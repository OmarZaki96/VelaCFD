// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's massSource fvModel (translated to type
// foundationMassSource): a mass flow rate (kg/s, a Function1 of time) spread
// over the cells of a zone by volume, S_i = V_i/V_zone*massFlowRate. The
// continuity and pressure equations take S as an explicit source; every
// other equation takes S times the field's value in the source, which each
// field's file gives in its `sources` dictionary (OpenFOAM 13 fvFieldSource
// conditions): source -= S sourceCoeff, diag += S internalCoeff on the
// right-hand side, sourceCoeff = (1 - internalCoeff) sourceValue.
//
// Field source conditions: uniformInletOutlet (uniformInletValue; internal
// coefficient 1 where S <= 0), uniformFixedValue (uniformValue), internal,
// turbulentIntensityKineticEnergy (1.5 I^2 |U|^2 with U's value in the
// source), turbulentMixingLengthDissipationRate (Cmu^0.75 k^1.5/L),
// turbulentMixingLengthFrequency (k^0.5/(Cmu^0.25 L)); the energy takes T's
// condition (he of the source temperature and the species' source values
// at the cell pressure) or uniformInletOutletEnergyTemperature /
// uniformFixedEnergyTemperature (uniformInletHe / uniformHe).

#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::fv {

namespace fs = std::filesystem;

namespace {

// A scalar given plain or dimensioned ("[0 1 0 0 0 0 0] 0.01", or with a
// name in front, as OpenFOAM 14 writes the field sources back).
double plainOrDimensioned(const io::Dictionary& e, const std::string& key) {
    io::TokenStream ts(e.lookupStream(key), e.path() + "/" + key);
    if (!ts.eof() && ts.peek().isWord()) ts.next();
    if (!ts.eof() && ts.peek().isPunct('[')) io::readDimensions(ts);
    double v = 0;
    io::readValue(ts, v);
    ts.expectEnd();
    return v;
}

// source += V S psi where S > 0, diag -= V S where S < 0 (a free function:
// CUDA rejects device lambdas in private member functions).
template <class T>
void addSuSpSource(const scalar* V, const scalar* s, FvMatrix<T>& eqn) {
    const label nc = eqn.psi().context().nCells();
    const T* psi = eqn.psi().internal().data();
    T* src = eqn.source().data();
    scalar* diag = eqn.ldu().diag().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar m = V[c] * s[c];
            if (m > 0)
                src[c] += m * psi[c];
            else
                diag[c] -= m;
        });
}

// One field's source condition.
struct FieldSource {
    std::string type;
    std::unique_ptr<Function1<scalar>> sValue;  // scalar uniform values
    std::unique_ptr<Function1<Vec3>> vValue;    // vector uniform values
    scalar intensity = 0, mixingLength = 0, Cmu = scalar(0.09);
    std::string other;    // U of turbulentIntensityKineticEnergy, k of the mixing-length ones
    bool energy = false;  // uniform he given (the *EnergyTemperature types)
};

class FoundationMassSource final : public FvOption, public VoFPhaseSource {
public:
    FoundationMassSource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        sel_.read(coeffs(), host);
        // OpenFOAM 13 phase massSource (multiphaseEuler): the fields of the
        // phase (U.<phase>, T.<phase>, ...) and its continuity, the density
        // thermo:rho.<phase>.
        // OpenFOAM 14 VoF phase sources (below) name the mixture's fields:
        // the phase is an Euler-Euler phase only when it has its own U or T.
        const std::string ph = coeffs().getOrDefault<std::string>("phase", "");
        const fs::path t0 = fs::path(host.dir(host.startTime));
        if (!ph.empty() && (fs::exists(t0 / ("U." + ph)) || fs::exists(t0 / ("T." + ph)))) phase_ = ph;
        const std::string sfx = phase_.empty() ? "" : "." + phase_;
        if (!phase_.empty()) rhoName_ = "thermo:rho" + sfx;
        // volumeSource (incompressible solvers): a volumetric flow rate
        // (m3/s), the continuity source of the pressure equation.
        volume_ = type_ == "foundationVolumeSource";
        if (volume_ && !host.volumeSources)
            io::refuse("fvModels", name_ + ": volumeSource is supported in the incompressible solvers only");
        mdot_ = Function1<scalar>::New(volume_ ? "volumetricFlowRate" : "massFlowRate", coeffs());
        // OpenFOAM 14 phase volumeSource (incompressibleVoF): a source of the
        // phase's fraction and of the mixture's continuity; the momentum
        // equation takes it times the phase's density.
        // OpenFOAM 14 phase massSource (compressibleVoF): a source of the
        // phase's continuity; the mixture's momentum, energy and turbulence
        // equations take it mass-weighted (the solver adds the phase terms).
        if (const io::Entry* pe = phase_.empty() ? coeffs().findEntry("phase") : nullptr) {
            if (!volume_ && host.volumeSources)
                io::refuse("fvModels", name_ +
                                           ": massSource of one phase is supported in compressibleVoF "
                                           "(incompressibleVoF takes volumeSource)");
            vofPhase_ = io::toString(pe->stream());
            alphaName_ = coeffs().getOrDefault<std::string>("alpha", "alpha." + vofPhase_);
            if (volume_) rhoPhase_ = phaseDensity(host, vofPhase_);
        }
        readSources(host);
        std::vector<std::string> names;
        for (const auto& [f, s] : sources_) names.push_back(f);
        if (sources_.count("T" + sfx)) {
            heName_ = energyName(host, phase_) + sfx;
            names.push_back(heName_);
        }
        if (!rhoName_.empty()) names.push_back(rhoName_);
        setFieldNames(names);
    }

    // OpenFOAM 13 population balance size groups f<i>.<phase> without a
    // file of their own are made from fDefault.<phase>, sources included.
    label applyToField(const std::string& field) const override {
        const label i = FvOption::applyToField(field);
        if (i >= 0 || phase_.empty()) return i;
        const std::string sfx = "." + phase_;
        if (field.size() <= sfx.size() + 1 || field[0] != 'f' ||
            field.compare(field.size() - sfx.size(), sfx.size(), sfx) != 0)
            return -1;
        for (std::size_t k = 1; k < field.size() - sfx.size(); ++k)
            if (field[k] < '0' || field[k] > '9') return -1;
        return FvOption::applyToField("fDefault" + sfx);
    }
    const std::string& phaseFraction() const override { return alphaName_; }
    void correctVoF() override {}
    // fvModels.source(alpha): Su = S_i/V_i in the zone, Sp = 0.
    void phaseSuSp(Array<scalar>& Su, Array<scalar>& Sp) override {
        const label nc = host_.ctx.nCells();
        const auto& vol = host_.ctx.mesh().hostGeometry().cellVolumes;
        const std::vector<scalar> s = rates();
        std::vector<scalar> su(static_cast<std::size_t>(nc), scalar(0));
        for (std::size_t i = 0; i < s.size(); ++i) su[sel_.cells[i]] = s[i] / vol[sel_.cells[i]];
        Su.assign(su);
        Sp.assign(std::vector<scalar>(static_cast<std::size_t>(nc), scalar(0)));
    }
    bool phaseContinuity(Array<scalar>& S) override {
        if (vofPhase_.empty() || !volume_) return false;
        const label nc = host_.ctx.nCells();
        const std::vector<scalar> s = rates();
        std::vector<scalar> o(static_cast<std::size_t>(nc), scalar(0));
        for (std::size_t i = 0; i < s.size(); ++i) o[sel_.cells[i]] = s[i];
        S.assign(o);
        return true;
    }
    bool phaseMass(Array<scalar>& S, Array<scalar>& T, Array<Vec3>& U) override {
        if (vofPhase_.empty() || volume_) return false;
        const label nc = host_.ctx.nCells();
        const std::vector<scalar> s = rates();
        // The energy source takes he(T of the condition): a condition with
        // an implicit part (inletOutlet, internal) is not supported here.
        for (const scalar c : internalCoeff(source("T"), s))
            if (c != 0)
                io::refuse("fvModels", name() + ": the " + source("T").type +
                                           " source condition of T of a phase massSource is not supported "
                                           "(uniformFixedValue is)");
        if (source("T").energy)
            io::refuse("fvModels", name() + ": an energy source condition of a phase massSource is not supported");
        const std::vector<scalar> Ts = sourceValue("T", s);
        const std::vector<Vec3> Us = vectorValue("U", s);
        std::vector<scalar> o(static_cast<std::size_t>(nc), scalar(0)), ot(static_cast<std::size_t>(nc), scalar(0));
        std::vector<Vec3> ou(static_cast<std::size_t>(nc), Vec3{});
        for (std::size_t i = 0; i < s.size(); ++i) {
            const auto c = static_cast<std::size_t>(sel_.cells[i]);
            o[c] = s[i];
            ot[c] = Ts[i];
            ou[c] = Us[i];
        }
        S.assign(o);
        T.assign(ot);
        U.assign(ou);
        continuityUsed_ = true;
        return true;
    }

    bool addMassSource(scalar* S) override {
        const std::vector<scalar> s = rates();
        Array<label> cells;
        cells.assign(sel_.cells);
        Array<scalar> d;
        d.assign(s);
        const label* c = cells.data();
        const scalar* v = d.data();
        parallel_for(sel_.size(), VELA_LAMBDA(label i) { S[c[i]] += v[i]; });
        continuityUsed_ = true;
        return true;
    }

    void addSup(const volScalarField& /*rho*/, fvScalarMatrix& eqn, label fieldi) override { add(eqn, fieldi); }
    void addSup(const volScalarField& /*rho*/, fvVectorMatrix& eqn, label fieldi) override { add(eqn, fieldi); }
    void addSup(fvScalarMatrix& eqn, label fieldi) override {
        if (!volume_ && phase_.empty()) kinematic();
        add(eqn, fieldi);
    }
    void addSup(fvVectorMatrix& eqn, label fieldi) override {
        if (!volume_ && phase_.empty()) kinematic();
        add(eqn, fieldi);
    }

private:
    CellSelection sel_;
    std::unique_ptr<Function1<scalar>> mdot_;
    std::map<std::string, FieldSource> sources_;
    std::string heName_;
    std::string phase_, rhoName_;
    bool continuityUsed_ = false;
    bool volume_ = false;
    std::string vofPhase_, alphaName_;  // phase volume/massSource (OpenFOAM 14 VoF)
    scalar rhoPhase_ = 1;

    // rho of constant/physicalProperties.<phase> (OpenFOAM reads it there).
    static scalar phaseDensity(const OptionsHost& host, const std::string& phase) {
        const fs::path p = fs::path(host.dir("constant")) / ("physicalProperties." + phase);
        if (!fs::exists(p)) io::refuse("fvModels", "volumeSource of phase " + phase + ": no " + p.string());
        io::ParseOptions po;
        po.caseDir = host.caseDir;
        const io::Dictionary d = io::readDictionary(p.string(), po);
        const io::TokenList& t = d.lookupStream("rho");
        for (auto it = t.rbegin(); it != t.rend(); ++it)
            if (it->isNumber()) return static_cast<scalar>(it->number());
        return static_cast<scalar>(d.get<double>("rho"));
    }

    // The thermophysical model of the fields: the phase's (Euler-Euler) or
    // the solver's.
    const thermo::FluidThermo* phaseThermo() const {
        if (!phase_.empty()) return host_.phaseThermo ? host_.phaseThermo(phase_) : nullptr;
        return host_.thermo;
    }

    [[noreturn]] void kinematic() const {
        io::refuse("fvModels", name() +
                                   ": massSource is supported in the compressible multicomponentFluid solver "
                                   "only");
    }

    // S_i = V_i/V_zone massFlowRate (kg/s), as OpenFOAM's fvTotalSource.
    std::vector<scalar> rates() const {
        const auto& vol = host_.ctx.mesh().hostGeometry().cellVolumes;
        const scalar m = mdot_->value(host_.time());
        std::vector<scalar> s(sel_.cells.size());
        for (std::size_t i = 0; i < s.size(); ++i) s[i] = (vol[sel_.cells[i]] / sel_.V) * m;
        return s;
    }

    static std::string energyName(const OptionsHost& host, const std::string& phase) {
        for (const char* f : {"physicalProperties", "thermophysicalProperties"}) {
            const fs::path p = fs::path(host.dir("constant")) / (phase.empty() ? std::string(f) : f + ("." + phase));
            if (!fs::exists(p)) continue;
            io::ParseOptions po;
            po.caseDir = host.caseDir;
            const io::Dictionary d = io::readDictionary(p.string(), po);
            if (const io::Dictionary* t = d.findDict("thermoType")) {
                const std::string e = t->getOrDefault<std::string>("energy", "sensibleEnthalpy");
                return e.find("Enthalpy") != std::string::npos ? "h" : "e";
            }
        }
        return "h";
    }

    void readSources(const OptionsHost& host) {
        const fs::path dir = fs::path(host.timeDir(host.startTime));
        std::error_code ec;
        for (const auto& de : fs::directory_iterator(dir, ec)) {
            if (!de.is_regular_file()) continue;
            std::string f = de.path().filename().string();
            const bool orig = f.size() > 5 && f.compare(f.size() - 5, 5, ".orig") == 0;
            if (orig) {
                f = f.substr(0, f.size() - 5);
                if (fs::exists(dir / f)) continue;
            }
            // (a phase source reads the files of that phase, f.<phase>)
            if (!phase_.empty()) {
                const std::string sfx = "." + phase_;
                if (f.size() <= sfx.size() || f.compare(f.size() - sfx.size(), sfx.size(), sfx) != 0) continue;
                if (f.find('.') != f.size() - sfx.size()) continue;
            } else if (f.find('.') != std::string::npos) {
                continue;
            }
            {
                std::ifstream in(de.path());
                std::stringstream ss;
                ss << in.rdbuf();
                if (ss.str().find("sources") == std::string::npos) continue;
            }
            io::ParseOptions po;
            po.caseDir = host.caseDir;
            const io::Dictionary d = io::readDictionary(de.path().string(), po);
            const io::Dictionary* s = d.findDict("sources");
            if (!s) continue;
            const io::Dictionary* e = s->findDict(name());
            if (!e) continue;
            // A vector field: internalField uniform (x y z) or List<vector>.
            bool vec = false;
            if (const io::Entry* in = d.findEntry("internalField"); in && in->isStream()) {
                const std::string t = io::toString(in->stream());
                vec = t.find('(') < t.find_first_of("0123456789.-") || t.find("List<vector>") != std::string::npos;
            }
            sources_[f] = readSource(*e, f, vec);
        }
        const std::string U = phase_.empty() ? "U" : "U." + phase_;
        if (!sources_.count(U))
            io::refuse("fvModels", name() + ": massSource needs a `sources { " + name() + " { ... } }` entry in " +
                                       (dir / U).string());
    }

    FieldSource readSource(const io::Dictionary& e, const std::string& field, bool vec) const {
        FieldSource s;
        s.type = e.get<std::string>("type");
        // OpenFOAM 14's names of the same conditions.
        if (s.type == "turbulentKineticEnergy") s.type = "turbulentIntensityKineticEnergy";
        if (s.type == "turbulentEpsilon") s.type = "turbulentMixingLengthDissipationRate";
        if (s.type == "turbulentOmega") s.type = "turbulentMixingLengthFrequency";
        const auto uniform = [&](const char* key) {
            if (vec)
                s.vValue = Function1<Vec3>::New(key, e);
            else
                s.sValue = Function1<scalar>::New(key, e);
        };
        if (s.type == "uniformInletOutlet") {
            uniform("uniformInletValue");
        } else if (s.type == "uniformFixedValue") {
            uniform("uniformValue");
        } else if (s.type == "internal") {
        } else if (s.type == "turbulentIntensityKineticEnergy") {
            s.intensity = static_cast<scalar>(plainOrDimensioned(e, "intensity"));
            s.other = e.getOrDefault<std::string>("U", "U");
        } else if (s.type == "turbulentMixingLengthDissipationRate" || s.type == "turbulentMixingLengthFrequency") {
            s.mixingLength = static_cast<scalar>(plainOrDimensioned(e, "mixingLength"));
            s.other = e.getOrDefault<std::string>("k", "k");
            s.Cmu = static_cast<scalar>(e.getOrDefault<double>("Cmu", 0.09));
        } else if (s.type == "uniformInletOutletEnergyTemperature") {
            s.sValue = Function1<scalar>::New("uniformInletHe", e);
            s.energy = true;
        } else if (s.type == "uniformFixedEnergyTemperature") {
            s.sValue = Function1<scalar>::New("uniformHe", e);
            s.energy = true;
        } else {
            io::refuse("fvModels", name() + ": the " + s.type + " source condition of " + field +
                                       " is not supported (uniformInletOutlet, uniformFixedValue, internal, "
                                       "turbulentIntensityKineticEnergy, turbulentMixingLength*)");
        }
        return s;
    }

    // internalCoeff of a condition on the zone cells.
    static std::vector<scalar> internalCoeff(const FieldSource& s, const std::vector<scalar>& S) {
        std::vector<scalar> ic(S.size(), 0);
        const bool inletOutlet = s.type == "uniformInletOutlet" || s.type == "uniformInletOutletEnergyTemperature" ||
                                 s.type == "turbulentIntensityKineticEnergy" ||
                                 s.type == "turbulentMixingLengthDissipationRate" ||
                                 s.type == "turbulentMixingLengthFrequency";
        for (std::size_t i = 0; i < S.size(); ++i) {
            if (s.type == "internal")
                ic[i] = 1;
            else if (inletOutlet)
                ic[i] = S[i] <= 0 ? scalar(1) : scalar(0);  // neg0
        }
        return ic;
    }

    const FieldSource& source(const std::string& f) const {
        auto it = sources_.find(f);
        if (it == sources_.end())
            io::refuse("fvModels", name() + ": field " + f + " has no source condition for " + name() +
                                       " (a `sources` entry in its file)");
        return it->second;
    }

    std::vector<scalar> internalValues(const std::string& f) const {
        const volScalarField* p = host_.ctx.registry().scalarField(f);
        if (!p && phaseThermo()) {
            const thermo::FluidThermo& th = *phaseThermo();
            for (label i = 0; i < th.nSpecies(); ++i)
                if (th.Y(i).name() == f) p = &th.Y(i);
            if (f == th.T().name()) p = &th.T();
            if (f == th.p().name()) p = &th.p();
        }
        if (!p) io::refuse("fvModels", name() + ": field " + f + " is not available to the mass source");
        const std::vector<scalar> all = p->internal().toHost();
        std::vector<scalar> v(sel_.cells.size());
        for (std::size_t i = 0; i < v.size(); ++i) v[i] = all[sel_.cells[i]];
        return v;
    }
    std::vector<Vec3> internalVectors(const std::string& f) const {
        const volVectorField* p = host_.ctx.registry().vectorField(f);
        if (!p) io::refuse("fvModels", name() + ": field " + f + " is not available to the mass source");
        const std::vector<Vec3> all = p->internal().toHost();
        std::vector<Vec3> v(sel_.cells.size());
        for (std::size_t i = 0; i < v.size(); ++i) v[i] = all[sel_.cells[i]];
        return v;
    }

    // sourceValue of a scalar field's condition.
    std::vector<scalar> sourceValue(const std::string& f, const std::vector<scalar>& S) const {
        const FieldSource& s = source(f);
        const scalar t = static_cast<scalar>(host_.time());
        if (s.sValue) return std::vector<scalar>(S.size(), s.sValue->value(t));
        if (s.type == "internal") return internalValues(f);
        if (s.type == "turbulentIntensityKineticEnergy") {
            const std::vector<Vec3> U = vectorValue(s.other, S);
            std::vector<scalar> r(S.size());
            for (std::size_t i = 0; i < r.size(); ++i) r[i] = scalar(1.5) * (s.intensity * s.intensity) * magSqr(U[i]);
            return r;
        }
        const std::vector<scalar> k = value(s.other, S);
        std::vector<scalar> r(S.size());
        for (std::size_t i = 0; i < r.size(); ++i) {
            if (s.type == "turbulentMixingLengthDissipationRate")
                r[i] = std::pow(s.Cmu, scalar(0.75)) * k[i] * std::sqrt(k[i]) / s.mixingLength;
            else
                r[i] = std::sqrt(k[i]) / (std::pow(s.Cmu, scalar(0.25)) * s.mixingLength);
        }
        return r;
    }
    std::vector<Vec3> sourceVector(const std::string& f, const std::vector<scalar>& S) const {
        const FieldSource& s = source(f);
        if (s.vValue) return std::vector<Vec3>(S.size(), s.vValue->value(host_.time()));
        if (s.type == "internal") return internalVectors(f);
        io::refuse("fvModels", name() + ": the " + s.type + " source condition of " + f + " is not supported");
    }

    // value = sourceCoeff + internalCoeff*internal.
    std::vector<scalar> value(const std::string& f, const std::vector<scalar>& S) const {
        const std::vector<scalar> ic = internalCoeff(source(f), S), sv = sourceValue(f, S), in = internalValues(f);
        std::vector<scalar> r(S.size());
        for (std::size_t i = 0; i < r.size(); ++i) r[i] = (1 - ic[i]) * sv[i] + ic[i] * in[i];
        return r;
    }
    std::vector<Vec3> vectorValue(const std::string& f, const std::vector<scalar>& S) const {
        const std::vector<scalar> ic = internalCoeff(source(f), S);
        const std::vector<Vec3> sv = sourceVector(f, S), in = internalVectors(f);
        std::vector<Vec3> r(S.size());
        for (std::size_t i = 0; i < r.size(); ++i) r[i] = (1 - ic[i]) * sv[i] + ic[i] * in[i];
        return r;
    }

    // he of the source: T's condition (or a given he) with the species'
    // source values, at the cell pressure.
    std::vector<scalar> heSourceValue(const std::vector<scalar>& S) const {
        const std::string Tn = phase_.empty() ? "T" : "T." + phase_;
        const FieldSource& Ts = source(Tn);
        if (Ts.energy) return std::vector<scalar>(S.size(), Ts.sValue->value(host_.time()));
        const thermo::FluidThermo* th = phaseThermo();
        if (!th) io::refuse("fvModels", name() + ": the energy source needs the thermophysical model");
        const std::vector<scalar> T = sourceValue(Tn, S);
        const std::vector<scalar> p = internalValues(th->p().name());
        const auto& set = th->settings();
        std::vector<scalar> he(S.size());
        if (!set.multiComponent()) {
            for (std::size_t i = 0; i < he.size(); ++i) he[i] = set.props.HE(p[i], T[i]);
            return he;
        }
        const int n = static_cast<int>(set.speciesProps.size());
        std::vector<std::vector<scalar>> Y(static_cast<std::size_t>(n));
        std::vector<const scalar*> Yp(static_cast<std::size_t>(n));
        for (int k = 0; k < n; ++k) {
            Y[static_cast<std::size_t>(k)] = value(set.species[static_cast<std::size_t>(k)], S);
            Yp[static_cast<std::size_t>(k)] = Y[static_cast<std::size_t>(k)].data();
        }
        for (std::size_t i = 0; i < he.size(); ++i)
            he[i] = thermo::mixSpecies(set.speciesProps.data(), n, Yp.data(), static_cast<label>(i)).HE(p[i], T[i]);
        return he;
    }

public:
    // Public only because it holds extended __device__ lambdas (nvcc).
    template <class T>
    void add(FvMatrix<T>& eqn, label fieldi) {
        // (the field the option matched: Euler-Euler phase equations may
        // name their matrix field without the phase)
        const std::string f =
            phase_.empty() || fieldi < 0 ? eqn.psi().name() : fieldNames()[static_cast<std::size_t>(fieldi)];
        const std::vector<scalar> S = rates();
        if constexpr (std::is_same_v<T, scalar>) {
            if (!rhoName_.empty() && f == rhoName_) {
                // The phase continuity (OpenFOAM fvTotalSource::addSource):
                // the mass rate itself.
                continuityUsed_ = true;
                Array<label> cells;
                cells.assign(sel_.cells);
                Array<scalar> ds;
                ds.assign(S);
                const label* c = cells.data();
                const scalar* a = ds.data();
                scalar* src = eqn.source().data();
                parallel_for(sel_.size(), VELA_LAMBDA(label i) { src[c[i]] += a[i]; });
                return;
            }
        }
        if (!continuityUsed_ && !volume_ && phase_.empty())
            io::refuse("fvModels", name() +
                                       ": massSource is supported in the multicomponentFluid solver with "
                                       "clouds only (its continuity source is not applied here)");
        const bool he = f == heName_;
        const std::vector<scalar> ic =
            internalCoeff(he ? source(phase_.empty() ? std::string("T") : "T." + phase_) : source(f), S);
        std::vector<T> su(S.size());
        std::vector<scalar> sp(S.size());
        if constexpr (std::is_same_v<T, Vec3>) {
            const std::vector<Vec3> sv = sourceVector(f, S);
            for (std::size_t i = 0; i < S.size(); ++i) su[i] = (S[i] * (1 - ic[i])) * sv[i];
        } else {
            const std::vector<scalar> sv = he ? heSourceValue(S) : sourceValue(f, S);
            for (std::size_t i = 0; i < S.size(); ++i) su[i] = S[i] * ((1 - ic[i]) * sv[i]);
        }
        for (std::size_t i = 0; i < S.size(); ++i) sp[i] = S[i] * ic[i];
        if constexpr (std::is_same_v<T, Vec3>) {
            // A phase source in the mixture momentum equation: rho_phase
            // times the volumetric source (OpenFOAM's eqn += rhoi*volEqn).
            if (!vofPhase_.empty() && volume_)
                for (std::size_t i = 0; i < S.size(); ++i) {
                    su[i] = rhoPhase_ * su[i];
                    sp[i] = rhoPhase_ * sp[i];
                }
        }
        Array<label> cells;
        cells.assign(sel_.cells);
        Array<T> dsu;
        dsu.assign(su);
        Array<scalar> dsp;
        dsp.assign(sp);
        const label* c = cells.data();
        const T* a = dsu.data();
        const scalar* b = dsp.data();
        T* src = eqn.source().data();
        scalar* diag = eqn.ldu().diag().data();
        // OpenFOAM: eqn == model source, whose source -= S sourceCoeff and
        // diag += S internalCoeff.
        parallel_for(
            sel_.size(), VELA_LAMBDA(label i) {
                src[c[i]] += a[i];
                diag[c[i]] -= b[i];
            });
    }

private:
};

// OpenFOAM 13 zeroDimensionalFixedPressure (fvConstraint and fvModel pair,
// type foundationZeroDimensionalFixedPressure): holds the pressure of a
// zero-dimensional case at a Function1 of time by adding or removing mass.
// The constraint keeps a source S (kg/m3/s, written as
// zeroDimensionalFixedPressure:source once it exists): each pressure
// equation first takes S back out, sets S to its residual at the target
// pressure, (A p_t - b)/V, and adds it again, so that it solves to p_t. The
// model adds S as the mass source of the continuity and pressure equations
// and S psi to every other density-weighted equation, explicitly where S > 0
// and implicitly where S < 0 (OpenFOAM -SuSp(-S, psi)). S is zero until the
// first pressure equation, also on a restart (OpenFOAM reads it from the
// directory of the time being solved).
class ZeroDimensionalFixedPressure final : public FvOption {
public:
    ZeroDimensionalFixedPressure(std::string name, std::string type, const io::Dictionary& dict,
                                 const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        pName_ = coeffs().getOrDefault<std::string>("p", "p");
        rhoName_ = coeffs().getOrDefault<std::string>("rho", "rho");
        p_ = Function1<scalar>::New("pressure", coeffs());
        for (const auto& pt : host.ctx.patches())
            if (pt.size > 0 && pt.type != "empty")
                io::refuse("fvConstraints", name_ +
                                                ": zeroDimensionalFixedPressure needs a zero-dimensional mesh (patch " +
                                                pt.name + " is not empty)");
        setFieldNames({"*"});
        host.log << "    Setting pressure of " << pName_ << " for zero-dimensional mesh\n";
    }

    // Every field's equation except those of the pressure and the density
    // (OpenFOAM addsSupToField: all; those two take the mass source).
    label applyToField(const std::string& field) const override {
        return field == pName_ || field == rhoName_ ? -1 : 0;
    }

    bool addMassSource(scalar* S) override {
        if (!exists_) return true;
        const scalar* s = S_.data();
        const scalar* V = host_.ctx.mesh().view().V;
        parallel_for(host_.ctx.nCells(), VELA_LAMBDA(label c) { S[c] += V[c] * s[c]; });
        return true;
    }

    bool constrainPressure(fvScalarMatrix& pEqn) override {
        if (pEqn.psi().name() != pName_) return false;
        const label nc = host_.ctx.nCells();
        if (!exists_) {
            fillArray(S_, nc, scalar(0));
            exists_ = true;
        }
        const scalar* V = host_.ctx.mesh().view().V;
        scalar* b = pEqn.source().data();
        scalar* s = S_.data();
        // pEqn += S: the previous source out again.
        parallel_for(nc, VELA_LAMBDA(label c) { b[c] -= V[c] * s[c]; });
        // S = pEqn & p_t: the residual per volume at the target pressure.
        Array<scalar>& p = pEqn.psi().internal();
        Array<scalar> keep = p.clone();
        const scalar pt = p_->value(host_.time());
        scalar* pp = p.data();
        parallel_for(nc, VELA_LAMBDA(label c) { pp[c] = pt; });
        const Array<scalar> r = pEqn.applyToPsi();
        const scalar* kp = keep.data();
        parallel_for(nc, VELA_LAMBDA(label c) { pp[c] = kp[c]; });
        const scalar* rr = r.data();
        // pEqn -= S.
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                s[c] = rr[c];
                b[c] += V[c] * rr[c];
            });
        return true;
    }

    void addSup(const volScalarField& /*rho*/, fvScalarMatrix& eqn, label /*fieldi*/) override { add(eqn); }
    void addSup(const volScalarField& /*rho*/, fvVectorMatrix& eqn, label /*fieldi*/) override { add(eqn); }
    void addSup(fvScalarMatrix& /*eqn*/, label) override { incompressible(); }
    void addSup(fvVectorMatrix& /*eqn*/, label) override { incompressible(); }

    std::vector<io::FieldData> writeData() const override {
        if (!exists_) return {};
        io::FieldData out;
        out.name = "zeroDimensionalFixedPressure:source";
        out.className = "volScalarField::Internal";
        out.nComponents = 1;
        out.dimensions.exponents = {1, -3, -1, 0, 0, 0, 0};
        const std::vector<scalar> h = S_.toHost();
        bool uniform = true;
        for (scalar x : h) uniform = uniform && x == h.front();
        out.internalUniform = uniform && !h.empty();
        if (out.internalUniform)
            out.internal.push_back(static_cast<double>(h.front()));
        else
            for (scalar x : h) out.internal.push_back(static_cast<double>(x));
        return {out};
    }

private:
    std::string pName_, rhoName_;
    std::unique_ptr<Function1<scalar>> p_;
    Array<scalar> S_;
    bool exists_ = false;

    [[noreturn]] void incompressible() const {
        io::refuse("fvModels", name() + ": zeroDimensionalFixedPressure is supported in the compressible solvers only");
    }

    // RHS + S psi: source += V S psi where S > 0, diag -= V S where S < 0.
    template <class T>
    void add(FvMatrix<T>& eqn) {
        if (!exists_) return;
        addSuSpSource(host_.ctx.mesh().view().V, S_.data(), eqn);
    }
};

}  // namespace

std::unique_ptr<FvOption> makeMassSourceOption(const std::string& name, const std::string& type,
                                               const io::Dictionary& dict, const OptionsHost& host) {
    if (type == "foundationZeroDimensionalFixedPressure")
        return std::make_unique<ZeroDimensionalFixedPressure>(name, type, dict, host);
    if (type != "foundationMassSource" && type != "foundationVolumeSource") return nullptr;
    return std::make_unique<FoundationMassSource>(name, type, dict, host);
}

}  // namespace vela::fv
