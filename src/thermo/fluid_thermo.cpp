// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// hePsiThermo / heRhoThermo for a pure mixture: property evaluation on the
// device, the energy boundary conditions derived from T's, and reading of
// constant/thermophysicalProperties.
#include "vela/thermo/fluid_thermo.hpp"

#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::thermo {

double universalGasConstant() { return 1e3 * (kAvogadro * kBoltzmann); }

namespace {

using L = io::UnreadLevel;

const std::vector<io::UnreadRule> thermoRules = {
    // Comments and alternatives that tutorials keep in the file.
    {"mixture/specie/nMoles", L::quiet},
    {"mixture/specie/massFraction", L::quiet},
    // pRef of the buoyant tutorials (hotRoom), which OpenFOAM v1912 does
    // not read either.
    {"pRef", L::quiet},
};

std::string word(const io::Dictionary& d, const char* key) { return d.get<std::string>(key); }

// constAnIso: kappa (k1 k2 k3) along the axes e1, e2, e3 of the file's
// cartesian coordinateSystem; returns sum k_i e_i e_i^T in global axes.
// The rotation is given by two orthogonal axes (rotation or
// coordinateRotation, type axes or axesRotation) or is none.
SymmTensor anisotropicKappa(const io::Dictionary& d, const Vec3& k, const std::string& file) {
    const auto refuse = [&](const std::string& what) {
        io::refuse("thermophysicalProperties", file + ": constAnIso " + what);
    };
    if (!d.isDict("coordinateSystem"))
        throw std::runtime_error(file + ": transport constAnIso needs a coordinateSystem dictionary");
    const io::Dictionary& cs = d.subDict("coordinateSystem");
    const std::string type = cs.getOrDefault<std::string>("type", "cartesian");
    if (type != "cartesian") refuse("coordinateSystem type " + type + " (cartesian is supported)");
    if (cs.found("origin")) cs.findEntry("origin")->markUsed();  // a translation: no effect on kappa
    Vec3 e[3] = {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}};
    const io::Dictionary* rd = cs.isDict("rotation")             ? &cs.subDict("rotation")
                               : cs.isDict("coordinateRotation") ? &cs.subDict("coordinateRotation")
                                                                 : nullptr;
    const io::Dictionary& axes = rd ? *rd : cs;
    if (rd) {
        const std::string rt = rd->getOrDefault<std::string>("type", "axes");
        if (rt == "none") return SymmTensor(k.x, 0, 0, k.y, 0, k.z);
        if (rt != "axes" && rt != "axesRotation")
            refuse("rotation type " + rt + " (axes, axesRotation and none are supported)");
    }
    const bool h1 = axes.found("e1"), h2 = axes.found("e2"), h3 = axes.found("e3");
    if (h1 + h2 + h3 == 0 && !rd) return SymmTensor(k.x, 0, 0, k.y, 0, k.z);
    if (h1 + h2 + h3 != 2) refuse("rotation: give exactly two of e1, e2, e3");
    const auto unit = [&](const char* key) {
        const Vec3 v = axes.get<Vec3>(key);
        const scalar m = mag(v);
        if (!(m > 0)) throw std::runtime_error(file + ": coordinate axis " + key + " is zero");
        return v / m;
    };
    const auto cross = [](const Vec3& a, const Vec3& b) {
        return Vec3{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
    };
    Vec3 a, b;
    if (h1 && h3) {
        a = unit("e1");
        b = unit("e3");
        e[0] = a, e[2] = b, e[1] = cross(b, a);
    } else if (h1 && h2) {
        a = unit("e1");
        b = unit("e2");
        e[0] = a, e[1] = b, e[2] = cross(a, b);
    } else {
        a = unit("e2");
        b = unit("e3");
        e[1] = a, e[2] = b, e[0] = cross(a, b);
    }
    const scalar ab = a.x * b.x + a.y * b.y + a.z * b.z;
    if (ab > scalar(1e-9) || ab < scalar(-1e-9)) refuse("rotation: axes that are not orthogonal");
    const scalar kk[3] = {k.x, k.y, k.z};
    SymmTensor K;
    for (int i = 0; i < 3; ++i) {
        const Vec3& v = e[i];
        K.xx += kk[i] * v.x * v.x;
        K.xy += kk[i] * v.x * v.y;
        K.xz += kk[i] * v.x * v.z;
        K.yy += kk[i] * v.y * v.y;
        K.yz += kk[i] * v.y * v.z;
        K.zz += kk[i] * v.z * v.z;
    }
    return K;
}

}  // namespace

ThermoSettings readThermophysicalProperties(const io::Case& c, const std::string& phase) {
    ThermoSettings s;
    s.file = c.constantDir() + "/thermophysicalProperties" + (phase.empty() ? "" : "." + phase);
    if (!io::fileExists(s.file)) {
        io::refuse("thermophysicalProperties",
                   "constant/thermophysicalProperties not found; compressible solvers need it (OpenFOAM.org "
                   "physicalProperties files are not read yet)");
    }
    s.dict = io::readDictionary(s.file, c.parseOptions());
    io::notices().watch(s.dict, s.file, thermoRules);
    const io::Dictionary& tt = s.dict.subDict("thermoType");
    s.type = word(tt, "type");
    const std::string mixture = word(tt, "mixture");
    const auto refuseModel = [&](const std::string& what, const std::string& name, const std::string& supported) {
        io::refuse("thermophysicalProperties",
                   s.file + ": " + what + " " + name + " is not implemented (supported: " + supported + ")");
    };
    if (s.type != "hePsiThermo" && s.type != "heRhoThermo" && s.type != "heSolidThermo")
        refuseModel("type", s.type, "hePsiThermo, heRhoThermo, heSolidThermo");
    if (mixture != "pureMixture") refuseModel("mixture", mixture, "pureMixture");
    if (tt.found("properties"))
        refuseModel("properties", word(tt, "properties"), "the specie/thermo/transport form; liquidProperties later");
    const std::string transport = word(tt, "transport");
    const std::string thermo = word(tt, "thermo");
    const std::string eos = word(tt, "equationOfState");
    const std::string specie = word(tt, "specie");
    const std::string energy = word(tt, "energy");
    const bool solid = s.type == "heSolidThermo";
    if (solid) {
        // Isotropic solid with constant properties (the multi-region
        // tutorials' form).
        if (transport != "constIso" && transport != "constAnIso")
            refuseModel("transport", transport, "constIso, constAnIso for heSolidThermo");
        if (word(tt, "thermo") != "hConst") refuseModel("thermo", word(tt, "thermo"), "hConst for heSolidThermo");
        if (word(tt, "equationOfState") != "rhoConst")
            refuseModel("equationOfState", word(tt, "equationOfState"), "rhoConst for heSolidThermo");
        if (word(tt, "energy") != "sensibleEnthalpy")
            refuseModel("energy", word(tt, "energy"), "sensibleEnthalpy for heSolidThermo");
    } else if (transport != "const" && transport != "sutherland") {
        refuseModel("transport", transport, "const, sutherland");
    }
    if (thermo != "hConst" && thermo != "eConst" && thermo != "janaf")
        refuseModel("thermo", thermo, "hConst, eConst, janaf");
    if (eos != "perfectGas" && eos != "rhoConst" && eos != "incompressiblePerfectGas" && eos != "perfectFluid" &&
        eos != "rPolynomial")
        refuseModel("equationOfState", eos,
                    "perfectGas, rhoConst, incompressiblePerfectGas, perfectFluid, rPolynomial");
    // OpenFOAM v1912 builds hePsiThermo only with perfectGas (psi = 0 otherwise).
    if (eos != "perfectGas" && s.type == "hePsiThermo")
        refuseModel("equationOfState", eos + " with hePsiThermo", "perfectGas with hePsiThermo; use heRhoThermo");
    if (specie != "specie") refuseModel("specie", specie, "specie");
    if (energy != "sensibleEnthalpy" && energy != "sensibleInternalEnergy")
        refuseModel("energy", energy, "sensibleEnthalpy, sensibleInternalEnergy");

    const io::Dictionary& mix = s.dict.subDict("mixture");
    ThermoProperties& p = s.props;
    const io::Dictionary& sp = mix.subDict("specie");
    p.R = static_cast<scalar>(universalGasConstant() / sp.get<double>("molWeight"));
    p.eos = eos == "perfectGas"     ? ThermoProperties::perfectGas
            : eos == "rhoConst"     ? ThermoProperties::rhoConst
            : eos == "perfectFluid" ? ThermoProperties::perfectFluid
            : eos == "rPolynomial"  ? ThermoProperties::rPolynomial
                                    : ThermoProperties::incompressiblePerfectGas;
    if (eos != "perfectGas") {
        const io::Dictionary& ed = mix.subDict("equationOfState");
        if (eos == "rhoConst") {
            p.rho0 = static_cast<scalar>(ed.get<double>("rho"));
        } else if (eos == "perfectFluid") {
            // Its own gas constant replaces the specie's in every relation.
            p.R = static_cast<scalar>(ed.get<double>("R"));
            p.rho0 = static_cast<scalar>(ed.get<double>("rho0"));
        } else if (eos == "rPolynomial") {
            const auto c = ed.get<std::vector<double>>("C");
            if (c.size() != 5) throw std::runtime_error(ed.sourceName() + ": rPolynomial C needs 5 coefficients");
            for (int i = 0; i < 5; ++i) p.C[i] = static_cast<scalar>(c[i]);
        } else {
            p.pRef = static_cast<scalar>(ed.get<double>("pRef"));
        }
    }
    const io::Dictionary& td = mix.subDict("thermodynamics");
    if (thermo == "janaf") {
        p.capacity = ThermoProperties::janaf;
        p.Tlow = static_cast<scalar>(td.get<double>("Tlow"));
        p.Thigh = static_cast<scalar>(td.get<double>("Thigh"));
        p.Tcommon = static_cast<scalar>(td.get<double>("Tcommon"));
        if (!(p.Tlow < p.Thigh) || !(p.Tcommon > p.Tlow) || p.Tcommon > p.Thigh)
            throw std::runtime_error(td.sourceName() + ": janaf needs Tlow < Tcommon <= Thigh");
        for (const char* key : {"lowCpCoeffs", "highCpCoeffs"}) {
            const auto a = td.get<std::vector<double>>(key);
            if (a.size() != 7) throw std::runtime_error(td.sourceName() + ": " + key + " needs 7 coefficients");
            scalar* dst = key[0] == 'l' ? p.lowCp : p.highCp;
            // Mass basis, as OpenFOAM (molar coefficients times R).
            for (int i = 0; i < 7; ++i) dst[i] = static_cast<scalar>(a[i] * (universalGasConstant() / sp.get<double>("molWeight")));
        }
    } else {
        p.capacity = thermo == "hConst" ? ThermoProperties::hConst : ThermoProperties::eConst;
        p.c = static_cast<scalar>(td.get<double>(thermo == "hConst" ? "Cp" : "Cv"));
        p.Hf = static_cast<scalar>(td.get<double>("Hf"));
    }
    const io::Dictionary& tr = mix.subDict("transport");
    if (solid && transport == "constAnIso") {
        p.transport = ThermoProperties::constIso;
        const Vec3 k = tr.get<Vec3>("kappa");
        p.kappa0 = mag(k);
        s.anisotropic = true;
        s.kappaTensor = anisotropicKappa(s.dict, k, s.file);
    } else if (solid) {
        p.transport = ThermoProperties::constIso;
        p.kappa0 = static_cast<scalar>(tr.get<double>("kappa"));
    } else if (transport == "const") {
        p.transport = ThermoProperties::constTransport;
        p.mu0 = static_cast<scalar>(tr.get<double>("mu"));
        p.rPr = static_cast<scalar>(1.0 / tr.get<double>("Pr"));
    } else {
        p.transport = ThermoProperties::sutherland;
        p.As = static_cast<scalar>(tr.get<double>("As"));
        p.Ts = static_cast<scalar>(tr.get<double>("Ts"));
    }
    p.energy =
        energy == "sensibleEnthalpy" ? ThermoProperties::sensibleEnthalpy : ThermoProperties::sensibleInternalEnergy;
    s.dpdt = s.dict.getOrDefault<bool>("dpdt", true);
    s.updateT = s.dict.getOrDefault<bool>("updateT", true);
    if (!s.updateT)
        io::refuse("thermophysicalProperties", s.file + ": updateT false (T owned by another model) is not supported");
    return s;
}

// ============================================================== FluidThermo

namespace {

// Energy patch kinds (OpenFOAM heBoundaryTypes).
enum HeKind : int { heOther = 0, heFixed = 1, heGradient = 2, heMixed = 3 };

int energyKind(const fv::PatchField<scalar>& pf) {
    if (pf.isEmpty() || pf.coupled()) return heOther;
    const auto* m = dynamic_cast<const fv::MixedPatchField<scalar>*>(&pf);
    if (!m) {
        // Symmetry and wedge keep their constraint types.
        return heOther;
    }
    using K = fv::MixedPatchField<scalar>::Kind;
    switch (m->kind()) {
        case K::fixedValue:
        case K::calculated:
            return heFixed;
        case K::zeroGradient:
        case K::fixedGradient:
            return heGradient;
        default:
            return heMixed;
    }
}

}  // namespace

FluidThermo::FluidThermo(const fv::FvContext& ctx, const io::Case& c, const std::string& startTime,
                         fv::volScalarField& p)
    : FluidThermo(ctx, readThermophysicalProperties(c), c.readField("T", startTime), p) {}

FluidThermo::FluidThermo(const fv::FvContext& ctx, ThermoSettings settings, io::FieldData Tdata, fv::volScalarField& p)
    : settings_(std::move(settings)), ctx_(ctx), p_(p) {
    Tdata_ = std::move(Tdata);
    T_ = std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(ctx, Tdata_));
    const label nc = ctx.nCells();
    psi_ = std::make_unique<fv::volScalarField>(ctx, "thermo:psi", scalar(0), "calculated");
    mu_ = std::make_unique<fv::volScalarField>(ctx, "thermo:mu", scalar(0), "calculated");
    alpha_ = std::make_unique<fv::volScalarField>(ctx, "thermo:alpha", scalar(0), "calculated");
    if (!psiThermo()) rho_ = std::make_unique<fv::volScalarField>(ctx, "thermo:rho", scalar(0), "calculated");

    // Energy field: boundary conditions derived from T's.
    std::vector<fv::PatchFieldSpec<scalar>> specs(T_->nPatches());
    heKind_.assign(T_->nPatches(), heOther);
    for (label i = 0; i < T_->nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = T_->patchField(i);
        const int k = energyKind(pf);
        heKind_[i] = k;
        const std::size_t n = static_cast<std::size_t>(pf.size());
        auto& s = specs[i];
        switch (k) {
            case heFixed:
                s.type = "fixedValue";
                s.value.assign(n, scalar(0));
                break;
            case heGradient:
                s.type = "fixedGradient";
                s.gradient.assign(n, scalar(0));
                break;
            case heMixed:
                s.type = "mixed";
                s.refValue.assign(n, scalar(0));
                s.refGradient.assign(n, scalar(0));
                s.valueFraction.assign(n, scalar(1));
                break;
            default:
                s.type = pf.type();
                break;
        }
    }
    he_ = std::make_unique<fv::volScalarField>(ctx, energyName(settings_.props), std::vector<scalar>(nc, scalar(0)),
                                               specs);
    initEnergy();
    calculate(true);
}

FluidThermo::~FluidThermo() = default;

void FluidThermo::initEnergy() {
    // he = HE(p, T) on cells and boundary faces; gradient patches take the
    // snGrad of these values (OpenFOAM heThermo::init and
    // heBoundaryCorrection).
    const ThermoProperties tp = settings_.props;
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    const scalar* pc = p_.internal().data();
    const scalar* Tc = T_->internal().data();
    const scalar* pb = p_.boundary().data();
    const scalar* Tb = T_->boundary().data();
    scalar* hc = he_->internal().data();
    scalar* hb = he_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { hc[c] = tp.HE(pc[c], Tc[c]); });
    parallel_for(nb, VELA_LAMBDA(label b) { hb[b] = tp.HE(pb[b], Tb[b]); });
    he_->updateGhosts();
    const FvMeshView m = ctx_.mesh().view();
    const label nInt = ctx_.nInternalFaces();
    for (label i = 0; i < he_->nPatches(); ++i) {
        if (heKind_[i] == heOther) continue;
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(he_->patchField(i));
        const label s0 = mp.start(), b0 = mp.boundaryStart();
        if (heKind_[i] == heFixed) {
            scalar* rv = mp.refValue().data();
            parallel_for(mp.size(), VELA_LAMBDA(label k) { rv[k] = hb[b0 + k]; });
            continue;
        }
        // Gradient and mixed: refGrad = snGrad of the initial values; mixed
        // keeps the value fraction and reference value of T's condition.
        scalar* rg = mp.refGrad().data();
        parallel_for(
            mp.size(), VELA_LAMBDA(label k) {
                const label f = s0 + k;
                rg[k] = (hb[b0 + k] - hc[m.owner[f]]) * m.deltaCoeffs[f];
            });
        if (heKind_[i] == heMixed) {
            const auto& Tm = dynamic_cast<const fv::MixedPatchField<scalar>&>(T_->patchField(i));
            mem::copyBackendToBackend(mp.valueFraction().data(), Tm.valueFraction().data(), mp.size() * sizeof(scalar));
            scalar* rv = mp.refValue().data();
            const scalar* Trv = Tm.refValue().data();
            parallel_for(mp.size(), VELA_LAMBDA(label k) { rv[k] = tp.HE(pb[b0 + k], Trv[k]); });
        }
    }
    (void)nInt;
}

void FluidThermo::calculate(bool updateCellT) {
    const ThermoProperties tp = settings_.props;
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    const scalar* pc = p_.internal().data();
    const scalar* hc = he_->internal().data();
    scalar* Tc = T_->internal().data();
    scalar* psic = psi_->internal().data();
    scalar* muc = mu_->internal().data();
    scalar* alc = alpha_->internal().data();
    scalar* rhoc = rho_ ? rho_->internal().data() : nullptr;
    Array<int> failed(1);
    int* fail = failed.data();
    parallel_for(1, VELA_LAMBDA(label) { fail[0] = 0; });
    const bool cellT = updateCellT;
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar p = pc[c];
            scalar T = Tc[c];
            if (cellT) {
                T = tp.THE(hc[c], p, T);
                if (T < 0) fail[0] = 1;
                Tc[c] = T;
            }
            psic[c] = tp.psi(p, T);
            if (rhoc) rhoc[c] = tp.rho(p, T);
            muc[c] = tp.mu(p, T);
            alc[c] = tp.alphah(p, T);
        });
    // Boundary faces: patches where T fixes the value give he; the others
    // take T from he.
    const scalar* pb = p_.boundary().data();
    scalar* hb = he_->boundary().data();
    scalar* Tb = T_->boundary().data();
    scalar* psib = psi_->boundary().data();
    scalar* mub = mu_->boundary().data();
    scalar* alb = alpha_->boundary().data();
    scalar* rhob = rho_ ? rho_->boundary().data() : nullptr;
    for (label i = 0; i < T_->nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = T_->patchField(i);
        // Empty patches hold no physical values (p is 0 there): inverting
        // the energy on them could fail on whatever T they hold.
        if (pf.size() == 0 || pf.isEmpty()) continue;
        const label b0 = pf.boundaryStart();
        const bool fixes = pf.fixesValue();
        parallel_for(
            pf.size(), VELA_LAMBDA(label k) {
                const label b = b0 + k;
                const scalar p = pb[b];
                scalar T = Tb[b];
                if (fixes) {
                    hb[b] = tp.HE(p, T);
                } else {
                    T = tp.THE(hb[b], p, T);
                    if (T < 0) fail[0] = 1;
                    Tb[b] = T;
                }
                psib[b] = tp.psi(p, T);
                if (rhob) rhob[b] = tp.rho(p, T);
                mub[b] = tp.mu(p, T);
                alb[b] = tp.alphah(p, T);
            });
    }
    (void)nb;
    if (failed.toHost()[0])
        throw std::runtime_error(
            "thermo: temperature iteration did not converge (negative temperature or more than 100 Newton "
            "iterations); the energy field is unphysical");
    T_->updateGhosts();
}

void FluidThermo::correct() { calculate(true); }

void FluidThermo::setEnergyFrom(const fv::volScalarField& T) {
    const ThermoProperties tp = settings_.props;
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    const scalar* pc = p_.internal().data();
    const scalar* pb = p_.boundary().data();
    const scalar* Tc = T.internal().data();
    const scalar* Tb = T.boundary().data();
    scalar* hc = he_->internal().data();
    scalar* hb = he_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { hc[c] = tp.HE(pc[c], Tc[c]); });
    parallel_for(nb, VELA_LAMBDA(label b) { hb[b] = tp.HE(pb[b], Tb[b]); });
    he_->updateGhosts();
}

void FluidThermo::Cv(Array<scalar>& cells, Array<scalar>& boundary) const {
    const ThermoProperties tp = settings_.props;
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    cells.resize(nc);
    boundary.resize(nb);
    const scalar* pc = p_.internal().data();
    const scalar* pb = p_.boundary().data();
    const scalar* Tc = T_->internal().data();
    const scalar* Tb = T_->boundary().data();
    scalar* oc = cells.data();
    scalar* ob = boundary.data();
    parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = tp.Cv(pc[c], Tc[c]); });
    parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = tp.Cv(pb[b], Tb[b]); });
}

void FluidThermo::rho(fv::volScalarField& rho) const {
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    scalar* rc = rho.internal().data();
    scalar* rb = rho.boundary().data();
    if (rho_) {
        mem::copyBackendToBackend(rc, rho_->internal().data(), nc * sizeof(scalar));
        mem::copyBackendToBackend(rb, rho_->boundary().data(), nb * sizeof(scalar));
    } else {
        const scalar* pc = p_.internal().data();
        const scalar* pb = p_.boundary().data();
        const scalar* sc = psi_->internal().data();
        const scalar* sb = psi_->boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { rc[c] = pc[c] * sc[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { rb[b] = pb[b] * sb[b]; });
    }
    rho.updateGhosts();
}

void FluidThermo::correctRho(const Array<scalar>& dCells, const Array<scalar>& dBoundary, scalar rhoMin,
                             scalar rhoMax) {
    if (!rho_) return;
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    scalar* rc = rho_->internal().data();
    scalar* rb = rho_->boundary().data();
    const scalar* dc = dCells.data();
    const scalar* db = dBoundary.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar r = rc[c] + dc[c];
            r = r > rhoMin ? r : rhoMin;
            rc[c] = r < rhoMax ? r : rhoMax;
        });
    parallel_for(
        nb, VELA_LAMBDA(label b) {
            scalar r = rb[b] + db[b];
            r = r > rhoMin ? r : rhoMin;
            rb[b] = r < rhoMax ? r : rhoMax;
        });
}

void FluidThermo::updateEnergyBoundaries() {
    // Tw.evaluate() of every energy patch, then the energy coefficients.
    T_->correctBoundaryConditions();
    const ThermoProperties tp = settings_.props;
    const scalar* pb = p_.boundary().data();
    const scalar* Tb = T_->boundary().data();
    scalar* hb = he_->boundary().data();
    for (label i = 0; i < he_->nPatches(); ++i) {
        const int kind = heKind_[i];
        if (kind == heOther) continue;
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(he_->patchField(i));
        if (mp.size() == 0) continue;
        const label b0 = mp.boundaryStart();
        if (kind == heFixed) {
            // operator==(he(pw, Tw)): coefficients and face values.
            scalar* rv = mp.refValue().data();
            parallel_for(
                mp.size(), VELA_LAMBDA(label k) {
                    const scalar h = tp.HE(pb[b0 + k], Tb[b0 + k]);
                    rv[k] = h;
                    hb[b0 + k] = h;
                });
            continue;
        }
        const auto& Tp = dynamic_cast<const fv::MixedPatchField<scalar>&>(T_->patchField(i));
        // Cpv(pw, Tw) * dT/dn, with dT/dn = T's gradient (zeroGradient: 0)
        // or, for mixed, refGrad. OpenFOAM adds deltaCoeffs*(he(pw, Tw) -
        // he(pw, Tw, faceCells)): the same temperature with the face cells'
        // composition, which is zero for a pure mixture.
        scalar* rg = mp.refGrad().data();
        const bool mixed = kind == heMixed;
        const scalar* Trg = Tp.refGrad().data();
        parallel_for(
            mp.size(), VELA_LAMBDA(label k) {
                const label b = b0 + k;
                rg[k] = tp.Cpv(pb[b], Tb[b]) * Trg[k];
            });
        if (mixed) {
            mem::copyBackendToBackend(mp.valueFraction().data(), Tp.valueFraction().data(), mp.size() * sizeof(scalar));
            scalar* rv = mp.refValue().data();
            const scalar* Trv = Tp.refValue().data();
            parallel_for(mp.size(), VELA_LAMBDA(label k) { rv[k] = tp.HE(pb[b0 + k], Trv[k]); });
        }
    }
}

fv::volScalarField FluidThermo::alphahe() const {
    fv::volScalarField a(ctx_, "alphahe", scalar(0), "calculated");
    const ThermoProperties tp = settings_.props;
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    const scalar* pc = p_.internal().data();
    const scalar* pb = p_.boundary().data();
    const scalar* Tc = T_->internal().data();
    const scalar* Tb = T_->boundary().data();
    const scalar* ac = alpha_->internal().data();
    const scalar* ab = alpha_->boundary().data();
    scalar* oc = a.internal().data();
    scalar* ob = a.boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = tp.CpByCpv(pc[c], Tc[c]) * ac[c]; });
    parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = tp.CpByCpv(pb[b], Tb[b]) * ab[b]; });
    a.updateGhosts();
    return a;
}

fv::volScalarField FluidThermo::alphaEff(const fv::volScalarField& alphat) const {
    fv::volScalarField a(ctx_, "alphaEff", scalar(0), "calculated");
    const ThermoProperties tp = settings_.props;
    const label nc = ctx_.nCells(), nb = ctx_.nBoundaryFaces();
    const scalar* pc = p_.internal().data();
    const scalar* pb = p_.boundary().data();
    const scalar* Tc = T_->internal().data();
    const scalar* Tb = T_->boundary().data();
    const scalar* ac = alpha_->internal().data();
    const scalar* ab = alpha_->boundary().data();
    const scalar* tc = alphat.internal().data();
    const scalar* tb = alphat.boundary().data();
    scalar* oc = a.internal().data();
    scalar* ob = a.boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { oc[c] = tp.CpByCpv(pc[c], Tc[c]) * (ac[c] + tc[c]); });
    parallel_for(nb, VELA_LAMBDA(label b) { ob[b] = tp.CpByCpv(pb[b], Tb[b]) * (ab[b] + tb[b]); });
    a.updateGhosts();
    return a;
}

Array<scalar> FluidThermo::CpCells() const {
    const ThermoProperties tp = settings_.props;
    const label nc = ctx_.nCells();
    Array<scalar> out(nc);
    scalar* o = out.data();
    const scalar* pc = p_.internal().data();
    const scalar* Tc = T_->internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = tp.Cp(pc[c], Tc[c]); });
    return out;
}

void FluidThermo::storeOldTimes() {
    he_->storeOldTime();
    T_->storeOldTime();
}

io::FieldData FluidThermo::TwriteData() const { return solvers::toFieldData(*T_, Tdata_); }

}  // namespace vela::thermo
