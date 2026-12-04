// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Multi-region conjugate heat transfer: chtMultiRegionSimpleFoam and
// chtMultiRegionFoam cases with solid regions.
#include "vela/solvers/cht_multi_region.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <ctime>
#include <limits>
#include <map>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_matrix.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/linalg/solver.hpp"
#include "vela/mesh/fv_mesh.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::solvers {

// A coupled patch: the faces of a patch of this region and, for each, the
// boundary face of the neighbour region's sample patch nearest its centre
// (OpenFOAM mappedPatchBase sampleMode nearestPatchFace).
struct ChtMultiRegionSolver::Coupling {
    label patch = -1;
    int nbrRegion = -1;
    label nbrPatch = -1;
    Array<label> nbrFace;  // neighbour-region face index, one per face
};

struct ChtMultiRegionSolver::Region {
    std::string name;
    bool solid = true;
    std::unique_ptr<io::Case> cs;
    std::unique_ptr<FvMesh> mesh;
    std::unique_ptr<fv::FvContext> ctx;
    io::FieldData pdata;
    std::unique_ptr<fv::volScalarField> p;
    std::unique_ptr<thermo::FluidThermo> thermo;
    std::unique_ptr<fv::FvSchemes> schemes;
    std::map<std::string, std::unique_ptr<linalg::LinearSolver>> solvers;
    std::vector<Coupling> couplings;
    label nNonOrthCorr = 0;
    bool finalIter = false;  // final outer corrector of a transient step (the *Final solvers)
    // Finite-volume options of the region (heat sources, constraints) and
    // the density their sources are weighted with.
    std::unique_ptr<fv::volScalarField> rho;
    std::unique_ptr<fv::OptionsHost> optionsHost;
    std::unique_ptr<fv::FvOptions> options;

    linalg::LinearSolver& linearSolver(const std::string& field) {
        auto it = solvers.find(field);
        if (it != solvers.end()) return *it->second;
        auto s = linalg::makeSolver(fv::solverControls(io::solverDict(cs->fvSolution(), field)));
        auto& ref = *s;
        solvers.emplace(field, std::move(s));
        return ref;
    }
};

namespace {

// ----------------------------------------------------- jouleHeatingSource

// eqn.source += V sigma |grad V|^2 (Joule heating, explicit).
void addJouleHeatingKernel(fv::fvScalarMatrix& eqn, const scalar* sigma, const Vec3* g) {
    const fv::FvView v = eqn.context().view();
    scalar* src = eqn.source().data();
    parallel_for(eqn.context().nCells(), VELA_LAMBDA(label c) { src[c] += v.m.V[c] * dot(sigma[c] * g[c], g[c]); });
}

// jouleHeatingSource with an isotropic electrical conductivity: each time
// the energy equation is assembled, laplacian(sigma, V) = 0 is solved for
// the electric potential V ("jouleHeatingSource:V") and sigma |grad V|^2 is
// added to the equation. sigma is the field "jouleHeatingSource:sigma" read
// from the start time, or a Function1 of T (coefficient `sigma`).
class JouleHeatingSource : public fv::FvOption {
public:
    JouleHeatingSource(ChtMultiRegionSolver::Region& r, const std::string& name, const std::string& type,
                       const io::Dictionary& dict, const fv::OptionsHost& host);
    void addSup(fv::fvScalarMatrix& eqn, label fieldi) override;
    std::vector<io::FieldData> writeData() const override;

private:
    ChtMultiRegionSolver::Region& r_;
    std::string Vname_, sigmaName_;
    io::FieldData Vdata_, sigmaData_;
    std::unique_ptr<fv::volScalarField> V_, sigma_;
    std::unique_ptr<fv::Function1<scalar>> sigmaVsT_;
};

}  // namespace

namespace {

double cpuSeconds() { return static_cast<double>(std::clock()) / CLOCKS_PER_SEC; }

// constant/regionProperties: regions ( fluid (a b) solid (c d) ).
std::vector<std::pair<std::string, std::vector<std::string>>> readRegionProperties(const io::Case& c) {
    const std::string file = c.dir() + "/constant/regionProperties";
    if (!io::fileExists(file))
        throw std::runtime_error("constant/regionProperties not found: a multi-region case lists its regions there");
    const io::Dictionary d = io::readDictionary(file, c.parseOptions());
    const io::TokenList& ts = d.lookupStream("regions");
    std::vector<std::pair<std::string, std::vector<std::string>>> out;
    using T = io::Token::Type;
    std::size_t i = 0;
    auto punct = [&](char ch) { return i < ts.size() && ts[i].type == T::Punctuation && ts[i].punct == ch; };
    if (!punct('(')) throw std::runtime_error(file + ": regions must be a list ( type (names) ... )");
    ++i;
    while (i < ts.size() && !punct(')')) {
        if (ts[i].type != T::Word) throw std::runtime_error(file + ": expected a region type in regions");
        std::pair<std::string, std::vector<std::string>> group{ts[i].text, {}};
        ++i;
        if (!punct('(')) throw std::runtime_error(file + ": expected ( after " + group.first);
        ++i;
        while (i < ts.size() && !punct(')')) {
            if (ts[i].type != T::Word && ts[i].type != T::String)
                throw std::runtime_error(file + ": expected a region name in " + group.first);
            group.second.push_back(ts[i].text);
            ++i;
        }
        ++i;  // ')'
        out.push_back(std::move(group));
    }
    return out;
}

// Mixed coefficients of the coupled temperature condition
// (turbulentTemperatureCoupledBaffleMixed without layers or radiation):
// refValue = T of the neighbour's face cell, refGrad = 0, valueFraction =
// nbrKDelta/(nbrKDelta + myKDelta) with KDelta = kappa*deltaCoeffs.
void coupledTemperatureKernel(label n, label start, const FvMeshView me, const FvMeshView nbr,
                              thermo::ThermoProperties tpMe, thermo::ThermoProperties tpNbr, const scalar* pMeB,
                              const scalar* TMeB, const scalar* pNbrB, const scalar* TNbrB, const scalar* TNbrC,
                              const label* nbrFace, scalar* refValue, scalar* refGrad, scalar* valueFraction) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const label b = f - me.nInternalFaces;
            const label g = nbrFace[k];
            const label gb = g - nbr.nInternalFaces;
            const scalar KDelta = tpMe.kappa(pMeB[b], TMeB[b]) * me.deltaCoeffs[f];
            const scalar nbrKDelta = tpNbr.kappa(pNbrB[gb], TNbrB[gb]) * nbr.deltaCoeffs[g];
            refValue[k] = TNbrC[nbr.owner[g]];
            refGrad[k] = scalar(0);
            valueFraction[k] = nbrKDelta / (nbrKDelta + KDelta);
        });
}

// fvm::ddt(rho, h), Euler: diag += rDt*rho*V, source += rDt*rho0*h0*V.
void solidDdtKernel(const FvMeshView m, scalar rDt, const scalar* rho, const scalar* h0, scalar* diag, scalar* src) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            diag[c] += rDt * rho[c] * m.V[c];
            src[c] += rDt * rho[c] * h0[c] * m.V[c];
        });
}

// Largest dc^2*kappa/(rho Cp) over faces [f0, f0+n) (internal faces: linear
// interpolates of kappa and rho*Cp; boundary faces: their own values).
scalar diffusionMax(const FvMeshView m, label f0, label n, thermo::ThermoProperties tp, const scalar* pC,
                    const scalar* TC, const scalar* pB, const scalar* TB) {
    return parallel_max<scalar>(
        n,
        VELA_LAMBDA(label k) {
            const label f = f0 + k;
            scalar kappa, rhoCp;
            if (f < m.nInternalFaces) {
                const label o = m.owner[f], nb = m.neighbour[f];
                const scalar w = m.weights[f];
                kappa = w * tp.kappa(pC[o], TC[o]) + (1 - w) * tp.kappa(pC[nb], TC[nb]);
                rhoCp = w * tp.rho(pC[o], TC[o]) * tp.Cp(pC[o], TC[o]) +
                        (1 - w) * tp.rho(pC[nb], TC[nb]) * tp.Cp(pC[nb], TC[nb]);
            } else {
                const label b = f - m.nInternalFaces;
                kappa = tp.kappa(pB[b], TB[b]);
                rhoCp = tp.rho(pB[b], TB[b]) * tp.Cp(pB[b], TB[b]);
            }
            return m.deltaCoeffs[f] * m.deltaCoeffs[f] * kappa / rhoCp;
        },
        scalar(0));
}

}  // namespace

// ============================================================== set-up

namespace {

JouleHeatingSource::JouleHeatingSource(ChtMultiRegionSolver::Region& r, const std::string& name,
                                       const std::string& type, const io::Dictionary& dict, const fv::OptionsHost& host)
    : FvOption(name, type, dict, host), r_(r), Vname_(type + ":V"), sigmaName_(type + ":sigma") {
    const io::Dictionary& c = coeffs();
    if (c.getOrDefault<bool>("anisotropicElectricalConductivity", false))
        io::refuse("fvOptions", c.path() +
                                    "/anisotropicElectricalConductivity: anisotropic conductivity is not "
                                    "supported yet");
    setFieldNames({r.thermo->he().name()});
    host.log << "    Using scalar electrical conductivity\n";
    if (c.found("sigma")) {
        // sigma(T): a solver field with calculated patches, set from the cell
        // and face temperatures before each potential solve.
        sigmaVsT_ = fv::Function1<scalar>::New("sigma", c);
        host.log << "    Conductivity 'sigma' read from dictionary as f(T)\n";
        sigma_ = std::make_unique<fv::volScalarField>(*r.ctx, sigmaName_, scalar(0), "calculated");
    } else {
        host.log << "    Conductivity 'sigma' read from file\n";
        sigmaData_ = r.cs->readField(sigmaName_, host.startTime);
        sigma_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(*r.ctx, sigmaData_));
    }
    Vdata_ = r.cs->readField(Vname_, host.startTime);
    V_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(*r.ctx, Vdata_));
}

void JouleHeatingSource::addSup(fv::fvScalarMatrix& eqn, label /*fieldi*/) {
    if (sigmaVsT_) {
        std::vector<scalar> T = r_.thermo->T().internalToHost();
        for (scalar& t : T) t = static_cast<scalar>(sigmaVsT_->value(static_cast<double>(t)));
        sigma_->internal().assign(T);
        T = r_.thermo->T().boundaryToHost();
        for (scalar& t : T) t = static_cast<scalar>(sigmaVsT_->value(static_cast<double>(t)));
        sigma_->boundary().assign(T);
    }
    // Electric potential.
    fv::fvScalarMatrix VEqn =
        fv::fvm::laplacian(*sigma_, *V_, r_.schemes->laplacian("laplacian(" + sigmaName_ + "," + Vname_ + ")"),
                           r_.schemes->grad("grad(" + Vname_ + ")"));
    VEqn.negate();  // positive diagonal for the preconditioners (same solution)
    const double a = fv::relaxFactor(r_.cs->fvSolution(), "equations", Vname_, r_.finalIter);
    if (a > 0) VEqn.relax(static_cast<scalar>(a));
    for (const auto& perf : VEqn.solve(r_.linearSolver(r_.finalIter ? Vname_ + "Final" : Vname_)))
        host_.log << perf.str(std::max(1, r_.cs->control().writePrecision)) << "\n";
    // Joule heating.
    const fv::volVectorField gradV = fv::fvc::grad(*V_, r_.schemes->grad("grad(" + Vname_ + ")"));
    addJouleHeatingKernel(eqn, sigma_->internal().data(), gradV.internal().data());
}

std::vector<io::FieldData> JouleHeatingSource::writeData() const {
    std::vector<io::FieldData> out;
    out.push_back(toFieldData(*V_, Vdata_));
    if (sigmaVsT_) {
        io::DimensionSet d;  // [A^2 s^3/(kg m^3)]
        d.exponents = {-1, -3, 3, 0, 0, 2, 0};
        out.push_back(toFieldData(*sigma_, d));
    } else {
        out.push_back(toFieldData(*sigma_, sigmaData_));
    }
    return out;
}

std::unique_ptr<fv::FvOption> makeRegionOption(ChtMultiRegionSolver::Region& r, const std::string& name,
                                               const std::string& type, const io::Dictionary& dict,
                                               const fv::OptionsHost& host) {
    if (type == "jouleHeatingSource") return std::make_unique<JouleHeatingSource>(r, name, type, dict, host);
    return nullptr;
}

}  // namespace

ChtMultiRegionSolver::ChtMultiRegionSolver(const std::string& caseDir, std::ostream& log, bool transient)
    : caseDir_(caseDir), log_(log), transient_(transient) {
    cpu0_ = cpuSeconds();
    if (parallel::active())
        io::refuse("parallel", "decomposed multi-region runs are not supported yet; run the case serially");
    fv::setRegionCouplingActive(true);
    case_ = std::make_unique<io::Case>(caseDir);
    const io::ControlDict& control = case_->control();
    const io::TimeDir t0 = io::startTimeDir(caseDir, control);
    time_ = std::make_unique<RunTime>(control, t0.value);
    log_ << "Create time\n\n";

    const auto groups = readRegionProperties(*case_);
    for (const auto& [type, names] : groups) {
        if (type == "fluid") {
            if (!names.empty())
                io::refuse("fluidRegions", "fluid regions (" + names.front() +
                                               ", ...) need the buoyant fluid solver, which is not implemented yet; "
                                               "solid regions are supported");
            continue;
        }
        if (type != "solid") io::refuse("regionProperties", "region type " + type + " (fluid and solid are)");
        for (const std::string& n : names) {
            auto r = std::make_unique<Region>();
            r->name = n;
            r->solid = true;
            regions_.push_back(std::move(r));
        }
    }
    if (regions_.empty()) throw std::runtime_error("constant/regionProperties lists no regions");

    for (auto& rp : regions_) {
        Region& r = *rp;
        log_ << "Create solid mesh for region " << r.name << " for time = " << t0.name << "\n\n";
        r.cs = std::make_unique<io::Case>(caseDir, r.name);
        const PolyMesh& pm = r.cs->readMesh();
        for (const Patch& p : pm.patches) {
            if (p.type == "cyclic" || p.type == "cyclicAMI" || p.type == "processor")
                io::refuse("multiRegionCoupled", "region " + r.name + ", patch " + p.name + ": " + p.type +
                                                     " patches in multi-region cases are not supported yet");
        }
        r.mesh = std::make_unique<FvMesh>(pm);
        r.ctx = std::make_unique<fv::FvContext>(*r.mesh);
        r.ctx->registry().setTime(t0.value);
        r.schemes = std::make_unique<fv::FvSchemes>(r.cs->fvSchemes());

        log_ << "*** Reading solid mesh thermophysical properties for region " << r.name << "\n\n";
        r.pdata = r.cs->readField("p", t0.name);
        r.p = std::make_unique<fv::volScalarField>(makeVolField<scalar>(*r.ctx, r.pdata));
        r.thermo = std::make_unique<thermo::FluidThermo>(*r.ctx, *r.cs, t0.name, *r.p);
        if (!r.thermo->solidThermo())
            io::refuse("thermophysicalProperties", "region " + r.name + " is listed as solid but its thermoType is " +
                                                       r.thermo->settings().type + " (heSolidThermo is needed)");
        r.rho = std::make_unique<fv::volScalarField>(*r.ctx, "rho", scalar(0), "calculated");
        r.thermo->rho(*r.rho);

        // Finite-volume options of the region (createSolidFields.H).
        fv::OptionsHost host{*r.ctx,
                             pm,
                             r.cs->meshExtras(),
                             caseDir,
                             t0.name,
                             log_,
                             [this] { return time_->value(); },
                             [this] { return time_->writeTime(); },
                             [this](double x) { return num(x); },
                             scalar(0)};
        host.region = r.name;
        host.extraOptions = [&r](const std::string& n, const std::string& type, const io::Dictionary& d,
                                 const fv::OptionsHost& h) { return makeRegionOption(r, n, type, d, h); };
        r.optionsHost = std::make_unique<fv::OptionsHost>(std::move(host));
        log_ << "    Adding fvOptions\n\n";
        r.options = std::make_unique<fv::FvOptions>(*r.optionsHost);
        r.options->setDensity(r.rho.get(), nullptr, r.thermo.get(), r.schemes.get());
        const io::Dictionary* algo = r.cs->fvSolution().findDict(transient_ ? "PIMPLE" : "SIMPLE");
        if (algo) r.nNonOrthCorr = algo->getOrDefault<label>("nNonOrthogonalCorrectors", 0);
        if (transient_) {
            for (const char* term : {"ddt(rho,h)", "ddt(betav*rho,h)"}) {
                if (r.schemes->ddt(term).kind != fv::DdtScheme::Kind::Euler)
                    io::refuse("ddtSchemes", "region " + r.name + ": only the Euler time scheme is supported (" +
                                                 std::string(term) + ")");
            }
        }
    }

    // Couplings: every coupled temperature patch samples a patch of another
    // region.
    for (auto& rp : regions_) {
        Region& r = *rp;
        const fv::volScalarField& T = r.thermo->T();
        for (label i = 0; i < T.nPatches(); ++i) {
            const fv::PatchField<scalar>& pf = T.patchField(i);
            if (pf.type() != fv::coupledTemperatureType()) continue;
            const Patch& p = r.ctx->patches()[i];
            const PatchMapping& mp = p.mapping;
            if (mp.sampleRegion.empty() || mp.samplePatch.empty())
                throw std::runtime_error("region " + r.name + ", patch " + p.name + ": " + pf.type() +
                                         " needs a mappedWall patch with sampleRegion and samplePatch");
            if (mp.sampleMode != "nearestPatchFace")
                io::refuse("mappedSampleMode", "region " + r.name + ", patch " + p.name + ": sampleMode " +
                                                   mp.sampleMode + " between regions (nearestPatchFace is supported)");
            // Settings of the condition: the plain solid-solid form.
            const io::Dictionary& pd = r.thermo->Tdata().patches[static_cast<std::size_t>(i)].dict;
            const std::string where = "region " + r.name + ", patch " + p.name + ": ";
            const std::string Tnbr = pd.getOrDefault<std::string>("Tnbr", "T");
            if (Tnbr != "T") io::refuse("coupledTemperature", where + "Tnbr " + Tnbr + " (T is supported)");
            const std::string kappaMethod = pd.getOrDefault<std::string>("kappaMethod", "solidThermo");
            if (kappaMethod != "solidThermo")
                io::refuse("coupledTemperature", where + "kappaMethod " + kappaMethod + " (solidThermo is supported)");
            for (const char* key : {"qr", "qrNbr"}) {
                const std::string q = pd.getOrDefault<std::string>(key, "none");
                if (q != "none")
                    io::refuse("coupledTemperature", where + key + " " + q + " (radiation) is not supported yet");
            }
            for (const char* key : {"thicknessLayers", "kappaLayers"}) {
                bool layers = false;  // "0()" and "()" are empty lists
                if (pd.found(key))
                    for (const io::Token& t : pd.lookupStream(key))
                        layers = layers || t.type == io::Token::Type::Scalar ||
                                 (t.type == io::Token::Type::Label && t.labelValue != 0);
                if (layers)
                    io::refuse("coupledTemperature", where + key + " (contact resistance) is not supported yet");
                if (pd.found(key)) pd.findEntry(key)->markUsed();
            }
            if (pd.found("kappa")) pd.findEntry("kappa")->markUsed();  // only read by kappaMethod lookup
            Coupling c;
            c.patch = i;
            for (std::size_t k = 0; k < regions_.size(); ++k)
                if (regions_[k]->name == mp.sampleRegion) c.nbrRegion = static_cast<int>(k);
            if (c.nbrRegion < 0)
                throw std::runtime_error("region " + r.name + ", patch " + p.name + ": sampleRegion " +
                                         mp.sampleRegion + " is not a region of constant/regionProperties");
            Region& s = *regions_[static_cast<std::size_t>(c.nbrRegion)];
            const auto& sp = s.ctx->patches();
            for (std::size_t k = 0; k < sp.size(); ++k)
                if (sp[k].name == mp.samplePatch) c.nbrPatch = static_cast<label>(k);
            if (c.nbrPatch < 0)
                throw std::runtime_error("region " + r.name + ", patch " + p.name + ": samplePatch " + mp.samplePatch +
                                         " not found in region " + s.name);
            // The nearest face centre of the sample patch (offsets are not
            // supported: the patches of split regions coincide).
            if (mp.offsetMode == "nonuniform" || mag(mp.offset) > 0 || mp.distance != 0)
                io::refuse("mappedOffset", "region " + r.name + ", patch " + p.name +
                                               ": offsets between regions are not supported yet");
            const Patch& q = sp[static_cast<std::size_t>(c.nbrPatch)];
            const auto& Cme = r.mesh->hostGeometry().faceCentres;
            const auto& Cnbr = s.mesh->hostGeometry().faceCentres;
            std::vector<label> map(static_cast<std::size_t>(p.size));
            for (label k = 0; k < p.size; ++k) {
                const Vec3 x = Cme[static_cast<std::size_t>(p.start + k)];
                scalar best = std::numeric_limits<scalar>::max();
                label arg = -1;
                for (label j = 0; j < q.size; ++j) {
                    const scalar d = magSqr(Cnbr[static_cast<std::size_t>(q.start + j)] - x);
                    if (d < best) {
                        best = d;
                        arg = q.start + j;
                    }
                }
                if (arg < 0)
                    throw std::runtime_error("region " + r.name + ", patch " + p.name + ": sample patch " + q.name +
                                             " of region " + s.name + " has no faces");
                map[static_cast<std::size_t>(k)] = arg;
            }
            c.nbrFace.assign(map);
            r.couplings.push_back(std::move(c));
        }
    }
    // OpenFOAM evaluates the coupled conditions once the fields exist.
    for (auto& rp : regions_) {
        updateCoupledTemperature(*rp);
        rp->thermo->T().correctBoundaryConditions();
    }
    log_ << "\nStarting time loop\n\n";
}

ChtMultiRegionSolver::~ChtMultiRegionSolver() { fv::setRegionCouplingActive(false); }

const fv::volScalarField& ChtMultiRegionSolver::T(int i) const {
    return regions_[static_cast<std::size_t>(i)]->thermo->T();
}

std::string ChtMultiRegionSolver::num(double x) const {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", std::max(1, case_->control().writePrecision), x);
    return buf;
}

int ChtMultiRegionSolver::postProcess(const std::vector<std::string>&) {
    io::refuse("postProcess", "-postProcess with multi-region cases is not supported yet");
}

// ============================================================== algorithm

void ChtMultiRegionSolver::updateCoupledTemperature(Region& r) {
    fv::volScalarField& T = r.thermo->T();
    for (Coupling& c : r.couplings) {
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(T.patchField(c.patch));
        if (mp.size() == 0) continue;
        Region& s = *regions_[static_cast<std::size_t>(c.nbrRegion)];
        const fv::volScalarField& Tn = s.thermo->T();
        coupledTemperatureKernel(mp.size(), mp.start(), r.ctx->mesh().view(), s.ctx->mesh().view(),
                                 r.thermo->properties(), s.thermo->properties(), r.p->boundary().data(),
                                 T.boundary().data(), s.p->boundary().data(), Tn.boundary().data(),
                                 Tn.internal().data(), c.nbrFace.data(), mp.refValue().data(), mp.refGrad().data(),
                                 mp.valueFraction().data());
    }
}

void ChtMultiRegionSolver::solveSolid(Region& r, bool finalIter) {
    thermo::FluidThermo& th = *r.thermo;
    fv::volScalarField& h = th.he();
    const FvMeshView m = r.ctx->mesh().view();
    r.finalIter = finalIter && transient_;
    const std::string solverName = r.finalIter ? h.name() + "Final" : h.name();
    th.rho(*r.rho);
    for (label nonOrth = 0; nonOrth <= r.nNonOrthCorr; ++nonOrth) {
        // The coupled condition and the energy coefficients are updated
        // when the equation is assembled (OpenFOAM updateCoeffs).
        updateCoupledTemperature(r);
        th.updateEnergyBoundaries();
        const fv::volScalarField& alpha = th.alpha();
        fv::fvScalarMatrix E =
            fv::fvm::laplacian(alpha, h, r.schemes->laplacian("laplacian(alpha,h)"), r.schemes->grad("grad(h)"));
        E.negate();
        if (transient_) {
            solidDdtKernel(m, scalar(1) / static_cast<scalar>(time_->deltaT()), r.rho->internal().data(),
                           h.oldTime().data(), E.ldu().diag().data(), E.source().data());
        }
        r.options->addSup(E);  // == fvOptions(rho, h)
        const double a = fv::relaxFactor(r.cs->fvSolution(), "equations", h.name(), r.finalIter);
        if (a > 0) E.relax(static_cast<scalar>(a));
        r.options->constrain(E);
        for (const auto& perf : E.solve(r.linearSolver(solverName)))
            log_ << perf.str(std::max(1, case_->control().writePrecision)) << "\n";
        r.options->correct(h);
    }
    th.correct();
    r.options->checkApplied();
    // Min/max T (OpenFOAM prints with the default precision of 6).
    const Array<scalar>& Tc = th.T().internal();
    const scalar* t = Tc.data();
    const label nc = r.ctx->nCells();
    const scalar mn =
        -parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return -t[c]; }, std::numeric_limits<scalar>::lowest());
    const scalar mx =
        parallel_max<scalar>(nc, VELA_LAMBDA(label c) { return t[c]; }, std::numeric_limits<scalar>::lowest());
    char buf[96];
    std::snprintf(buf, sizeof(buf), "Min/max T:%g %g\n", static_cast<double>(mn), static_cast<double>(mx));
    log_ << buf;
}

scalar ChtMultiRegionSolver::solidDiffusionNumber() const {
    // Solid diffusion number of each region, max over its faces of
    // dc^2*kappa/(rho Cp)*deltaT (empty patches excluded), as OpenFOAM's
    // solidRegionDiffusionNo.
    scalar DiNum = 0;
    const scalar dt = static_cast<scalar>(time_->deltaT());
    for (const auto& rp : regions_) {
        const Region& r = *rp;
        const FvMeshView m = r.ctx->mesh().view();
        const thermo::FluidThermo& th = *r.thermo;
        const scalar* pC = r.p->internal().data();
        const scalar* pB = r.p->boundary().data();
        const scalar* TC = th.T().internal().data();
        const scalar* TB = th.T().boundary().data();
        scalar mx = diffusionMax(m, 0, m.nInternalFaces, th.properties(), pC, TC, pB, TB);
        for (label i = 0; i < th.T().nPatches(); ++i) {
            const fv::PatchField<scalar>& pf = th.T().patchField(i);
            if (pf.size() == 0 || pf.isEmpty()) continue;
            mx = std::max(mx, diffusionMax(m, pf.start(), pf.size(), th.properties(), pC, TC, pB, TB));
        }
        mx *= dt;
        log_ << "Region: " << r.name << " Diffusion Number max: " << num(mx) << "\n";
        DiNum = std::max(DiNum, mx);
    }
    return DiNum;
}

void ChtMultiRegionSolver::write() {
    for (auto& rp : regions_) {
        Region& r = *rp;
        const io::FieldData Td = r.thermo->TwriteData();
        const io::FieldData pd = toFieldData(*r.p, r.pdata);
        const std::vector<io::FieldData> od = r.options->writeData();
        std::vector<const io::FieldData*> fields{&Td, &pd};
        for (const auto& d : od) fields.push_back(&d);
        r.cs->writeTime(time_->value(), fields, time_->timeIndex(), time_->deltaT());
        r.options->write(r.cs->dir() + "/" + io::timeName(time_->value(), case_->control()) + "/" + r.name);
    }
}

int ChtMultiRegionSolver::run() {
    const io::Dictionary* pimple = case_->fvSolution().findDict("PIMPLE");
    const label nOuter = transient_ && pimple ? pimple->getOrDefault<label>("nOuterCorrectors", 1) : 1;
    // Adjustable time step: maxDi on the solid diffusion number (OpenFOAM
    // setInitialMultiRegionDeltaT and setMultiRegionDeltaT without fluids).
    const io::ControlDict& control = case_->control();
    const bool adjust = transient_ && control.adjustTimeStep;
    const double maxDi = control.dict.getOrDefault<double>("maxDi", 10.0);
    if (transient_) {
        const scalar DiNum = solidDiffusionNumber();
        if (adjust && time_->timeIndex() == 0 && DiNum > 1e-15) {
            const double dt = time_->deltaT();
            time_->setDeltaT(std::min(maxDi * dt / DiNum, std::min(dt, control.maxDeltaT)));
            log_ << "deltaT = " << num(time_->deltaT()) << "\n";
        }
    }
    while (time_->running()) {
        if (transient_) {
            const scalar DiNum = solidDiffusionNumber();
            if (adjust) {
                const double maxDeltaTSolid = maxDi / (DiNum + 1e-15);
                time_->setDeltaT(std::min(time_->deltaT() * std::min(1.2, maxDeltaTSolid), control.maxDeltaT));
                log_ << "deltaT = " << num(time_->deltaT()) << "\n";
            }
        }
        time_->increment();
        log_ << "Time = " << time_->timeName() << "\n\n";
        mem::orderFreeBlocks();  // same block addresses every step (automatic graphs)
        if (transient_) {
            for (auto& rp : regions_) rp->thermo->storeOldTimes();
        }
        for (label outer = 0; outer < nOuter; ++outer) {
            const bool finalIter = outer == nOuter - 1;
            for (auto& rp : regions_) {
                log_ << "\nSolving for solid region " << rp->name << "\n";
                solveSolid(*rp, finalIter);
            }
        }
        if (time_->writeTime()) write();
        char buf[128];
        std::snprintf(buf, sizeof(buf), "ExecutionTime = %g s  ClockTime = %d s\n\n", cpuSeconds() - cpu0_, 0);
        log_ << buf;
    }
    log_ << "End\n\n";
    io::notices().printSummary(log_);
    return 0;
}

}  // namespace vela::solvers
