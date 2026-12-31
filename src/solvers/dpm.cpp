// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// DPMFoam: the algorithm of OpenFOAM v1912's DPMFoam, step by step (written
// from the documented equations, no OpenFOAM code).
#include "vela/solvers/dpm.hpp"

#include <chrono>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/functionObjects/function_object.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/lagrangian.hpp"

namespace vela::solvers {

namespace {

VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }
VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }

// nu * dev2(T(g)), dev2(A) = A - (2/3) tr(A) I.
VELA_HD inline Tensor nuDev2T(scalar nu, const Tensor& g) {
    Tensor t = transpose(g);
    const scalar d = scalar(2) / scalar(3) * tr(t);
    t.xx -= d;
    t.yy -= d;
    t.zz -= d;
    return nu * t;
}

io::Dictionary readConstant(const std::string& caseDir, const std::string& name, bool watch) {
    const std::string file = caseDir + "/constant/" + name;
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    io::ParseOptions po;
    po.caseDir = caseDir;
    io::Dictionary d = io::readDictionary(file, po);
    if (watch) io::notices().watch(d, file);
    return d;
}

// OpenFOAM Foundation (incompressibleDenseParticleFluid) keeps the carrier's
// properties in constant/physicalProperties (continuousPhaseName,
// viscosityModel); v1912 DPMFoam in constant/transportProperties.
bool foundationLayout(const std::string& caseDir) {
    return io::foundationDialect() && !io::fileExists(caseDir + "/constant/transportProperties") &&
           io::fileExists(caseDir + "/constant/physicalProperties");
}

std::string carrierFile(const std::string& caseDir) {
    return foundationLayout(caseDir) ? "physicalProperties" : "transportProperties";
}

std::string continuousPhaseOf(const std::string& caseDir) {
    return readConstant(caseDir, carrierFile(caseDir), false)
        .get<std::string>(foundationLayout(caseDir) ? "continuousPhaseName" : "continuousPhase");
}

// rDt*(a - a0) + div_c: fvc::ddt(alphac) + fvc::div(flux) per cell. On a
// moving mesh (V, V0 given) the Euler ddt is rDt*(a - a0*V0/V).
Array<scalar> ddtPlusDiv(const Array<scalar>& a, const Array<scalar>& a0, scalar rDt, const fv::volScalarField& div,
                         const scalar* V = nullptr, const scalar* V0 = nullptr) {
    const label n = a.size();
    Array<scalar> out(n);
    const scalar* pa = a.data();
    const scalar* p0 = a0.data();
    const scalar* d = div.internal().data();
    scalar* o = out.data();
    if (V) {
        parallel_for(n, VELA_LAMBDA(label c) { o[c] = rDt * (pa[c] - p0[c] * V0[c] / V[c]) + d[c]; });
    } else {
        parallel_for(n, VELA_LAMBDA(label c) { o[c] = rDt * (pa[c] - p0[c]) + d[c]; });
    }
    return out;
}

}  // namespace

std::string& DPMSolver::cloudName() {
    static thread_local std::string name = "kinematicCloud";
    return name;
}

bool& DPMSolver::mppic() {
    static thread_local bool on = false;
    return on;
}

DPMSolver::DPMSolver(const std::string& caseDir, std::ostream& log, bool movingMesh)
    : IncompressibleSolver(caseDir, log, "PIMPLE", [&caseDir, movingMesh] {
          Setup s;
          s.twoPhase = true;
          s.phase = continuousPhaseOf(caseDir);
          s.movingMesh = movingMesh;
          s.ufName = "Ucf";
          return s;
      }()) {
    const fv::FvContext& ctx = *ctx_;
    phase_ = setup_.phase;
    // Coupled patches: only cyclicAMI, serial, in the v2412 forms (v2412's
    // hitCyclicAMIPatch is ported; v1912's AMI crossing loses parcels
    // outside the mesh on a turning rotor, so it is not matched).
    for (const Patch& pt : polyMesh_->patches) {
        if (pt.type.rfind("cyclic", 0) != 0 || pt.size == 0) continue;
        // Plain cyclics (v2412): particle::hitCyclicPatch is ported.
        if (pt.type == "cyclic" && io::v2412Dialect()) continue;
        if (parallel::active())
            io::refuse("coupledPatches",
                       "decomposed DPMFoam cases with " + pt.type + " patches (" + pt.name + ") are not supported yet");
        const std::string& tr = pt.coupling.transform;
        if (pt.type != "cyclicAMI" || tr == "rotational" || tr == "translational" || !io::v2412Dialect())
            io::refuse("coupledPatches", "DPMFoam cases with " + pt.type + " patches (" + pt.name +
                                             ") are supported only as untransformed cyclicAMI in OpenFOAM v2412 cases");
    }
    if (ctx.nGhosts() > 0 && !parallel::active() && !io::v2412Dialect())
        io::refuse("coupledPatches", "DPMFoam cases with coupled (cyclic, AMI) patches are not supported yet");
    readGravity();

    const bool foundation = foundationLayout(case_.dir());
    const std::string carrier = carrierFile(case_.dir());
    log_ << "Reading " << carrier << "\n\n";
    {
        static thread_local io::Dictionary tp;
        tp = readConstant(case_.dir(), carrier, true);
        (void)tp.get<std::string>(foundation ? "continuousPhaseName" : "continuousPhase");
        std::string model = tp.getOrDefault<std::string>(foundation ? "viscosityModel" : "transportModel",
                                                         foundation ? "constant" : "Newtonian");
        if (foundation && model == "constant") model = "Newtonian";
        if (model != "Newtonian")
            io::refuse("transportModel",
                       "constant/" + carrier + ": viscosity model " + model + " is not supported yet (Newtonian)");
        nuc_ = fv::options_detail::readDimensionedScalar(tp, "nu");
        rhocValue_ = fv::options_detail::readDimensionedScalar(tp, "rho." + phase_);
    }
    // The continuous phase's momentum transport model
    // (constant/turbulenceProperties.<phase>), created once alphac exists.
    std::string turbFile;
    for (const std::string& n : {"momentumTransport." + phase_, "turbulenceProperties." + phase_})
        if (turbFile.empty() && io::fileExists(case_.constantDir() + "/" + n)) turbFile = case_.constantDir() + "/" + n;
    const io::TurbulenceProperties turbProps = io::readTurbulencePropertiesFile(turbFile, case_.dir());
    turbulent_ = turbProps.simulationType != "laminar" && turbProps.turbulence;
    if (turbProps.simulationType == "laminar" && !turbProps.model.empty() && turbProps.model != "Stokes")
        io::refuse("laminarModel", turbProps.file + ": laminar model " + turbProps.model + " is not supported yet");
    for (const std::string& term : {"ddt(alpha." + phase_ + ",U." + phase_ + ")", "ddt(alpha." + phase_ + ")"}) {
        if (schemes_.ddt(term).kind != fv::DdtScheme::Kind::Euler)
            io::refuse("ddtSchemes", "DPMFoam cases support the Euler time derivative only (" + term + ")");
    }
    // setRefCell reads the reference only when p needs one; the tutorials
    // keep pRefCell and pRefValue with a fixed-value outlet.
    if (!p_->needReference()) {
        if (const io::Dictionary* ad = case_.fvSolution().findDict("PIMPLE")) {
            for (const char* k : {"pRefCell", "pRefValue", "pRefPoint"})
                if (const io::Entry* e = ad->findEntry(k, false, false)) e->markUsed();
        }
    }
    if (!mrf_->empty()) io::notices().ignored("constant/MRFProperties", "", "DPMFoam has no MRF zones");
    if (!fvOptions_->options().empty())
        io::notices().ignored("fvOptions", "", "DPMFoam applies no finite-volume options");

    nu_ = nuc_;
    *turbulenceProps_ = turbProps;

    rhoc_ = std::make_unique<fv::volScalarField>(ctx, "rho." + phase_, rhocValue_, "calculated");
    muc_ = std::make_unique<fv::volScalarField>(ctx, "mu." + phase_, rhocValue_ * nuc_, "calculated");
    nuEff_ = std::make_unique<fv::volScalarField>(ctx, "nuEff." + phase_, nuc_, "calculated");
    log_ << "Creating field alphac\n\n";
    alphac_ = std::make_unique<fv::volScalarField>(ctx, "alpha." + phase_, scalar(0), "calculated");
    ctx_->registry().add(*alphac_);
    ctx_->registry().add(*rhoc_);
    ctx_->registry().add(*muc_);
    V_.assign(mesh_->hostGeometry().cellVolumes);
    alphaPhic_ = std::make_unique<fv::surfaceScalarField>(ctx, "alphaPhi." + phase_, scalar(0));

    polyGeometry_ = computeGeometry(*polyMesh_);
    trackMesh_ = std::make_unique<lagrangian::TrackMesh>(*polyMesh_, polyGeometry_, nullptr, &case_.meshExtras());
    setAmiCrossing(*polyMesh_, *mesh_, *trackMesh_);
    if (foundation) {
        // OpenFOAM Foundation: the cloud is "cloud" (constant/cloudProperties,
        // cloudPositions); its type selects MPPIC.
        cloudName() = "cloud";
        const io::Dictionary cp = readConstant(case_.dir(), "cloudProperties", false);
        const std::string type = cp.getOrDefault<std::string>("type", "collidingCloud");
        if (type == "MPPICCloud")
            mppic() = true;
        else if (type == "collidingCloud")
            mppic() = false;
        else
            io::refuse("cloudType", "constant/cloudProperties: cloud type " + type +
                                        " (collidingCloud and MPPICCloud are supported)");
    }
    log_ << "Constructing kinematicCloud " << cloudName() << "\n";
    cloud_ = std::make_unique<lagrangian::KinematicCloud>(cloudName(), case_, *trackMesh_, g_, log_, phase_, mppic());
    alphacMin_ = scalar(1) - cloud_->alphaMax();
    cloud_->readRestart(case_.dataDir() + "/" + startTimeName_);
    updateCloudFunctionFields();  // registered before the function objects
    if (const std::string un = cloud_->collisionUName(); !un.empty() && un != U_->name())
        io::refuse("pairCollisionCoeffs", "constant/" + cloudName() + "Properties: pairCollisionCoeffs U " + un +
                                              " (this solver's carrier velocity is " + U_->name() + ")");
    if (const std::string an = cloud_->alphacName(); !an.empty() && an != alphac_->name())
        io::refuse("alphac", "constant/" + cloudName() + "Properties: drag alphac " + an +
                                 " (this solver's carrier volume fraction is " + alphac_->name() + ")");
    cloud_->setCarrier(&rhoc_->internal(), &U_->internal(), &muc_->internal(), &U_->boundary());
    cloud_->setAlphac(&alphac_->internal());
    if (cloud_->needsPointValues("rho") || cloud_->needsPointValues("U") || cloud_->needsPointValues("mu")) {
        pointInterp_ = std::make_unique<lagrangian::PointInterpolation>(*polyMesh_, polyGeometry_, &case_.meshExtras());
        if (cloud_->needsPointValues("U") && pointInterp_->hasConstraintPatches())
            io::refuse("interpolationSchemes", "cellPoint interpolation of " + U_->name() +
                                                   " on a mesh with wedge patches is not supported yet");
        if (cloud_->needsPointValues("rho")) pointInterp_->interpolate(rhoc_->internal(), rhoc_->boundary(), rhoP_);
        if (cloud_->needsPointValues("mu")) pointInterp_->interpolate(muc_->internal(), muc_->boundary(), muP_);
        updatePointValues();
    }
    if (cloud_->implicitPacking())
        cloud_->setImplicitPackingSolver([this](lagrangian::ImplicitPackingData& d) { implicitPacking(d); });
    updateAlphac();
    // The phase model (the continuous phase's stress is assembled by the
    // solver); OpenFOAM's DPMFoam never validates it, OpenFOAM 13's
    // incompressibleDenseParticleFluid does (nut from the initial k).
    if (turbulent_) {
        nucField_ = std::make_unique<fv::volScalarField>(ctx, "nu", nuc_, "calculated");
        log_ << "Creating turbulence model\n\n";
    }
    createTurbulence(nullptr, io::foundationDialect());
    updateNuEff();
    // OpenFOAM 13's algorithm (implicit drag, face buoyancy) in Foundation
    // cases, unless VELA_V1912_FORMS asks for DPMFoam's.
    of13_ = io::foundationCompressibleForms();
    if (motion_) {
        if (turbulent_) io::refuse("dynamicMesh", "DPMDyMFoam with a turbulence model is not supported yet (laminar)");
        // MPPICCloud::motion: "MPPIC packing/damping modelling does not
        // support moving meshes" (v1912 stops in the first step). From
        // v2012 on, OpenFOAM stops only for a damping model.
        if (io::esiSince(2012) ? cloud_->mppicDamping() : cloud_->mppicPackingOrDamping())
            io::refuse("dynamicMesh", "constant/" + cloudName() + "Properties: MPPIC " +
                                          (io::esiSince(2012) ? "damping models do" : "packing and damping models do") +
                                          " not support moving meshes (as in OpenFOAM)");
        const io::Dictionary* pd = case_.fvSolution().findDict("PIMPLE");
        // createDyMControls: correctPhi defaults to on for a dynamic mesh.
        dpmCorrectPhi_ = !pd || pd->getOrDefault<bool>("correctPhi", true);
        if (pd && pd->getOrDefault<bool>("checkMeshCourantNo", false))
            io::refuse("checkMeshCourantNo", "system/fvSolution PIMPLE: checkMeshCourantNo is not supported yet");
        if (pd && pd->getOrDefault<bool>("moveMeshOuterCorrectors", false))
            io::notices().ignored("PIMPLE/moveMeshOuterCorrectors", "", "DPMDyMFoam moves the mesh once per step");
        setupMeshMotion();
    }
    reportNotices(false);
}

// mesh.update(); phic = Sf & Ucf; CorrectPhi (rAUf 1) and the continuity
// errors; phic made relative. The parcels keep their barycentric
// coordinates and are tracked through tets that move across the step.
void DPMSolver::moveMeshAndCloudGeometry() {
    const std::vector<Vec3> oldPoints = polyMesh_->points;
    moveMesh(dpmCorrectPhi_, true);
    if (!dpmCorrectPhi_) {
        // correctPhi off: phic = Sf & Ucf on the moved faces, made relative
        // (no CorrectPhi, no continuity errors).
        const fv::FvView v = ctx_->view();
        const Vec3* uf = Uf_.data();
        scalar* ph = phi_->values().data();
        parallel_for(
            v.m.nFaces, VELA_LAMBDA(label f) { ph[f] = v.active(f) != 0 ? dot(v.m.Sf[f], uf[f]) : scalar(0); });
        makeFluxRelative(*phi_);
    }
    polyGeometry_ = computeGeometry(*polyMesh_);
    trackMesh_->movePoints(oldPoints);
    setAmiCrossing(*polyMesh_, *mesh_, *trackMesh_);
    V_.assign(mesh_->hostGeometry().cellVolumes);
    if (pointInterp_) {
        // volPointInterpolation's weights follow the mesh; its
        // pointConstraints (made by the first interpolation, after the
        // first move) keep their patch-edge constraints.
        auto pi = std::make_unique<lagrangian::PointInterpolation>(*polyMesh_, polyGeometry_, &case_.meshExtras());
        if (pointConstraintsMade_) pi->keepEdgeConstraintsOf(*pointInterp_);
        pointConstraintsMade_ = true;
        pointInterp_ = std::move(pi);
        if (rhoP_.size()) pointInterp_->interpolate(rhoc_->internal(), rhoc_->boundary(), rhoP_);
        if (muP_.size()) pointInterp_->interpolate(muc_->internal(), muc_->boundary(), muP_);
    }
    setCloudWallVelocity(*U_, *cloud_, false);
    cloud_->setMeshDeltaT(time_->deltaT());
}

void DPMSolver::updateNuEff() {
    // nuEff = nut + nu, evaluated when used (the model's nut keeps its file
    // values until the first correct).
    const fv::volScalarField* nut = turbulent_ ? turbulence_->findField("nut") : nullptr;
    if (!nut) return;
    const scalar nu = nuc_;
    const scalar* ni = nut->internal().data();
    const scalar* nb = nut->boundary().data();
    scalar* ei = nuEff_->internal().data();
    scalar* eb = nuEff_->boundary().data();
    parallel_for(nuEff_->internal().size(), VELA_LAMBDA(label c) { ei[c] = ni[c] + nu; });
    parallel_for(nuEff_->boundary().size(), VELA_LAMBDA(label b) { eb[b] = nb[b] + nu; });
}

void DPMSolver::addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) {
    // fvm::ddt(alphac, psi), Euler: diag rDt alphac V, source rDt alphac0 psi0 V.
    const fv::FvView v = ctx_->view();
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const scalar* a = alphac_->internal().data();
    const scalar* a0 = alphacOld_.data();
    const scalar* f0 = psi.nOldTimes() > 0 ? psi.oldTime().data() : psi.internal().data();
    scalar* D = eqn.ldu().diag().data();
    scalar* S = eqn.source().data();
    parallel_for(
        ctx_->nCells(), VELA_LAMBDA(label c) {
            D[c] += rDt * a[c] * v.m.V[c];
            S[c] += rDt * a0[c] * f0[c] * v.m.V0[c];
        });
}

void DPMSolver::implicitPacking(lagrangian::ImplicitPackingData& d) { mppicImplicitPacking(d, *rhoc_, cloudName()); }

void IncompressibleSolver::mppicImplicitPacking(lagrangian::ImplicitPackingData& d, const fv::volScalarField& rhoc,
                                                const std::string& cn) {
    // PackingModels::Implicit::cacheFields, the finite-volume part.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = v.nActiveBoundaryFaces;
    const scalar dt = d.deltaT, rDt = scalar(1) / d.deltaT;
    const std::string& an = d.alphaName;
    // OpenFOAM 13: d2dt2(alpha) - laplacian(interpolate(tauPrime/rho), alpha)
    // [+ div(phiGByA, alpha)] with phiGByA = (g & Sf) interpolate(1 - rhoc/rho)
    // (no deltaT factors), phiCorrect = deltaT flux/interpolate(alpha). The
    // packing model's own alpha field never gets an old time (only the
    // predictor's copy is set), so both old times are the new alpha.
    const bool of13 = io::foundationDialect();
    const scalar fdt = of13 ? scalar(1) : dt;

    fv::volScalarField alpha(ctx, an, scalar(0), "zeroGradient");
    fv::volScalarField rho(ctx, cn + ":rho", scalar(0), "zeroGradient");
    fv::volScalarField tauPrime(ctx, cn + ":tauPrime", scalar(0), "zeroGradient");
    {
        const scalar* ai = d.alpha.data();
        const scalar* ri = d.rho.data();
        const scalar* ti = d.tauPrime.data();
        scalar* a = alpha.internal().data();
        scalar* r = rho.internal().data();
        scalar* t = tauPrime.internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                a[c] = ai[c];
                r[c] = ri[c];
                t[c] = ti[c];
            });
    }
    alpha.correctBoundaryConditions();
    rho.correctBoundaryConditions();
    tauPrime.correctBoundaryConditions();

    // phiGByA = deltaT (g & Sf) interpolate(1 - rhoc/rho)
    std::unique_ptr<fv::surfaceScalarField> phiGByA;
    if (d.applyGravity) {
        fv::volScalarField X(ctx, "(1-(" + rhoc.name() + "|" + rho.name() + "))", scalar(0), "calculated");
        {
            const scalar* hi = rhoc.internal().data();
            const scalar* hb = rhoc.boundary().data();
            const scalar* ri = rho.internal().data();
            const scalar* rb = rho.boundary().data();
            scalar* xi = X.internal().data();
            scalar* xb = X.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { xi[c] = scalar(1) - hi[c] / ri[c]; });
            parallel_for(nb, VELA_LAMBDA(label b) { xb[b] = scalar(1) - hb[b] / rb[b]; });
        }
        phiGByA = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(X));
        phiGByA->setName("phiGByA");
        scalar* pg = phiGByA->values().data();
        const Vec3 g = d.g;
        parallel_for(
            nf, VELA_LAMBDA(label f) { pg[f] = v.active(f) != 0 ? (fdt * dot(g, v.m.Sf[f])) * pg[f] : scalar(0); });
    }
    // tauPrimeByRhoAf = interpolate(deltaT tauPrime/rho)
    fv::volScalarField Y(
        ctx,
        of13 ? "(" + tauPrime.name() + "|" + rho.name() + ")" : "((deltaT*" + tauPrime.name() + ")|" + rho.name() + ")",
        scalar(0), "calculated");
    {
        const scalar* ti = tauPrime.internal().data();
        const scalar* tb = tauPrime.boundary().data();
        const scalar* ri = rho.internal().data();
        const scalar* rb = rho.boundary().data();
        scalar* yi = Y.internal().data();
        scalar* yb = Y.boundary().data();
        if (of13) {
            parallel_for(nc, VELA_LAMBDA(label c) { yi[c] = ti[c] / ri[c]; });
            parallel_for(nb, VELA_LAMBDA(label b) { yb[b] = tb[b] / rb[b]; });
        } else {
            parallel_for(nc, VELA_LAMBDA(label c) { yi[c] = dt * ti[c] / ri[c]; });
            parallel_for(nb, VELA_LAMBDA(label b) { yb[b] = dt * tb[b] / rb[b]; });
        }
    }
    fv::surfaceScalarField gammaf = fv::fvc::interpolate(Y);
    gammaf.setName("tauPrimeByRhoAf");

    // fvm::ddt(alpha) - fvc::ddt(alpha) - fvm::laplacian(tauPrimeByRhoAf, alpha)
    //   [+ fvm::div(phiGByA, alpha)]
    Array<scalar> rDtA(nc);
    // EulerD2dt2Scheme::fvmD2dt2 (static mesh) when of13.
    const scalar dt0 = time_ && time_->deltaT0() > 0 ? static_cast<scalar>(time_->deltaT0()) : dt;
    const scalar coefft = (dt + dt0) / (2 * dt), coefft00 = (dt + dt0) / (2 * dt0), coefft0 = coefft + coefft00;
    const scalar rDeltaT2 = scalar(4.0) / ((dt + dt0) * (dt + dt0));
    {
        scalar* o = rDtA.data();
        if (of13)
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = coefft * rDeltaT2; });
        else
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = rDt; });
    }
    fv::fvScalarMatrix M = fv::fvm::Sp(rDtA, alpha);
    if (of13) {
        const scalar* a = alpha.internal().data();
        scalar* S = M.source().data();
        parallel_for(nc, VELA_LAMBDA(label c) { S[c] = rDeltaT2 * v.m.V[c] * (coefft0 * a[c] - coefft00 * a[c]); });
    } else {
        const scalar* a = alpha.internal().data();
        const scalar* a0 = d.alphaOld->data();
        scalar* S = M.source().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                S[c] = rDt * a0[c] * v.m.V[c];
                S[c] += v.m.V[c] * (rDt * (a[c] - a0[c]));
            });
    }
    const fv::GradScheme gradA = schemes_.grad("grad(" + an + ")");
    M -= fv::fvm::laplacian(gammaf, alpha, schemes_.laplacian("laplacian(tauPrimeByRhoAf," + an + ")"), gradA);
    if (phiGByA) {
        const fv::DivScheme ds = schemes_.div("div(phiGByA," + an + ")");
        const fv::GradScheme dg = schemes_.grad(ds.interp.gradName.empty() ? "grad(" + an + ")" : ds.interp.gradName);
        M += fv::fvm::div(*phiGByA, alpha, ds, dg);
    }
    logSolve(M.solve(linearSolver(an)));
    alpha.correctBoundaryConditions();
    {
        const scalar* a = alpha.internal().data();
        scalar* o = d.alpha.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = a[c]; });
    }

    // phiCorrect = flux/interpolate(alpha), limited against the mean parcel
    // flux (linearInterpolate(uAverage) & Sf, the velocity zero on the
    // boundary) on the internal faces.
    auto flux = M.flux();
    const fv::surfaceScalarField alphaf = fv::fvc::interpolate(alpha);
    if (d.phiCorrect.size() != nf) d.phiCorrect.resize(nf);
    {
        const scalar* fl = flux.values().data();
        const scalar* af = alphaf.values().data();
        scalar* pc = d.phiCorrect.data();
        if (of13)
            parallel_for(nf, VELA_LAMBDA(label f) { pc[f] = v.active(f) != 0 ? dt * fl[f] / af[f] : scalar(0); });
        else
            parallel_for(nf, VELA_LAMBDA(label f) { pc[f] = v.active(f) != 0 ? fl[f] / af[f] : scalar(0); });
    }
    if (d.applyLimiting) {
        fv::volVectorField Ua(ctx, cn + ":U", Vec3{}, "calculated");
        {
            const Vec3* ui = d.uAverage.data();
            Vec3* uo = Ua.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { uo[c] = ui[c]; });
        }
        const fv::surfaceVectorField Uf = fv::fvc::interpolate(Ua);
        const Vec3* uf = Uf.values().data();
        const scalar* pg = phiGByA ? phiGByA->values().data() : nullptr;
        scalar* pc = d.phiCorrect.data();
        // OpenFOAM limits the internal faces only (not processor faces).
        const label nif = ctx.mesh().nPolyInternalFaces();
        if (pg) parallel_for(nf, VELA_LAMBDA(label f) { pc[f] -= of13 ? dt * pg[f] : pg[f]; });
        parallel_for(
            nif, VELA_LAMBDA(label f) {
                const scalar phiCurr = dot(uf[f], v.m.Sf[f]);
                scalar phiCorr = pc[f];
                if (phiCurr * phiCorr < 0) {
                } else if (phiCorr > 0) {
                    const scalar x = phiCorr - phiCurr;
                    phiCorr = x > 0 ? x : scalar(0);
                } else {
                    const scalar x = phiCorr - phiCurr;
                    phiCorr = x < 0 ? x : scalar(0);
                }
                pc[f] = phiCorr;
            });
        if (pg) parallel_for(nf, VELA_LAMBDA(label f) { pc[f] += of13 ? dt * pg[f] : pg[f]; });
    }
    fv::surfaceScalarField phiCorrect(ctx, cn + ":phiCorrect", scalar(0));
    {
        const scalar* pc = d.phiCorrect.data();
        scalar* o = phiCorrect.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = pc[f]; });
    }
    if (ctx.nGhosts() > 0) {
        // The parcels look phiCorrect up by PolyMesh face: map from the
        // FvMesh numbering (coupled patch faces from their coupled faces).
        const FvMesh& fm = ctx.mesh();
        const PolyMesh& pm = polyMeshRef();
        const label npf = pm.nFaces(), npi = fm.nPolyInternalFaces(), ng = ctx.nGhosts();
        std::vector<label> fvOf(static_cast<std::size_t>(npf));
        for (label f = 0; f < npf; ++f) fvOf[static_cast<std::size_t>(f)] = f < npi ? f : f + ng;
        for (std::size_t pi = 0; pi < pm.patches.size(); ++pi) {
            const label patchi = static_cast<label>(pi);
            if (!fm.coupledPatch(patchi)) continue;
            const Patch& pp = pm.patches[pi];
            for (label i = 0; i < pp.size; ++i)
                fvOf[static_cast<std::size_t>(pp.start + i)] = fm.coupledFace(patchi, i);
        }
        const Array<label> map(fvOf);
        Array<scalar> polyPhi(npf);
        const label* mp = map.data();
        const scalar* src = d.phiCorrect.data();
        scalar* dst = polyPhi.data();
        parallel_for(npf, VELA_LAMBDA(label f) { dst[f] = src[mp[f]]; });
        d.phiCorrect = std::move(polyPhi);
    }
    // The v1912 reference shows no aliasing here (VELA_EMULATE_V1912_ALIASING).
    const auto uCorrect = fv::fvc::reconstruct(phiCorrect, false, false);
    if (d.uCorrect.size() != nc) d.uCorrect.resize(nc);
    {
        const Vec3* u = uCorrect.internal().data();
        Vec3* o = d.uCorrect.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = u[c]; });
    }
}

DPMSolver::~DPMSolver() = default;

const fv::volScalarField* DPMSolver::findExtraScalarField(const std::string& name) const {
    if (name == alphac_->name()) return alphac_.get();
    if (name == rhoc_->name()) return rhoc_.get();
    if (name == muc_->name()) return muc_.get();
    for (const auto& f : cloudFnCells_)
        if (f->name() == name) return f.get();
    return nullptr;
}

const fv::surfaceScalarField* DPMSolver::findExtraSurfaceField(const std::string& name) const {
    for (const auto& f : cloudFnFaces_)
        if (f->name() == name) return f.get();
    return nullptr;
}

void DPMSolver::updateCloudFunctionFields() {
    if (!cloud_) return;
    const fv::FvContext& ctx = *ctx_;
    if (cloudFnCells_.empty() && cloudFnFaces_.empty()) {
        for (const std::string& n : cloud_->cloudFunctionCellFields()) {
            cloudFnCells_.push_back(std::make_unique<fv::volScalarField>(ctx, n, scalar(0), "zeroGradient"));
            ctx_->registry().add(*cloudFnCells_.back());
        }
        for (const std::string& n : cloud_->cloudFunctionFaceFields()) {
            cloudFnFaces_.push_back(std::make_unique<fv::surfaceScalarField>(ctx, n, scalar(0)));
            ctx_->registry().add(*cloudFnFaces_.back());
        }
    }
    Array<scalar> v;
    for (auto& f : cloudFnCells_) {
        if (!cloud_->cloudFunctionCells(f->name(), v)) continue;
        f->setInternal(v);
        f->correctBoundaryConditions();
    }
    // PolyMesh face values to the FvMesh faces (empty faces dropped).
    if (cloudFnFaces_.empty()) return;
    const std::vector<label>& polyFace = ctx.mesh().polyFaces();
    if (cloudFnPolyFace_.size() != label(polyFace.size()) || ctx.mesh().topologyVersion() != cloudFnPolyFaceVer_) {
        cloudFnPolyFace_.assign(polyFace);
        cloudFnPolyFaceVer_ = ctx.mesh().topologyVersion();
    }
    for (auto& f : cloudFnFaces_) {
        cloud_->cloudFunctionFaces(f->name(), cloudFnPolyFace_, f->values());
    }
}

void DPMSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*rhoc_, dimensions(1, -3, 0)));
    data.push_back(toFieldData(*muc_, dimensions(1, -1, -1)));
    data.push_back(toFieldData(*alphac_, dimensions(0, 0, 0)));
}

void DPMSolver::writeExtraFiles(const std::string& timeDir) const {
    cloud_->write(timeDir, case_.control().writePrecision);
}

void DPMSolver::updatePointValues() {
    if (pointInterp_ && cloud_->needsPointValues("U")) pointInterp_->interpolate(U_->internal(), U_->boundary(), UP_);
    cloud_->setPointValues(rhoP_.size() ? &rhoP_ : nullptr, UP_.size() ? &UP_ : nullptr, muP_.size() ? &muP_ : nullptr);
}

void DPMSolver::updateAlphac() {
    // alphac = max(1 - theta, alphacMin); theta's boundary values are those
    // of the face cells (extrapolated), so alphac's are too.
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells(), nb = v.nActiveBoundaryFaces;
    Array<scalar> theta;
    cloud_->theta(V_, theta);
    const scalar* t = theta.data();
    const scalar amin = alphacMin_;
    scalar* ac = alphac_->internal().data();
    scalar* ab = alphac_->boundary().data();
    parallel_for(nc, VELA_LAMBDA(label c) { ac[c] = maxS(scalar(1) - t[c], amin); });
    parallel_for(nb, VELA_LAMBDA(label b) { ab[b] = ac[v.m.owner[v.m.nInternalFaces + b]]; });
    alphacf_ = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(*alphac_));
    const scalar* af = alphacf_->values().data();
    const scalar* ph = phi_->values().data();
    scalar* o = alphaPhic_->values().data();
    parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { o[f] = af[f] * ph[f]; });
}

void DPMSolver::cloudSources() {
    // cloud.SU(Uc) (semi-implicit): UTrans/Vdt - Sp(UCoeff/Vdt, Uc) + UCoeff/Vdt*Uc
    // with Vdt = V*deltaT; DPMFoam keeps its diagonal (times 1/rhoc) and
    // moves the source into cloudVolSUSu = -source/V.
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    if (!cloudVolSUSu_)
        cloudVolSUSu_ = std::make_unique<fv::volVectorField>(ctx, "cloudVolSUSu", Vec3{}, "zeroGradient");
    cloudDiag_.resize(nc);
    scalar* cd = cloudDiag_.data();
    Vec3* su = cloudVolSUSu_->internal().data();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const FvMeshView m = ctx.mesh().view();
    const bool coupled = cloud_->coupled() && cloud_->UTrans().size() == nc;
    if (!coupled) {
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                cd[c] = 0;
                su[c] = Vec3{};
            });
    } else {
        const Vec3* ut = cloud_->UTrans().data();
        const scalar* uc = cloud_->UCoeff().data();
        const Vec3* U = U_->internal().data();
        const scalar* rho = rhoc_->internal().data();
        if (cloud_->semiImplicitU()) {
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = m.V[c];
                    const scalar Vdt = V * dt;
                    const Vec3 a = ut[c] / Vdt;
                    const scalar b = uc[c] / Vdt;
                    const Vec3 s = -(V * a) - V * (b * U[c]);
                    su[c] = (-s) / V;
                    cd[c] = -(V * b) * (scalar(1) / rho[c]);
                });
        } else {
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const Vec3 s = -(ut[c] / dt);
                    su[c] = (-s) / m.V[c];
                    cd[c] = 0;
                });
        }
    }
    cloudVolSUSu_->correctBoundaryConditions();
}

std::unique_ptr<fv::fvVectorMatrix> DPMSolver::assembleUcEqn(bool finalOuter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = v.nActiveBoundaryFaces;
    fv::volVectorField& U = *U_;
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const std::string aPhiName = alphaPhic_->name();

    // fvm::ddt(alphac, Uc), Euler: diag (rDt alphac) V, source rDt alphac0 Uc0 V.
    Array<scalar> rDtAlpha(nc);
    {
        const scalar* a = alphac_->internal().data();
        scalar* o = rDtAlpha.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = rDt * a[c]; });
    }
    auto M = std::make_unique<fv::fvVectorMatrix>(fv::fvm::Sp(rDtAlpha, U));
    {
        const scalar* a0 = alphacOld_.data();
        const Vec3* u0 = U.oldTime().data();
        Vec3* S = M->source().data();
        // V0: the old cell volumes (the same as V on a static mesh).
        parallel_for(nc, VELA_LAMBDA(label c) { S[c] = rDt * a0[c] * u0[c] * v.m.V0[c]; });
    }
    {
        const fv::fvc::GradReuse reuse({&U});
        const fv::DivScheme ds = schemes_.div("div(" + aPhiName + "," + U.name() + ")");
        const fv::GradScheme dg =
            schemes_.grad(ds.interp.gradName.empty() ? "grad(" + U.name() + ")" : ds.interp.gradName);
        *M += fv::fvm::div(*alphaPhic_, U, ds, dg);
        // - fvm::Sp(fvc::ddt(alphac) + fvc::div(alphaPhic), Uc)
        const fv::volScalarField divAPhi = fv::fvc::div(*alphaPhic_);
        *M -= fv::fvm::Sp(
            ddtPlusDiv(alphac_->internal(), alphacOld_, rDt, divAPhi, meshMoving() ? v.m.V : nullptr, v.m.V0), U);

        // divDevRhoReff(Uc) of the laminar phase model:
        // - fvc::div((alphac nuEff) dev2(T(grad(Uc)))) - fvm::laplacian(alphac nuEff, Uc)
        const std::string aNu = "(" + alphac_->name() + "*" + nuEff_->name() + ")";
        fv::volScalarField gamma(ctx, aNu, scalar(0), "calculated");
        {
            const scalar* ai = alphac_->internal().data();
            const scalar* ab = alphac_->boundary().data();
            const scalar* ni = nuEff_->internal().data();
            const scalar* nbv = nuEff_->boundary().data();
            scalar* gi = gamma.internal().data();
            scalar* gb = gamma.boundary().data();
            parallel_for(nc, VELA_LAMBDA(label c) { gi[c] = ai[c] * ni[c]; });
            parallel_for(nb, VELA_LAMBDA(label b) { gb[b] = ab[b] * nbv[b]; });
        }
        const auto gradUp = fv::fvc::gradShared(U, schemes_.grad("grad(" + U.name() + ")"));
        const fv::volTensorField& gradU = *gradUp;
        fv::volTensorField tau(ctx, "(" + aNu + "*dev2(T(grad(" + U.name() + "))))", fv::volTensorField::Unset{},
                               "calculated");
        {
            const scalar* gi = gamma.internal().data();
            const scalar* gb = gamma.boundary().data();
            const Tensor* gri = gradU.internal().data();
            const Tensor* grb = gradU.boundary().data();
            Tensor* ti = tau.internal().data();
            Tensor* tb = tau.boundary().data();
            // OpenFOAM 13: interpolate(alphac nuEff) (Sf & interpolate(dev2(T(grad(Uc))))).
            const bool split = of13_;
            parallel_for(nc, VELA_LAMBDA(label c) { ti[c] = nuDev2T(split ? scalar(1) : gi[c], gri[c]); });
            parallel_for(nb, VELA_LAMBDA(label b) { tb[b] = nuDev2T(split ? scalar(1) : gb[b], grb[b]); });
        }
        const auto divTau = of13_ ? fv::fvc::div(gamma, tau) : fv::fvc::div(tau);
        fv::fvVectorMatrix S =
            -fv::fvm::laplacian(gamma, U, schemes_.laplacian("laplacian(" + aNu + "," + U.name() + ")"),
                                schemes_.grad("grad(" + U.name() + ")"));
        S.addSource(divTau.internal(), 1);
        *M += S;
    }
    const double relax = fv::relaxFactor(case_.fvSolution(), "equations", U.name(), finalOuter);
    if (of13_) {
        if (relax > 0) M->relax(static_cast<scalar>(relax));
        return M;  // the drag enters the predictor and corrector
    }
    // == (1/rhoc)*cloudSU (its source moved to cloudVolSUSu): diag -= cloud
    // diag, before UcEqn.relax() (OpenFOAM relaxes the whole equation).
    {
        scalar* D = M->ldu().diag().data();
        const scalar* cd = cloudDiag_.data();
        parallel_for(nc, VELA_LAMBDA(label c) { D[c] -= cd[c]; });
    }
    if (relax > 0) M->relax(static_cast<scalar>(relax));

    // rAUc, rAUcf ("Dp") and phicForces = flux(rAUc cloudVolSUSu/rhoc) + rAUcf (g & Sf).
    rAUc_ = std::make_unique<fv::volScalarField>(ctx, "rAUc", scalar(0), "zeroGradient");
    {
        const Array<scalar> A = M->A();
        const scalar* pa = A.data();
        scalar* r = rAUc_->internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { r[c] = scalar(1) / pa[c]; });
        rAUc_->correctBoundaryConditions();
    }
    rAUcf_ = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(*rAUc_));
    {
        fv::volVectorField F(ctx, "((rAUc*cloudVolSUSu)|rhoc)", Vec3{}, "calculated");
        const scalar* ri = rAUc_->internal().data();
        const scalar* rb = rAUc_->boundary().data();
        const Vec3* si = cloudVolSUSu_->internal().data();
        const Vec3* sb = cloudVolSUSu_->boundary().data();
        const scalar* hi = rhoc_->internal().data();
        const scalar* hb = rhoc_->boundary().data();
        Vec3* fi = F.internal().data();
        Vec3* fb = F.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { fi[c] = (ri[c] * si[c]) / hi[c]; });
        parallel_for(nb, VELA_LAMBDA(label b) { fb[b] = (rb[b] * sb[b]) / hb[b]; });
        phicForces_ = std::make_unique<fv::surfaceScalarField>(fv::fvc::flux(F));
        scalar* pf = phicForces_->values().data();
        const scalar* rf = rAUcf_->values().data();
        const Vec3 g = g_;
        parallel_for(
            v.m.nFaces,
            VELA_LAMBDA(label f) { pf[f] = v.active(f) != 0 ? pf[f] + rf[f] * dot(g, v.m.Sf[f]) : scalar(0); });
    }
    return M;
}

void DPMSolver::correctPressureDPM(fv::fvVectorMatrix& UcEqn, bool finalInner) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces();
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const fv::volScalarField& rAUc = *rAUc_;
    const fv::surfaceScalarField& rAUcf = *rAUcf_;
    const fv::surfaceScalarField& alphacf = *alphacf_;
    const fv::surfaceScalarField& phicForces = *phicForces_;

    // HbyA = constrainHbyA(rAUc H, Uc, p).
    fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "zeroGradient");
    {
        const Array<Vec3> H = UcEqn.H();
        const Vec3* ph = H.data();
        const scalar* r = rAUc.internal().data();
        Vec3* hb = HbyA.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { hb[c] = r[c] * ph[c]; });
        HbyA.correctBoundaryConditions();
        const Vec3* ub = U.boundary().data();
        Vec3* hbb = HbyA.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.assignable() || pf.isEmpty() || fv::extrapolatesHbyA(*p_, i)) continue;
            const label b0 = pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = ub[b0 + k]; });
        }
    }

    // phiHbyA = flux(HbyA) + alphacf rAUcf ddtCorr(Uc, phic).
    fv::surfaceScalarField phiHbyA = fv::fvc::flux(HbyA);
    {
        Array<scalar> fixMask(nb);
        scalar* fm = fixMask.data();
        parallel_for(nb, VELA_LAMBDA(label b) { fm[b] = 1; });
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (!pf.fixesValue()) continue;
            const label b0 = pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { fm[b0 + k] = 0; });
        }
        const Vec3* uo = U.oldTime().data();
        const Vec3* uob = UoldB_.data();
        // ddtCorr(Uc, phic); on a moving mesh ddtCorr(Uc, Ucf): the old flux
        // is that of the old face velocity through the current faces.
        Array<scalar> phiUf0;
        if (meshMoving()) {
            phiUf0 = Array<scalar>(nf);
            const Vec3* uf0 = UfOld_.data();
            scalar* p0 = phiUf0.data();
            parallel_for(nf, VELA_LAMBDA(label f) { p0[f] = v.active(f) != 0 ? dot(v.m.Sf[f], uf0[f]) : scalar(0); });
        }
        const scalar* po = meshMoving() ? phiUf0.data() : phiOld_.data();
        const scalar* af = alphacf.values().data();
        const scalar* rf = rAUcf.values().data();
        scalar* ph = phiHbyA.values().data();
        const scalar small = scalar(io::openfoamSmall());
        // cyclicAMI faces get no correction either (ddtCouplingCoeff).
        const scalar* gmask = ddtCorrGhostMask();
        const label nPolyIn = mesh_->nPolyInternalFaces();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) {
                    ph[f] = 0;
                    return;
                }
                const Vec3 Sf = v.m.Sf[f];
                Vec3 u0f;
                if (f < v.m.nInternalFaces) {
                    const scalar w = v.m.weights[f];
                    u0f = w * (uo[v.m.owner[f]] - uo[v.m.neighbour[f]]) + uo[v.m.neighbour[f]];
                } else {
                    u0f = uob[f - v.m.nInternalFaces];
                }
                const scalar phiCorr = po[f] - dot(Sf, u0f);
                scalar coeff = scalar(1) - minS(absS(phiCorr) / (absS(po[f]) + small), scalar(1));
                if (f >= v.m.nInternalFaces)
                    coeff *= fm[f - v.m.nInternalFaces];
                else if (gmask && f >= nPolyIn)
                    coeff *= gmask[f - nPolyIn];
                ph[f] += (af[f] * rf[f]) * (coeff * (rDt * phiCorr));
            });
    }
    if (p.needReference()) {
        if (meshMoving()) makeRelative(phiHbyA);
        adjustPhi(phiHbyA);
        if (meshMoving()) makeRelative(phiHbyA, -1);
    }
    {
        scalar* ph = phiHbyA.values().data();
        const scalar* pf = phicForces.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { ph[f] += pf[f]; });
    }

    // constrainPressure(p, Uc, phiHbyA, rAUcf).
    for (label i = 0; i < p.nPatches(); ++i) {
        auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&p.patchField(i));
        if (!mp || !fv::isFixedFluxPressure(*mp) || mp->size() == 0) continue;
        const label s0 = mp->start(), b0 = mp->boundaryStart();
        const scalar* ph = phiHbyA.values().data();
        const Vec3* ub = U.boundary().data();
        const scalar* ra = rAUcf.values().data();
        scalar* g = mp->refGrad().data();
        parallel_for(
            mp->size(), VELA_LAMBDA(label k) {
                const label f = s0 + k;
                g[k] = (ph[f] - dot(v.m.Sf[f], ub[b0 + k])) / (v.m.magSf[f] * ra[f]);
            });
        fv::snGradConstrained(*mp);
    }
    // OpenFOAM only updates the gradient: the boundary values stay those of
    // the last evaluation (they enter grad(p) of the laplacian's
    // non-orthogonal correction) until the solve evaluates them.

    // laplacian(alphacf rAUcf, p) == ddt(alphac) + div(alphacf phiHbyA)
    fv::surfaceScalarField gammaf(ctx, "(alphacf*Dp)", scalar(0));
    fv::surfaceScalarField aPhiHbyA(ctx, "(alphacf*phiHbyA)", scalar(0));
    {
        const scalar* af = alphacf.values().data();
        const scalar* rf = rAUcf.values().data();
        const scalar* ph = phiHbyA.values().data();
        scalar* gf = gammaf.values().data();
        scalar* ap = aPhiHbyA.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                gf[f] = af[f] * rf[f];
                ap[f] = af[f] * ph[f];
            });
    }
    const Array<scalar> rhs = ddtPlusDiv(alphac_->internal(), alphacOld_, rDt, fv::fvc::div(aPhiHbyA),
                                         meshMoving() ? v.m.V : nullptr, v.m.V0);
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian((alphacf*Dp)," + pName + ")");
    const io::Dictionary* pd = case_.fvSolution().findDict("PIMPLE");
    const label nNonOrth = pd ? pd->getOrDefault<label>("nNonOrthogonalCorrectors", 0) : 0;
    for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
        const bool finalNonOrth = nonOrth == nNonOrth;
        fv::fvScalarMatrix pEqn = fv::fvm::laplacian(gammaf, p, lapS, gradP) == rhs;
        if (p.needReference() && pRefCell_ >= 0) pEqn.setReference(pRefCell_, pRefValue_);
        profileMark("pressure assembly");
        logSolve(pEqn.solve(linearSolver(finalInner && finalNonOrth ? pName + "Final" : pName)));
        profileMark("pressure solve");
        if (!finalNonOrth) continue;
        const auto fl = pEqn.flux();
        // phic = phiHbyA - flux/alphacf
        {
            const scalar* a = phiHbyA.values().data();
            const scalar* b = fl.values().data();
            const scalar* af = alphacf.values().data();
            scalar* out = phi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { out[f] = v.active(f) != 0 ? a[f] - b[f] / af[f] : scalar(0); });
        }
        // p.relax(): the field relaxation factor of p (pFinal in the final
        // outer corrector), from the value at the outer corrector's start.
        {
            const double alpha = fv::relaxFactor(case_.fvSolution(), "fields", pName, finalOuter_);
            if (alpha >= 0 && alpha != 1 && pPrev_.size() == p.internal().size()) {
                const scalar a = static_cast<scalar>(alpha);
                const auto blend = [a](Array<scalar>& x, const Array<scalar>& x0) {
                    scalar* px = x.data();
                    const scalar* p0 = x0.data();
                    parallel_for(x.size(), VELA_LAMBDA(label i) { px[i] = p0[i] + a * (px[i] - p0[i]); });
                };
                blend(p.internal(), pPrev_);
                if (pPrevB_.size() == p.boundary().size()) {
                    blend(p.boundary(), pPrevB_);
                    p.evaluateCoupled();
                } else {
                    p.correctBoundaryConditions();
                }
            }
        }
        // Uc = HbyA + rAUc reconstruct((phicForces - flux/alphacf)/rAUcf):
        // OpenFOAM evaluates pEqn.flux() again here, from the RELAXED p.
        const auto flU = pEqn.flux();
        fv::surfaceScalarField q(ctx, "q", scalar(0));
        {
            const scalar* pf = phicForces.values().data();
            const scalar* b = flU.values().data();
            const scalar* af = alphacf.values().data();
            const scalar* rf = rAUcf.values().data();
            scalar* qo = q.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) { qo[f] = v.active(f) != 0 ? (pf[f] - b[f] / af[f]) / rf[f] : scalar(0); });
        }
        const auto rec = fv::fvc::reconstruct(q);
        {
            Vec3* ui = U.internal().data();
            const Vec3* hb = HbyA.internal().data();
            const scalar* r = rAUc.internal().data();
            const Vec3* rc = rec.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { ui[c] = hb[c] + r[c] * rc[c]; });
        }
        U.correctBoundaryConditions();
        if (meshMoving()) {
            // Ucf = interpolate(Uc) with its normal part from phic; phic
            // made relative to the mesh motion.
            correctUf();
            makeRelative(*phi_);
        }
    }
    continuityErrorsDPM();
}

void DPMSolver::dragFields13() {
    // Fd = -cloudSU.source()/V/rhoc, Dc = -cloudSU.diag()/V/rhoc (both
    // zeroGradient), Dcf = interpolate(Dc), phid = flux(Fd)/(Dcf + small).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces();
    if (!Fd13_) {
        Fd13_ = std::make_unique<fv::volVectorField>(ctx, "Fd", Vec3{}, "zeroGradient");
        Dc13_ = std::make_unique<fv::volScalarField>(ctx, "Dc", scalar(0), "zeroGradient");
    }
    {
        const Vec3* su = cloudVolSUSu_->internal().data();  // -source/V
        const scalar* rho = rhoc_->internal().data();
        Vec3* fd = Fd13_->internal().data();
        scalar* dc = Dc13_->internal().data();
        const bool coupled = cloud_->coupled() && cloud_->UTrans().size() == nc;
        const bool semi = coupled && cloud_->semiImplicitU();
        const scalar* uc = semi ? cloud_->UCoeff().data() : nullptr;
        const scalar dt = static_cast<scalar>(time_->deltaT());
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                fd[c] = su[c] / rho[c];
                if (uc) {
                    const scalar V = v.m.V[c];
                    const scalar b = uc[c] / (V * dt);
                    dc[c] = (V * b) / V / rho[c];
                } else {
                    dc[c] = 0;
                }
            });
    }
    Fd13_->correctBoundaryConditions();
    Dc13_->correctBoundaryConditions();
    Dcf13_ = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(*Dc13_));
    phid13_ = std::make_unique<fv::surfaceScalarField>(fv::fvc::flux(*Fd13_));
    {
        scalar* ph = phid13_->values().data();
        const scalar* df = Dcf13_->values().data();
        const scalar small = scalar(io::openfoamSmall());
        parallel_for(nf, VELA_LAMBDA(label f) { ph[f] = v.active(f) != 0 ? ph[f] / (df[f] + small) : scalar(0); });
    }
}

void DPMSolver::momentumPredictor13(fv::fvVectorMatrix& UcEqn, bool finalOuter) {
    // solve(UcEqn == reconstruct(Fgf - snGrad(p) magSf - Dcf (phic - phid))
    //               + Dc reconstruct(phic - phid) + Fd - fvm::Sp(Dc, Uc))
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces();
    const auto snP =
        fv::fvc::snGrad(*p_, schemes_.snGrad("snGrad(" + p_->name() + ")"), schemes_.grad("grad(" + p_->name() + ")"));
    fv::surfaceScalarField a(ctx, "a", scalar(0)), d(ctx, "(phic-phid)", scalar(0));
    {
        const scalar* sp = snP.values().data();
        const scalar* df = Dcf13_->values().data();
        const scalar* pc = phi_->values().data();
        const scalar* pd = phid13_->values().data();
        scalar* ao = a.values().data();
        scalar* dd = d.values().data();
        const Vec3 g = g_;
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) return;
                const scalar dp = pc[f] - pd[f];
                dd[f] = dp;
                ao[f] = (dot(g, v.m.Sf[f]) - sp[f] * v.m.magSf[f]) - df[f] * dp;
            });
    }
    const auto ra = fv::fvc::reconstruct(a);
    const auto rd = fv::fvc::reconstruct(d);
    Array<Vec3> rhs(nc);
    {
        const Vec3* x = ra.internal().data();
        const Vec3* y = rd.internal().data();
        const scalar* dc = Dc13_->internal().data();
        const Vec3* fd = Fd13_->internal().data();
        Vec3* o = rhs.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = (x[c] + dc[c] * y[c]) + fd[c]; });
    }
    Array<scalar> diag0(nc);
    {
        const scalar* d0 = UcEqn.ldu().diag().data();
        scalar* o = diag0.data();
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = d0[c]; });
    }
    UcEqn.addSp(Dc13_->internal());
    profileMark("momentum assembly");
    logSolve(UcEqn.solve(linearSolver(finalOuter ? U_->name() + "Final" : U_->name()), rhs));
    profileMark("momentum solve");
    {
        scalar* d0 = UcEqn.ldu().diag().data();
        const scalar* o = diag0.data();
        parallel_for(nc, VELA_LAMBDA(label c) { d0[c] = o[c]; });
    }
}

void DPMSolver::correctPressure13(fv::fvVectorMatrix& UcEqn, bool finalInner) {
    // incompressibleDenseParticleFluid::correctPressure (OpenFOAM 13).
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = v.nActiveBoundaryFaces;
    fv::volVectorField& U = *U_;
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const fv::surfaceScalarField& alphacf = *alphacf_;
    const scalar* dcI = Dc13_->internal().data();
    const scalar* dcB = Dc13_->boundary().data();
    const scalar* dcf = Dcf13_->values().data();
    const scalar* phd = phid13_->values().data();

    // rAUc, r1ADUc = 1/(1 + rAUc Dc), rAUcf, r1ADUcf, rADUcf ("Dp").
    rAUc_ = std::make_unique<fv::volScalarField>(ctx, "rAUc", scalar(0), "calculated");
    fv::volScalarField r1ADUc(ctx, "r1ADUc", scalar(0), "calculated");
    {
        const Array<scalar> A = UcEqn.A();
        const scalar* pa = A.data();
        scalar* r = rAUc_->internal().data();
        scalar* q = r1ADUc.internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                r[c] = scalar(1) / pa[c];
                q[c] = 1 / (1 + r[c] * dcI[c]);
            });
        // calculated: the boundary values of 1/A are those of A's (zero-
        // gradient-like extrapolation of the cell value).
        scalar* rb = rAUc_->boundary().data();
        scalar* qb = r1ADUc.boundary().data();
        parallel_for(
            nb, VELA_LAMBDA(label b) {
                rb[b] = r[v.m.owner[v.m.nInternalFaces + b]];
                qb[b] = 1 / (1 + rb[b] * dcB[b]);
            });
    }
    const fv::volScalarField& rAUc = *rAUc_;
    rAUcf_ = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(rAUc));
    const scalar* rf = rAUcf_->values().data();
    fv::surfaceScalarField r1ADUcf(ctx, "r1ADUcf", scalar(0)), rADUcf(ctx, "Dp", scalar(0));
    {
        scalar* q = r1ADUcf.values().data();
        scalar* o = rADUcf.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) return;
                q[f] = 1 / (1 + rf[f] * dcf[f]);
                o[f] = q[f] * rf[f];
            });
    }

    // HbyA = constrainHbyA(rAUc H, Uc, p).
    fv::volVectorField HbyA(ctx, "HbyA", Vec3{}, "zeroGradient");
    {
        const Array<Vec3> H = UcEqn.H();
        const Vec3* ph = H.data();
        const scalar* r = rAUc.internal().data();
        Vec3* hb = HbyA.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { hb[c] = r[c] * ph[c]; });
        HbyA.correctBoundaryConditions();
        const Vec3* ub = U.boundary().data();
        Vec3* hbb = HbyA.boundary().data();
        for (label i = 0; i < U.nPatches(); ++i) {
            const fv::PatchField<Vec3>& pf = U.patchField(i);
            if (pf.assignable() || pf.isEmpty() || fv::extrapolatesHbyA(*p_, i)) continue;
            const label b0 = pf.boundaryStart();
            parallel_for(pf.size(), VELA_LAMBDA(label k) { hbb[b0 + k] = ub[b0 + k]; });
        }
    }

    // phiHbyAD = r1ADUcf (flux(HbyA) + alphacf rAUcf ddtCorr(Uc, phic)).
    fv::surfaceScalarField phiHbyAD = fv::fvc::flux(HbyA);
    phiHbyAD.setName("phiHbyAD");
    {
        const Array<scalar> fixMask = ddtCorrBoundaryMask();
        const scalar* fm = fixMask.data();
        const Vec3* uo = U.oldTime().data();
        const Vec3* uob = UoldB_.data();
        Array<scalar> phiUf0;
        if (meshMoving()) {
            phiUf0 = Array<scalar>(nf);
            const Vec3* uf0 = UfOld_.data();
            scalar* p0 = phiUf0.data();
            parallel_for(nf, VELA_LAMBDA(label f) { p0[f] = v.active(f) != 0 ? dot(v.m.Sf[f], uf0[f]) : scalar(0); });
        }
        const scalar* po = meshMoving() ? phiUf0.data() : phiOld_.data();
        const scalar* af = alphacf.values().data();
        const scalar* q = r1ADUcf.values().data();
        scalar* ph = phiHbyAD.values().data();
        const scalar small = scalar(io::openfoamSmall());
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) == 0) {
                    ph[f] = 0;
                    return;
                }
                const Vec3 Sf = v.m.Sf[f];
                Vec3 u0f;
                if (f < v.m.nInternalFaces) {
                    const scalar w = v.m.weights[f];
                    u0f = w * (uo[v.m.owner[f]] - uo[v.m.neighbour[f]]) + uo[v.m.neighbour[f]];
                } else {
                    u0f = uob[f - v.m.nInternalFaces];
                }
                const scalar phiCorr = po[f] - dot(Sf, u0f);
                scalar coeff = scalar(1) - minS(absS(phiCorr) / (absS(po[f]) + small), scalar(1));
                if (f >= v.m.nInternalFaces) coeff *= fm[f - v.m.nInternalFaces];
                ph[f] = q[f] * (ph[f] + (af[f] * rf[f]) * (coeff * (rDt * phiCorr)));
            });
    }
    if (p.needReference()) {
        if (meshMoving()) makeRelative(phiHbyAD);
        adjustPhi(phiHbyAD);
        if (meshMoving()) makeRelative(phiHbyAD, -1);
    }
    // phiHbyAD += rADUcf (Fgf + Dcf phid)
    {
        scalar* ph = phiHbyAD.values().data();
        const scalar* o = rADUcf.values().data();
        const Vec3 g = g_;
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) != 0) ph[f] += o[f] * (dot(g, v.m.Sf[f]) + dcf[f] * phd[f]);
            });
    }

    // constrainPressure(p, Uc, phiHbyAD, rADUcf).
    for (label i = 0; i < p.nPatches(); ++i) {
        auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&p.patchField(i));
        if (!mp || !fv::isFixedFluxPressure(*mp) || mp->size() == 0) continue;
        const label s0 = mp->start(), b0 = mp->boundaryStart();
        const scalar* ph = phiHbyAD.values().data();
        const Vec3* ub = U.boundary().data();
        const scalar* ra = rADUcf.values().data();
        scalar* gr = mp->refGrad().data();
        parallel_for(
            mp->size(), VELA_LAMBDA(label k) {
                const label f = s0 + k;
                gr[k] = (ph[f] - dot(v.m.Sf[f], ub[b0 + k])) / (v.m.magSf[f] * ra[f]);
            });
    }

    // laplacian(alphacf rADUcf, p) == ddt(alphac) + div(alphacf phiHbyAD)
    fv::surfaceScalarField gammaf(ctx, "(alphacf*Dp)", scalar(0));
    fv::surfaceScalarField aPhi(ctx, "(alphacf*phiHbyAD)", scalar(0));
    {
        const scalar* af = alphacf.values().data();
        const scalar* o = rADUcf.values().data();
        const scalar* ph = phiHbyAD.values().data();
        scalar* gf = gammaf.values().data();
        scalar* ap = aPhi.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                gf[f] = af[f] * o[f];
                ap[f] = af[f] * ph[f];
            });
    }
    const Array<scalar> rhs =
        ddtPlusDiv(alphac_->internal(), alphacOld_, rDt, fv::fvc::div(aPhi), meshMoving() ? v.m.V : nullptr, v.m.V0);
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian((alphacf*Dp)," + pName + ")");
    const io::Dictionary* pd = case_.fvSolution().findDict("PIMPLE");
    const label nNonOrth = pd ? pd->getOrDefault<label>("nNonOrthogonalCorrectors", 0) : 0;
    for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
        const bool finalNonOrth = nonOrth == nNonOrth;
        fv::fvScalarMatrix pEqn = fv::fvm::laplacian(gammaf, p, lapS, gradP) == rhs;
        if (p.needReference() && pRefCell_ >= 0) pEqn.setReference(pRefCell_, pRefValue_);
        profileMark("pressure assembly");
        logSolve(pEqn.solve(linearSolver(finalInner && finalNonOrth ? pName + "Final" : pName)));
        profileMark("pressure solve");
        if (!finalNonOrth) continue;
        const auto fl = pEqn.flux();
        // phic = phiHbyAD - flux/alphacf
        {
            const scalar* a = phiHbyAD.values().data();
            const scalar* b = fl.values().data();
            const scalar* af = alphacf.values().data();
            scalar* out = phi_->values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { out[f] = v.active(f) != 0 ? a[f] - b[f] / af[f] : scalar(0); });
        }
        // Uc = r1ADUc (HbyA + rAUc (reconstruct(Fgf - flux/alphacf/rADUcf
        //        - Dcf (phic - phid)) + Dc reconstruct(phic - phid) + Fd))
        fv::surfaceScalarField q(ctx, "q", scalar(0)), dq(ctx, "(phic-phid)", scalar(0));
        {
            const scalar* b = fl.values().data();
            const scalar* af = alphacf.values().data();
            const scalar* o = rADUcf.values().data();
            const scalar* pc = phi_->values().data();
            scalar* qo = q.values().data();
            scalar* dd = dq.values().data();
            const Vec3 g = g_;
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) return;
                    const scalar dp = pc[f] - phd[f];
                    dd[f] = dp;
                    qo[f] = (dot(g, v.m.Sf[f]) - b[f] / af[f] / o[f]) - dcf[f] * dp;
                });
        }
        const auto rq = fv::fvc::reconstruct(q);
        const auto rdq = fv::fvc::reconstruct(dq);
        {
            Vec3* ui = U.internal().data();
            const Vec3* hb = HbyA.internal().data();
            const scalar* r = rAUc.internal().data();
            const scalar* s = r1ADUc.internal().data();
            const Vec3* x = rq.internal().data();
            const Vec3* y = rdq.internal().data();
            const Vec3* fd = Fd13_->internal().data();
            parallel_for(
                nc, VELA_LAMBDA(label c) { ui[c] = s[c] * (hb[c] + r[c] * ((x[c] + dcI[c] * y[c]) + fd[c])); });
        }
        U.correctBoundaryConditions();
        if (meshMoving()) {
            correctUf();
            makeRelative(*phi_);
        }
    }
    continuityErrorsDPM();
}

void DPMSolver::continuityErrorsDPM() {
    // contErr = ddt(alphac) + div(alphacf phic), volume-weighted averages.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells();
    fv::surfaceScalarField aPhi(ctx, "(alphacf*phic)", scalar(0));
    {
        const scalar* af = alphacf_->values().data();
        const scalar* ph = phi_->values().data();
        scalar* o = aPhi.values().data();
        parallel_for(v.m.nFaces, VELA_LAMBDA(label f) { o[f] = af[f] * ph[f]; });
    }
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const Array<scalar> ce =
        ddtPlusDiv(alphac_->internal(), alphacOld_, rDt, fv::fvc::div(aPhi), meshMoving() ? v.m.V : nullptr, v.m.V0);
    const scalar* e = ce.data();
    const SumsMaxes<3> r = parallel_sum<SumsMaxes<3>>(
        nc, VELA_LAMBDA(label c) {
            SumsMaxes<3> t;
            t.v[0] = v.m.V[c];
            t.v[1] = v.m.V[c] * absS(e[c]);
            t.v[2] = v.m.V[c] * e[c];
            return t;
        });
    scalar sums[3] = {r.v[0], r.v[1], r.v[2]};
    parallel::sum(sums, 3);
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const scalar sl = dt * (sums[1] / sums[0]), gl = dt * (sums[2] / sums[0]);
    cumulativeContErr_ += gl;
    log_ << "time step continuity errors : sum local = " << num(sl) << ", global = " << num(gl)
         << ", cumulative = " << num(cumulativeContErr_) << "\n";
}

void DPMSolver::step() {
    clearSolverRecords();
    storeOldTimes();
    // alphac's old level: the previous step's value (none before its first use).
    if (!alphacOld_.empty()) alphacOld_ = alphac_->internal().clone();
    if (meshMoving()) {
        // CorrectPhi's continuity errors use ddt(alphac) before the cloud
        // moves: the old level of the first step is the initial alphac.
        // Without CorrectPhi the first use comes after the cloud (none).
        if (alphacOld_.empty() && dpmCorrectPhi_) alphacOld_ = alphac_->internal().clone();
        moveMeshAndCloudGeometry();
    }

    log_ << "Evolving " << cloud_->name() << "\n";
    updatePointValues();
    setCloudForceFields(*U_, schemes_, case_, *cloud_, *trackMesh_);
    cloud_->evolve(time_->value(), time_->deltaT(), -1, time_->writeTime());
    updateCloudFunctionFields();
    profileMark("cloud");
    updateAlphac();
    if (alphacOld_.empty()) alphacOld_ = alphac_->internal().clone();
    cloudSources();
    if (of13_) dragFields13();

    const io::Dictionary* d = case_.fvSolution().findDict("PIMPLE");
    if (!d) throw std::runtime_error("fvSolution: missing PIMPLE dictionary");
    const label nOuter = std::max<label>(1, d->getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d->getOrDefault<label>("nCorrectors", 1);
    const bool predictor = d->getOrDefault<bool>("momentumPredictor", true);
    for (label outer = 1; outer <= nOuter; ++outer) {
        log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        finalOuter_ = final;
        pPrev_ = p_->internal().clone();
        pPrevB_ = p_->boundary().clone();
        updateNuEff();
        auto UcEqn = assembleUcEqn(final);
        if (of13_) {
            if (predictor) momentumPredictor13(*UcEqn, final);
            for (label corr = 1; corr <= nCorr; ++corr) {
                correctPressure13(*UcEqn, final && corr == nCorr);
                profileMark("pressure correction");
            }
        } else if (predictor) {
            // solve(UcEqn == reconstruct(phicForces/rAUcf - snGrad(p) |Sf|))
            const fv::FvView v = ctx_->view();
            const auto snP = fv::fvc::snGrad(*p_, schemes_.snGrad("snGrad(" + p_->name() + ")"),
                                             schemes_.grad("grad(" + p_->name() + ")"));
            fv::surfaceScalarField fl(*ctx_, "force", scalar(0));
            {
                scalar* o = fl.values().data();
                const scalar* a = phicForces_->values().data();
                const scalar* r = rAUcf_->values().data();
                const scalar* b = snP.values().data();
                parallel_for(
                    v.m.nFaces,
                    VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? a[f] / r[f] - b[f] * v.m.magSf[f] : scalar(0); });
            }
            const auto rhs = fv::fvc::reconstruct(fl);
            profileMark("momentum assembly");
            logSolve(UcEqn->solve(linearSolver(final ? U_->name() + "Final" : U_->name()), rhs.internal()));
            profileMark("momentum solve");
        }
        if (!of13_) {
            for (label corr = 1; corr <= nCorr; ++corr) {
                correctPressureDPM(*UcEqn, final && corr == nCorr);
                profileMark("pressure correction");
            }
        }
        // pimple.turbCorr(): the final outer corrector unless
        // turbOnFinalIterOnly is off.
        if (turbulent_ && (final || !d->getOrDefault<bool>("turbOnFinalIterOnly", true))) {
            if (!turbulence_->frozen()) turbulence_->correct(final);
            profileMark("turbulence");
        }
    }
}

int DPMSolver::run() {
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    if (case_.control().adjustTimeStep)
        io::refuse("adjustTimeStep", "system/controlDict: adjustTimeStep in DPMFoam cases is not supported yet");
    while (time_->running()) {
        scalar mean = 0, co = 0;
        courantNumber(mean, co);
        log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        profileMark("other (logging, time control)");
        mem::orderFreeBlocks();
        step();
        ++nIterations_;
        if (time_->writeTime()) writeFields();
        logExecutionTime();
        executeFunctionObjects();
        if (stopRequested_) {
            if (!time_->writeTime()) {
                time_->forceWrite();
                writeFields();
            }
            break;
        }
        if (nIterations_ == 1) reportNotices(true);
    }
    endFunctionObjects();
    reportNotices(true);
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

}  // namespace vela::solvers
