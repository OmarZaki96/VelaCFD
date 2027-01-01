// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's clouds fvModel in a multicomponentFluid with p_rgh (a region
// of a foamMultiRun case, or a single-region fire): the Lagrangian cloud evolves in clouds::correct (once
// per time step) on the carrier fields. A coupled cloud's sources
// (explicit schemes) enter the carrier's continuity, p_rgh, momentum,
// species and energy equations.
#include <memory>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/lagrangian/cloud13.hpp"
#include "vela/lagrangian/cloud_files.hpp"
#include "vela/lagrangian/kinematic_cloud.hpp"
#include "vela/lagrangian/point_interpolation.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/solvers/buoyant.hpp"
#include "vela/solvers/lagrangian.hpp"

namespace vela::solvers {

struct CompressibleSolver::FoundationCloud {
    MeshGeometry geometry;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh;
    std::unique_ptr<lagrangian::KinematicCloud> cloud;
    std::unique_ptr<lagrangian::PointInterpolation> pointInterp;
    Array<scalar> Cpc, kappac, rhoP, muP;
    Array<Vec3> UP;
    // V Srho = sum rhoTrans/dt (the explicit Srho matrix's source).
    Array<scalar> rhoSrc;
};

void CompressibleSolver::setUpFoundationCloud(const std::string& name) {
    const std::string where = (case_.region().empty() ? "" : "region " + case_.region() + ": ") + "the clouds fvModel";
    if (foundationCloud_) return;
    if (!hasSpecies()) io::refuse("clouds", where + " outside a multicomponentFluid solver");
    const std::string props = case_.constantDir() + "/" + name + "Properties";
    if (!io::fileExists(props)) throw std::runtime_error(where + ": " + props + " not found");
    std::string type;
    {
        const io::Dictionary d = io::readDictionary(props, case_.parseOptions());
        type = d.getOrDefault<std::string>("type", "reactingMultiphaseCloud");
    }
    const bool spray = type == "sprayCloud";
    if (type != "reactingCloud" && type != "reactingMultiphaseCloud" && !spray)
        io::refuse("cloudType", where + ": cloud type " + type +
                                    " is not supported yet here (reactingCloud, reactingMultiphaseCloud, sprayCloud)");
    auto rc = std::make_shared<FoundationCloud>();
    rc->geometry = computeGeometry(*polyMesh_);
    rc->trackMesh = std::make_unique<lagrangian::TrackMesh>(*polyMesh_, rc->geometry, nullptr, &case_.meshExtras());
    setAmiCrossing(*polyMesh_, *mesh_, *rc->trackMesh, false);
    rc->cloud = std::make_unique<lagrangian::KinematicCloud>(
        name, case_, *rc->trackMesh, g_, log_, "", false,
        type == "reactingMultiphaseCloud" ? lagrangian::CloudKind::reactingMultiphase : lagrangian::CloudKind::reacting,
        spray);
    lagrangian::KinematicCloud& c = *rc->cloud;
    if (c.coupled() &&
        (c.semiImplicitU() || c.semiImplicitH() || c.semiImplicitRho() || c.semiImplicitYi()))
        io::refuse("sourceTerms", where +
                                      ": semiImplicit cloud source terms are not supported yet "
                                      "(explicit)");
    if (c.dispersion()) io::refuse("clouds", where + ": cloud dispersion models are not supported yet");
    if (c.reactingSettings().radiation) io::refuse("clouds", where + ": cloud radiation is not supported yet");
    if (c.active() && !c.transient())
        io::refuse("clouds", where + ": steady-state cloud tracking is not supported yet");
    c.readRestart(case_.dataDir() + "/" + startTimeName_ + (case_.region().empty() ? "" : "/" + case_.region()));
    for (const char* k : {"liquids", "solids"})
        if (const io::Entry* e = thermo_->settings().dict.findEntry(k)) lagrangian::markEntryTreeUsed(*e);
    const label nc = ctx_->nCells();
    rc->Cpc = Array<scalar>(nc);
    rc->kappac = Array<scalar>(nc);
    c.setCarrier(&rho_->internal(), &U_->internal(), &thermo_->mu().internal(), &U_->boundary());
    std::vector<const Array<scalar>*> Y;
    for (label i = 0; i < thermo_->nSpecies(); ++i) Y.push_back(&thermo_->Y(i).internal());
    c.setThermoCarrier(&thermo_->T().internal(), &rc->Cpc, &rc->kappac, &pt_->internal(), thermo_->settings().species,
                       thermo_->settings().speciesProps, Y);
    if (c.needsPointValues("rho") || c.needsPointValues("U") || c.needsPointValues("mu")) {
        rc->pointInterp = std::make_unique<lagrangian::PointInterpolation>(*polyMesh_, rc->geometry,
                                                                          &case_.meshExtras());
        if (c.needsPointValues("U") && rc->pointInterp->hasConstraintPatches())
            io::refuse("interpolationSchemes",
                       "cellPoint interpolation of U on a mesh with symmetry or wedge patches (point constraints) "
                       "is not supported yet");
    }
    foundationCloud_ = std::move(rc);
}

void CompressibleSolver::setUpFoundationCloudModel() {
    // `clouds (a b);`, default the single cloud "cloud".
    const std::string f = case_.constantDir() + "/fvModels";
    if (!io::foundationDialect() || !io::fileExists(f)) return;
    const io::Dictionary d = io::readDictionary(f, case_.parseOptions());
    std::vector<std::string> names;
    for (const io::Entry* e : d.entries()) {
        if (!e->isDict() || e->dict().getOrDefault<std::string>("type", "") != "clouds") continue;
        if (e->dict().found("clouds"))
            names = e->dict().get<std::vector<std::string>>("clouds");
        else
            names = {"cloud"};
    }
    if (names.empty()) return;
    if (names.size() > 1) io::refuse("fvModels", f + ": more than one cloud with p_rgh is not supported yet");
    if (lts_) io::refuse("ddtSchemes", f + ": local time stepping (localEuler) with a cloud and p_rgh");
    if (meshDynamic()) io::refuse("fvModels", f + ": the clouds model on a moving mesh");
    setUpFoundationCloud(names.front());
}

lagrangian::KinematicCloud* CompressibleSolver::foundationCloud() {
    return foundationCloud_ ? foundationCloud_->cloud.get() : nullptr;
}

std::vector<const lagrangian::KinematicCloud*> CompressibleSolver::lagrangianClouds() const {
    if (!foundationCloud_) return {};
    return {foundationCloud_->cloud.get()};
}

void CompressibleSolver::evolveFoundationCloud() {
    if (!foundationCloud_) return;
    FoundationCloud& rc = *foundationCloud_;
    lagrangian::KinematicCloud& c = *rc.cloud;
    {
        std::vector<const Array<scalar>*> Y;
        for (label i = 0; i < thermo_->nSpecies(); ++i) Y.push_back(&thermo_->Y(i).internal());
        c.setCarrierY(Y);
    }
    // thermo.Cp() and thermo.kappa() at the cell state.
    const thermo::FluidThermo::MixtureView mv = thermo_->mixtureView();
    const scalar* pc = pt_->internal().data();
    const scalar* Tc = thermo_->T().internal().data();
    scalar* cp = rc.Cpc.data();
    scalar* ka = rc.kappac.data();
    parallel_for(
        ctx_->nCells(), VELA_LAMBDA(label i) {
            const thermo::ThermoProperties m = mv.cell(i);
            cp[i] = m.Cp(pc[i], Tc[i]);
            ka[i] = m.kappa(pc[i], Tc[i]);
        });
    if (rc.pointInterp) {
        if (c.needsPointValues("rho")) rc.pointInterp->interpolate(rho_->internal(), rho_->boundary(), rc.rhoP);
        if (c.needsPointValues("U")) rc.pointInterp->interpolate(U_->internal(), U_->boundary(), rc.UP);
        if (c.needsPointValues("mu"))
            rc.pointInterp->interpolate(thermo_->mu().internal(), thermo_->mu().boundary(), rc.muP);
        c.setPointValues(rc.rhoP.size() ? &rc.rhoP : nullptr, rc.UP.size() ? &rc.UP : nullptr,
                         rc.muP.size() ? &rc.muP : nullptr);
    }
    setCloudForceFields(*U_, schemes_, case_, c, *rc.trackMesh);
    c.evolve(time_->value(), time_->deltaT(), time_->timeIndex(), time_->writeTime());
    if (!c.coupled()) return;
    // ReactingCloud::Srho(rho), explicit: the species' rhoTrans over dt, in
    // rhoEqn (continuitySource_) and the p_rgh equation.
    const label nc = ctx_->nCells();
    if (rc.rhoSrc.size() != nc) rc.rhoSrc = Array<scalar>(nc);
    const int ns = static_cast<int>(thermo_->nSpecies());
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const scalar* rt = c.rhoTrans().data();
    scalar* rs = rc.rhoSrc.data();
    parallel_for(
        nc, VELA_LAMBDA(label i) {
            scalar sum = 0;
            for (int k = 0; k < ns; ++k) sum += rt[static_cast<std::size_t>(k) * nc + i];
            rs[i] = -(-sum / dt);
        });
    continuitySource_ = rc.rhoSrc.data();
}

bool CompressibleSolver::foundationCloudCoupled() const {
    return foundationCloud_ && foundationCloud_->cloud->coupled();
}

const scalar* CompressibleSolver::foundationCloudRhoSource() const {
    return foundationCloudCoupled() && foundationCloud_->rhoSrc.size() ? foundationCloud_->rhoSrc.data() : nullptr;
}

struct BuoyantSolver::ParcelCloud {
    MeshGeometry geometry;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh;
    std::unique_ptr<lagrangian::Cloud13> cloud;
    Array<Vec3> Su;  // the carrier momentum source (CarrierEqn<vector>::Su)
};

void BuoyantSolver::setUpParcelCloud(const std::string& name) {
    const std::string where = "constant/fvModels/" + name + " (parcelCloud)";
    if (parcelCloud_) io::refuse("fvModels", where + ": more than one parcel cloud");
    if (!case_.region().empty()) io::refuse("fvModels", where + " in a region of a multi-region case");
    if (!transient_ || lts_) io::refuse("fvModels", where + " in a steady or local time stepping run");
    if (meshDynamic()) io::refuse("fvModels", where + " on a moving mesh");
    if (hasSpecies() || reacting_) io::refuse("fvModels", where + " with a multicomponent carrier");
    auto pc = std::make_shared<ParcelCloud>();
    pc->geometry = computeGeometry(*polyMesh_);
    pc->trackMesh = std::make_unique<lagrangian::TrackMesh>(*polyMesh_, pc->geometry);
    pc->cloud = std::make_unique<lagrangian::Cloud13>(name, case_, *polyMesh_, pc->geometry, *pc->trackMesh,
                                                      startTimeName_, g_);
    pc->Su = Array<Vec3>(ctx_->nCells());
    parcelCloud_ = std::move(pc);
}

void BuoyantSolver::evolveParcelCloud() {
    if (!parcelCloud_) return;
    ParcelCloud& pc = *parcelCloud_;
    const fv::volScalarField* k = turbulence_->findField("k");
    const fv::volScalarField* eps = turbulence_->findField("epsilon");
    pc.cloud->solveCoupled(time_->value(), time_->deltaT(), time_->timeIndex(), U_->internal(), U_->boundary(),
                           rho_->internal(), thermo_->mu().internal(), k ? &k->internal() : nullptr,
                           eps ? &eps->internal() : nullptr);
    pc.Su.assign(pc.cloud->carrierSu());
}

void BuoyantSolver::clearParcelCloudSource() {
    if (!parcelCloud_) return;
    Vec3* su = parcelCloud_->Su.data();
    parallel_for(ctx_->nCells(), VELA_LAMBDA(label i) { su[i] = Vec3{}; });
}

void BuoyantSolver::writeParcelCloud() const {
    if (!parcelCloud_) return;
    parcelCloud_->cloud->write(case_.dataDir() + "/" + time_->timeName(), time_->timeName(), time_->value(),
                               case_.control().writePrecision);
}

void BuoyantSolver::addMomentumSource(fv::fvVectorMatrix& UEqn) {
    if (parcelCloud_) {
        // == fvModels.source(rho, U): the cloud fvModel's carrierEqn(U):
        // source -= Su/deltaT.
        const scalar dt = static_cast<scalar>(time_->deltaT());
        const Vec3* su = parcelCloud_->Su.data();
        Vec3* S = UEqn.source().data();
        parallel_for(ctx_->nCells(), VELA_LAMBDA(label i) { S[i] = S[i] - (Vec3{} - su[i] / dt); });
    }
    addFoundationCloudMomentum(UEqn);
}

void BuoyantSolver::addSpecieReactionRate(fv::fvScalarMatrix& eqn, label specie) {
    addFoundationCloudSpecie(eqn, specie);
}

void CompressibleSolver::addFoundationCloudMomentum(fv::fvVectorMatrix& UEqn) {
    // == fvModels.source(rho, U): MomentumCloud::SU(U), explicit:
    // source += UTrans/dt.
    if (!foundationCloudCoupled()) return;
    const lagrangian::KinematicCloud& c = *foundationCloud_->cloud;
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const Vec3* ut = c.UTrans().data();
    Vec3* S = UEqn.source().data();
    parallel_for(ctx_->nCells(), VELA_LAMBDA(label i) { S[i] = S[i] - (Vec3{} - ut[i] / dt); });
}

void CompressibleSolver::addFoundationCloudSpecie(fv::fvScalarMatrix& eqn, label specie) {
    // == fvModels.source(rho, Yi): ReactingCloud::SYi(i, Yi), explicit:
    // source += rhoTrans_i/dt.
    if (!foundationCloudCoupled()) return;
    const lagrangian::KinematicCloud& c = *foundationCloud_->cloud;
    const label nc = ctx_->nCells();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const scalar* rt = c.rhoTrans().data() + static_cast<std::size_t>(specie) * nc;
    scalar* S = eqn.source().data();
    parallel_for(nc, VELA_LAMBDA(label i) { S[i] -= -rt[i] / dt; });
}

void CompressibleSolver::addFoundationCloudEnergy(fv::fvScalarMatrix& E) {
    // == rho*(U & g) + fvModels.source(rho, he): the field is moved into the
    // cloud's Sh(he) matrix (explicit: source -hsTrans/dt), then subtracted.
    const lagrangian::KinematicCloud& c = *foundationCloud_->cloud;
    const FvMeshView m = ctx_->mesh().view();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const scalar* hs = c.hsTrans().data();
    const scalar* r = rho_->internal().data();
    const Vec3* u = U_->internal().data();
    const Vec3 g = g_;
    scalar* S = E.source().data();
    parallel_for(
        ctx_->nCells(), VELA_LAMBDA(label i) {
            scalar rs = -hs[i] / dt;
            rs -= m.V[i] * (r[i] * dot(u[i], g));
            S[i] -= rs;
        });
}

void CompressibleSolver::writeFoundationCloud(const std::string& regionTimeDir) const {
    if (foundationCloud_) foundationCloud_->cloud->write(regionTimeDir, case_.control().writePrecision);
}

}  // namespace vela::solvers
