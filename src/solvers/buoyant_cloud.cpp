// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's clouds fvModel in a multicomponentFluid region of a
// foamMultiRun case: the Lagrangian cloud evolves in clouds::correct (once
// per time step) on the region's carrier fields. Only uncoupled clouds
// (solution coupled no) for now: the carrier equations take no sources.
#include <memory>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/lagrangian/cloud_files.hpp"
#include "vela/lagrangian/kinematic_cloud.hpp"
#include "vela/lagrangian/point_interpolation.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/solvers/buoyant.hpp"

namespace vela::solvers {

struct BuoyantSolver::RegionCloud {
    MeshGeometry geometry;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh;
    std::unique_ptr<lagrangian::KinematicCloud> cloud;
    std::unique_ptr<lagrangian::PointInterpolation> pointInterp;
    Array<scalar> Cpc, kappac, rhoP, muP;
    Array<Vec3> UP;
};

void BuoyantSolver::setUpFoundationCloud() {
    const std::string where = "region " + case_.region() + ": the clouds fvModel";
    if (regionCloud_) return;
    if (!foundationMulticomponent_) io::refuse("clouds", where + " outside a multicomponentFluid region");
    const std::string props = case_.constantDir() + "/cloudProperties";
    if (!io::fileExists(props)) throw std::runtime_error(where + ": " + props + " not found");
    std::string type;
    {
        const io::Dictionary d = io::readDictionary(props, case_.parseOptions());
        type = d.getOrDefault<std::string>("type", "reactingMultiphaseCloud");
    }
    if (type != "reactingCloud")
        io::refuse("cloudType", where + ": cloud type " + type + " is not supported yet in a region (reactingCloud)");
    auto rc = std::make_shared<RegionCloud>();
    rc->geometry = computeGeometry(*polyMesh_);
    rc->trackMesh = std::make_unique<lagrangian::TrackMesh>(*polyMesh_, rc->geometry, nullptr, &case_.meshExtras());
    rc->cloud = std::make_unique<lagrangian::KinematicCloud>("cloud", case_, *rc->trackMesh, g_, log_, "", false,
                                                             lagrangian::CloudKind::reacting, false);
    lagrangian::KinematicCloud& c = *rc->cloud;
    if (c.coupled())
        io::refuse("clouds", where + ": coupled clouds (solution coupled yes) in a region are not supported yet");
    if (c.dispersion()) io::refuse("clouds", where + ": cloud dispersion models in a region are not supported yet");
    if (c.reactingSettings().radiation)
        io::refuse("clouds", where + ": cloud radiation in a region is not supported yet");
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
    regionCloud_ = std::move(rc);
}

lagrangian::KinematicCloud* BuoyantSolver::foundationCloud() {
    return regionCloud_ ? regionCloud_->cloud.get() : nullptr;
}

std::vector<const lagrangian::KinematicCloud*> BuoyantSolver::lagrangianClouds() const {
    if (!regionCloud_) return {};
    return {regionCloud_->cloud.get()};
}

void BuoyantSolver::evolveFoundationCloud() {
    if (!regionCloud_) return;
    RegionCloud& rc = *regionCloud_;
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
    c.evolve(time_->value(), time_->deltaT(), time_->timeIndex(), time_->writeTime());
}

void BuoyantSolver::writeFoundationCloud(const std::string& regionTimeDir) const {
    if (regionCloud_) regionCloud_->cloud->write(regionTimeDir, case_.control().writePrecision);
}

}  // namespace vela::solvers
