// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM 13's VoFClouds fvModel in a compressibleVoF region of a
// foamMultiRun case: Lagrangian clouds whose carrier is one phase of the
// mixture (its thermo's rho, mu, T, Cp and kappa) moving with the mixture
// velocity. They evolve once per time step (the fvModels' correct). The
// model names the phase that takes the clouds' sources (rho, he, U), which
// makes the mixture divergent (compressibleVoF::divergent()) even where the
// sources are zero.
#include <memory>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/lagrangian/cloud_files.hpp"
#include "vela/lagrangian/kinematic_cloud.hpp"
#include "vela/lagrangian/point_interpolation.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/solvers/compressible_inter.hpp"
#include "vela/solvers/lagrangian.hpp"

namespace vela::solvers {

struct CompressibleInterSolver::VoFCloud {
    std::string where;
    int phase = 1, carrier = 2;
    MeshGeometry geometry;
    std::unique_ptr<lagrangian::TrackMesh> trackMesh;
    std::unique_ptr<lagrangian::KinematicCloud> cloud;
    std::unique_ptr<lagrangian::PointInterpolation> pointInterp;
    Array<scalar> Cpc, kappac, rhoP, muP;
    Array<Vec3> UP;
};

void CompressibleInterSolver::readVoFClouds(const std::vector<std::pair<std::string, std::string>>& models) {
    if (models.empty()) return;
    if (models.size() > 1) io::refuse("VoFClouds", "more than one VoFClouds fvModel is not supported");
    if (case_.region().empty())
        io::refuse("VoFClouds", "VoFClouds outside a compressibleVoF region of a foamMultiRun case");
    if (fdym_ || dym_ || isoAdv_) io::refuse("VoFClouds", "VoFClouds on a moving mesh is not supported yet");
    if (cavitation_.model >= 0) io::refuse("VoFClouds", "VoFClouds together with VoFCavitation is not supported yet");
    const auto& [name, file] = models.front();
    static thread_local io::Dictionary fd;  // kept alive for the unread-keyword scan
    fd = io::readDictionary(file, case_.parseOptions());
    io::notices().watch(fd, file, {});
    const io::Dictionary& d = fd.subDict(name);
    d.findEntry("type");
    d.findEntry("libs");
    auto vc = std::make_shared<VoFCloud>();
    vc->where = "region " + case_.region() + ": the VoFClouds fvModel " + name;
    const std::string phase = d.get<std::string>("phase"), carrier = d.get<std::string>("carrierPhase");
    for (const std::string& ph : {phase, carrier})
        if (ph != phase1_ && ph != phase2_)
            io::refuse("VoFClouds", vc->where + ": " + ph + " is not a phase of the mixture");
    if (phase == carrier) io::refuse("VoFClouds", vc->where + ": phase and carrierPhase are the same phase");
    vc->phase = phase == phase1_ ? 1 : 2;
    vc->carrier = carrier == phase1_ ? 1 : 2;
    if (const io::Entry* e = d.findEntry("clouds")) {
        const auto names = d.get<std::vector<std::string>>("clouds");
        if (names.size() != 1 || names.front() != "cloud")
            io::refuse("VoFClouds", vc->where + ": clouds other than the one cloud `cloud` are not supported yet");
        (void)e;
    }
    vofCloud_ = std::move(vc);
}

lagrangian::KinematicCloud* CompressibleInterSolver::foundationCloud() {
    if (!vofCloud_) return nullptr;
    VoFCloud& vc = *vofCloud_;
    if (vc.cloud) return vc.cloud.get();
    const std::string props = case_.constantDir() + "/cloudProperties";
    if (!io::fileExists(props)) throw std::runtime_error(vc.where + ": " + props + " not found");
    std::string type;
    {
        const io::Dictionary d = io::readDictionary(props, case_.parseOptions());
        type = d.getOrDefault<std::string>("type", "");
    }
    if (type != "thermoCloud")
        io::refuse("cloudType",
                   vc.where + ": cloud type " + type + " is not supported yet in a VoF region (thermoCloud)");
    const std::string carrierName = vc.carrier == 1 ? phase1_ : phase2_;
    vc.geometry = computeGeometry(*polyMesh_);
    vc.trackMesh = std::make_unique<lagrangian::TrackMesh>(*polyMesh_, vc.geometry, nullptr, &case_.meshExtras());
    setAmiCrossing(*polyMesh_, *mesh_, *vc.trackMesh, false);
    vc.cloud =
        std::make_unique<lagrangian::KinematicCloud>("cloud", case_, *vc.trackMesh, g_, log_, "", false,
                                                     lagrangian::CloudKind::thermo, false, "", true, carrierName);
    lagrangian::KinematicCloud& c = *vc.cloud;
    if (c.coupled()) io::refuse("VoFClouds", vc.where + ": coupled clouds in a VoF region are not supported yet");
    if (c.dispersion()) io::refuse("VoFClouds", vc.where + ": cloud dispersion models are not supported yet");
    if (c.reactingSettings().radiation) io::refuse("VoFClouds", vc.where + ": cloud radiation is not supported yet");
    if (c.active() && !c.transient())
        io::refuse("VoFClouds", vc.where + ": steady-state cloud tracking is not supported yet");
    c.readRestart(case_.dataDir() + "/" + startTimeName_ + "/" + case_.region());
    const thermo::FluidThermo& th = thermoOf(vc.carrier);
    for (const char* k : {"liquids", "solids"})
        if (const io::Entry* e = th.settings().dict.findEntry(k)) lagrangian::markEntryTreeUsed(*e);
    const label nc = ctx_->nCells();
    vc.Cpc = Array<scalar>(nc);
    vc.kappac = Array<scalar>(nc);
    c.setCarrier(&th.rhoField()->internal(), &U_->internal(), &th.mu().internal(), &U_->boundary());
    c.setThermoCarrier(&T_->internal(), &vc.Cpc, &vc.kappac, &pStatic().internal(), th.settings().species,
                       th.settings().speciesProps, {});
    if (c.needsPointValues("rho") || c.needsPointValues("U") || c.needsPointValues("mu")) {
        vc.pointInterp = std::make_unique<lagrangian::PointInterpolation>(*polyMesh_, vc.geometry, &case_.meshExtras());
        if (c.needsPointValues("U") && vc.pointInterp->hasConstraintPatches())
            io::refuse("interpolationSchemes",
                       "cellPoint interpolation of U on a mesh with symmetry or wedge patches (point constraints) "
                       "is not supported yet");
    }
    return vc.cloud.get();
}

std::vector<const lagrangian::KinematicCloud*> CompressibleInterSolver::lagrangianClouds() const {
    if (!vofCloud_ || !vofCloud_->cloud) return {};
    return {vofCloud_->cloud.get()};
}

void CompressibleInterSolver::evolveFoundationCloud() {
    lagrangian::KinematicCloud* cp = foundationCloud();
    if (!cp) return;
    VoFCloud& vc = *vofCloud_;
    lagrangian::KinematicCloud& c = *cp;
    // The carrier thermo's Cp() and kappa() at the cell state.
    const thermo::FluidThermo& th = thermoOf(vc.carrier);
    const thermo::FluidThermo::MixtureView mv = th.mixtureView();
    const scalar* pc = pStatic().internal().data();
    const scalar* Tc = T_->internal().data();
    scalar* cpd = vc.Cpc.data();
    scalar* ka = vc.kappac.data();
    parallel_for(
        ctx_->nCells(), VELA_LAMBDA(label i) {
            const thermo::ThermoProperties m = mv.cell(i);
            cpd[i] = m.Cp(pc[i], Tc[i]);
            ka[i] = m.kappa(pc[i], Tc[i]);
        });
    if (vc.pointInterp) {
        const fv::volScalarField& rho = *th.rhoField();
        if (c.needsPointValues("rho")) vc.pointInterp->interpolate(rho.internal(), rho.boundary(), vc.rhoP);
        if (c.needsPointValues("U")) vc.pointInterp->interpolate(U_->internal(), U_->boundary(), vc.UP);
        if (c.needsPointValues("mu")) vc.pointInterp->interpolate(th.mu().internal(), th.mu().boundary(), vc.muP);
        c.setPointValues(vc.rhoP.size() ? &vc.rhoP : nullptr, vc.UP.size() ? &vc.UP : nullptr,
                         vc.muP.size() ? &vc.muP : nullptr);
    }
    setCloudForceFields(*U_, schemes_, case_, c, *vc.trackMesh);
    c.evolve(time_->value(), time_->deltaT(), time_->timeIndex(), time_->writeTime());
}

void CompressibleInterSolver::writeRegionFields() {
    writeFields();
    if (vofCloud_ && vofCloud_->cloud)
        vofCloud_->cloud->write(case_.dataDir() + "/" + time_->timeName() + "/" + case_.region(),
                                case_.control().writePrecision);
}

}  // namespace vela::solvers
