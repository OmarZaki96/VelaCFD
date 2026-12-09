// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// potentialFreeSurfaceFoam (OpenFOAM v1912) on a static mesh: pimpleFoam's
// momentum and pressure correctors on p_gh (PimpleSolver with the pressure
// named p_gh), plus the kinematic pressure p and the wave height zeta.
#include "vela/solvers/potential_free_surface.hpp"

#include <ostream>
#include <stdexcept>

#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

PotentialFreeSurfaceSolver::PotentialFreeSurfaceSolver(const std::string& caseDir, std::ostream& log)
    : PimpleSolver(caseDir, log, [] {
          IncompressibleSolver::Setup s;
          s.pressureName = "p_gh";
          return s;
      }()) {
    const fv::FvContext& ctx = *ctx_;
    // createFields.H: p (MUST_READ), g, zeta (READ_IF_PRESENT), then p_gh.
    log_ << "Reading field p (kinematic)\n\n";
    pStaticData_ = case_.readField("p", startTimeName_);
    pStatic_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, pStaticData_));
    readGravity();
    // readGravitationalAcceleration.H: no reference height.
    hRef_ = 0;
    makeGh(false);

    log_ << "Creating field zeta\n\n";
    zetaFromFile_ = case_.hasField("zeta", startTimeName_);
    if (zetaFromFile_) {
        zetaData_ = case_.readField("zeta", startTimeName_);
        zeta_ = std::make_unique<fv::volVectorField>(makeVolField<Vec3>(ctx, zetaData_));
    } else {
        zeta_ = std::make_unique<fv::volVectorField>(ctx, "zeta", Vec3{0, 0, 0}, "calculated");
    }
    // The conditions carry zeta's patch values from here on.
    const std::vector<Vec3> zb = zeta_->boundary().toHost();
    for (label i = 0; i < p_->nPatches(); ++i) {
        if (auto* w = dynamic_cast<fv::WaveSurfacePressurePatchField*>(&p_->patchField(i))) {
            if (w->zetaName() != "zeta")
                io::refuse("waveSurfacePressureZeta", "waveSurfacePressure on patch " + ctx.patches()[i].name +
                                                          " names the field " + w->zetaName() +
                                                          "; potentialFreeSurfaceFoam creates zeta");
            const label b0 = w->boundaryStart();
            w->setZeta(std::vector<Vec3>(zb.begin() + b0, zb.begin() + b0 + w->size()));
        }
    }

    log_ << "Creating field p_gh\n\n";
    initialisePGh();
    ctx_->registry().add(*pStatic_);
    ctx_->registry().add(*zeta_);
    reportNotices(false);
}

PotentialFreeSurfaceSolver::~PotentialFreeSurfaceSolver() {
    ctx_->registry().remove("p");
    ctx_->registry().remove("zeta");
}

void PotentialFreeSurfaceSolver::initialisePGh() {
    // p_gh = p - (g & C): the boundary as OpenFOAM's assignment (fixed-value
    // conditions such as waveSurfacePressure keep their values).
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar* ps = pStatic_->internal().data();
    const scalar* psb = pStatic_->boundary().data();
    const scalar* gi = gh_->internal().data();
    const scalar* gb = gh_->boundary().data();
    scalar* pi = p_->internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { pi[c] = ps[c] - gi[c]; });
    Array<scalar> nbv(nb);
    scalar* o = nbv.data();
    if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { o[b] = psb[b] - gb[b]; });
    euler::assignBoundary(*p_, nbv);
    if (ctx_->nGhosts() > 0) p_->updateGhosts();
    (void)v;
}

void PotentialFreeSurfaceSolver::updateStaticPressure() {
    // p = p_gh + (g & C).
    const label nc = ctx_->nCells(), nb = ctx_->nBoundaryFaces();
    const scalar* pg = p_->internal().data();
    const scalar* pgb = p_->boundary().data();
    const scalar* gi = gh_->internal().data();
    const scalar* gb = gh_->boundary().data();
    scalar* ps = pStatic_->internal().data();
    parallel_for(nc, VELA_LAMBDA(label c) { ps[c] = pg[c] + gi[c]; });
    Array<scalar> nbv(nb);
    scalar* o = nbv.data();
    if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { o[b] = pgb[b] + gb[b]; });
    euler::assignBoundary(*pStatic_, nbv);
    if (ctx_->nGhosts() > 0) pStatic_->updateGhosts();
}

void PotentialFreeSurfaceSolver::step() {
    PimpleSolver::step();
    updateStaticPressure();
    syncZeta();
}

void PotentialFreeSurfaceSolver::syncZeta() {
    // zeta: the internal field as read, the patch values of the
    // waveSurfacePressure conditions.
    Array<Vec3>& zb = zeta_->boundary();
    for (label i = 0; i < p_->nPatches(); ++i) {
        if (const auto* w = dynamic_cast<const fv::WaveSurfacePressurePatchField*>(&p_->patchField(i))) {
            const Vec3* src = w->zeta().data();
            Vec3* dst = zb.data() + w->boundaryStart();
            parallel_for(w->size(), VELA_LAMBDA(label k) { dst[k] = src[k]; });
        }
    }
}

const fv::volScalarField* PotentialFreeSurfaceSolver::findExtraScalarField(const std::string& name) const {
    if (name == "p") return pStatic_.get();
    return nullptr;
}

void PotentialFreeSurfaceSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(*pStatic_, pStaticData_));
    data.push_back(zetaFromFile_ ? toFieldData(*zeta_, zetaData_)
                                 : toFieldData(*zeta_, dimensions(0, 1, 0), "calculated"));
}

}  // namespace vela::solvers
