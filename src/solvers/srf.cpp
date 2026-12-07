// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// SRFSimpleFoam and SRFPimpleFoam (OpenFOAM v1912): the solved velocity is
// Urel, relative to the single rotating frame of constant/SRFProperties.
#include "vela/fv/srf.hpp"

#include <ostream>

#include "vela/core/exec.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

class SrfState {
public:
    SrfState(const fv::FvContext& ctx, const fv::SrfFrame& f) : frame(f), U(ctx, "U", Vec3{}, "calculated") {}

    // U = Urel + omega ^ r on cells and boundary faces (r: the position
    // relative to the axis; face centres on the boundary).
    void update(const fv::volVectorField& Urel) {
        const fv::FvView v = U.context().view();
        const Vec3 om = frame.omega, o = frame.origin, ax = frame.axis;
        const Vec3* ui = Urel.internal().data();
        const Vec3* ub = Urel.boundary().data();
        Vec3* ai = U.internal().data();
        Vec3* ab = U.boundary().data();
        parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ai[c] = ui[c] + fv::srfVelocity(om, o, ax, v.m.C[c]); });
        parallel_for(
            v.nActiveBoundaryFaces,
            VELA_LAMBDA(label b) { ab[b] = ub[b] + fv::srfVelocity(om, o, ax, v.m.Cf[v.m.nInternalFaces + b]); });
        if (U.context().nGhosts() > 0) U.updateGhosts();
    }

    // + Su = 2 omega ^ Urel + omega ^ (omega ^ (C - origin)) on the left.
    void addSu(fv::fvVectorMatrix& M, const fv::volVectorField& Urel) const {
        const fv::FvView v = Urel.context().view();
        const Vec3 om = frame.omega, o = frame.origin;
        const Vec3 om2 = scalar(2) * om;
        const Vec3* ui = Urel.internal().data();
        Array<Vec3> su(v.m.nCells);
        Vec3* s = su.data();
        parallel_for(
            v.m.nCells, VELA_LAMBDA(label c) { s[c] = cross(om2, ui[c]) + cross(om, cross(om, v.m.C[c] - o)); });
        M.addSource(su, -1);
    }

    fv::SrfFrame frame;
    fv::volVectorField U;
};

namespace {
// The frame must exist before the fields are read (SRF boundary conditions).
void setFrame(const std::string& caseDir, bool transient) {
    fv::SrfFrame f = fv::readSrfFrame(caseDir);
    f.transient = transient;
    fv::setSrfFrame(f);
}
}  // namespace

// ------------------------------------------------------------ SRFSimpleFoam

SrfSimpleSolver::SrfSimpleSolver(const std::string& caseDir, std::ostream& log)
    : SimpleSolver(caseDir, log, [&] {
          setFrame(caseDir, false);
          Setup s;
          s.velocityName = "Urel";
          s.deferTurbulence = true;
          return s;
      }()) {
    hbyaCopiesVelocity_ = true;
    log_ << "Creating SRF model\n\n";
    srf_ = std::make_unique<SrfState>(*ctx_, *fv::srfFrame());
    srf_->update(*U_);
    ctx_->registry().add(srf_->U);
    createTurbulence(&srf_->U);
}

SrfSimpleSolver::~SrfSimpleSolver() {
    if (ctx_ && srf_) ctx_->registry().remove("U");
}

fv::fvVectorMatrix SrfSimpleSolver::momentumStress(fv::volVectorField& U) {
    // OpenFOAM builds the implicit laplacian of divDevReff first, which
    // updates the boundary coefficients that the explicit part's boundary
    // gradient (snGrad) then sees.
    U.updateCoeffs();
    fv::fvVectorMatrix M = turbulence_->divDevReff(U);
    srf_->addSu(M, U);
    return M;
}

void SrfSimpleSolver::updateDerivedVelocity() { srf_->update(*U_); }

void SrfSimpleSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(srf_->U, dimensions(0, 1, -1)));
}

// ------------------------------------------------------------ SRFPimpleFoam

SrfPimpleSolver::SrfPimpleSolver(const std::string& caseDir, std::ostream& log)
    : PimpleSolver(caseDir, log, [&] {
          setFrame(caseDir, true);
          Setup s;
          s.velocityName = "Urel";
          s.deferTurbulence = true;
          return s;
      }()) {
    alwaysSolveMomentum_ = true;
    hbyaCopiesVelocity_ = true;
    log_ << "Creating SRF model\n\n";
    srf_ = std::make_unique<SrfState>(*ctx_, *fv::srfFrame());
    srf_->update(*U_);
    ctx_->registry().add(srf_->U);
    createTurbulence(&srf_->U);
}

SrfPimpleSolver::~SrfPimpleSolver() {
    if (ctx_ && srf_) ctx_->registry().remove("U");
}

fv::fvVectorMatrix SrfPimpleSolver::momentumStress(fv::volVectorField& U) {
    // OpenFOAM builds the implicit laplacian of divDevReff first, which
    // updates the boundary coefficients that the explicit part's boundary
    // gradient (snGrad) then sees.
    U.updateCoeffs();
    fv::fvVectorMatrix M = turbulence_->divDevReff(U);
    srf_->addSu(M, U);
    return M;
}

void SrfPimpleSolver::updateDerivedVelocity() { srf_->update(*U_); }

void SrfPimpleSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    data.push_back(toFieldData(srf_->U, dimensions(0, 1, -1)));
}

}  // namespace vela::solvers
