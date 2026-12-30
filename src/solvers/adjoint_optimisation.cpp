// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// adjointOptimisationFoam, singleRun (OpenFOAM v1912's adjoint optimisation
// library): the primal flow by SIMPLE until system/optimisationDict's
// residualControl is met, the objectives, the adjoint flow by adjointSimple
// (adjoint boundary conditions from the objectives' boundary derivatives,
// ATC), then the surface-point shape sensitivities (E-SI, with the adjoint
// mesh movement equation).
#include "vela/solvers/adjoint_optimisation.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>

#include "../utilities/primitive_patch.hpp"
#include "vela/core/exec.hpp"
#include "vela/fa/fa_io.hpp"
#include "vela/fa/fa_mesh.hpp"
#include "vela/fa/fa_operators.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/models/momentum_transport.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/adjoint_isqp.hpp"
#include "vela/solvers/adjoint_topology.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

constexpr scalar vSmall = 1e-300;

// ---- small tensor helpers (OpenFOAM operator order) ------------------------

// A & B (inner product of two tensors).
VELA_HD inline Tensor innerTT(const Tensor& a, const Tensor& b) {
    return {a.xx * b.xx + a.xy * b.yx + a.xz * b.zx, a.xx * b.xy + a.xy * b.yy + a.xz * b.zy,
            a.xx * b.xz + a.xy * b.yz + a.xz * b.zz, a.yx * b.xx + a.yy * b.yx + a.yz * b.zx,
            a.yx * b.xy + a.yy * b.yy + a.yz * b.zy, a.yx * b.xz + a.yy * b.yz + a.yz * b.zz,
            a.zx * b.xx + a.zy * b.yx + a.zz * b.zx, a.zx * b.xy + a.zy * b.yy + a.zz * b.zy,
            a.zx * b.xz + a.zy * b.yz + a.zz * b.zz};
}

// nu*dev(T(g)) (the adjoint laminar stress, dev and not dev2).
VELA_HD inline Tensor nuDevT(scalar nu, const Tensor& g) {
    Tensor t = transpose(g);
    const scalar d = tr(t) / 3;
    t.xx -= d;
    t.yy -= d;
    t.zz -= d;
    return nu * t;
}

Vec3 unitNormal(const FvMeshView& m, label f) { return m.Sf[f] / m.magSf[f]; }

// Values of patch `p` of a boundary array.
template <class T>
const T* patchSlice(const fv::FvContext& ctx, const Array<T>& b, label patchi) {
    const auto& p = ctx.patches()[patchi];
    return b.data() + (p.start - ctx.view().m.nInternalFaces);
}

// ---- adjoint boundary conditions ------------------------------------------

// Fixed-value adjoint conditions whose value comes from the solver.
class AdjointVelocityPatchField : public fv::MixedPatchField<Vec3> {
public:
    enum class Kind { wall, inlet, outlet, outletFlux, farField };
    AdjointVelocityPatchField(const fv::FvContext& ctx, label patchi, const fv::PatchFieldSpec<Vec3>& spec,
                              const AdjointOptimisationSolver& s, Kind kind, std::string typeName)
        : fv::MixedPatchField<Vec3>(ctx, patchi, fv::MixedPatchField<Vec3>::Kind::fixedValue, spec,
                                    std::move(typeName)),
          s_(s),
          kind_(kind) {}

    bool assignable() const override { return kind_ == Kind::outlet || kind_ == Kind::outletFlux; }
    // adjointOutletVelocity::operator=: the normal component only.
    void assign(const Vec3* values, Vec3* boundary) const override {
        const FvMeshView m = ctx_.view().m;
        const label start = start_;
        Vec3* b = boundary + bstart_;
        const Vec3* v = values + bstart_;
        mem::synchronize();
        for (label i = 0; i < size_; ++i) {
            const Vec3 nf = unitNormal(m, start + i);
            b[i] = nf * dot(nf, v[i]);
        }
    }
    // The outlet value is set in evaluate (assignBoundaryValue), the others
    // in updateCoeffs.
    bool valueSetOnUpdate() const override { return kind_ != Kind::outlet; }
    void updateCoeffs(const fv::PatchUpdateArgs&) override {
        if (kind_ == Kind::outlet || size_ == 0) return;
        Array<Vec3>& rv = refValue();
        mem::synchronize();
        if (kind_ == Kind::wall) {
            s_.adjointWallVelocityValue(patchi_, rv.data());
        } else if (kind_ == Kind::farField) {
            s_.adjointFarFieldVelocityValue(patchi_, rv.data());
        } else if (kind_ == Kind::outletFlux) {
            s_.adjointOutletFluxValue(patchi_, rv.data());
        } else {
            const std::vector<Vec3> src = s_.normalVelocitySource(patchi_);
            for (label i = 0; i < size_; ++i) rv.data()[i] = -src[i];
        }
    }
    void evaluate(const Vec3* internal, Vec3* boundary) const override {
        if (kind_ == Kind::outlet && size_ > 0) {
            mem::synchronize();
            auto& rv = const_cast<Array<Vec3>&>(refValue());
            s_.adjointOutletVelocityValue(patchi_, rv.data());
        }
        fv::MixedPatchField<Vec3>::evaluate(internal, boundary);
    }
    // adjointInletVelocity: valueInternalCoeffs one, valueBoundaryCoeffs zero.
    // adjointFarFieldVelocity: the same where the primal flow enters
    // (neg(phi)), fixed value where it leaves (pos(phi), phi = 0 included).
    // adjointOutletVelocityFlux: every coefficient zero (the value acts only
    // through explicit terms).
    void gradientInternalCoeffs(Vec3* out) const override {
        if (kind_ != Kind::outletFlux) return fv::MixedPatchField<Vec3>::gradientInternalCoeffs(out);
        for (label i = 0; i < size_; ++i) out[bstart_ + i] = Vec3{};
    }
    void gradientBoundaryCoeffs(const Vec3* internal, const Vec3* boundary, Vec3* out) const override {
        if (kind_ != Kind::outletFlux)
            return fv::MixedPatchField<Vec3>::gradientBoundaryCoeffs(internal, boundary, out);
        for (label i = 0; i < size_; ++i) out[bstart_ + i] = Vec3{};
    }
    void valueInternalCoeffs(Vec3* out) const override {
        if (kind_ == Kind::outletFlux) {
            for (label i = 0; i < size_; ++i) out[bstart_ + i] = Vec3{};
            return;
        }
        if (kind_ != Kind::inlet && kind_ != Kind::farField) return fv::MixedPatchField<Vec3>::valueInternalCoeffs(out);
        mem::synchronize();
        const scalar* phi = s_.primalFlux() + start_;
        for (label i = 0; i < size_; ++i)
            out[bstart_ + i] = (kind_ == Kind::inlet || phi[i] < 0) ? Vec3{1, 1, 1} : Vec3{};
    }
    void valueBoundaryCoeffs(const Vec3* internal, const Vec3* boundary, Vec3* out) const override {
        if (kind_ == Kind::outletFlux) {
            for (label i = 0; i < size_; ++i) out[bstart_ + i] = Vec3{};
            return;
        }
        if (kind_ != Kind::inlet && kind_ != Kind::farField)
            return fv::MixedPatchField<Vec3>::valueBoundaryCoeffs(internal, boundary, out);
        mem::synchronize();
        const scalar* phi = s_.primalFlux() + start_;
        for (label i = 0; i < size_; ++i)
            out[bstart_ + i] = (kind_ == Kind::inlet || phi[i] < 0) ? Vec3{} : boundary[bstart_ + i];
    }
    bool batchableEvaluate() const override { return false; }

private:
    const AdjointOptimisationSolver& s_;
    Kind kind_;
};

// adjointOutletPressure, and adjointFarFieldPressure: fixed value where
// the primal flow leaves (pos(phi)), the cell value with zero gradient
// coefficients where it enters.
class AdjointPressurePatchField : public fv::MixedPatchField<scalar> {
public:
    AdjointPressurePatchField(const fv::FvContext& ctx, label patchi, const fv::PatchFieldSpec<scalar>& spec,
                              const AdjointOptimisationSolver& s, bool farField)
        : fv::MixedPatchField<scalar>(ctx, patchi, fv::MixedPatchField<scalar>::Kind::fixedValue, spec,
                                      farField ? "adjointFarFieldPressure" : "adjointOutletPressure"),
          s_(s),
          farField_(farField) {}
    void updateCoeffs(const fv::PatchUpdateArgs&) override {
        if (size_ == 0) return;
        Array<scalar>& rv = refValue();
        mem::synchronize();
        if (farField_)
            s_.adjointFarFieldPressureValue(patchi_, rv.data());
        else
            s_.adjointOutletPressureValue(patchi_, rv.data());
    }
    bool batchableEvaluate() const override { return false; }
    // adjointFarFieldPressure::operator=: only the inflow faces take the
    // assigned value.
    void assign(const scalar* values, scalar* boundary) const override {
        if (!farField_) return fv::MixedPatchField<scalar>::assign(values, boundary);
        mem::synchronize();
        const scalar* phi = s_.primalFlux() + start_;
        for (label i = 0; i < size_; ++i)
            if (phi[i] < 0) boundary[bstart_ + i] = values[bstart_ + i];
    }
    void valueInternalCoeffs(scalar* out) const override {
        if (!farField_) return fv::MixedPatchField<scalar>::valueInternalCoeffs(out);
        mem::synchronize();
        const scalar* phi = s_.primalFlux() + start_;
        for (label i = 0; i < size_; ++i) out[bstart_ + i] = phi[i] < 0 ? scalar(1) : scalar(0);
    }
    void valueBoundaryCoeffs(const scalar* internal, const scalar* boundary, scalar* out) const override {
        if (!farField_) return fv::MixedPatchField<scalar>::valueBoundaryCoeffs(internal, boundary, out);
        mem::synchronize();
        const scalar* phi = s_.primalFlux() + start_;
        for (label i = 0; i < size_; ++i) out[bstart_ + i] = phi[i] < 0 ? scalar(0) : boundary[bstart_ + i];
    }
    void gradientInternalCoeffs(scalar* out) const override {
        if (!farField_) return fv::MixedPatchField<scalar>::gradientInternalCoeffs(out);
        mem::synchronize();
        const scalar* phi = s_.primalFlux() + start_;
        const scalar* dc = ctx_.view().m.deltaCoeffs + start_;
        for (label i = 0; i < size_; ++i) out[bstart_ + i] = phi[i] < 0 ? scalar(0) : -dc[i];
    }
    void gradientBoundaryCoeffs(const scalar* internal, const scalar* boundary, scalar* out) const override {
        if (!farField_) return fv::MixedPatchField<scalar>::gradientBoundaryCoeffs(internal, boundary, out);
        mem::synchronize();
        const scalar* phi = s_.primalFlux() + start_;
        const scalar* dc = ctx_.view().m.deltaCoeffs + start_;
        for (label i = 0; i < size_; ++i) out[bstart_ + i] = phi[i] < 0 ? scalar(0) : dc[i] * boundary[bstart_ + i];
    }

private:
    const AdjointOptimisationSolver& s_;
    bool farField_;
};

// ---- dictionary helpers ------------------------------------------------------

// OpenFOAM's polyBoundaryMesh::patchSet with groups: each name (a word or a
// regular expression) selects the patches it matches; when it matches none,
// the groups (inGroups) it matches select their patches.
std::vector<label> selectPatches(const fv::FvContext& ctx, const std::vector<std::string>& names,
                                 const std::string& what, const std::vector<io::PatchInfo>* info = nullptr) {
    std::vector<label> out;
    std::vector<bool> taken(ctx.patches().size(), false);
    for (const std::string& n : names) {
        const bool pattern = n.find_first_of(".*+?[]()|^$\\") != std::string::npos;
        const auto matches = [&](const std::string& s) {
            return pattern ? std::regex_match(s, std::regex(n)) : s == n;
        };
        bool found = false;
        for (std::size_t i = 0; i < ctx.patches().size(); ++i) {
            if (matches(ctx.patches()[i].name)) {
                found = true;
                taken[i] = true;
            }
        }
        if (!found && info) {
            for (std::size_t i = 0; i < ctx.patches().size() && i < info->size(); ++i) {
                for (const std::string& g : (*info)[i].groups) {
                    if (matches(g)) {
                        found = true;
                        taken[i] = true;
                    }
                }
            }
        }
        if (!found && !pattern) throw std::runtime_error(what + ": no patch or patch group named '" + n + "'");
    }
    // OpenFOAM's patchSet (a labelHashSet): sorted patch indices.
    for (std::size_t i = 0; i < taken.size(); ++i)
        if (taken[i]) out.push_back(static_cast<label>(i));
    return out;
}

// The residualControl entries are matched as patterns against the solved
// fields: read each one once so that -strict sees them used.
void markResidualControl(const io::Dictionary* rc) {
    if (!rc) return;
    for (const std::string& k : rc->keys()) (void)rc->get<scalar>(k);
}

std::string fmtG(double x, int prec) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", prec, x);
    return buf;
}

}  // namespace

// ---------------------------------------------------------------------------

AdjointOptimisationSolver::AdjointOptimisationSolver(const std::string& caseDir, std::ostream& log)
    : SimpleSolver(caseDir, log) {
    // Time::readDict (v1912 and v2412): no compression of binary output.
    if (case_.control().writeFormat == "binary") case_.setWriteCompression(false);
    readOptimisationDict();
    for (label k = 0; k < nAdjointSolvers(); ++k) {
        activateAdjoint(k);
        readAdjointFields();
    }
    activateAdjoint(0);
    reportNotices(false);
}

AdjointOptimisationSolver::~AdjointOptimisationSolver() {
    for (label i = 0; i < nAdjointSolvers(); ++i) {
        const std::string sfx = i == activeAdjoint_ ? fieldSuffix_ : adjointStates_[i].fieldSuffix;
        for (const char* b : {"phia", "Ua", "pa", "nuaTilda"}) ctx_->registry().remove(b + sfx);
    }
    ctx_->registry().remove("ma");
    ctx_->registry().remove("da");
    for (label i = 0; i < nAdjointSolvers(); ++i) {
        const std::string sfx = i == activeAdjoint_ ? fieldSuffix_ : adjointStates_[i].fieldSuffix;
        if (sfx.empty()) continue;
        ctx_->registry().remove("ma" + sfx);
        ctx_->registry().remove("da" + sfx);
    }
    for (label k = 0; k < static_cast<label>(primalStates_.size()); ++k) {
        const std::string sfx = k == activePrimal_ ? primalSuffix_ : primalStates_[k].suffix;
        for (const char* b : {"U", "p", "phi"}) ctx_->registry().remove(b + sfx);
    }
}

void AdjointOptimisationSolver::swapAdjointState(AdjointState& s) {
    std::swap(adjointName_, s.name);
    std::swap(fieldSuffix_, s.fieldSuffix);
    std::swap(isConstraint_, s.isConstraint);
    std::swap(isDoubleSided_, s.isDoubleSided);
    std::swap(isNullAdjoint_, s.isNull);
    std::swap(adjointInactive_, s.inactive);
    std::swap(noSensitivities_, s.noSens);
    std::swap(adjointIters_, s.iters);
    std::swap(adjointInitialIters_, s.initialIters);
    std::swap(adjointResidualControl_, s.residualControl);
    std::swap(adjointControls_, s.controls);
    std::swap(objectives_, s.objectives);
    std::swap(atcModel_, s.atcModel);
    std::swap(atcLimiter_, s.atcLimiter);
    std::swap(Uadata_, s.Uadata);
    std::swap(padata_, s.padata);
    std::swap(madata_, s.madata);
    std::swap(Ua_, s.Ua);
    std::swap(ma_, s.ma);
    std::swap(pa_, s.pa);
    std::swap(phia_, s.phia);
    std::swap(paPrevIter_, s.paPrevIter);
    std::swap(paPrevIterBoundary_, s.paPrevIterBoundary);
    std::swap(adjointContErr_, s.contErr);
    std::swap(maCreated_, s.maCreated);
    std::swap(maWritten_, s.maWritten);
    std::swap(objectiveFileStarted_, s.fileStarted);
    std::swap(solverSens_, s.sens);
    std::swap(adjointPrimal_, s.primal);
    std::swap(operatingPointWeight_, s.opWeight);
    std::swap(sa_, s.sa);
    std::swap(nuaData_, s.nuaData);
    std::swap(nuaTilda_, s.nuaTilda);
    std::swap(sst_, s.sst);
    std::swap(kaData_, s.kaData);
    std::swap(waData_, s.waData);
    std::swap(ka_, s.ka);
    std::swap(wa_, s.wa);
    std::swap(adjMomentumBCSource_, s.adjMomentumBCSource);
    std::swap(da_, s.da);
    std::swap(daData_, s.daData);
    std::swap(daCreated_, s.daCreated);
    std::swap(daWritten_, s.daWritten);
}

void AdjointOptimisationSolver::activateAdjoint(label i) {
    if (i != activeAdjoint_) {
        swapAdjointState(adjointStates_[activeAdjoint_]);  // park the active solver
        swapAdjointState(adjointStates_[i]);
        activeAdjoint_ = i;
        Uap_ = Ua_.get();
        pap_ = pa_.get();
        phiap_ = phia_.get();
    }
    activatePrimal(adjointPrimal_);
}

void AdjointOptimisationSolver::swapPrimalState(PrimalState& s) {
    std::swap(primalName_, s.name);
    std::swap(primalSuffix_, s.suffix);
    std::swap(primalIters_, s.iters);
    std::swap(primalInitialIters_, s.initialIters);
    std::swap(primalResidualControl_, s.residualControl);
    std::swap(solutionControls_, s.controls);
    std::swap(Udata_, s.Udata);
    std::swap(pdata_, s.pdata);
    std::swap(U_, s.U);
    std::swap(p_, s.p);
    std::swap(phi_, s.phi);
    std::swap(turbulence_, s.turbulence);
    std::swap(pPrevIter_, s.pPrevIter);
    std::swap(pPrevIterBoundary_, s.pPrevIterBoundary);
    std::swap(cumulativeContErr_, s.contErr);
    std::swap(momentumPhiName_, s.momentumPhiName);
}

void AdjointOptimisationSolver::activatePrimal(label i) {
    if (primalStates_.empty() || i == activePrimal_) return;
    swapPrimalState(primalStates_[activePrimal_]);  // park the active solver
    swapPrimalState(primalStates_[i]);
    activePrimal_ = i;
    Up_ = U_.get();
    pp_ = p_.get();
    phip_ = phi_.get();
    primalSA_ = dynamic_cast<const models::SpalartAllmaras*>(turbulence_.get());
    primalSST_ = dynamic_cast<models::KOmegaSST*>(turbulence_.get());
    ctx_->registry().add(models::kNuEffRegistryName, turbulence_->nuEff());
}

void AdjointOptimisationSolver::setupPrimalSolvers(const std::vector<std::string>& names,
                                                   const std::vector<std::string>& suffixes) {
    // incompressibleVars::setFields: p, U and phi read from <base><suffix>
    // when that file exists, else from the base file, and renamed; phi
    // without a file is interpolate(U) & Sf. The momentum transport model of
    // each solver reads its fields the same way (renameTurbulenceField).
    const fv::FvContext& ctx = *ctx_;
    const auto read = [&](const std::string& base, const std::string& sfx) {
        const std::string own = base + sfx;
        io::FieldData fd =
            case_.readField(!sfx.empty() && case_.hasField(own, startTimeName_) ? own : base, startTimeName_);
        fd.name = own;
        return fd;
    };
    // The base solver's fields and model go: they are replaced by the
    // renamed ones.
    for (const std::string& n : {U_->name(), p_->name(), phi_->name()}) ctx_->registry().remove(n);
    for (const io::FieldData& d : turbulence_->writeData()) ctx_->registry().remove(d.name);
    turbulence_.reset();
    U_.reset();
    p_.reset();
    phi_.reset();
    primalStates_.resize(names.size());
    for (std::size_t k = 0; k < names.size(); ++k) {
        PrimalState& ps = primalStates_[k];
        ps.name = names[k];
        ps.suffix = suffixes[k];
        log_ << "Reading field p" << ps.suffix << "\n";
        ps.pdata = read("p", ps.suffix);
        ps.p = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, ps.pdata));
        log_ << "Reading field U" << ps.suffix << "\n";
        ps.Udata = read("U", ps.suffix);
        ps.U = std::make_unique<fv::volVectorField>(makeVolField<Vec3>(ctx, ps.Udata));
        const std::string phiName = "phi" + ps.suffix;
        if (case_.hasField(phiName, startTimeName_) || (ps.suffix.empty() && case_.hasField("phi", startTimeName_))) {
            ps.phi = std::make_unique<fv::surfaceScalarField>(makeSurfaceField(ctx, read("phi", ps.suffix)));
        } else {
            ps.phi = std::make_unique<fv::surfaceScalarField>(fv::fvc::flux(*ps.U));
            ps.phi->setName(phiName);
        }
        ps.momentumPhiName = phiName;
        ps.pPrevIter = Array<scalar>(ctx.nCells());
        ps.pPrevIterBoundary = Array<scalar>(ps.p->boundary().size());
    }
    // The members hold primal solver 0; then each model is made with its
    // own U and phi.
    swapPrimalState(primalStates_[0]);
    activePrimal_ = 0;
    for (label k = 0; k < static_cast<label>(names.size()); ++k) {
        activePrimal_ = -1;
        if (k > 0) {
            swapPrimalState(primalStates_[k - 1]);
            swapPrimalState(primalStates_[k]);
        }
        activePrimal_ = k;
        ctx_->registry().add(*p_);
        ctx_->registry().add(*U_);
        ctx_->registry().add(*phi_);
        turbulenceSuffix_ = primalSuffix_;
        createTurbulence(nullptr, false);
    }
    turbulenceSuffix_.clear();
    const label last = static_cast<label>(names.size()) - 1;
    activePrimal_ = last;
    activatePrimal(0);
    Up_ = U_.get();
    pp_ = p_.get();
    phip_ = phi_.get();
}

void AdjointOptimisationSolver::aggregateSensitivities() {
    // adjointSolverManager::aggregateSensitivities (objective solvers) and
    // constraintSensitivities / constraintValues: the single-sided constraint
    // solvers, then each double-sided one as (J, +sens) and its negated left
    // side (targetLeft - J, -sens).
    const label active = activeAdjoint_;
    objectiveSens_.clear();
    constraintSens_.clear();
    constraintValues_.clear();
    for (int pass = 0; pass < 3; ++pass)
        for (label k = 0; k < nAdjointSolvers(); ++k) {
            activateAdjoint(k);
            if (pass != (isDoubleSided_ ? 2 : isConstraint_ ? 1 : 0)) continue;
            if (pass == 0) {
                if (objectiveSens_.empty()) objectiveSens_.assign(solverSens_.size(), 0);
                for (std::size_t i = 0; i < solverSens_.size(); ++i) objectiveSens_[i] += solverSens_[i];
                continue;
            }
            for (bool negate : {false, true}) {
                if (negate && pass == 1) break;
                scalar v = 0;
                for (const Objective& o : objectives_) v += o.weight * JCycle(o, negate);
                constraintValues_.push_back(operatingPointWeight_ * v);
                constraintSens_.push_back(solverSens_);
                if (negate)
                    for (scalar& x : constraintSens_.back()) x = -x;
            }
        }
    activateAdjoint(active);
}

label AdjointOptimisationSolver::nConstraintValues() const {
    label n = 0;
    for (label k = 0; k < nAdjointSolvers(); ++k) {
        const bool active = k == activeAdjoint_;
        const AdjointState* st = active ? nullptr : &adjointStates_[static_cast<std::size_t>(k)];
        if (active ? isDoubleSided_ : st->isDoubleSided)
            n += 2;
        else if (active ? isConstraint_ : st->isConstraint)
            ++n;
    }
    return n;
}

namespace {

// v1912 sensitivity type of a v2412 (parameterisation, sensitivity) pair.
std::string v1912SensitivityType(const std::string& shapeType, const std::string& sensType) {
    if (sensType == "surfacePoints" || sensType == "surface") return sensType;
    if (sensType == "shapeESI" || sensType == "shapeFI") {
        const bool fi = sensType == "shapeFI";
        if (shapeType == "volumetricBSplines") return fi ? "volumetricBSplinesFI" : "volumetricBSplines";
        if (shapeType == "Bezier") return fi ? "BezierFI" : "Bezier";
        io::refuse("designVariables shapeType " + shapeType,
                   "optimisationDict: shapeType " + shapeType + " (volumetricBSplines and Bezier are supported)");
    }
    io::refuse("sensitivityType " + sensType,
               "optimisationDict: sensitivityType " + sensType +
                   " (surfacePoints, surface, shapeESI, shapeFI and multiple are supported)");
    return {};
}

// One v2412 sensitivity dictionary (sensitivityType + options) as a v1912
// one (type + options).
// The bound keys of v2412 volumetricBSplines design variables (read with
// the mesh movement).
constexpr const char* kShapeBoundKeys[] = {"nonOverlappingCPs", "updateBounds", "lowerCPBounds", "upperCPBounds",
                                           "lowerBounds",       "upperBounds",  "lowerBound",    "upperBound"};

io::Dictionary v1912SensitivityDict(const io::Dictionary& src, const std::string& shapeType) {
    io::Dictionary out(src);
    const std::string st = src.get<std::string>("sensitivityType");
    out.remove("sensitivityType");
    out.setText("type", v1912SensitivityType(shapeType, st));
    return out;
}

}  // namespace

// OpenFOAM v2412 moved the sensitivities into optimisation/designVariables
// (sensitivityType, with the parameterisation as `type shape; shapeType
// <morpher>`). Rewrite such a dictionary into the v1912 layout this solver
// reads (optimisation/sensitivities, optimisation/optimisationType). Returns
// whether the dictionary had the v2412 layout.
void AdjointOptimisationSolver::detectV2412Layout(const std::string& caseDir) {
    try {
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary d = io::readDictionary(caseDir + "/system/optimisationDict", po);
        const io::Dictionary* opt = d.findDict("optimisation");
        if (opt && opt->findDict("designVariables") && !opt->findDict("sensitivities")) io::setV2412Dialect(true);
    } catch (const std::exception&) {
        // A missing or unreadable dictionary is reported by the solver.
    }
}

bool AdjointOptimisationSolver::translateV2412OptimisationDict(io::Dictionary& d) {
    io::Dictionary* opt = d.findDict("optimisation");
    if (!opt) return false;
    const io::Dictionary* dvp = opt->findDict("designVariables");
    if (!dvp || opt->findDict("sensitivities")) return false;
    const io::Dictionary dv(*dvp);
    std::string shapeType;
    if (const io::Entry* t = dv.findEntry("type")) {
        (void)t;
        const std::string type = dv.get<std::string>("type");
        if (type == "topO" || type == "levelSet") {
            // Porosity-based and level-set topology optimisation: read by
            // readTopO.
            if (dv.get<std::string>("sensitivityType") != "topO")
                io::refuse("sensitivityType " + dv.get<std::string>("sensitivityType"),
                           "optimisationDict: topO design variables with sensitivityType " +
                               dv.get<std::string>("sensitivityType") + " (only topO)");
            shapeType = "topO";
        } else if (type != "shape") {
            io::refuse("designVariables type " + type,
                       "optimisationDict: designVariables type " + type + " (shape, topO and levelSet are supported)");
        } else {
            shapeType = dv.get<std::string>("shapeType");
        }
    }
    // v2412 optimisation loops: volumetricBSplines design variables with a
    // fixed step; Bezier design variables compute sensitivities only.
    if (d.getOrDefault<std::string>("optimisationManager", "singleRun") != "singleRun") {
        if (shapeType == "Bezier")
            io::refuse("v2412 Bezier optimisation loop",
                       "optimisationDict: a v2412 optimisation loop with Bezier design variables (sensitivities "
                       "only)");
        if (opt->findDict("lineSearch"))
            io::refuse("v2412 line search", "optimisationDict: a line search in a v2412 optimisation loop");
    }
    io::Dictionary sens;
    const std::string st = dv.get<std::string>("sensitivityType");
    if (shapeType == "topO") {
        sens.setText("type", "topO");
        opt->set("topO", io::Dictionary(dv));
    } else if (st == "multiple") {
        sens.setText("type", "multiple");
        if (const io::Entry* p = dv.findEntry("patches")) sens.set("patches", p->stream());
        io::Dictionary types;
        for (const std::string& k : dv.get<std::vector<std::string>>("sensitivityTypes"))
            types.set(k, v1912SensitivityDict(dv.subDict(k), shapeType));
        sens.set("sensTypes", std::move(types));
    } else {
        sens = v1912SensitivityDict(dv, shapeType);
        for (const char* k : {"shapeType", "maxInitChange"}) sens.remove(k);
        for (const char* k : kShapeBoundKeys) sens.remove(k);
    }
    // The rest of the case follows v2412 too (e.g. its wall distance).
    io::setV2412Dialect(true);
    // v2412 appends the solver names to the field names whenever there are
    // several primal solvers, or several adjoint solvers that allocate
    // fields (type other than null).
    if (io::Dictionary* primals = d.findDict("primalSolvers")) {
        std::vector<std::string> names;
        for (const std::string& k : primals->keys())
            if (primals->isDict(k)) names.push_back(k);
        if (names.size() > 1)
            for (const std::string& k : names) primals->subDict(k).setText("useSolverNameForFields", "true");
        // (v2412 takes consistent from solutionControls only: a solver-level
        // key is ignored)
        for (const std::string& k : names) primals->subDict(k).remove("consistent");
    }
    if (io::Dictionary* managers = d.findDict("adjointManagers")) {
        std::vector<io::Dictionary*> solvers;
        for (const std::string& m : managers->keys()) {
            if (!managers->isDict(m)) continue;
            io::Dictionary* as = managers->subDict(m).findDict("adjointSolvers");
            if (!as) continue;
            for (const std::string& k : as->keys())
                if (as->isDict(k)) as->subDict(k).remove("consistent");
            for (const std::string& k : as->keys())
                if (as->isDict(k) && as->subDict(k).getOrDefault<std::string>("type", "") != "null")
                    solvers.push_back(&as->subDict(k));
        }
        if (solvers.size() > 1)
            for (io::Dictionary* sd : solvers) sd->setText("useSolverNameForFields", "true");
    }
    opt->remove("designVariables");
    opt->set("sensitivities", std::move(sens));
    if (shapeType == "topO") {
        // (steadyOptimisation reads the design and update method itself)
    } else if (!shapeType.empty() && d.get<std::string>("optimisationManager") == "steadyOptimisation") {
        io::Dictionary ot;
        ot.setText("type", "shapeOptimisation");
        opt->set("optimisationType", std::move(ot));
        if (!opt->findDict("meshMovement")) {
            io::Dictionary mm;
            mm.setText("type", shapeType);
            if (const io::Entry* m = dv.findEntry("maxInitChange")) mm.set("maxAllowedDisplacement", m->stream());
            for (const char* k : kShapeBoundKeys)
                if (const io::Entry* e = dv.findEntry(k)) mm.set(k, e->stream());
            opt->set("meshMovement", std::move(mm));
        }
    }
    return true;
}

void AdjointOptimisationSolver::readOptimisationDict() {
    io::ParseOptions po;
    po.caseDir = case_.dir();
    optDict_ = io::readDictionary(case_.dir() + "/system/optimisationDict", po);
    if (const io::Dictionary* o = optDict_.findDict("optimisation"))
        if (const io::Dictionary* dv = o->findDict("designVariables"))
            volBSplinesDesignVars_ = dv->getOrDefault<std::string>("type", "") == "shape" &&
                                     dv->getOrDefault<std::string>("shapeType", "") == "volumetricBSplines";
    v2412Layout_ = translateV2412OptimisationDict(optDict_);
    // A v2412 run without design variables (reEval: primal and objectives
    // only) is recognised by the case's v2412 dialect.
    if (!v2412Layout_ && !optDict_.findDict("optimisation") && io::v2412Dialect()) v2412Layout_ = true;
    io::notices().watch(optDict_, "system/optimisationDict", {});
    const io::Dictionary& d = optDict_;
    const std::string manager = d.get<std::string>("optimisationManager");
    if (manager != "singleRun" && manager != "steadyOptimisation")
        io::refuse("optimisationManager",
                   "optimisationManager " + manager + " (singleRun and steadyOptimisation are supported)");
    steadyOpt_ = manager == "steadyOptimisation";
    // v1912's adjointOptimisationFoam never executes the controlDict
    // function objects (its loop does not call Time::run()).
    if (const io::Entry* fo = case_.control().dict.findEntry("functions")) {
        std::function<void(const io::Dictionary&)> markAll = [&](const io::Dictionary& dd) {
            for (const std::string& k : dd.keys()) {
                const io::Entry* e = dd.findEntry(k);
                if (e && e->isDict()) markAll(e->dict());
            }
        };
        if (fo->isDict()) markAll(fo->dict());
        log_ << "Note: the function objects of system/controlDict are not executed (as in v1912's "
                "adjointOptimisationFoam)\n";
    }
    log_ << "optimisationManager type : " << manager << "\n";

    // Primal solvers: incompressible simple solvers, one per operating point.
    const io::Dictionary& primals = d.subDict("primalSolvers");
    const auto pk = primals.keys();
    if (pk.empty()) throw std::runtime_error("optimisationDict: no primal solver");
    std::vector<std::string> suffixes;
    bool renamed = false;
    for (const std::string& pn : pk) {
        const io::Dictionary& p1 = primals.subDict(pn);
        if (!p1.getOrDefault<bool>("active", true)) io::refuse("primalSolvers", "an inactive primal solver");
        if (p1.get<std::string>("type") != "incompressible")
            io::refuse("primalSolvers", "primal solver type " + p1.get<std::string>("type"));
        if (p1.get<std::string>("solver") != "simple")
            io::refuse("primalSolvers", "primal solver " + p1.get<std::string>("solver") + " (only simple)");
        const bool own = p1.getOrDefault<bool>("useSolverNameForFields", false);
        if (pk.size() > 1 && !own)
            throw std::runtime_error("optimisationDict: primal solver " + pn +
                                     " shares its field names with another solver (set useSolverNameForFields)");
        renamed = renamed || own;
        suffixes.push_back(own ? pn : std::string());
    }
    if (renamed) setupPrimalSolvers(pk, suffixes);
    ctx_->registry().setGradCacheAcrossMotion(true);
    {
        const io::Dictionary& simple = SimpleSolver::dict();
        (void)simple.getOrDefault<bool>("momentumPredictor", true);
        (void)simple.getOrDefault<bool>("consistent", false);
        (void)simple.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
    }
    for (label k = 0; k < static_cast<label>(pk.size()); ++k) {
        if (renamed) activatePrimal(k);
        primalName_ = pk[k];
        const io::Dictionary& pc = primals.subDict(primalName_).subDict("solutionControls");
        primalIters_ = pc.get<label>("nIters");
        (void)pc.getOrDefault<bool>("momentumPredictor", true);
        (void)pc.getOrDefault<bool>("consistent", false);
        (void)pc.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
        // SIMPLEControlOpt: the first optimisation cycle may iterate longer.
        primalInitialIters_ = steadyOpt_ ? pc.getOrDefault<label>("nInitialIters", primalIters_) : primalIters_;
        primalResidualControl_ = pc.findDict("residualControl");
        solutionControls_ = &pc;
        markResidualControl(primalResidualControl_);
        if (const io::Dictionary* av = pc.findDict("averaging")) {
            mean_.average = av->getOrDefault<bool>("average", false);
            mean_.startIter = av->getOrDefault<label>("startIter", -1);
        }
        // SIMPLEControl::read: a start past nIters (not nInitialIters)
        // turns the averaging off.
        if (mean_.average && mean_.startIter > primalIters_) {
            log_ << "--> FOAM Warning : \n    From function virtual bool Foam::SIMPLEControl::read()\n"
                 << "    Average start iteration is larger than nIter in solver " << primalName_
                 << "\n\tDisabling averaging ...\n\n";
            mean_.average = false;
        }
        mean_.averageIter = primals.subDict(primalName_).getOrDefault<label>("averageIter", 0);
        if (mean_.average && renamed)
            io::refuse("averaging", "averaged primal fields with several primal solvers (multi-point runs)");
        if (mean_.average && mean_.averageIter > 0)
            io::refuse("averageIter", "continuing an averaged primal run (averageIter > 0 in the primal solver dict)");
    }
    if (renamed) activatePrimal(0);

    // Adjoint managers (one per operating point) and their solvers.
    const io::Dictionary& managers = d.subDict("adjointManagers");
    const auto mk = managers.keys();
    if (mk.empty()) throw std::runtime_error("optimisationDict: no adjoint manager");
    label nAdj = 0, nNonNullAdj = 0;
    for (const std::string& mn : mk) {
        const io::Dictionary& sd = managers.subDict(mn).subDict("adjointSolvers");
        for (const std::string& an : sd.keys()) {
            ++nAdj;
            if (!(v2412Layout_ && sd.subDict(an).getOrDefault<std::string>("type", "") == "null")) ++nNonNullAdj;
        }
    }
    adjointStates_.resize(static_cast<std::size_t>(nAdj));
    label k = 0;
    for (const std::string& mn : mk) {
        managerName_ = mn;
        const io::Dictionary& am = managers.subDict(managerName_);
        const std::string primalOfManager = am.get<std::string>("primalSolver");
        const auto pit = std::find(pk.begin(), pk.end(), primalOfManager);
        if (pit == pk.end())
            throw std::runtime_error("optimisationDict: adjoint manager " + managerName_ + " names primal solver " +
                                     primalOfManager);
        const label primalIndex = static_cast<label>(pit - pk.begin());
        if (am.findEntry("operatingPointWeights")) io::refuse("operatingPointWeights", "multi-point optimisation");
        // Weights this operating point in the aggregated sensitivities of a
        // shape optimisation; a single run writes the solver's own maps.
        const scalar opWeight = am.getOrDefault<scalar>("operatingPointWeight", 1);
        const io::Dictionary& adjs = am.subDict("adjointSolvers");
        const auto ak = adjs.keys();
        if (ak.empty()) throw std::runtime_error("optimisationDict: no adjoint solver in " + managerName_);
        for (const std::string& an : ak) {
            activateAdjoint(k);
            adjointPrimal_ = primalIndex;
            operatingPointWeight_ = opWeight;
            activatePrimal(primalIndex);
            ++k;
            adjointName_ = an;
            const io::Dictionary& as = adjs.subDict(adjointName_);
            adjointInactive_ = !as.getOrDefault<bool>("active", true);
            // v2412 adjointNull: no adjoint equations; its objectives (geometric
            // constraints) are evaluated with the primal and differentiated
            // with zero adjoint fields.
            isNullAdjoint_ = v2412Layout_ && as.get<std::string>("type") == "null";
            if (!isNullAdjoint_ && as.get<std::string>("type") != "incompressible")
                io::refuse("adjointSolvers", "adjoint solver type " + as.get<std::string>("type"));
            if (!isNullAdjoint_ && as.get<std::string>("solver") != "adjointSimple")
                io::refuse("adjointSolvers",
                           "adjoint solver " + as.get<std::string>("solver") + " (only adjointSimple)");
            // useSolverNameForFields: the fields are <base><solver name> (read
            // from that file if present, else from the base file). A null
            // solver's (zero, never written) fields always carry its name.
            fieldSuffix_ =
                isNullAdjoint_ || as.getOrDefault<bool>("useSolverNameForFields", false) ? adjointName_ : std::string();
            if (nNonNullAdj > 1 && fieldSuffix_.empty())
                throw std::runtime_error("optimisationDict: adjoint solver " + adjointName_ +
                                         " shares its field names with another solver (set useSolverNameForFields)");
            isConstraint_ = as.getOrDefault<bool>("isConstraint", false);
            // v2412: a double-sided constraint is not a (single-sided) one.
            isDoubleSided_ = v2412Layout_ && as.getOrDefault<bool>("isDoubleSidedConstraint", false);
            if (isDoubleSided_) isConstraint_ = false;
            noSensitivities_ = !as.getOrDefault<bool>("computeSensitivities", true);
            if ((adjointInactive_ || noSensitivities_) && (!v2412Layout_ || steadyOpt_ || sensitivitiesOnly_))
                io::refuse("adjointSolvers", adjointInactive_ ? "an inactive adjoint solver outside a v2412 singleRun"
                                                              : "computeSensitivities false outside a v2412 singleRun");
            if (!noSensitivities_ && !optDict_.findDict("optimisation"))
                throw std::runtime_error("optimisationDict: adjoint solver " + adjointName_ +
                                         " computes sensitivities but there is no optimisation dictionary");
            if (isNullAdjoint_) {
                adjointIters_ = adjointInitialIters_ = 0;
                adjointResidualControl_ = nullptr;
                adjointControls_ = nullptr;
                atcModel_ = "cancel";
            } else {
                const io::Dictionary& ac = as.subDict("solutionControls");
                adjointIters_ = ac.get<label>("nIters");
                adjointInitialIters_ =
                    steadyOpt_ ? ac.getOrDefault<label>("nInitialIters", adjointIters_) : adjointIters_;
                adjointResidualControl_ = ac.findDict("residualControl");
                adjointControls_ = &ac;
                // solutionControl::read: read at construction.
                (void)ac.getOrDefault<bool>("momentumPredictor", true);
                (void)ac.getOrDefault<bool>("consistent", false);
                (void)ac.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
                markResidualControl(adjointResidualControl_);
                if (ac.findDict("averaging") && ac.subDict("averaging").getOrDefault<bool>("average", false))
                    io::refuse("averaging", "averaged adjoint fields");
                (void)ac.getOrDefault<bool>("printMaxMags", false);
            }

            // Objectives.
            const io::Dictionary& od = as.subDict("objectives");
            if (od.get<std::string>("type") != (isNullAdjoint_ ? "geometric" : "incompressible"))
                io::refuse("objectives", "objective type " + od.get<std::string>("type"));
            const io::Dictionary& names = od.subDict("objectiveNames");
            log_ << "\nConstructing objective functions \n\n";
            for (const std::string& n : names.keys()) {
                const io::Dictionary& o = names.subDict(n);
                Objective obj;
                obj.name = n;
                obj.type = o.get<std::string>("type");
                obj.weight = o.get<scalar>("weight");
                obj.normalise = o.getOrDefault<bool>("normalize", false) || o.getOrDefault<bool>("normalise", false);
                if (obj.normalise && !v2412Layout_) io::refuse("normalize", "normalised objectives");
                if (v2412Layout_ && o.findEntry("target")) {
                    obj.target = o.get<scalar>("target");
                    obj.hasTarget = true;
                }
                if (v2412Layout_ && o.findEntry("targetLeft")) {
                    obj.targetLeft = o.get<scalar>("targetLeft");
                    obj.hasTargetLeft = true;
                }
                if (obj.normalise && o.findEntry("normFactor")) {
                    obj.normFactor = o.get<scalar>("normFactor");
                    obj.hasNormFactor = true;
                }
                if (o.findEntry("integrationStartTime") || o.findEntry("integrationEndTime"))
                    io::refuse("integrationStartTime", "time-integrated objectives");
                log_ << "Creating objective function : " << n << " of type " << obj.type << "\n";
                if (obj.type == "PtLosses") {
                    if (o.findEntry("patches")) {
                        obj.patches = selectPatches(*ctx_, o.get<std::vector<std::string>>("patches"), "PtLosses",
                                                    &case_.meshExtras().patches);
                    } else {
                        // The patches with a mass flow (non-coupled patches whose
                        // initial flux sums to more than SMALL).
                        log_ << "\n--> FOAM Warning : No patches provided to PtLosses. Chossing them according to the "
                                "patch mass flows\n\n";
                        const std::vector<scalar> phiH = phi_->values().toHost();
                        const auto& ps = ctx_->patches();
                        for (label pi = 0; pi < static_cast<label>(ps.size()); ++pi) {
                            if (ctx_->coupledPatch(pi) || ps[pi].type == "empty") continue;
                            scalar mass = 0;
                            for (label i = 0; i < ps[pi].size; ++i) mass += phiH[ps[pi].start + i];
                            if (std::abs(parallel::sum(mass)) > scalar(1e-15)) obj.patches.push_back(pi);
                        }
                    }
                    if (obj.patches.empty())
                        throw std::runtime_error("No valid patch name on which to minimize " + obj.type);
                    log_ << "Minimizing " << obj.type << " in patches:\n";
                    for (label p : obj.patches) log_ << "\t " << ctx_->patches()[p].name << "\n";
                } else if (obj.type == "force" || obj.type == "moment") {
                    obj.patches = selectPatches(*ctx_, o.get<std::vector<std::string>>("patches"), obj.type,
                                                &case_.meshExtras().patches);
                    if (obj.patches.empty())
                        throw std::runtime_error("No valid patch name on which to minimize " + obj.type);
                    obj.direction = o.get<Vec3>("direction");
                    const scalar Aref = o.get<scalar>("Aref");
                    obj.rhoInf = o.get<scalar>("rhoInf");
                    const scalar UInf = o.get<scalar>("UInf");
                    if (obj.type == "force") {
                        // objectiveForce: no rhoInf in the coefficient.
                        obj.denom = scalar(0.5) * UInf * UInf * Aref;
                    } else {
                        obj.centre = o.get<Vec3>("rotationCenter");
                        const scalar lRef = o.get<scalar>("lRef");
                        obj.invDenom = scalar(2.) / (obj.rhoInf * UInf * UInf * Aref * lRef);
                    }
                } else if ((obj.type == "topOVolume" || obj.type == "topOSolidVolume") && v2412Layout_) {
                    // objectiveTopO(Solid)Volume: (fluid or solid) volume
                    // fraction of beta minus the target percentage.
                    obj.percentage = fv::Function1<scalar>::New("percentage", o);
                    obj.percentInDenom = o.getOrDefault<bool>("percentInDenom", true);
                } else if (obj.type == "partialVolume") {
                    // objectivePartialVolume: (V - V0)/V0 with V = -1/3 sum Sf.Cf
                    // over the patches; V0 given or the initial volume.
                    obj.patches = selectPatches(*ctx_, o.get<std::vector<std::string>>("patches"), obj.type,
                                                &case_.meshExtras().patches);
                    std::sort(obj.patches.begin(), obj.patches.end());
                    if (o.findEntry("initialVolume")) {
                        obj.initVol = o.get<scalar>("initialVolume");
                    } else {
                        obj.initVol = 0;
                        for (label pi : obj.patches) obj.initVol -= scalar(1.0 / 3.0) * partialVolumePatchSum(pi);
                    }
                } else if ((obj.type == "flowRate" || obj.type == "uniformityPatch") && v2412Layout_) {
                    // objectiveFlowRate / objectiveUniformityPatch: patches in
                    // patch order (patchSet sortedToc).
                    if (o.findEntry("patches")) {
                        obj.patches = selectPatches(*ctx_, o.get<std::vector<std::string>>("patches"), obj.type,
                                                    &case_.meshExtras().patches);
                        std::sort(obj.patches.begin(), obj.patches.end());
                    } else if (obj.type == "uniformityPatch") {
                        log_ << "\n--> FOAM Warning : No patches provided to uniformityPatch. Choosing them according "
                                "to the patch mass flows\n\n";
                        const std::vector<scalar> phiH = phi_->values().toHost();
                        const auto& ps = ctx_->patches();
                        for (label pi = 0; pi < static_cast<label>(ps.size()); ++pi) {
                            if (ctx_->coupledPatch(pi)) continue;
                            scalar mass = 0;
                            for (label i = 0; i < ps[pi].size; ++i) mass += phiH[ps[pi].start + i];
                            if (parallel::sum(mass) > scalar(1e-15)) obj.patches.push_back(pi);
                        }
                    } else {
                        o.get<std::vector<std::string>>("patches");  // the missing-entry error
                    }
                    if (obj.patches.empty())
                        throw std::runtime_error("No valid patch name on which to minimize " + obj.type);
                    obj.zoneUMean.assign(obj.patches.size(), Vec3{});
                    obj.zoneUVar.assign(obj.patches.size(), 0);
                    obj.patchValues.assign(obj.patches.size(), 0);
                } else if (obj.type == "flowRatePartition" && v2412Layout_) {
                    obj.inletPatches = selectPatches(*ctx_, o.get<std::vector<std::string>>("inletPatches"), obj.type,
                                                     &case_.meshExtras().patches);
                    std::sort(obj.inletPatches.begin(), obj.inletPatches.end());
                    obj.patches = selectPatches(*ctx_, o.get<std::vector<std::string>>("outletPatches"), obj.type,
                                                &case_.meshExtras().patches);
                    std::sort(obj.patches.begin(), obj.patches.end());
                    const char* key = o.findEntry("targetFractions") ? "targetFractions" : "targetPercentages";
                    if (o.findEntry(key))
                        obj.targetFractions = o.get<std::vector<scalar>>(key);
                    else
                        obj.targetFractions.assign(obj.patches.size(),
                                                   scalar(1.) / static_cast<scalar>(obj.patches.size()));
                    if (obj.targetFractions.size() != obj.patches.size())
                        throw std::runtime_error("Inconsistent sizes for targetFractions and outletPatches");
                    obj.patchValues.assign(obj.patches.size(), 0);
                    obj.flowRateDiff.assign(obj.patches.size(), 0);
                } else if ((obj.type == "uniformityCellZone" || obj.type == "nutSqr" ||
                            obj.type == "powerDissipation") &&
                           v2412Layout_) {
                    // objectiveUniformityCellZone: half the volume-weighted
                    // variance of U in each zone (zones in zone order).
                    const auto names = o.get<std::vector<std::string>>("zones");
                    for (const io::Zone& z : case_.meshExtras().cellZones) {
                        bool match = false;
                        for (const std::string& zn : names) {
                            const bool pattern = zn.find_first_of(".*+?[]()|^$\\") != std::string::npos;
                            match = match || (pattern ? std::regex_match(z.name, std::regex(zn)) : z.name == zn);
                        }
                        if (!match) continue;
                        obj.zoneNames.push_back(z.name);
                        obj.zoneCells.push_back(z.labels);
                    }
                    label nZoneCells = 0;
                    for (const auto& zc : obj.zoneCells) nZoneCells += static_cast<label>(zc.size());
                    if (parallel::sum(static_cast<long long>(nZoneCells)) == 0)
                        throw std::runtime_error("objective " + n + ": the cellZones given contain no cells");
                    if (obj.type == "nutSqr" && turbulence_->findField("nuTilda") == nullptr)
                        io::refuse("objective nutSqr", "objective nutSqr without the Spalart-Allmaras model");
                    obj.zoneUMean.assign(obj.zoneCells.size(), Vec3{});
                    obj.zoneUVar.assign(obj.zoneCells.size(), 0);
                    obj.zoneVol.assign(obj.zoneCells.size(), 0);
                } else {
                    io::refuse("objective " + obj.type,
                               "objective " + n + " of type " + obj.type +
                                   " (PtLosses, force, moment and partialVolume are supported)");
                }
                objectives_.push_back(std::move(obj));
            }

            if (!isNullAdjoint_) {
                // ATC.
                const io::Dictionary& atc = as.subDict("ATCModel");
                atcModel_ = atc.get<std::string>("ATCModel");
                adjointRASProperties_ = io::readDictionary(case_.dir() + "/constant/adjointRASProperties", po);
                log_ << "Selecting adjointRAS turbulence model "
                     << adjointRASProperties_.get<std::string>("adjointRASModel") << "\n";
                if (atcModel_ != "standard" && atcModel_ != "cancel")
                    io::refuse("ATCModel " + atcModel_,
                               "ATCModel " + atcModel_ + " (standard and cancel are supported)");
                log_ << "ATCModel type " << atcModel_ << "\n";
                if (atc.getOrDefault<scalar>("extraConvection", 0) > 0 ||
                    atc.getOrDefault<scalar>("extraDiffusion", 0) > 0)
                    io::refuse("extraConvection", "ATC extraConvection/extraDiffusion");
                if (atc.getOrDefault<bool>("reconstructGradients", false))
                    io::refuse("reconstructGradients", "ATC with reconstructed gradients");
                atcLimiter_ = Array<scalar>(computeAtcLimiter(atc, nullptr));
            }
        }
    }  // adjoint managers
    activateAdjoint(0);

    // Adjoint turbulence: adjointLaminar, or adjointSpalartAllmaras with
    // the primal SpalartAllmaras.
    {
        const io::Dictionary& ar = adjointRASProperties_;
        io::notices().watch(ar, "constant/adjointRASProperties", {});
        const std::string model = ar.get<std::string>("adjointRASModel");
        if (!ar.getOrDefault<bool>("adjointTurbulence", true)) io::refuse("adjointTurbulence", "adjointTurbulence off");
        (void)ar.getOrDefault<bool>("printCoeffs", false);
        if (model == "adjointLaminar") {
            if (!dynamic_cast<const models::LaminarStokes*>(turbulence_.get()))
                io::refuse("adjointOptimisation turbulence",
                           "adjointLaminar with a turbulent primal flow (frozen turbulence)");
        } else if (model == "adjointSpalartAllmaras") {
            // One adjoint model per (non-null) adjoint solver, on its primal
            // solver's model; several adjoint solvers may share one primal.
            for (label k = 0; k < nAdjointSolvers(); ++k) {
                activateAdjoint(k);
                if (isNullAdjoint_) continue;  // no adjoint fields, no adjoint model
                saRead(ar);
            }
            activateAdjoint(0);
        } else if (model == "adjointkOmegaSST" && v2412Layout_) {
            if (nPrimalSolvers() > 1) io::refuse("adjointkOmegaSST", "adjointkOmegaSST with several primal solvers");
            for (label k = 0; k < nAdjointSolvers(); ++k) {
                activateAdjoint(k);
                if (isNullAdjoint_) continue;
                sstRead(ar);
            }
            activateAdjoint(0);
        } else {
            io::refuse("adjointRASModel " + model,
                       "adjointRASModel " + model +
                           " (adjointLaminar, adjointSpalartAllmaras and, in v2412 cases, adjointkOmegaSST are"
                           " supported)");
        }
    }

    // Sensitivities (a v2412 case without design variables computes none).
    if (!d.findDict("optimisation")) {
        log_ << "Found 0 adjoint solvers acting as constraints\n";
        return;
    }
    const io::Dictionary& sens = d.subDict("optimisation").subDict("sensitivities");
    const std::string sensType = sens.get<std::string>("type");
    log_ << "\nadjointSensitivity type : " << sensType << "\n";
    if (sensType == "topO") {
        readTopO(d.subDict("optimisation").subDict("topO"));
    } else if (sensType == "multiple") {
        multipleSens_ = true;
        const auto parentPatches = sens.get<std::vector<std::string>>("patches");
        const io::Dictionary& types = sens.subDict("sensTypes");
        for (const std::string& k : types.keys()) {
            if (!types.isDict(k)) continue;
            SensitivitySpec sp;
            readSensitivitySpec(types.subDict(k), k, parentPatches, sp);
            log_ << "adjointSensitivity type : " << sp.type << "\n";
            sensSpecs_.push_back(std::move(sp));
        }
    } else {
        SensitivitySpec sp;
        readSensitivitySpec(sens, "", {}, sp);
        sensSpecs_.push_back(std::move(sp));
    }
    for (const SensitivitySpec& sp : sensSpecs_) {
        includeDistance_ = includeDistance_ || sp.includeDistance;
        includeMeshMovement_ = includeMeshMovement_ || sp.includeMeshMovement;
        writeAllSurfaceFiles_ = writeAllSurfaceFiles_ || sp.writeAll;
    }
    log_ << "Found 0 adjoint solvers acting as constraints\n";
    if (steadyOpt_) readOptimisationLoop();
    // v2412 builds the ISQP update method with the optimisation loop, so its
    // whole (zero) state is written at the first write time.
    if (steadyOpt_ && v2412Layout_ && updateMethod_ == "ISQP" && isqpCoeffs_ && !boxes_.empty()) ensureShapeIsqp();
}

// steadyOptimisation: optimisationType shapeOptimisation, the update method
// and the volumetricBSplines mesh movement.
void AdjointOptimisationSolver::readOptimisationLoop() {
    const io::Dictionary& opt = optDict_.subDict("optimisation");
    if (topO_) {
        readTopOLoop(opt);
        return;
    }
    if (v2412Layout_) {
        // designVariablesUpdate: the convergence criteria of the loop.
        static const io::Dictionary none;
        const io::Dictionary* cv = opt.findDict("convergence");
        const io::Dictionary& c = cv ? *cv : none;
        convergence_.designVariables = c.findEntry("designVariables") != nullptr;
        if (convergence_.designVariables) convergence_.designVariablesTol = c.get<scalar>("designVariables");
        convergence_.objective = c.findEntry("objective") != nullptr;
        if (convergence_.objective) convergence_.objectiveTol = c.get<scalar>("objective");
        convergence_.feasibilityTol = c.getOrDefault<scalar>("feasibilityThreshold", 1e-6);
        if (convergence_.designVariables)
            log_ << "Optimisation will run until the max. scaled correction of the design variables is < "
                 << num(convergence_.designVariablesTol) << "\n";
        if (convergence_.objective)
            log_ << "Optimisation will run until the relative update of the objective function is < "
                 << num(convergence_.objectiveTol) << "\n";
        if (!convergence_.designVariables && !convergence_.objective)
            log_ << "No convergence criterion defined for optimsation\nIt will run for " << num(time_->endTime())
                 << " optimisation cycles \n\n";
        log_ << "Feasibility threshold is " << num(convergence_.feasibilityTol) << "\n";
    }
    const io::Dictionary& ot = opt.subDict("optimisationType");
    const std::string type = ot.get<std::string>("type");
    log_ << "optimisationType type : " << type << "\n";
    if (type != "shapeOptimisation")
        io::refuse("optimisationType " + type, "optimisationType " + type + " (only shapeOptimisation)");
    writeEachMesh_ = ot.getOrDefault<bool>("writeEachMesh", false);
    updateGeometry_ = ot.getOrDefault<bool>("updateGeometry", true);
    if (sensSpecs_.size() != 1 || multipleSens_ ||
        (sensSpecs_[0].type != "volumetricBSplines" && sensSpecs_[0].type != "volumetricBSplinesFI"))
        io::refuse("shapeOptimisation sensitivities",
                   "a shape optimisation with sensitivities other than volumetricBSplines(FI)");
    optPatches_ = sensSpecs_[0].patches;

    const io::Dictionary& um = opt.subDict("updateMethod");
    updateMethod_ = um.get<std::string>("method");
    log_ << "updateMethod type : " << updateMethod_ << "\n";
    if (updateMethod_ != "steepestDescent" && updateMethod_ != "conjugateGradient" && updateMethod_ != "BFGS" &&
        updateMethod_ != "DBFGS" && updateMethod_ != "LBFGS" && updateMethod_ != "SR1" && updateMethod_ != "SQP" &&
        updateMethod_ != "constraintProjection" && !(v2412Layout_ && updateMethod_ == "ISQP"))
        io::refuse("updateMethod " + updateMethod_,
                   "updateMethod " + updateMethod_ +
                       " (steepestDescent, conjugateGradient, BFGS, DBFGS, LBFGS, SR1, SQP, constraintProjection"
                       " and, v2412, ISQP are supported)");
    (void)um.getOrDefault<bool>("globalSum", false);
    if (um.findEntry("eta")) {
        eta_ = um.get<scalar>("eta");
        etaSet_ = true;
    }
    lineSearchType_.clear();
    if (const io::Dictionary* ls = um.findDict("lineSearch")) {
        const std::string type = ls->getOrDefault<std::string>("type", "none");
        if (type != "none" && type != "ArmijoConditions")
            io::refuse("lineSearch " + type, "lineSearch type " + type + " (only ArmijoConditions)");
        if (type == "ArmijoConditions") {
            // lineSearch: coefficients in the dictionary itself, model
            // coefficients in the optional <type>Coeffs subdictionaries.
            lineSearchType_ = type;
            initialStep_ = ls->getOrDefault<scalar>("initialStep", 1);
            minStep_ = ls->getOrDefault<scalar>("minStep", 0.3);
            lineSearchMaxIters_ = ls->getOrDefault<label>("maxIters", 4);
            extrapolateInitialStep_ = ls->getOrDefault<bool>("extrapolateInitialStep", false);
            const io::Dictionary* lc = ls->findDict(type + "Coeffs");
            // (v2412: optionalSubDict, the keys may sit in lineSearch itself)
            if (!lc && v2412Layout_) lc = ls;
            c1_ = lc ? lc->getOrDefault<scalar>("c1", 1e-4) : scalar(1e-4);
            stepUpdateType_ = ls->getOrDefault<std::string>("stepUpdateType", "bisection");
            if (stepUpdateType_ != "bisection" && stepUpdateType_ != "quadratic")
                throw std::runtime_error("lineSearch: unknown stepUpdateType " + stepUpdateType_ +
                                         " (bisection, quadratic)");
            const io::Dictionary* sc = ls->findDict(stepUpdateType_ + "Coeffs");
            if (!sc && v2412Layout_) sc = ls;
            if (stepUpdateType_ == "bisection")
                stepRatio_ = sc ? sc->getOrDefault<scalar>("ratio", 0.7) : scalar(0.7);
            else
                stepRatio_ = sc ? sc->getOrDefault<scalar>("minRatio", 0.1) : scalar(0.1);
            log_ << "lineSearch type : " << type << "\nstepUpdate type : " << stepUpdateType_ << "\n";
        }
    }
    if (lineSearchType_.empty())
        log_ << "lineSearch type : none\nNo line search method specified. Proceeding with constant step\n";
    if (updateMethod_ != "steepestDescent") {
        // updateMethod::coeffsDict: the subdictionary named after the method.
        static const io::Dictionary empty;
        const io::Dictionary* cd = um.findDict(updateMethod_);
        // (v2412 updateMethod::coeffsDict is optionalSubDict: the keys may
        // sit in updateMethod itself)
        const io::Dictionary& c = cd ? *cd : v2412Layout_ ? um : empty;
        if (updateMethod_ == "ISQP") {
            isqpCoeffs_ = &c;
            sqpDelta_ = c.getOrDefault<scalar>("delta", 0.1);
        } else if (updateMethod_ == "constraintProjection") {
            useCorrection_ = c.getOrDefault<bool>("useCorrection", true);
        } else if (updateMethod_ == "SQP") {
            etaHessian_ = c.getOrDefault<scalar>("etaHessian", 1);
            scaleFirstHessian_ = c.getOrDefault<bool>("scaleFirstHessian", false);
            dampingGamma_ = c.getOrDefault<scalar>("dumpingThreshold", 0.2);
            sqpDelta_ = c.getOrDefault<scalar>("delta", 0.1);
            // (read by the tutorials' dictionaries, not by v1912's SQP)
            (void)c.getOrDefault<label>("nSteepestDescent", 1);
        } else if (updateMethod_ == "conjugateGradient") {
            betaType_ = c.getOrDefault<std::string>("betaType", "FletcherReeves");
            if (betaType_ != "FletcherReeves" && betaType_ != "PolakRibiere" && betaType_ != "PolakRibiereRestarted")
                throw std::runtime_error("conjugateGradient: invalid betaType " + betaType_ +
                                         ". Valid options are FletcherReeves, PolakRibiere, PolakRibiereRestarted");
        } else {
            etaHessian_ = c.getOrDefault<scalar>("etaHessian", 1);
            nSteepestDescent_ = c.getOrDefault<label>("nSteepestDescent", 1);
        }
        if (updateMethod_ == "BFGS" || updateMethod_ == "DBFGS") {
            scaleFirstHessian_ = c.getOrDefault<bool>("scaleFirstHessian", false);
            curvatureThreshold_ = c.getOrDefault<scalar>("curvatureThreshold", 1e-10);
        }
        if (updateMethod_ == "DBFGS") dampingGamma_ = c.getOrDefault<scalar>("gamma", 0.2);
        if (updateMethod_ == "LBFGS") nPrevSteps_ = c.getOrDefault<label>("nPrevSteps", 10);
        if (updateMethod_ == "SR1") ratioThreshold_ = c.getOrDefault<scalar>("ratioThreshold", 1e-8);
        if (updateMethod_ == "constraintProjection") {
            // (no active design variables: every control point moves)
        } else if (c.findEntry("activeDesignVariables")) {
            activeDesignVars_ = c.get<std::vector<label>>("activeDesignVariables");
        } else {
            log_ << "\t Did not find explicit definition of active design variables. Treating all available ones "
                    "as active\n";
        }
    }

    {
        // optimisationType: constraint solvers need a constrained method.
        const label nConstraints = nConstraintValues();
        const bool constrained =
            updateMethod_ == "SQP" || updateMethod_ == "constraintProjection" || updateMethod_ == "ISQP";
        if (nConstraints && !constrained)
            throw std::runtime_error("optimisationDict: found " + std::to_string(nConstraints) +
                                     " adjoint solvers corresponding to constraints but the optimisation method used (" +
                                     updateMethod_ +
                                     ") is not a constrainedOptimisationMethod (SQP, constraintProjection)");
        if (!nConstraints && constrained)
            log_ << "\n--> FOAM Warning : Did not find any adjoint solvers corresponding to constraints but the "
                    "optimisation method used ("
                 << updateMethod_ << ") is a constrainedOptimisationMethod.\n\n";
    }

    const io::Dictionary& mm = opt.subDict("meshMovement");
    const std::string mtype = mm.get<std::string>("type");
    log_ << "optMeshMovement type : " << mtype << "\n";
    if (mtype != "volumetricBSplines")
        io::refuse("meshMovement " + mtype, "meshMovement " + mtype + " (only volumetricBSplines)");
    if (mm.getOrDefault<bool>("writeMeshQualityMetrics", false))
        io::refuse("writeMeshQualityMetrics", "mesh quality metric fields");
    readShapeBounds(mm);
    if (mm.findEntry("maxAllowedDisplacement")) {
        maxAllowedDisplacement_ = mm.get<scalar>("maxAllowedDisplacement");
        maxDispSet_ = true;
    }
    if (!etaSet_ && !maxDispSet_)
        throw std::runtime_error(
            "optimisationDict: neither eta (updateMethod) nor maxAllowedDisplacement "
            "(meshMovement) have been set");
    // A restart would read the update method's state from
    // <time>/uniform/updateMethodDict.
    const std::string umd = case_.dataDir() + "/" + startTimeName_ + "/uniform/updateMethodDict";
    if (io::fileExists(umd)) {
        if (!v2412Layout_ && updateMethod_ != "steepestDescent" && updateMethod_ != "conjugateGradient" &&
            updateMethod_ != "BFGS" && updateMethod_ != "DBFGS" && updateMethod_ != "SR1")
            io::refuse("updateMethodDict", "restarting a shape optimisation with " + updateMethod_ + " (" +
                                               startTimeName_ + "/uniform/updateMethodDict)");
        if (updateMethod_ == "LBFGS" || !lineSearchType_.empty())
            io::refuse("updateMethodDict", "restarting a shape optimisation with " +
                                               (lineSearchType_.empty() ? updateMethod_ : "a line search"));
        restartOpt_ = true;
    }
    log_ << "displacementMethod type : volumetricBSplinesMotionSolver\n";
}

// One sensitivity type (adjointSensitivity, with the parent dictionaries
// searched for its patches as v1912 does).
void AdjointOptimisationSolver::readSensitivitySpec(const io::Dictionary& d, const std::string& name,
                                                    const std::vector<std::string>& parentPatches, SensitivitySpec& s) {
    s.name = name;
    s.type = d.get<std::string>("type");
    const std::vector<std::string> patchNames =
        d.found("patches") ? d.get<std::vector<std::string>>("patches") : parentPatches;
    s.patches = selectPatches(*ctx_, patchNames, "sensitivities", &case_.meshExtras().patches);
    // The surface part: the dictionary itself (surfacePoints) or its
    // surfaceSensitivities (volumetricBSplines).
    const bool bezier = s.type == "Bezier" || s.type == "BezierFI";
    const bool si = s.type == "volumetricBSplines" || s.type == "Bezier";
    const bool fi = s.type == "volumetricBSplinesFI" || s.type == "BezierFI";
    if (s.type != "surfacePoints" && s.type != "surface" && !si && !fi)
        io::refuse("sensitivities " + s.type,
                   "sensitivities of type " + s.type +
                       " (surface, surfacePoints, volumetricBSplines, volumetricBSplinesFI, Bezier, BezierFI and"
                       " multiple are supported)");
    const io::Dictionary* sd = &d;
    if (si) {
        if (const io::Dictionary* sub = d.findDict("surfaceSensitivities")) sd = sub;
    }
    s.surfacePatches = sd != &d && sd->found("patches")
                           ? selectPatches(*ctx_, sd->get<std::vector<std::string>>("patches"), "sensitivities",
                                           &case_.meshExtras().patches)
                           : s.patches;
    // v2412's sensitivitySurface derives from sensitivitySurfacePoints, whose
    // includeSurfaceArea defaults to false; v1912's surface type defaults to true.
    s.includeSurfaceArea = sd->getOrDefault<bool>("includeSurfaceArea", si || (s.type == "surface" && !v2412Layout_));
    if (s.type == "surface" && d.getOrDefault<bool>("writeGeometricInfo", false))
        io::refuse("writeGeometricInfo", "surface sensitivities with writeGeometricInfo");
    s.includePressure = sd->getOrDefault<bool>("includePressure", true);
    s.includeGradStress = sd->getOrDefault<bool>("includeGradStressTerm", true);
    s.includeTransposeStresses = sd->getOrDefault<bool>("includeTransposeStresses", true);
    s.includeDivTerm = sd->getOrDefault<bool>("includeDivTerm", false);
    // includeDistance defaults to the adjoint turbulence model's choice
    // (true for adjointSpalartAllmaras).
    s.includeDistance = sd->getOrDefault<bool>("includeDistance", sa_ != nullptr);
    if (s.includeDistance && !sa_)
        io::refuse("includeDistance", "distance sensitivities without an adjoint turbulence model that uses them");
    if (const io::Dictionary* ed = sd->findDict("adjointEikonalSolver")) {
        s.eikonalIters = ed->getOrDefault<label>("iters", 1000);
        s.eikonalTolerance = ed->getOrDefault<scalar>("tolerance", 1e-6);
        s.eikonalEpsilon = ed->getOrDefault<scalar>("epsilon", 0.1);
    }
    s.includeMeshMovement = !fi && sd->getOrDefault<bool>("includeMeshMovement", true);
    s.includeObjective = sd->getOrDefault<bool>("includeObjectiveContribution", true);
    s.writeAll = sd->getOrDefault<bool>("writeAllSurfaceFiles", false);
    if (v2412Layout_ && (s.type == "surface" || s.type == "surfacePoints"))
        s.suffix = d.getOrDefault<std::string>("suffix", "");
    if (v2412Layout_ && s.type == "surface") {
        s.smooth = d.getOrDefault<bool>("smoothSensitivities", false);
        if (s.smooth) {
            s.smoothIters = d.getOrDefault<label>("iters", 500);
            s.smoothTolerance = d.getOrDefault<scalar>("tolerance", 1e-6);
            if (d.found("radius"))
                s.smoothRadius = d.get<scalar>("radius");
            else
                s.radiusMultiplier = d.getOrDefault<scalar>("meanRadiusMultiplier", 10);
        }
    }
    if (const io::Dictionary* mm = sd->findDict("adjointMeshMovementSolver")) {
        s.meshMovementIters = mm->getOrDefault<label>("iters", 1000);
        s.meshMovementTolerance = mm->getOrDefault<scalar>("tolerance", 1e-6);
    }
    if (si) {
        // SIBase: the surface area is always included, and the objective
        // terms are taken by the parameterisation, not the surface part.
        s.cpObjective = d.getOrDefault<bool>("includeObjectiveContribution", true);
        if (sd != &d && sd->found("includeSurfaceArea") && !s.includeSurfaceArea)
            log_ << "includeSurfaceArea is always on for volumetricBSplines\n";
        s.includeSurfaceArea = true;
        if (s.cpObjective) s.includeObjective = false;
        if (s.includeObjective)
            io::refuse("includeObjectiveContribution",
                       s.type + " with the objective terms in surfaceSensitivities only");
    }
    if (s.type == "BezierFI") {
        if (const io::Dictionary* dd = d.findDict("dxdbSolver")) {
            s.dxdbIters = dd->getOrDefault<label>("iters", 1000);
            s.dxdbTolerance = dd->getOrDefault<scalar>("tolerance", 1e-7);
        }
    }
    if (bezier) {
        readBezier();
        // v2412 builds the mesh's volumetricBSplines motion solver whatever
        // the parameterisation, so its boxes' files are written too.
        const std::string dmPath = case_.dir() + "/constant/dynamicMeshDict";
        if (v2412Layout_ && std::filesystem::exists(dmPath) &&
            io::readDictionary(dmPath).getOrDefault<std::string>("solver", "") == "laplacianMotionSolver") {
            const std::string start = case_.dataDir() + "/" + startTimeName_;
            for (const char* f : {"pointMotionU", "cellMotionU", "pointMotionU.gz", "cellMotionU.gz"})
                if (std::filesystem::exists(start + "/" + f))
                    io::refuse("laplacianMotionSolver",
                               std::string("Bezier displacement starting from ") + startTimeName_ + "/" + f);
            laplacianMotionFields_ = true;
        }
        if (v2412Layout_ && boxes_.empty() && std::filesystem::exists(dmPath) &&
            io::readDictionary(dmPath).getOrDefault<std::string>("solver", "") == "volumetricBSplinesMotionSolver") {
            const std::vector<label> keep = activeDesignVars_;
            readVolBSplines();
            activeDesignVars_ = keep;
        }
    } else if (si || fi)
        readVolBSplines();
}

// Bezier: nBezier, the confined directions and the dxidXj_<i> point tensor
// fields of the start time (read once).
void AdjointOptimisationSolver::readBezier() {
    if (nBezier_ > 0) return;
    const io::Dictionary& bd = optDict_.subDict("Bezier");
    nBezier_ = bd.get<label>("nBezier");
    bezierConfine_.assign(3, {});
    const char* keys[3] = {"confineXmovement", "confineYmovement", "confineZmovement"};
    for (int dir = 0; dir < 3; ++dir) {
        const std::vector<bool> c = bd.get<std::vector<bool>>(keys[dir]);
        if (static_cast<label>(c.size()) != nBezier_)
            throw std::runtime_error("Bezier: confineMovement lists sizes are incompatible with nBezier " +
                                     std::to_string(nBezier_));
        bezierConfine_[dir].assign(c.begin(), c.end());
    }
    const std::size_t np = static_cast<std::size_t>(polyMesh_->nPoints());
    dxidXj_.assign(static_cast<std::size_t>(nBezier_), {});
    for (label cp = 0; cp < nBezier_; ++cp) {
        const std::string f = case_.dataDir() + "/" + startTimeName_ + "/dxidXj_" + std::to_string(cp);
        const bool plain = std::filesystem::exists(f);
        if (!plain && !std::filesystem::exists(f + ".gz")) throw std::runtime_error("Bezier: cannot find " + f);
        const io::FieldData fd = io::readField(plain ? f : f + ".gz");
        const std::vector<double> v = fd.internalValues(np);
        if (v.size() != 9 * np) throw std::runtime_error("Bezier: " + f + " is not a point tensor field");
        auto& t = dxidXj_[static_cast<std::size_t>(cp)];
        t.resize(np);
        for (std::size_t i = 0; i < np; ++i)
            for (int k = 0; k < 9; ++k) t[i][k] = static_cast<scalar>(v[9 * i + k]);
    }
}

// volBSplinesBase: the morphing boxes of constant/dynamicMeshDict
// (volumetricBSplinesMotionSolverCoeffs), built once.
void AdjointOptimisationSolver::readVolBSplines() {
    if (!boxes_.empty()) return;
    applyRestartPoints();  // (both: the mesh of the start time)
    const io::Dictionary dm = io::readDictionary(case_.dir() + "/constant/dynamicMeshDict");
    const io::Dictionary& coeffs = dm.subDict("volumetricBSplinesMotionSolverCoeffs");
    const auto numf = [this](double x) { return num(x); };
    const std::string cpsDir = case_.dir() + "/constant/controlPoints";
    for (const std::string& k : coeffs.keys()) {
        if (!coeffs.isDict(k)) continue;
        const io::Dictionary& bd = coeffs.subDict(k);
        log_ << "NURBS3DVolume type : " << bd.get<std::string>("type") << "\n";
        adjoint::VolBSplinesBox box(k, bd, cpsDir, startTimeName_);
        // v2412 NURBS3DVolume reads <time>/uniform/volumetricBSplines/
        // <box>cpsBsplines (written with every time) when present.
        const std::string ucps =
            case_.dataDir() + "/" + startTimeName_ + "/uniform/volumetricBSplines/" + k + "cpsBsplines";
        if (v2412Layout_ && io::fileExists(ucps)) {
            const io::Dictionary cd = io::readDictionary(ucps);
            if (cd.findEntry("controlPoints")) {
                const std::vector<double> v =
                    io::readPatchEntry(cd, "controlPoints", 3, static_cast<std::size_t>(box.nCPs()));
                std::vector<Vec3> cps(static_cast<std::size_t>(box.nCPs()));
                for (std::size_t i = 0; i < cps.size(); ++i)
                    cps[i] = Vec3{static_cast<scalar>(v[3 * i]), static_cast<scalar>(v[3 * i + 1]),
                                  static_cast<scalar>(v[3 * i + 2])};
                box.setControlPoints(cps);
            }
        }
        // The control points as placed (constant/controlPoints) and as CSV.
        log_ << "Writing control point positions to file\n";
        // Every processor has read constant/controlPoints (controlPointsDefinition
        // fromFile, a continued run) before the master rewrites it: a slower
        // processor could otherwise read a half-written file.
        parallel::barrier();
        writeControlPoints(box, startTimeName_, true);
        // Parametric coordinates, read back when a previous run wrote them.
        const std::string stored = case_.dataDir() + "/" + startTimeName_ + "/parametricCoordinates" + k;
        std::vector<Vec3> storedValues;
        const bool readStored = bd.getOrDefault<bool>("readStoredData", true) &&
                                (std::filesystem::exists(stored) || std::filesystem::exists(stored + ".gz"));
        if (readStored) {
            const io::FieldData fd = io::readField(std::filesystem::exists(stored) ? stored : stored + ".gz");
            const std::vector<double> v = fd.internalValues(static_cast<std::size_t>(polyMesh_->nPoints()));
            storedValues.resize(static_cast<std::size_t>(polyMesh_->nPoints()));
            for (std::size_t i = 0; i < storedValues.size(); ++i)
                storedValues[i] = Vec3{static_cast<scalar>(v[3 * i]), static_cast<scalar>(v[3 * i + 1]),
                                       static_cast<scalar>(v[3 * i + 2])};
        }
        box.computeParametricCoordinates(polyMesh_->points, readStored ? &storedValues : nullptr, log_, numf);
        boxes_.push_back(std::move(box));
    }
    if (boxes_.empty())
        throw std::runtime_error("dynamicMeshDict: no morphing box in volumetricBSplinesMotionSolverCoeffs");
    if (v2412Layout_ && activeDesignVars_.empty()) {
        // v2412 update methods act on the design variables' active list
        // (the control point directions the boxes leave free).
        label offset = 0;
        for (const auto& box : boxes_) {
            const auto& a = box.activeDesignVariables();
            for (std::size_t i = 0; i < a.size(); ++i)
                if (a[i]) activeDesignVars_.push_back(offset + static_cast<label>(i));
            offset += 3 * box.nCPs();
        }
    }
    // The design variables' bounds (volumetricBSplinesDesignVariables).
    if (v2412Layout_ && boundsRead_) initShapeBounds();
    // parametricCoordinates<box> in the start time.
    writeExtraFiles(case_.dataDir() + "/" + startTimeName_);
}

void AdjointOptimisationSolver::writeControlPoints(const adjoint::VolBSplinesBox& box, const std::string& timeName,
                                                   bool initial) const {
    adjoint::writeControlPoints(
        case_.dir(), box, timeName, [this](double x) { return num(x); }, case_.control().writeOptions(), initial);
}

void AdjointOptimisationSolver::tagAdjointSolverName(io::FieldData& fd) const {
    // The adjoint conditions write the name of their adjoint solver back
    // (adjointBoundaryCondition: solverName after type).
    static const std::set<std::string> adjointTypes = {
        "adjointOutletPressure", "adjointFarFieldPressure", "adjointWallVelocity",       "adjointWallVelocityLowRe",
        "adjointInletVelocity",  "adjointOutletVelocity",   "adjointOutletVelocityFlux", "adjointFarFieldVelocity",
        "adjointInletNuaTilda",  "adjointOutletNuaTilda",   "adjointOutletNuaTildaFlux", "adjointFarFieldNuaTilda",
        "adjointOutletKa",       "adjointOutletWa",         "adjointFarFieldTMVar1",     "adjointFarFieldTMVar2",
        "kaqRWallFunction"};
    for (auto& pd : fd.patches) {
        if (!adjointTypes.count(pd.type)) continue;
        if (pd.type == "adjointWallVelocity") {  // its wall-function constants first
            if (!pd.dict.found("kappa")) pd.dict.setText("kappa", num(0.41));
            if (!pd.dict.found("E")) pd.dict.setText("E", num(9.8));
        }
        pd.dict.setText("solverName", adjointName_);
    }
}

void AdjointOptimisationSolver::readAdjointFields() {
    const fv::FvContext& ctx = *ctx_;
    const auto convert = [&](io::FieldData data, const std::vector<std::string>& types) {
        for (auto& pd : data.patches)
            for (const std::string& t : types)
                if (pd.type == t) pd.type = "fixedValue";
        return data;
    };
    // variablesSet::readFieldOK: <base><suffix> if that file exists, else
    // the base file, renamed.
    // A null solver (OpenFOAM allocates no fields for it) whose case has
    // neither file gets zero fields shaped like the primal ones.
    const auto zeroLike = [&](const std::string& primal) {
        io::FieldData fd = case_.readField(primal, startTimeName_);
        fd.internalUniform = true;
        fd.internal.assign(static_cast<std::size_t>(fd.nComponents), 0.0);
        const std::string zero = fd.nComponents == 1 ? "uniform 0" : "uniform (0 0 0)";
        for (auto& pd : fd.patches) {
            if (pd.type == "empty" || pd.type == "symmetry" || pd.type == "symmetryPlane" || pd.type == "wedge" ||
                ctx_->coupledPatch(static_cast<label>(&pd - fd.patches.data())))
                continue;
            pd.type = "fixedValue";
            pd.dict = io::Dictionary();
            pd.dict.setText("type", "fixedValue");
            pd.dict.setText("value", zero);
            pd.hasValue = true;
            pd.valueUniform = true;
            pd.value.assign(static_cast<std::size_t>(fd.nComponents), 0.0);
        }
        return fd;
    };
    const auto readAdjoint = [&](const std::string& base, const std::string& primal) {
        const std::string custom = base + fieldSuffix_;
        io::FieldData fd;
        if (!fieldSuffix_.empty() && case_.hasField(custom, startTimeName_))
            fd = case_.readField(custom, startTimeName_);
        else if (isNullAdjoint_ && !case_.hasField(base, startTimeName_))
            fd = zeroLike(primal);
        else
            fd = case_.readField(base, startTimeName_);
        fd.name = custom;
        return fd;
    };
    const auto primalFile = [&](const std::string& base) {
        return case_.hasField(base + primalSuffix_, startTimeName_) ? base + primalSuffix_ : base;
    };
    padata_ = readAdjoint("pa", primalFile("p"));
    tagAdjointSolverName(padata_);
    pa_ = std::make_unique<fv::volScalarField>(
        makeVolField<scalar>(ctx, convert(padata_, {"adjointOutletPressure", "adjointFarFieldPressure"})));
    Uadata_ = readAdjoint("Ua", primalFile("U"));
    tagAdjointSolverName(Uadata_);
    Ua_ = std::make_unique<fv::volVectorField>(makeVolField<Vec3>(
        ctx, convert(Uadata_, {"adjointWallVelocity", "adjointInletVelocity", "adjointOutletVelocity",
                               "adjointOutletVelocityFlux", "adjointFarFieldVelocity"})));
    for (std::size_t i = 0; i < Uadata_.patches.size(); ++i) {
        const auto& pd = Uadata_.patches[i];
        const label pi = static_cast<label>(i);
        if (pd.type == "adjointWallVelocityLowRe" || pd.type == "adjointZeroInlet")
            io::refuse(pd.type, "patch " + pd.name + ": Ua condition " + pd.type + " is not implemented yet");
        AdjointVelocityPatchField::Kind k;
        if (pd.type == "adjointWallVelocity") {
            // kappa and E are read by the condition (OpenFOAM writes them
            // back) but act only on wall-function walls.
            for (const char* key : {"kappa", "E"})
                if (pd.dict.found(key)) (void)pd.dict.get<double>(key);
            k = AdjointVelocityPatchField::Kind::wall;
        } else if (pd.type == "adjointInletVelocity") {
            k = AdjointVelocityPatchField::Kind::inlet;
        } else if (pd.type == "adjointOutletVelocity") {
            k = AdjointVelocityPatchField::Kind::outlet;
        } else if (pd.type == "adjointOutletVelocityFlux") {
            k = AdjointVelocityPatchField::Kind::outletFlux;
        } else if (pd.type == "adjointFarFieldVelocity") {
            k = AdjointVelocityPatchField::Kind::farField;
        } else {
            continue;
        }
        fv::PatchFieldSpec<Vec3> spec;
        spec.type = "fixedValue";
        spec.fieldName = "Ua" + fieldSuffix_;
        const auto vals = Uadata_.patchValues(i, ctx.patches()[i].size);
        for (std::size_t j = 0; j + 2 < vals.size(); j += 3)
            spec.value.push_back(
                Vec3{static_cast<scalar>(vals[j]), static_cast<scalar>(vals[j + 1]), static_cast<scalar>(vals[j + 2])});
        if (spec.value.empty()) spec.value.push_back(Vec3{});
        (void)pd.dict.getOrDefault<std::string>("solverName", "");
        Ua_->setPatchField(pi, std::make_unique<AdjointVelocityPatchField>(ctx, pi, spec, *this, k, pd.type));
    }
    for (std::size_t i = 0; i < padata_.patches.size(); ++i) {
        const auto& pd = padata_.patches[i];
        const label pi = static_cast<label>(i);
        if (pd.type != "adjointOutletPressure" && pd.type != "adjointFarFieldPressure") continue;
        fv::PatchFieldSpec<scalar> spec;
        spec.type = "fixedValue";
        spec.fieldName = "pa" + fieldSuffix_;
        for (double v : padata_.patchValues(i, ctx.patches()[i].size)) spec.value.push_back(static_cast<scalar>(v));
        if (spec.value.empty()) spec.value.push_back(0);
        (void)pd.dict.getOrDefault<std::string>("solverName", "");
        pa_->setPatchField(pi, std::make_unique<AdjointPressurePatchField>(ctx, pi, spec, *this,
                                                                           pd.type == "adjointFarFieldPressure"));
    }
    if (case_.hasField("phia" + fieldSuffix_, startTimeName_) ||
        (fieldSuffix_.empty() && case_.hasField("phia", startTimeName_))) {
        phia_ = std::make_unique<fv::surfaceScalarField>(makeSurfaceField(ctx, readAdjoint("phia", "")));
    } else {
        phia_ = std::make_unique<fv::surfaceScalarField>(ctx, "phia" + fieldSuffix_);
        phia_->values() = fv::fvc::flux(*Ua_).values().clone();
    }
    if (isNullAdjoint_) {
        // adjointNull: zero adjoint fields (never solved or written).
        const std::size_t nc = static_cast<std::size_t>(ctx.nCells());
        pa_->setInternal(std::vector<scalar>(nc, 0));
        Ua_->setInternal(std::vector<Vec3>(nc, Vec3{}));
        pa_->boundary().assign(std::vector<scalar>(pa_->boundary().size(), 0));
        Ua_->boundary().assign(std::vector<Vec3>(Ua_->boundary().size(), Vec3{}));
        phia_->values().assign(std::vector<scalar>(phia_->values().size(), 0));
        atcLimiter_ = Array<scalar>(std::vector<scalar>(nc, 1));
    }
    ctx_->registry().add(*pa_);
    ctx_->registry().add(*Ua_);
    ctx_->registry().add(*phia_);
    Up_ = U_.get();
    pp_ = p_.get();
    phip_ = phi_.get();
    Uap_ = Ua_.get();
    pap_ = pa_.get();
    phiap_ = phia_.get();
    if (sa_) saReadFields();
    if (sst_) sstReadFields();
    if (includeDistance_) {
        // adjointEikonalSolver: da, read if present, else zero; fixedValue
        // except zeroGradient on the walls.
        // v2412 names it da<solver> with useSolverNameForFields.
        const std::string daName = v2412Layout_ ? "da" + fieldSuffix_ : "da";
        if (case_.hasField(daName, startTimeName_)) {
            daData_ = case_.readField(daName, startTimeName_);
            da_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, daData_));
        } else {
            da_ = std::make_unique<fv::volScalarField>(ctx, daName, scalar(0), "fixedValue");
            for (std::size_t pi = 0; pi < ctx.patches().size(); ++pi) {
                if (!isWallPatchType(ctx.patches()[pi].type)) continue;
                fv::PatchFieldSpec<scalar> spec;
                spec.type = "zeroGradient";
                spec.fieldName = daName;
                da_->setPatchField(static_cast<label>(pi),
                                   fv::makePatchField<scalar>(ctx, static_cast<label>(pi), spec));
            }
            da_->correctBoundaryConditions();
            daCreated_ = true;
        }
        ctx_->registry().add(*da_);
        daWritten_ = !isNullAdjoint_;  // AUTO_WRITE from its creation
    }
    if (pa_->needReference())
        io::refuse("pa", "adjointOptimisationFoam with a pa that needs a reference level is not implemented");
    if (includeMeshMovement_) {
        // adjointMeshMovementSolver names it ma whatever the adjoint solver
        // (with several, the last solver's is written).
        // (v2412: ma<solver> with useSolverNameForFields.)
        const std::string maName = v2412Layout_ ? "ma" + fieldSuffix_ : "ma";
        if (case_.hasField(maName, startTimeName_)) {
            madata_ = case_.readField(maName, startTimeName_);
            madata_.name = maName;
            ma_ = std::make_unique<fv::volVectorField>(makeVolField<Vec3>(ctx, madata_));
        } else {
            // variablesSet::autoCreateMeshMovementField: zero, fixedValue on
            // every non-constraint patch.
            ma_ = std::make_unique<fv::volVectorField>(ctx, maName, Vec3{}, "fixedValue");
            maCreated_ = true;
        }
        ctx_->registry().add(*ma_);
    }
}

// ---- boundary contributions ----------------------------------------------------

std::vector<Vec3> AdjointOptimisationSolver::normalVelocitySource(label patchi) const {
    const auto& p = ctx_->patches()[patchi];
    const label b0 = p.start - ctx_->view().m.nInternalFaces;
    std::vector<Vec3> s(p.size, Vec3{});
    for (const Objective& o : objectives_)
        for (label i = 0; i < p.size; ++i) s[i] += o.weight * o.dJdp[b0 + i];
    return s;
}

std::vector<Vec3> AdjointOptimisationSolver::tangentVelocitySource(label patchi) const {
    const auto& p = ctx_->patches()[patchi];
    const label b0 = p.start - ctx_->view().m.nInternalFaces;
    std::vector<Vec3> s(p.size, Vec3{});
    for (const Objective& o : objectives_)
        for (label i = 0; i < p.size; ++i) s[i] += o.weight * o.dJdvt[b0 + i];
    if (sa_) {
        // The adjoint turbulence model's momentum boundary source, tangential part.
        const FvMeshView m = ctx_->view().m;
        for (label i = 0; i < p.size; ++i) {
            const Vec3 nf = unitNormal(m, p.start + i);
            const Vec3& t = adjMomentumBCSource_[b0 + i];
            s[i] += t - dot(t, nf) * nf;
        }
    }
    return s;
}

std::vector<scalar> AdjointOptimisationSolver::pressureSource(label patchi) const {
    const auto& p = ctx_->patches()[patchi];
    const label b0 = p.start - ctx_->view().m.nInternalFaces;
    std::vector<scalar> s(p.size, 0);
    for (const Objective& o : objectives_)
        for (label i = 0; i < p.size; ++i) s[i] += o.weight * o.dJdvn[b0 + i];
    if (sa_) {
        const FvMeshView m = ctx_->view().m;
        for (label i = 0; i < p.size; ++i) s[i] += dot(adjMomentumBCSource_[b0 + i], unitNormal(m, p.start + i));
    }
    return s;
}

std::vector<Tensor> AdjointOptimisationSolver::patchGradUa(label patchi) const {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const auto& pt = ctx.patches()[patchi];
    // interpolate(Ua) with the interpolation scheme (linear), on the faces
    // of the patch's cells only. No ghost exchange here: the patch is
    // evaluated on the processors that hold its faces, and the callers
    // (Ua/pa correctBoundaryConditions) have the ghosts filled.
    mem::synchronize();
    const Vec3* ub = Uap_->boundary().data();
    const Vec3* ui = Uap_->internal().data();
    std::vector<Tensor> g(pt.size);
    for (label i = 0; i < pt.size; ++i) {
        const label f0 = pt.start + i;
        const label c = m.owner[f0];
        Tensor r{};
        for (label k = m.cellFaceOffsets[c]; k < m.cellFaceOffsets[c + 1]; ++k) {
            const label f = m.cellFaces[k];
            if (f < m.nInternalFaces) {
                const Vec3 uf = m.weights[f] * (ui[m.owner[f]] - ui[m.neighbour[f]]) + ui[m.neighbour[f]];
                const Tensor flux = outer(m.Sf[f], uf);
                if (m.owner[f] == c)
                    r += flux;
                else
                    r -= flux;
            } else {
                r += outer(m.Sf[f], ub[f - m.nInternalFaces]);
            }
        }
        r = r / m.V[c];
        const Vec3 nf = unitNormal(m, f0);
        const label b = f0 - m.nInternalFaces;
        const Vec3 sn = (ub[b] - ui[c]) * m.deltaCoeffs[f0];
        // nf*snGrad + (g - nf*(nf & g))
        r = outer(nf, sn) + (r - outer(nf, dot(nf, r)));
        g[i] = r;
    }
    return g;
}

// adjointOutletVelocityFlux::manipulateMatrix: with every boundary
// coefficient zero, the patch flux enters the first cells as a source:
// pa Sf - nuEff dev(grad(Ua)) . Sf - (objective + turbulence velocity
// source) |Sf|.
void AdjointOptimisationSolver::outletFluxMomentumSource(fv::fvVectorMatrix& M) const {
    const FvMeshView m = ctx_->view().m;
    bool any = false;
    for (const auto& pd : Uadata_.patches) any = any || pd.type == "adjointOutletVelocityFlux";
    if (!any) return;
    mem::synchronize();
    Vec3* src = M.source().data();
    for (std::size_t pi = 0; pi < Uadata_.patches.size(); ++pi) {
        if (Uadata_.patches[pi].type != "adjointOutletVelocityFlux") continue;
        const label patchi = static_cast<label>(pi);
        const auto& pt = ctx_->patches()[patchi];
        if (pt.size == 0) continue;
        const label b0 = pt.start - m.nInternalFaces;
        const std::vector<Tensor> g = patchGradUa(patchi);
        const scalar* pab = pap_->boundary().data() + b0;
        const scalar* nub = turbulence_->nuEff().boundary().data() + b0;
        for (label i = 0; i < pt.size; ++i) {
            const label f = pt.start + i, b = b0 + i;
            Tensor dg = g[i];
            const scalar t3 = tr(dg) / 3;
            dg.xx -= t3;
            dg.yy -= t3;
            dg.zz -= t3;
            Vec3 vs{};
            for (const Objective& o : objectives_)
                if (!o.dJdv.empty()) vs += o.weight * o.dJdv[b];
            if (sa_) vs += adjMomentumBCSource_[b];
            src[m.owner[f]] += pab[i] * m.Sf[f] + dot(-nub[i] * dg, m.Sf[f]) - vs * m.magSf[f];
        }
    }
}

// adjointOutletVelocityFlux: Ua = phia / |Sf| nf.
void AdjointOptimisationSolver::adjointOutletFluxValue(label patchi, Vec3* out) const {
    const FvMeshView m = ctx_->view().m;
    const auto& pt = ctx_->patches()[patchi];
    const scalar* phiab = phiap_->values().data() + pt.start;
    for (label i = 0; i < pt.size; ++i) {
        const label f = pt.start + i;
        out[i] = (phiab[i] / m.magSf[f]) * unitNormal(m, f);
    }
}

void AdjointOptimisationSolver::adjointOutletVelocityValue(label patchi, Vec3* out) const {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const auto& pt = ctx.patches()[patchi];
    const label b0 = pt.start - m.nInternalFaces;
    const std::vector<Tensor> g = patchGradUa(patchi);
    const std::vector<Vec3> src = tangentVelocitySource(patchi);
    const scalar* phib = phip_->values().data() + pt.start;
    const scalar* phiab = phiap_->values().data() + pt.start;
    const scalar* nub = turbulence_->nuEff().boundary().data() + b0;
    const Vec3* ui = Uap_->internal().data();
    for (label i = 0; i < pt.size; ++i) {
        const label f = pt.start + i;
        const scalar magSf = m.magSf[f];
        const Vec3 nf = unitNormal(m, f);
        const scalar phiOverSurf = phib[i] / magSf;
        const Vec3 Uac = ui[m.owner[f]];
        const Vec3 Uac_t = Uac - nf * dot(Uac, nf);
        Tensor dg = g[i];
        const scalar t3 = tr(dg) / 3;
        dg.xx -= t3;
        dg.yy -= t3;
        dg.zz -= t3;
        const Vec3 expl = dot(nub[i] * dg, nf);
        const Vec3 expl_t = expl - dot(expl, nf) * nf;
        const scalar nd = nub[i] * m.deltaCoeffs[f];
        const scalar denom = phiOverSurf + nd;
        const Vec3 Uat = (nd * Uac_t - expl_t - src[i]) / denom;
        out[i] = (phiab[i] / magSf) * nf + Uat;
    }
}

void AdjointOptimisationSolver::adjointOutletPressureValue(label patchi, scalar* out) const {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const auto& pt = ctx.patches()[patchi];
    const label b0 = pt.start - m.nInternalFaces;
    const std::vector<Tensor> g = patchGradUa(patchi);
    const std::vector<scalar> src = pressureSource(patchi);
    const scalar* phib = phip_->values().data() + pt.start;
    const scalar* nub = turbulence_->nuEff().boundary().data() + b0;
    const Vec3* uab = Uap_->boundary().data() + b0;
    const Vec3* ui = Uap_->internal().data();
    for (label i = 0; i < pt.size; ++i) {
        const label f = pt.start + i;
        const Vec3 nf = unitNormal(m, f);
        const Vec3 snGradUa = (uab[i] - ui[m.owner[f]]) * m.deltaCoeffs[f];
        const scalar snGradUan = dot(snGradUa, nf);
        const scalar Uap_n = dot(uab[i], nf);
        const scalar phiOverSurf = phib[i] / m.magSf[f];
        Tensor dg = g[i];
        const scalar t3 = tr(dg) / 3;
        dg.xx -= t3;
        dg.yy -= t3;
        dg.zz -= t3;
        const Vec3 expl = dot(nub[i] * dg, nf);
        const scalar normalExpl = dot(expl, nf);
        out[i] = (Uap_n * phiOverSurf) + nub[i] * snGradUan + normalExpl + src[i];
    }
}

void AdjointOptimisationSolver::adjointWallVelocityValue(label patchi, Vec3* out) const {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const auto& pt = ctx.patches()[patchi];
    const std::vector<Vec3> src = normalVelocitySource(patchi);
    const Vec3* ui = Up_->internal().data();
    const Vec3* uai = Uap_->internal().data();
    // With nutUSpaldingWallFunction the t1 component is the cell's adjoint
    // velocity (the second term v1912 leaves out is left out here too).
    const bool spalding = isSpaldingPatch(patchi);
    for (label i = 0; i < pt.size; ++i) {
        const label f = pt.start + i;
        const Vec3 nf = unitNormal(m, f);
        const Vec3 Uc = ui[m.owner[f]];
        const Vec3 Uc_t = Uc - dot(Uc, nf) * nf;
        const Vec3 tf1 = Uc_t / mag(Uc_t);
        const Vec3 c = cross(tf1, nf);
        const Vec3 tf2 = c / mag(c);
        const Vec3 Uan = -dot(src[i], nf) * nf;
        const Vec3 Uap_t1 = spalding ? dot(uai[m.owner[f]], tf1) * tf1 : -dot(src[i], tf1) * tf1;
        const Vec3 Uap_t2 = -dot(src[i], tf2) * tf2;
        out[i] = Uan + Uap_t1 + Uap_t2;
    }
}

const scalar* AdjointOptimisationSolver::primalFlux() const { return phip_->values().data(); }

void AdjointOptimisationSolver::adjointFarFieldVelocityValue(label patchi, Vec3* out) const {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const auto& pt = ctx.patches()[patchi];
    const label b0 = pt.start - m.nInternalFaces;
    const std::vector<Vec3> srcV = tangentVelocitySource(patchi);
    const std::vector<Vec3> srcP = normalVelocitySource(patchi);
    const scalar* phib = phip_->values().data() + pt.start;
    const scalar* nub = turbulence_->nuEff().boundary().data() + b0;
    const Vec3* ui = Uap_->internal().data();
    for (label i = 0; i < pt.size; ++i) {
        const label f = pt.start + i;
        const Vec3 nf = unitNormal(m, f);
        if (phib[i] < 0) {
            out[i] = -srcP[i];
            continue;
        }
        const scalar phiOverSurf = phib[i] / m.magSf[f];
        const Vec3 Uac = ui[m.owner[f]];
        const Vec3 Uac_t = Uac - nf * dot(Uac, nf);
        const scalar nd = nub[i] * m.deltaCoeffs[f];
        const scalar denom = phiOverSurf + nd;
        out[i] = dot(Uac, nf) * nf + (Uac_t * nd - srcV[i]) / denom;
    }
}

void AdjointOptimisationSolver::adjointFarFieldPressureValue(label patchi, scalar* out) const {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const auto& pt = ctx.patches()[patchi];
    const label b0 = pt.start - m.nInternalFaces;
    const std::vector<scalar> src = pressureSource(patchi);
    const scalar* phib = phip_->values().data() + pt.start;
    const scalar* nub = turbulence_->nuEff().boundary().data() + b0;
    const Vec3* uab = Uap_->boundary().data() + b0;
    const Vec3* uai = Uap_->internal().data();
    const scalar* pai = pap_->internal().data();
    for (label i = 0; i < pt.size; ++i) {
        const label f = pt.start + i, c = m.owner[f];
        if (phib[i] < 0) {
            out[i] = pai[c];
            continue;
        }
        const Vec3 nf = unitNormal(m, f);
        const scalar Uac_n = dot(uai[c], nf);
        const scalar Uap_n = dot(uab[i], nf);
        const scalar phiOverSurf = phib[i] / m.magSf[f];
        const scalar snGradUan = m.deltaCoeffs[f] * (Uap_n - Uac_n);
        out[i] = Uap_n * phiOverSurf + 2 * nub[i] * snGradUan + src[i];
    }
}

// ---- objectives ---------------------------------------------------------------

void AdjointOptimisationSolver::allAdjointObjectives(double t) {
    // The objectives of the adjoint solvers of the active primal solver
    // after one of its iterations.
    const label active = activeAdjoint_, primal = activePrimal_;
    for (label k = 0; k < nAdjointSolvers(); ++k) {
        if ((k == activeAdjoint_ ? adjointPrimal_ : adjointStates_[k].primal) != primal) continue;
        activateAdjoint(k);
        computeObjectives(false);
        for (const Objective& o : objectives_) log_ << o.name << " : " << num(o.J) << "\n";
        // objective::accumulateJMean.
        if (mean_.average && mean_.iter >= mean_.startIter) {
            const scalar avIter = static_cast<scalar>(mean_.averageIter);
            const scalar oneOverItP1 = scalar(1.) / (avIter + 1);
            const scalar mult = avIter * oneOverItP1;
            for (Objective& o : objectives_) {
                if (mean_.averageIter == 0) o.JMean = 0;
                o.JMean = o.JMean * mult + o.J * oneOverItP1;
            }
        }
        writeObjectiveInstant(t);
    }
    activateAdjoint(active);
    activatePrimal(primal);
}

scalar AdjointOptimisationSolver::partialVolumePatchSum(label pi) const {
    // gSum(patch.Sf() & patch.Cf()).
    const FvMeshView m = ctx_->view().m;
    mem::synchronize();
    const auto& pt = ctx_->patches()[pi];
    scalar sum = 0;
    for (label i = 0; i < pt.size; ++i) sum += dot(m.Sf[pt.start + i], m.Cf[pt.start + i]);
    return parallel::sum(sum);
}

void AdjointOptimisationSolver::computeObjectives(bool updateDerivatives) {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const label nb = ctx.view().nBoundaryFaces;
    mem::synchronize();
    const Vec3* Ub = U_->boundary().data();
    const scalar* pb = p_->boundary().data();
    // devReff = -nuEff dev(twoSymm(grad(U))) on the boundary faces, for the
    // force and moment objectives.
    std::vector<Tensor> devReff;
    for (const Objective& o : objectives_) {
        if (o.type != "force" && o.type != "moment") continue;
        const auto gradU = fv::fvc::grad(*U_, schemes_.grad("grad(" + primalName(U_->name()) + ")"));
        mem::synchronize();
        const scalar* nub = turbulence_->nuEff().boundary().data();
        devReff.resize(nb);
        for (label b = 0; b < nb; ++b) {
            const Tensor g = gradU.boundary().data()[b];
            Tensor t = g + transpose(g);
            const scalar d = tr(t) / 3;
            t.xx -= d;
            t.yy -= d;
            t.zz -= d;
            devReff[b] = -(nub[b] * t);
        }
        break;
    }
    for (Objective& o : objectives_) {
        if (o.type == "force" || o.type == "moment") {
            forceObjective(o, devReff, updateDerivatives);
            continue;
        }
        if (o.type == "topOVolume" || o.type == "topOSolidVolume") {
            topOVolumeObjective(o, updateDerivatives);
            continue;
        }
        if (o.type == "partialVolume") {
            const scalar oneThird = scalar(1.0 / 3.0);
            o.J = 0;
            for (label pi : o.patches) o.J -= oneThird * partialVolumePatchSum(pi);
            o.J -= o.initVol;
            o.J /= o.initVol;
            if (!updateDerivatives) continue;
            // No flow dependence; the geometric multipliers of d(Sf)/db and
            // dx/db.
            o.dJdp.assign(nb, Vec3{});
            o.dJdv.assign(nb, Vec3{});
            o.dJdvt.assign(nb, Vec3{});
            o.dJdvn.assign(nb, 0);
            o.dSdbMult.assign(nb, Vec3{});
            o.dxdbDirectMult.assign(nb, Vec3{});
            for (label pi : o.patches) {
                const auto& pt = ctx.patches()[pi];
                for (label i = 0; i < pt.size; ++i) {
                    const label f = pt.start + i, b = f - m.nInternalFaces;
                    o.dxdbDirectMult[b] = -oneThird * unitNormal(m, f) / o.initVol;
                    o.dSdbMult[b] = -oneThird * m.Cf[f] / o.initVol;
                }
            }
            continue;
        }
        if (o.type == "powerDissipation") {
            // objectivePowerDissipation: 0.5 sum nuEff |twoSymm(grad(U))|^2 V
            // over the zones.
            const auto twoSymm = [](const Tensor& g) {
                return SymmTensor{2 * g.xx, g.xy + g.yx, g.xz + g.zx, 2 * g.yy, g.yz + g.zy, 2 * g.zz};
            };
            const auto gradU = fv::fvc::grad(*U_, schemes_.grad("grad(" + primalName(U_->name()) + ")"));
            const fv::volScalarField& nuEffF = turbulence_->nuEff();
            mem::synchronize();
            const Tensor* gU = gradU.internal().data();
            const scalar* nuEff = nuEffF.internal().data();
            o.J = 0;
            for (const auto& zc : o.zoneCells) {
                scalar sz = 0;
                for (label c : zc) sz += nuEff[c] * magSqr(twoSymm(gU[c])) * m.V[c];
                o.J += scalar(0.5) * parallel::sum(sz);
            }
            if (!updateDerivatives) continue;
            o.dJdp.assign(nb, Vec3{});
            o.dJdv.assign(nb, Vec3{});
            o.dJdvt.assign(nb, Vec3{});
            o.dJdvn.assign(nb, 0);
            const label nc = ctx.nCells();
            // dJ/dv = -2 div(nuEff twoSymm(grad(U))) in the zones.
            fv::volTensorField stress(ctx, "(nuEff*twoSymm(grad(U)))", Tensor{}, "calculated");
            mem::synchronize();
            const auto full = [&](const SymmTensor& t) {
                return Tensor{t.xx, t.xy, t.xz, t.xy, t.yy, t.yz, t.xz, t.yz, t.zz};
            };
            for (label c = 0; c < nc; ++c) stress.internal().data()[c] = full(nuEff[c] * twoSymm(gU[c]));
            for (label b = 0; b < ctx.view().nActiveBoundaryFaces; ++b)
                stress.boundary().data()[b] = full(nuEffF.boundary().data()[b] * twoSymm(gradU.boundary().data()[b]));
            stress.updateGhosts();
            const auto divStress = fv::fvc::div(stress);
            mem::synchronize();
            const scalar pow3Cv1 = sa_ ? sa_->Cv1 * (sa_->Cv1 * sa_->Cv1) : scalar(0);
            const fv::volScalarField* ntF = sa_ ? turbulence_->findField("nuTilda") : nullptr;
            const scalar nu = turbulence_->nu();
            o.dJdvCell.assign(static_cast<std::size_t>(nc), Vec3{});
            o.divDxDbMult.assign(static_cast<std::size_t>(nc), 0);
            o.gradDxDbMultCell.assign(static_cast<std::size_t>(nc), Tensor{});
            if (ntF) o.dJdTMvar1Cell.assign(static_cast<std::size_t>(nc), 0);
            for (const auto& zc : o.zoneCells)
                for (label c : zc) {
                    const SymmTensor S = twoSymm(gU[c]);
                    o.dJdvCell[c] = scalar(-2.0) * divStress.internal().data()[c];
                    o.divDxDbMult[c] = scalar(0.5) * nuEff[c] * magSqr(S);
                    o.gradDxDbMultCell[c] = scalar(-2.0) * nuEff[c] * innerTT(gU[c], full(S));
                    if (ntF) {
                        // 0.5 |S|^2 dnut/dnuTilda (Spalart-Allmaras)
                        const scalar nt = ntF->internal().data()[c];
                        const scalar chi = nt / nu, chi3 = chi * (chi * chi);
                        const scalar fv1 = chi3 / (chi3 + pow3Cv1);
                        const scalar q = chi / (chi3 + pow3Cv1);
                        const scalar dFv1dChi = scalar(3.0) * pow3Cv1 * (q * q);
                        o.dJdTMvar1Cell[c] = scalar(0.5) * magSqr(S) * (dFv1dChi * nt / nu + fv1);
                    }
                }
            continue;
        }
        if (o.type == "nutSqr") {
            // objectiveNutSqr: sum of nut^2 V over the zones; d/dnuTilda
            // through the Spalart-Allmaras nut = nuTilda fv1(chi).
            const auto sq = [](scalar x) { return x * x; };
            const auto cube = [&](scalar x) { return x * sq(x); };
            const fv::volScalarField& nutF = *turbulence_->findField("nut");
            const fv::volScalarField& ntF = *turbulence_->findField("nuTilda");
            mem::synchronize();
            const scalar* nut = nutF.internal().data();
            const scalar* nt = ntF.internal().data();
            o.J = 0;
            for (const auto& zc : o.zoneCells)
                for (label c : zc) o.J += sq(nut[c]) * m.V[c];
            o.J = parallel::sum(o.J);
            if (!updateDerivatives) continue;
            o.dJdp.assign(nb, Vec3{});
            o.dJdv.assign(nb, Vec3{});
            o.dJdvt.assign(nb, Vec3{});
            o.dJdvn.assign(nb, 0);
            const label nc = ctx.nCells();
            o.dJdTMvar1Cell.assign(static_cast<std::size_t>(nc), 0);
            o.divDxDbMult.assign(static_cast<std::size_t>(nc), 0);
            const scalar nu = turbulence_->nu();
            const scalar pow3Cv1 = cube(sa_ ? sa_->Cv1 : scalar(7.1));
            for (const auto& zc : o.zoneCells)
                for (label c : zc) {
                    const scalar chi = nt[c] / nu, chi3 = cube(chi);
                    const scalar fv1 = chi3 / (chi3 + pow3Cv1);
                    const scalar dFv1dChi = scalar(3.0) * pow3Cv1 * sq(chi / (chi3 + pow3Cv1));
                    o.dJdTMvar1Cell[c] = scalar(2) * nut[c] * (dFv1dChi * nt[c] / nu + fv1);
                    o.divDxDbMult[c] = sq(nut[c]);
                }
            continue;
        }
        if (o.type == "uniformityCellZone") {
            const Vec3* Ui = U_->internal().data();
            o.J = 0;
            for (std::size_t z = 0; z < o.zoneCells.size(); ++z) {
                scalar vol = 0;
                Vec3 uv{};
                for (label c : o.zoneCells[z]) vol += m.V[c];
                for (label c : o.zoneCells[z]) uv += Ui[c] * m.V[c];
                vol = parallel::sum(vol);
                scalar uvs[3] = {uv.x, uv.y, uv.z};
                parallel::sum(uvs, 3);
                uv = Vec3{uvs[0], uvs[1], uvs[2]};
                const Vec3 mean = uv / vol;
                scalar var = 0;
                for (label c : o.zoneCells[z]) var += magSqr(Ui[c] - mean) * m.V[c];
                var = parallel::sum(var) / vol;
                o.zoneVol[z] = vol;
                o.zoneUMean[z] = mean;
                o.zoneUVar[z] = var;
                o.J += scalar(0.5) * var;
            }
            if (!updateDerivatives) continue;
            o.dJdp.assign(nb, Vec3{});
            o.dJdv.assign(nb, Vec3{});
            o.dJdvt.assign(nb, Vec3{});
            o.dJdvn.assign(nb, 0);
            const label nc = ctx.nCells();
            o.dJdvCell.assign(static_cast<std::size_t>(nc), Vec3{});
            o.divDxDbMult.assign(static_cast<std::size_t>(nc), 0);
            for (std::size_t z = 0; z < o.zoneCells.size(); ++z)
                for (label c : o.zoneCells[z]) {
                    o.dJdvCell[c] = (Ui[c] - o.zoneUMean[z]) / o.zoneVol[z];
                    o.divDxDbMult[c] = scalar(0.5) * (magSqr(Ui[c] - o.zoneUMean[z]) - o.zoneUVar[z]) / o.zoneVol[z];
                }
            continue;
        }
        if (o.type == "flowRate" || o.type == "flowRatePartition") {
            // Sum of phi over each patch (gSum).
            const scalar* phiv = phi_->values().data();
            const auto patchFlow = [&](label pi) {
                const auto& pt = ctx.patches()[pi];
                scalar s = 0;
                for (label i = 0; i < pt.size; ++i) s += phiv[pt.start + i];
                return parallel::sum(s);
            };
            o.J = 0;
            if (o.type == "flowRate") {
                for (std::size_t k = 0; k < o.patches.size(); ++k) {
                    o.patchValues[k] = patchFlow(o.patches[k]);
                    o.J += o.patchValues[k];
                }
            } else {
                o.inletFlowRate = 0;
                for (label pi : o.inletPatches) o.inletFlowRate += patchFlow(pi);
                for (std::size_t k = 0; k < o.patches.size(); ++k) {
                    o.patchValues[k] = -patchFlow(o.patches[k]) / o.inletFlowRate;
                    o.flowRateDiff[k] = o.targetFractions[k] - o.patchValues[k];
                    o.J += scalar(0.5) * o.flowRateDiff[k] * o.flowRateDiff[k];
                }
            }
            if (!updateDerivatives) continue;
            o.dJdp.assign(nb, Vec3{});
            o.dJdv.assign(nb, Vec3{});
            o.dJdvt.assign(nb, Vec3{});
            o.dJdvn.assign(nb, 0);
            for (std::size_t k = 0; k < o.patches.size(); ++k) {
                const auto& pt = ctx.patches()[o.patches[k]];
                const scalar mult = o.type == "flowRate" ? scalar(1) : o.flowRateDiff[k] / o.inletFlowRate;
                for (label i = 0; i < pt.size; ++i) {
                    const label f = pt.start + i, b = f - m.nInternalFaces;
                    o.dJdv[b] = unitNormal(m, f) * mult;
                    o.dJdvn[b] = mult;
                }
            }
            continue;
        }
        if (o.type == "uniformityPatch") {
            o.J = 0;
            for (std::size_t k = 0; k < o.patches.size(); ++k) {
                const auto& pt = ctx.patches()[o.patches[k]];
                scalar sumMagSf = 0, uvs[3] = {0, 0, 0};
                for (label i = 0; i < pt.size; ++i) {
                    const label f = pt.start + i;
                    const scalar a = mag(m.Sf[f]);
                    const Vec3 u = Ub[f - m.nInternalFaces] * a;
                    sumMagSf += a;
                    uvs[0] += u.x;
                    uvs[1] += u.y;
                    uvs[2] += u.z;
                }
                sumMagSf = parallel::sum(sumMagSf);
                parallel::sum(uvs, 3);
                const Vec3 mean = Vec3{uvs[0], uvs[1], uvs[2]} / sumMagSf;
                scalar var = 0;
                for (label i = 0; i < pt.size; ++i) {
                    const label f = pt.start + i;
                    var += magSqr(Ub[f - m.nInternalFaces] - mean) * mag(m.Sf[f]);
                }
                o.zoneUMean[k] = mean;
                o.zoneUVar[k] = parallel::sum(var) / sumMagSf;
                o.patchValues[k] = sumMagSf;
                o.J += scalar(0.5) * o.zoneUVar[k];
            }
            if (!updateDerivatives) continue;
            o.dJdp.assign(nb, Vec3{});
            o.dJdv.assign(nb, Vec3{});
            o.dJdvt.assign(nb, Vec3{});
            o.dJdvn.assign(nb, 0);
            for (std::size_t k = 0; k < o.patches.size(); ++k) {
                const auto& pt = ctx.patches()[o.patches[k]];
                const scalar sumMagSf = o.patchValues[k];
                for (label i = 0; i < pt.size; ++i) {
                    const label f = pt.start + i, b = f - m.nInternalFaces;
                    const Vec3 nf = unitNormal(m, f);
                    const Vec3 d = Ub[b] - o.zoneUMean[k];
                    o.dJdv[b] = d / sumMagSf;
                    o.dJdvn[b] = dot(d, nf) / sumMagSf;
                    o.dJdvt[b] = (d - dot(d, nf) * nf) / sumMagSf;
                }
            }
            continue;
        }
        // PtLosses.
        o.J = 0;
        o.patchValues.assign(o.patches.size(), 0);
        for (std::size_t k = 0; k < o.patches.size(); ++k) {
            const auto& pt = ctx.patches()[o.patches[k]];
            double s = 0;
            for (label i = 0; i < pt.size; ++i) {
                const label f = pt.start + i, b = f - m.nInternalFaces;
                s += dot(Ub[b], m.Sf[f]) * (pb[b] + scalar(0.5) * magSqr(Ub[b]));
            }
            s = parallel::sum(static_cast<scalar>(s));
            const scalar pt_ = static_cast<scalar>(-s);
            o.patchValues[k] = std::abs(pt_);
            o.J += pt_;
        }
        if (!updateDerivatives) continue;
        o.dJdp.assign(nb, Vec3{});
        o.dJdv.assign(nb, Vec3{});
        o.dJdvt.assign(nb, Vec3{});
        o.dJdvn.assign(nb, 0);
        for (label pi : o.patches) {
            const auto& pt = ctx.patches()[pi];
            for (label i = 0; i < pt.size; ++i) {
                const label f = pt.start + i, b = f - m.nInternalFaces;
                const Vec3 nf = unitNormal(m, f);
                const Vec3 U = Ub[b];
                const scalar Un = dot(U, nf);
                o.dJdp[b] = -Un * nf;
                o.dJdv[b] = -(pb[b] + scalar(0.5) * magSqr(U)) * nf - Un * U;
                o.dJdvn[b] = -pb[b] - scalar(0.5) * magSqr(U) - Un * Un;
                o.dJdvt[b] = -Un * (U - Un * nf);
            }
        }
    }
    if (updateDerivatives) normaliseObjectives();
}

// v2412 objectiveManager::updateNormalizationFactor (the first update sets
// normFactor = JCycle/weight) and objective::doNormalization (every
// derivative divided by it).
void AdjointOptimisationSolver::normaliseObjectives() {
    for (Objective& o : objectives_) {
        if (!o.normalise) continue;
        if (!o.hasNormFactor) {
            o.normFactor = (mean_.average ? o.JMean : o.J) - (o.hasTarget ? o.target : scalar(0));
            o.hasNormFactor = true;
        }
        const scalar r = scalar(1.) / o.normFactor;
        for (auto* v : {&o.dJdp, &o.dJdv, &o.dJdvt, &o.dSdbMult, &o.dxdbDirectMult, &o.dJdvCell})
            for (Vec3& x : *v) x = x * r;
        for (auto* v : {&o.dJdvn, &o.divDxDbMult, &o.dJdTMvar1Cell, &o.dJdnut})
            for (scalar& x : *v) x *= r;
        for (Tensor& x : o.gradDxDbMultCell) x = x * r;
        o.dJdb *= r;
    }
}

// objectiveForce and objectiveMoment.
void AdjointOptimisationSolver::forceObjective(Objective& o, const std::vector<Tensor>& devReff,
                                               bool updateDerivatives) {
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const label nb = ctx.view().nBoundaryFaces;
    const scalar* pb = p_->boundary().data();
    const bool moment = o.type == "moment";
    Vec3 pressure{}, viscous{};
    for (label pi : o.patches) {
        const auto& pt = ctx.patches()[pi];
        Vec3 sp{}, sv{};
        for (label i = 0; i < pt.size; ++i) {
            const label f = pt.start + i, b = f - m.nInternalFaces;
            const Vec3 Sf = m.Sf[f];
            if (moment) {
                const Vec3 dx = m.Cf[f] - o.centre;
                sp += o.rhoInf * cross(dx, Sf) * pb[b];
                sv += o.rhoInf * cross(dx, dot(devReff[b], Sf));
            } else {
                sp += Sf * pb[b];
                sv += dot(devReff[b], Sf);
            }
        }
        scalar r[6] = {sp.x, sp.y, sp.z, sv.x, sv.y, sv.z};
        parallel::sum(r, 6);
        pressure += Vec3{r[0], r[1], r[2]};
        viscous += Vec3{r[3], r[4], r[5]};
    }
    const scalar value = dot(pressure + viscous, o.direction);
    o.J = moment ? value * o.invDenom : value / o.denom;
    if (!updateDerivatives) return;
    o.dJdp.assign(nb, Vec3{});
    o.dJdv.assign(nb, Vec3{});
    o.dJdvt.assign(nb, Vec3{});
    o.dJdvn.assign(nb, 0);
    o.dSdbMult.assign(nb, Vec3{});
    o.dxdbDirectMult.assign(nb, Vec3{});
    const Vec3& d = o.direction;
    for (label pi : o.patches) {
        const auto& pt = ctx.patches()[pi];
        for (label i = 0; i < pt.size; ++i) {
            const label f = pt.start + i, b = f - m.nInternalFaces;
            if (moment) {
                const Vec3 dx = m.Cf[f] - o.centre;
                const Vec3 a = cross(d, dx);
                o.dJdp[b] = a * o.invDenom * o.rhoInf;
                o.dSdbMult[b] = (o.rhoInf * dot(a, devReff[b]) + o.rhoInf * a * pb[b]) * o.invDenom;
                const Vec3 nf = unitNormal(m, f);
                const Vec3 force = o.rhoInf * (pb[b] * nf + dot(devReff[b], nf));
                o.dxdbDirectMult[b] = cross(force, d) * o.invDenom * o.rhoInf;
            } else {
                o.dJdp[b] = d / o.denom;
                o.dSdbMult[b] = (dot(d, devReff[b]) + d * pb[b]) / o.denom;
            }
        }
    }
    // dJ/dnut = -((devTwoSymm(grad U) & d) & n)/denom (force),
    // -rhoInf ((dx ^ (devTwoSymm(grad U) & n)) & d)/denom (moment).
    o.dJdnut.clear();
    if (sst_) {
        o.dJdnut.assign(nb, 0);
        const std::vector<Tensor> gU = sstPatchGradU();
        for (label pi : o.patches) {
            const auto& pt = ctx.patches()[pi];
            for (label i = 0; i < pt.size; ++i) {
                const label f = pt.start + i, b = f - m.nInternalFaces;
                const Tensor& g = gU[b];
                const Vec3 nf = unitNormal(m, f);
                // devTwoSymm(g) = g + g^T - (2/3) tr(g) I.
                const scalar tr3 = scalar(2) / 3 * (g.xx + g.yy + g.zz);
                const SymmTensor D{2 * g.xx - tr3, g.xy + g.yx, g.xz + g.zx,
                                   2 * g.yy - tr3, g.yz + g.zy, 2 * g.zz - tr3};
                if (moment) {
                    const Vec3 dx = m.Cf[f] - o.centre;
                    o.dJdnut[b] = -o.rhoInf * dot(cross(dx, dot(nf, D)), d) * o.invDenom;
                } else {
                    o.dJdnut[b] = -dot(dot(d, D), nf) / o.denom;
                }
            }
        }
    }
}

// The objectives after a primal solve: J from the instantaneous fields
// (objective::J uses pInst/UInst), the boundary derivatives from the mean
// fields when averaging has run (vars.U(), p()), which stay in place for
// the adjoint and the sensitivities.
void AdjointOptimisationSolver::meanObjectives() {
    if (!useMean()) {
        computeObjectives(true);
        return;
    }
    swapMean(false);
    computeObjectives(false);
    std::vector<std::pair<scalar, std::vector<scalar>>> inst;
    for (const Objective& o : objectives_) inst.emplace_back(o.J, o.patchValues);
    swapMean(true);
    computeObjectives(true);
    for (std::size_t i = 0; i < objectives_.size(); ++i) {
        objectives_[i].J = inst[i].first;
        objectives_[i].patchValues = inst[i].second;
    }
}

void AdjointOptimisationSolver::writeObjectiveInstant(double t) const {
    if (!parallel::master()) return;
    const int prec = logPrecision();
    for (const Objective& o : objectives_) {
        const std::string path = objectiveDir_ + "/" + o.name + "Instant" + adjointName_;
        std::ofstream f(path, std::ios::app);
        // v2412 pads the time (right-aligned) to precision + 6.
        if (v2412Layout_) f << std::setw(prec + 6);
        f << fmtG(t, prec) << "\t" << fmtG(o.J, prec) << "\n";
    }
}

void AdjointOptimisationSolver::writeObjectiveFile(double t) const {
    if (!parallel::master()) return;
    const int prec = logPrecision();
    const int width = prec + 5;
    // objective::writeMeanValue: <name>Mean<solver>, "time<tab>JMean".
    if (mean_.average)
        for (const Objective& o : objectives_) {
            std::ofstream f(objectiveDir_ + "/" + o.name + "Mean" + adjointName_, std::ios::app);
            f << fmtG(t, prec) << "\t" << fmtG(o.JMean, prec) << "\n";
        }
    if (v2412Layout_) {
        writeObjectiveFileV2412(t);
        return;
    }
    for (const Objective& o : objectives_) {
        const std::string path = objectiveDir_ + "/" + o.name + adjointName_;
        // One file per run: the header once, then a row per optimisation cycle.
        std::ofstream f(path, objectiveFileStarted_ ? std::ios::app : std::ios::trunc);
        if (o.type == "partialVolume") {  // objectivePartialVolume::write
            const int w = prec + 6;
            if (!objectiveFileStarted_)
                f << std::setw(4) << "#" << " " << std::setw(w) << "(V - VInit)/VInit" << " " << std::setw(w)
                  << "VInit" << "\n";
            f << std::setw(4) << fmtG(t, prec) << " " << std::setw(w) << fmtG(o.J, prec) << " " << std::setw(w)
              << fmtG(o.initVol, prec) << "\n";
            continue;
        }
        if (o.type != "PtLosses") {  // objective::write
            f << fmtG(t, prec) << "\t" << fmtG(o.J, prec) << "\n";
            continue;
        }
        if (!objectiveFileStarted_) {
            f << std::setw(4) << "#" << " " << std::setw(width) << "ptLosses" << " ";
            for (label p : o.patches) f << std::setw(width) << ctx_->patches()[p].name << " ";
            f << "\n";
        }
        f << std::setw(4) << fmtG(t, prec) << " " << std::setw(width) << fmtG(o.J, prec) << " ";
        for (scalar v : o.patchValues) f << std::setw(width) << fmtG(v, prec) << " ";
        f << "\n";
    }
    objectiveFileStarted_ = true;
}

// v2412 objective::write: every column left-aligned; "#", "J", "JCycle"
// (weight * J, or JMean when averaging) and the objective's own columns.
// v2412 simple::postLoop: an empty line ends the primal solve's block in
// the instantaneous files of the objectives that use it.
void AdjointOptimisationSolver::writeInstantSeparatorV2412(label primal) const {
    if (!v2412Layout_ || !parallel::master()) return;
    for (label k = 0; k < nAdjointSolvers(); ++k) {
        const AdjointState& st = adjointStates_[static_cast<std::size_t>(k)];
        const bool active = k == activeAdjoint_;
        if ((active ? adjointPrimal_ : st.primal) != primal) continue;
        const std::string& sname = active ? adjointName_ : st.name;
        for (const Objective& o : active ? objectives_ : st.objectives) {
            const std::string path = objectiveDir_ + "/" + o.name + "Instant" + sname;
            if (std::filesystem::exists(path)) std::ofstream(path, std::ios::app) << "\n";
        }
    }
}

void AdjointOptimisationSolver::writeObjectiveFileV2412(double t) const {
    const int prec = logPrecision();
    const int width0 = prec + 5;
    for (const Objective& o : objectives_) {
        const std::string path = objectiveDir_ + "/" + o.name + adjointName_;
        std::ofstream f(path, objectiveFileStarted_ ? std::ios::app : std::ios::trunc);
        f.setf(std::ios_base::left);
        const bool losses = o.type == "PtLosses";
        const bool partition = o.type == "flowRatePartition";
        int width = width0;
        if (partition)
            for (label p : o.patches) width = std::max(width, static_cast<int>(ctx_->patches()[p].name.size() + 5));
        if (!objectiveFileStarted_) {
            if (o.hasTarget)
                f << std::setw(width) << "#target" << " " << std::setw(width) << fmtG(o.target, prec) << "\n";
            if (o.hasTargetLeft)
                f << std::setw(width) << "#targetLeft" << " " << std::setw(width) << fmtG(o.targetLeft, prec) << "\n";
            if (o.normalise)
                f << std::setw(width) << "#normFactor " << " " << std::setw(width) << fmtG(o.normFactor, prec) << "\n";
            if (partition) {  // objectiveFlowRatePartition::addHeaderInfo
                f << std::setw(width) << "#inletFlowRate" << " " << std::setw(width) << fmtG(-o.inletFlowRate, prec)
                  << "\n";
                for (std::size_t k = 0; k < o.patches.size(); ++k)
                    f << std::setw(width) << "#" + ctx_->patches()[o.patches[k]].name + "Tar" << " " << std::setw(width)
                      << fmtG(o.targetFractions[k], prec) << "\n";
            }
            if (o.type == "partialVolume")
                f << std::setw(4) << "#" << " " << std::setw(width) << "VInit" << " " << std::setw(width)
                  << fmtG(o.initVol, prec) << "\n";
            f << std::setw(4) << "#" << " " << std::setw(width) << "J" << " " << std::setw(width) << "JCycle" << " ";
            if (o.hasTargetLeft) f << std::setw(width) << "JCycleLeft" << " ";
            if (losses)
                for (label p : o.patches) f << std::setw(width) << ctx_->patches()[p].name << " ";
            if (o.type == "uniformityCellZone")
                for (const std::string& z : o.zoneNames)
                    for (const char* c : {"-UMean", "-UVar", "-UStd", "-Vol"}) f << std::setw(width) << z + c << " ";
            if (o.percentage) f << std::setw(width) << "TargetVolume" << " ";
            for (label p : o.patches) {
                const std::string& pn = ctx_->patches()[p].name;
                if (o.type == "flowRate") f << std::setw(width) << pn + "FlowRate" << " ";
                if (partition) f << std::setw(width) << pn + "Ratio" << " ";
                if (o.type == "uniformityPatch")
                    for (const char* c : {"-UMean", "-UVar", "-UStd"}) f << std::setw(width) << pn + c << " ";
            }
            f << "\n";
        }
        const scalar jCycle = o.weight * JCycle(o);
        f << std::setw(4) << fmtG(t, prec) << " " << std::setw(width) << fmtG(o.J, prec) << " " << std::setw(width)
          << fmtG(jCycle, prec) << " ";
        if (o.hasTargetLeft) f << std::setw(width) << fmtG(o.weight * JCycle(o, true), prec) << " ";
        if (losses)
            for (scalar v : o.patchValues) f << std::setw(width) << fmtG(v, prec) << " ";
        for (std::size_t z = 0; z < (o.type == "uniformityCellZone" ? o.zoneNames.size() : 0); ++z)
            for (scalar v : {mag(o.zoneUMean[z]), o.zoneUVar[z], std::sqrt(o.zoneUVar[z]), o.zoneVol[z]})
                f << std::setw(width) << fmtG(v, prec) << " ";
        if (o.percentage) f << std::setw(width) << fmtG(o.percentage->value(time_->value()), prec) << " ";
        if (o.type == "flowRate" || partition)
            for (scalar v : o.patchValues) f << std::setw(width) << fmtG(v, prec) << " ";
        for (std::size_t k = 0; k < (o.type == "uniformityPatch" ? o.patches.size() : 0); ++k)
            for (scalar v : {mag(o.zoneUMean[k]), o.zoneUVar[k], std::sqrt(o.zoneUVar[k])})
                f << std::setw(width) << fmtG(v, prec) << " ";
        f << "\n";
    }
    if (objectives_.size() > 1 && parallel::master()) {
        // objectiveManager::writeObjectives: weightedObjective<solver>, the
        // weighted sum and each objective's JCycle (right-aligned).
        std::ofstream f(objectiveDir_ + "/weightedObjective" + adjointName_,
                        objectiveFileStarted_ ? std::ios::app : std::ios::trunc);
        if (!objectiveFileStarted_) {
            f << std::setw(4) << "#" << " " << std::setw(width0) << "weightedObjective" << " ";
            for (const Objective& o : objectives_) f << std::setw(width0) << o.name << " ";
            f << "\n";
        }
        scalar total = 0;
        for (const Objective& o : objectives_) total += o.weight * JCycle(o);
        f << std::setw(4) << fmtG(t, prec) << " " << std::setw(width0) << fmtG(total, prec) << " ";
        for (const Objective& o : objectives_) f << std::setw(width0) << fmtG(o.weight * JCycle(o), prec) << " ";
        f << "\n";
    }
    objectiveFileStarted_ = true;
}

bool AdjointOptimisationSolver::criteriaSatisfied(const io::Dictionary* rc) const {
    if (!rc || residuals_.empty()) return false;
    bool checked = false, achieved = true;
    for (const auto& [field, res] : residuals_) {
        const io::Entry* e = rc->findEntry(field);
        if (!e || !e->isStream()) continue;
        checked = true;
        achieved = achieved && res < rc->get<scalar>(field);
    }
    return checked && achieved;
}

// ---- the adjoint flow ------------------------------------------------------------

namespace {
void negate(label n, const scalar* a, scalar* b) {
    parallel_for(n, VELA_LAMBDA(label f) { b[f] = -a[f]; });
}

// ATC = limiter * (grad(U) & Ua).
void atcKernel(label n, const Tensor* g, const Vec3* Ua, const scalar* lim, Vec3* out) {
    parallel_for(n, VELA_LAMBDA(label c) { out[c] = dot(g[c], Ua[c]) * lim[c]; });
}

void devStressKernel(label n, const scalar* nu, const Tensor* g, Tensor* t) {
    parallel_for(n, VELA_LAMBDA(label i) { t[i] = nuDevT(nu[i], g[i]); });
}
}  // namespace

fv::fvVectorMatrix AdjointOptimisationSolver::adjointMomentum() {
    fv::volVectorField& Ua = *Ua_;
    const fv::FvContext& ctx = *ctx_;
    const label nc = ctx.nCells();
    fv::surfaceScalarField negPhi(ctx, "(-phi)");
    negate(ctx.nFaces(), phi_->values().data(), negPhi.values().data());
    const fv::DivScheme ds = schemes_.div("div(-" + primalName(phip_->name()) + "," + Ua.name() + ")");
    const fv::GradScheme gUa = schemes_.grad("grad(" + Ua.name() + ")");
    const fv::GradScheme dg = ds.interp.gradName.empty() ? gUa : schemes_.grad(ds.interp.gradName);
    fv::fvVectorMatrix M = fv::fvm::div(negPhi, Ua, ds, dg);

    // adjointLaminar::divDevReff: -laplacian(nuEff, Ua) - div(nuEff*dev(T(grad(Ua)))).
    {
        const fv::volScalarField& nuEff = turbulence_->nuEff();
        const auto gradUa = fv::fvc::grad(Ua, gUa);
        fv::volTensorField tau(ctx, "(nuEff*dev(T(grad(Ua))))", fv::volTensorField::Unset{}, "calculated");
        devStressKernel(nc, nuEff.internal().data(), gradUa.internal().data(), tau.internal().data());
        devStressKernel(ctx.view().nActiveBoundaryFaces, nuEff.boundary().data(), gradUa.boundary().data(),
                        tau.boundary().data());
        auto divTau = fv::fvc::div(tau);
        M -= fv::fvm::laplacian(nuEff, Ua, schemes_.laplacian("laplacian(nuEff," + Ua.name() + ")"), gUa);
        M.addSource(divTau.internal(), 1);
    }
    // adjointSpalartAllmaras::adjointMeanFlowSource (after the boundary
    // coefficients were updated with the previous boundary source).
    if (sa_) M.addSource(saMeanFlowSource(), -1);
    if (sst_) M.addSource(sstMeanFlowSource(), -1);
    // == fvOptions(Ua) (the topology optimisation's Brinkman sink).
    if (topO_) fvOptions_->addSup(M);
    // adjointWallVelocity::manipulateMatrix (nutUSpaldingWallFunction walls).
    if (sa_) saWallFunctionMomentumSource(M);
    // adjointOutletVelocityFlux::manipulateMatrix.
    outletFluxMomentumSource(M);

    // Volume-based objectives: matrix += weight*dJdv (objectiveManager::addSource).
    for (const Objective& o : objectives_) {
        if (o.dJdvCell.empty()) continue;
        Array<Vec3> src(nc);
        mem::synchronize();
        for (label c = 0; c < nc; ++c) src.data()[c] = o.weight * o.dJdvCell[c];
        M.addSource(src, -1);
    }
    // ATC (standard): + fvm::Su(limiter*(grad(U) & Ua)).
    if (atcModel_ == "standard") {
        const auto gradU = fv::fvc::grad(*U_, schemes_.grad("gradUATC"));
        Array<Vec3> atc(nc);
        atcKernel(nc, gradU.internal().data(), Ua.internal().data(), atcLimiter_.data(), atc.data());
        M.addSource(atc, -1);
    }
    const double r = fv::relaxFactor(case_.fvSolution(), "equations", Ua.name(), false);
    if (r > 0) M.relax(static_cast<scalar>(r));
    fvOptions_->constrain(M);
    return M;
}

// FvMesh::movePoints + FvContext::meshMoved; decomposed runs pass the
// processor couplings of the moved mesh.
void AdjointOptimisationSolver::moveDecomposable(const PolyMesh& pm, const std::vector<Vec3>& oldPoints) {
    if (decomposedCouplings_) {
        std::shared_ptr<const parallel::AmiHalo> amiHalo;
        label haloOffset = 0;
        const Couplings cp = decomposedCouplings_(pm, &amiHalo, &haloOffset);
        mesh_->movePoints(pm, oldPoints, true, &cp);
        ctx_->meshMoved(amiHalo);
    } else {
        mesh_->movePoints(pm, oldPoints);
        ctx_->meshMoved();
    }
}

void AdjointOptimisationSolver::adjointIterate() {
    clearSolverRecords();
    paPrevIter_ = pa_->internal().clone();
    paPrevIterBoundary_ = pa_->boundary().clone();
    fv::fvVectorMatrix M = adjointMomentum();
    std::swap(U_, Ua_);
    std::swap(p_, pa_);
    std::swap(phi_, phia_);
    std::swap(pPrevIter_, paPrevIter_);
    std::swap(pPrevIterBoundary_, paPrevIterBoundary_);
    std::swap(cumulativeContErr_, adjointContErr_);
    const auto restore = [this] {
        std::swap(U_, Ua_);
        std::swap(p_, pa_);
        std::swap(phi_, phia_);
        std::swap(pPrevIter_, paPrevIter_);
        std::swap(pPrevIterBoundary_, paPrevIterBoundary_);
        std::swap(cumulativeContErr_, adjointContErr_);
    };
    try {
        // adjointSimple: the adjoint solver's own solutionControls.
        static const io::Dictionary none;
        const io::Dictionary& d = adjointControls_ ? *adjointControls_ : none;
        if (d.getOrDefault<bool>("momentumPredictor", true)) solveMomentum(M, false);
        PressureCorrectorOptions o;
        o.consistent = d.getOrDefault<bool>("consistent", false);
        o.nNonOrthCorr = d.getOrDefault<label>("nNonOrthogonalCorrectors", 0);
        correctPressure(M, o);
    } catch (...) {
        restore();
        throw;
    }
    restore();
    // adjointSimple ends with pa.correctBoundaryConditions(): the outlet
    // condition is updated again with the corrected Ua.
    pa_->correctBoundaryConditions();
    if (sa_) saCorrect();
    if (sst_) sstCorrect();
}

// ---- primal averaging ------------------------------------------------------------------

namespace {
// The turbulence fields that RASModelVariables averages (TMVar1, nut).
fv::volScalarField* turbulenceMeanField(const models::IncompressibleMomentumTransport& t, const char* name) {
    return const_cast<fv::volScalarField*>(t.findField(name));
}
}  // namespace

// ATCModel::createLimiter / computeLimiter: 1, zero on the cells of the
// zeroATCcells mask (faceCells: next to the zeroATCPatchTypes patches;
// pointCells: using one of their points), then nSmooth passes of a localMin
// face interpolation and fvc::average. The zeroGradient limiter keeps the
// boundary values of the first correction (fvc::average copies the surface
// field's boundary values), returned in *boundary when asked.
std::vector<scalar> AdjointOptimisationSolver::computeAtcLimiter(const io::Dictionary& atc,
                                                                 std::vector<scalar>* boundary) {
    const std::string maskType = atc.getOrDefault<std::string>("maskType", "faceCells");
    if (maskType != "faceCells" && maskType != "pointCells")
        io::refuse("maskType", "ATC maskType " + maskType + " (faceCells and pointCells are supported)");
    if (atc.findEntry("zeroATCZones")) io::refuse("zeroATCZones", "ATC zones");
    const label nc = ctx_->nCells();
    const label nSmooth = atc.getOrDefault<label>("nSmooth", 0);
    std::vector<scalar> lim(static_cast<std::size_t>(nc), 1);
    std::vector<std::string> types;
    if (atc.findEntry("zeroATCPatchTypes")) types = atc.get<std::vector<std::string>>("zeroATCPatchTypes");
    const FvMeshView m = ctx_->view().m;
    mem::synchronize();
    if (maskType == "faceCells") {
        label n = 0;
        for (const auto& p : ctx_->patches())
            for (const std::string& t : types)
                if (p.type == t)
                    for (label i = 0; i < p.size; ++i) {
                        lim[m.owner[p.start + i]] = 0;
                        ++n;
                    }
        log_ << "Setting limiter on " << parallel::sum(static_cast<long long>(n)) << " cells\n\n";
    } else {
        const PolyMesh& pm = *polyMesh_;
        std::vector<char> pointMasked(pm.points.size(), 0);
        for (const auto& p : pm.patches)
            if (std::find(types.begin(), types.end(), p.type) != types.end())
                for (label f = p.start; f < p.start + p.size; ++f)
                    for (label k = 0; k < pm.faceSize(f); ++k) pointMasked[pm.face(f)[k]] = 1;
        std::vector<char> zeroed(static_cast<std::size_t>(nc), 0);
        for (label f = 0; f < pm.nFaces(); ++f) {
            bool any = false;
            for (label k = 0; k < pm.faceSize(f) && !any; ++k) any = pointMasked[pm.face(f)[k]];
            if (!any) continue;
            zeroed[pm.owner[f]] = 1;
            if (f < pm.nInternalFaces()) zeroed[pm.neighbour[f]] = 1;
        }
        label n = 0;
        for (label c = 0; c < nc; ++c)
            if (zeroed[c]) {
                lim[c] = 0;
                ++n;
            }
        log_ << "Zeroing ATC on " << parallel::sum(static_cast<long long>(n)) << " cells\n\n";
    }
    const label nIF = m.nInternalFaces, nB = ctx_->view().nBoundaryFaces;
    std::vector<scalar> lb(static_cast<std::size_t>(nB), 0);
    for (label b = 0; b < nB; ++b) lb[b] = lim[m.owner[nIF + b]];
    if (nSmooth > 0) {
        for (label f = 0; f < nIF; ++f)
            if (m.neighbour[f] >= nc) io::refuse("nSmooth", "ATC limiter smoothing across coupled patches");
        std::vector<scalar> num(static_cast<std::size_t>(nc)), den(static_cast<std::size_t>(nc));
        for (label it = 0; it < nSmooth; ++it) {
            std::fill(num.begin(), num.end(), 0);
            std::fill(den.begin(), den.end(), 0);
            for (label f = 0; f < nIF; ++f) {
                const label o = m.owner[f], nb = m.neighbour[f];
                const scalar v = m.magSf[f] * std::min(lim[o], lim[nb]);
                num[o] += v;
                num[nb] += v;
                den[o] += m.magSf[f];
                den[nb] += m.magSf[f];
            }
            for (const auto& p : ctx_->patches()) {
                if (p.type == "empty") continue;
                for (label i = 0; i < p.size; ++i) {
                    const label f = p.start + i;
                    num[m.owner[f]] += m.magSf[f] * lb[f - nIF];
                    den[m.owner[f]] += m.magSf[f];
                }
            }
            for (label c = 0; c < nc; ++c) lim[c] = num[c] / den[c];
        }
    }
    if (boundary) *boundary = std::move(lb);
    return lim;
}

// SIMPLEControl::checkMeanSolution: a primal solve that converged before
// averaging started uses the instantaneous fields.
// iter is the solver control's count at the convergence check (one more
// than the iterations done).
void AdjointOptimisationSolver::warnEarlyConvergence(label iter) {
    if (mean_.average && iter < mean_.startIter)
        log_ << "\n--> FOAM Warning : Solver " << primalName_
             << " converged before averaging started\n\tUsing instantaneous fields ...\n\n";
}

// incompressibleVars::resetMeanFields (start of every primal solve).
void AdjointOptimisationSolver::resetMean() {
    if (!mean_.average) return;
    swapMean(false);
    log_ << "Reseting mean fields to zero\n";
    log_ << "Reseting mean turbulent fields to zero\n";
    mem::synchronize();
    mean_.U.assign(U_->internal().size() + U_->boundary().size(), Vec3{});
    mean_.p.assign(p_->internal().size() + p_->boundary().size(), 0);
    mean_.phi.assign(phi_->values().size(), 0);
    const fv::volScalarField* nt = turbulenceMeanField(*turbulence_, "nuTilda");
    const fv::volScalarField* nu = turbulenceMeanField(*turbulence_, "nut");
    mean_.nuTilda.assign(nt ? nt->internal().size() + nt->boundary().size() : 0, 0);
    mean_.nut.assign(nu ? nu->internal().size() + nu->boundary().size() : 0, 0);
    mean_.averageIter = 0;
    mean_.iter = 0;
}

// incompressibleVars::computeMeanFields after a primal iteration (iteration
// counted from 1 in the solve; averaging from averaging/startIter on).
void AdjointOptimisationSolver::accumulateMean() {
    if (!mean_.average || mean_.iter < mean_.startIter) return;
    log_ << "Averaging fields\n";
    const scalar avIter = static_cast<scalar>(mean_.averageIter);
    const scalar oneOverItP1 = scalar(1.) / (avIter + 1);
    const scalar mult = avIter * oneOverItP1;
    mem::synchronize();
    const auto acc = [&](auto& meanv, const auto* in, const auto* bn, std::size_t ni) {
        for (std::size_t i = 0; i < meanv.size(); ++i) {
            const auto v = i < ni ? in[i] : bn[i - ni];
            meanv[i] = meanv[i] * mult + v * oneOverItP1;
        }
    };
    acc(mean_.U, U_->internal().data(), U_->boundary().data(), U_->internal().size());
    acc(mean_.p, p_->internal().data(), p_->boundary().data(), p_->internal().size());
    acc(mean_.phi, phi_->values().data(), phi_->values().data(), phi_->values().size());
    if (const fv::volScalarField* f = turbulenceMeanField(*turbulence_, "nuTilda"); f && !mean_.nuTilda.empty())
        acc(mean_.nuTilda, f->internal().data(), f->boundary().data(), f->internal().size());
    if (const fv::volScalarField* f = turbulenceMeanField(*turbulence_, "nut"); f && !mean_.nut.empty())
        acc(mean_.nut, f->internal().data(), f->boundary().data(), f->internal().size());
    ++mean_.averageIter;
}

// The mean fields in place of the instantaneous ones (vars.U(), p(), phi(),
// TMVar1(), nutRef() once averaging has run), or back.
void AdjointOptimisationSolver::swapMean(bool toMean) {
    if (toMean == mean_.swapped) return;
    if (toMean && !useMean()) return;
    mem::synchronize();
    {
        // fvSolution's cache holds the instantaneous fields' gradients only.
        auto& cache = ctx_->registry().gradCache();
        for (const std::string& n : {U_->name(), p_->name(), std::string("nuTilda"), std::string("nut")}) {
            const std::string key = "grad(" + n + ")";
            const auto it = cache.find(key);
            if (toMean) {
                if (it != cache.end()) instGradCache_[key] = it->second;
            }
            if (it != cache.end()) cache.erase(it);
            if (!toMean) {
                const auto st = instGradCache_.find(key);
                if (st != instGradCache_.end()) cache[key] = st->second;
            }
        }
        if (!toMean) instGradCache_.clear();
    }
    const auto swapIn = [&](auto& meanv, auto& stash, auto* in, auto* bn, std::size_t ni) {
        if (meanv.empty()) return;
        if (toMean) {
            stash.resize(meanv.size());
            for (std::size_t i = 0; i < meanv.size(); ++i) stash[i] = i < ni ? in[i] : bn[i - ni];
        }
        const auto& src = toMean ? meanv : stash;
        for (std::size_t i = 0; i < src.size(); ++i) (i < ni ? in[i] : bn[i - ni]) = src[i];
    };
    swapIn(mean_.U, mean_.Ust, U_->internal().data(), U_->boundary().data(), U_->internal().size());
    swapIn(mean_.p, mean_.pst, p_->internal().data(), p_->boundary().data(), p_->internal().size());
    swapIn(mean_.phi, mean_.phist, phi_->values().data(), phi_->values().data(), phi_->values().size());
    fv::volScalarField* nt = turbulenceMeanField(*turbulence_, "nuTilda");
    fv::volScalarField* nu = turbulenceMeanField(*turbulence_, "nut");
    if (nt) swapIn(mean_.nuTilda, mean_.nuTildast, nt->internal().data(), nt->boundary().data(), nt->internal().size());
    if (nu) swapIn(mean_.nut, mean_.nutst, nu->internal().data(), nu->boundary().data(), nu->internal().size());
    U_->updateGhosts();
    p_->updateGhosts();
    if (nt) nt->updateGhosts();
    if (nu) nu->updateGhosts();
    // nuEff = nu + nutRef() (the adjoint models' nuEff).
    if (auto* ev = dynamic_cast<models::EddyViscosity*>(turbulence_.get())) ev->updateNuEff();
    mean_.swapped = toMean;
}

// Writes the fields with the instantaneous primal values, plus the mean
// fields (<name>Mean, AUTO_WRITE copies of the instantaneous ones) when
// averaging is on.
void AdjointOptimisationSolver::writeAll() {
    const bool was = mean_.swapped;
    meanWriteData_.clear();
    if (mean_.average && !mean_.U.empty()) {
        // The mean values in the fields' own written form.
        const bool any = mean_.averageIter > 0;
        if (any) {
            swapMean(false);
            swapMean(true);
        } else {
            // Before averaging the mean fields are zero (resetMeanFields).
            swapMean(false);
        }
        std::vector<io::FieldData> all = collectFieldData(false);
        const std::set<std::string> names{U_->name(), p_->name(), phi_->name(), "nuTilda", "nut"};
        for (io::FieldData& d : all)
            if (names.count(d.name)) {
                if (!any) {
                    std::fill(d.internal.begin(), d.internal.end(), 0.0);
                    for (auto& pf : d.patches) std::fill(pf.value.begin(), pf.value.end(), 0.0);
                }
                d.name += "Mean";
                meanWriteData_.push_back(std::move(d));
            }
    }
    swapMean(false);
    writeFields();
    if (v2412Layout_) writeUniformV2412();
    meanWriteData_.clear();
    swapMean(was);
}

// ---- run -------------------------------------------------------------------------------

// computeSensitivities (v1912 utility): for each adjoint solver,
// objectiveManager::updateAndWrite (objective file row and
// <time>/uniform/objectiveDict<name>), then the sensitivities, all at the
// start time.
int AdjointOptimisationSolver::runSensitivitiesOnly() {
    objectiveDir_ = case_.dir() + "/optimisation/objective/" + startTimeName_;
    if (parallel::master()) std::filesystem::create_directories(objectiveDir_);
    for (label k = 0; k < nAdjointSolvers(); ++k) {
        activateAdjoint(k);
        computeObjectives(true);
        scalar total = 0;
        for (const Objective& o : objectives_) {
            log_ << o.type << " : " << num(o.J) << "\n";
            total += o.weight * o.J;
        }
        log_ << "Objective function manager\n    Weighted Lagrangian  : " << num(total) << "\n\n";
        writeObjectiveFile(time_->value());
        writeObjectiveMeanValues();
        computeSensitivities();
    }
    activateAdjoint(0);
    logExecutionTime();
    reportNotices(true);
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

// objective::writeMeanValue: JMean (0 unless averaged) in
// <time>/uniform/objectiveDict<objective name>.
// v2412 <time>/uniform/solvers/<solver> (simple/adjointSimple::writeData:
// averageIter, and an adjoint solver's design-variable sensitivities once
// computed) and <time>/uniform/objectives/<adjoint>/<adjoint>_<objective>
// (objective::writeData), written with every time directory.
// computeSensitivities false: v2412 keeps an empty sensitivities list,
// written with the solver's dictionary.
void AdjointOptimisationSolver::markNoSensitivities(label k) {
    const auto i = static_cast<std::size_t>(k);
    if (i >= v2412Derivatives_.size()) return;
    v2412Derivatives_[i].clear();
    v2412DerivativesSet_[i] = 1;
}

void AdjointOptimisationSolver::writeUniformV2412(bool solverDictsOnly) const {
    if (!solverDictsOnly) writeShapeUniformV2412();
    if (!parallel::master()) return;
    const std::string tn = time_->timeName();
    const std::string base = case_.dataDir() + "/" + tn + "/uniform";
    io::WriteOptions o = case_.control().writeOptions();
    const auto entry = [](const std::string& key) {
        std::string k = key;
        k.resize(std::max<std::size_t>(16, key.size() + 1), ' ');
        return k;
    };
    const auto num = [&](double v) {
        std::string out;
        io::appendScalar(out, v, o.precision);
        return out;
    };
    std::filesystem::create_directories(base + "/solvers");
    for (label pi = 0; pi < (solverDictsOnly ? 0 : nPrimalSolvers()); ++pi) {
        const std::string name = primalStates_.empty() || pi == activePrimal_ ? primalName_ : primalStates_[pi].name;
        const label avg = pi < static_cast<label>(primalAverageIter_.size()) ? primalAverageIter_[pi] : 0;
        io::writeFileContents(base + "/solvers/" + name,
                              io::fileHeader("simple", tn + "/uniform/solvers", name, o) + entry("averageIter") +
                                  std::to_string(avg) + ";\n" + io::fileFooter(),
                              o.compress);
    }
    for (label k = 0; k < nAdjointSolvers(); ++k) {
        const AdjointState& st = adjointStates_[static_cast<std::size_t>(k)];
        const std::string& sname = k == activeAdjoint_ ? adjointName_ : st.name;
        const bool isNull = k == activeAdjoint_ ? isNullAdjoint_ : st.isNull;
        std::string body = isNull ? std::string() : entry("averageIter") + "0;\n";
        if (k < static_cast<label>(v2412DerivativesSet_.size()) && v2412DerivativesSet_[k]) {
            const std::vector<scalar>& dv = v2412Derivatives_[static_cast<std::size_t>(k)];
            body += entry("sensitivities") + v2412ScalarList(dv, o, false) + ";\n";
        }
        io::writeFileContents(base + "/solvers/" + sname,
                              io::fileHeader(isNull ? "null" : "adjointSimple", tn + "/uniform/solvers", sname, o) +
                                  body + io::fileFooter(),
                              o.compress);
        if (solverDictsOnly) continue;
        const std::vector<Objective>& objs = k == activeAdjoint_ ? objectives_ : st.objectives;
        const std::string odir = base + "/objectives/" + sname;
        std::filesystem::create_directories(odir);
        for (const Objective& obj : objs) {
            const std::string name = sname + "_" + obj.name;
            std::string b;
            if (obj.type == "partialVolume") b += entry("initialVolume") + num(obj.initVol) + ";\n";
            b += entry("JMean") + num(obj.JMean) + ";\n";
            if (obj.hasNormFactor) b += entry("normFactor") + num(obj.normFactor) + ";\n";
            b += entry("weight") + num(obj.weight) + ";\n";
            io::writeFileContents(
                odir + "/" + name,
                io::fileHeader(obj.type, tn + "/uniform/objectives/" + sname, name, o) + b + io::fileFooter(),
                o.compress);
        }
    }
}

// v2412 shape optimisation state with every time directory: the update
// method (updateMethod::writeData), the design variables (the control
// points, volumetricBSplinesDesignVariables) and each morphing box's control
// points; the mesh points once the mesh has moved.
std::string v2412ScalarList(const std::vector<scalar>& v, const io::WriteOptions& o, bool uniformAllowed) {
    bool uniform = uniformAllowed && !v.empty();
    for (scalar x : v) uniform = uniform && x == v.front();
    std::string out;
    if (uniformAllowed && (v.empty() || uniform)) {
        out = "uniform ";
        io::appendScalar(out, v.empty() ? 0.0 : static_cast<double>(v.front()), o.precision);
        return out;
    }
    if (v.empty()) return "nonuniform List<scalar> 0()";
    if (!o.binary && v.size() <= 10) {
        // UList::writeList: short ASCII lists on one line.
        out = "nonuniform List<scalar> " + std::to_string(v.size()) + "(";
        for (std::size_t i = 0; i < v.size(); ++i) {
            if (i) out += " ";
            io::appendScalar(out, v[i], o.precision);
        }
        return out + ")";
    }
    out = "nonuniform List<scalar> \n" + std::to_string(v.size()) + "\n(";
    if (o.binary) {
        const std::vector<double> d(v.begin(), v.end());
        out.append(reinterpret_cast<const char*>(d.data()), d.size() * sizeof(double));
        return out + ")";
    }
    out += "\n";
    for (scalar x : v) {
        io::appendScalar(out, x, o.precision);
        out += "\n";
    }
    return out + ")\n";
}

namespace {
// NURBS3DVolume::writeData: <time>/uniform/volumetricBSplines/<box>cpsBsplines.
void writeBoxControlPointsV2412(const adjoint::VolBSplinesBox& box, const std::string& base, const std::string& tn,
                                const io::WriteOptions& o) {
    std::string cp = "controlPoints   nonuniform List<vector> \n" + std::to_string(box.nCPs()) + "\n(";
    if (o.binary) {
        std::vector<double> d;
        for (const Vec3& c : box.controlPoints()) d.insert(d.end(), {c.x, c.y, c.z});
        cp.append(reinterpret_cast<const char*>(d.data()), d.size() * sizeof(double));
        cp += ");\n";
    } else {
        cp += "\n";
        for (const Vec3& c : box.controlPoints()) {
            cp += "(";
            io::appendScalar(cp, c.x, o.precision);
            cp += " ";
            io::appendScalar(cp, c.y, o.precision);
            cp += " ";
            io::appendScalar(cp, c.z, o.precision);
            cp += ")\n";
        }
        cp += ")\n;\n";
    }
    const std::string name = box.name() + "cpsBsplines";
    std::filesystem::create_directories(base + "/volumetricBSplines");
    io::writeFileContents(
        base + "/volumetricBSplines/" + name,
        io::fileHeader("cartesian", tn + "/uniform/volumetricBSplines", name, o) + cp + io::fileFooter(), o.compress);
}
}  // namespace

void AdjointOptimisationSolver::writeShapeUniformV2412() const {
    if (topO_) {
        writeTopOUniform();
        return;
    }
    if (boxes_.empty()) return;
    const std::string tn = time_->timeName();
    io::WriteOptions o = case_.control().writeOptions();
    if (!steadyOpt_) {
        // Sensitivity runs: the morphing boxes' control points, and with
        // volumetricBSplines design variables their (unchanged) values.
        if (!parallel::master()) return;
        const std::string base = case_.dataDir() + "/" + tn + "/uniform";
        std::vector<scalar> dv;
        for (const auto& box : boxes_) {
            writeBoxControlPointsV2412(box, base, tn, o);
            for (const Vec3& c : box.controlPoints()) dv.insert(dv.end(), {c.x, c.y, c.z});
        }
        if (volBSplinesDesignVars_) {
            std::string k = "designVariables";
            k.resize(16, ' ');
            io::writeFileContents(
                base + "/volumetricBSplinesDesignVariables",
                io::fileHeader("volumetricBSplines", tn + "/uniform", "volumetricBSplinesDesignVariables", o) + k +
                    v2412ScalarList(dv, o) + ";\n" + io::fileFooter(),
                o.compress);
        }
        return;
    }
    if (meshMoved_) io::writePoints(polyMesh_->points, case_.dataDir() + "/" + tn + "/polyMesh", tn + "/polyMesh", o);
    if (!parallel::master()) return;
    const std::string base = case_.dataDir() + "/" + tn + "/uniform";
    std::filesystem::create_directories(base + "/volumetricBSplines");
    const auto entry = [](const std::string& key) {
        std::string k = key;
        k.resize(std::max<std::size_t>(16, key.size() + 1), ' ');
        return k;
    };
    const auto scalarList = [&](const std::vector<scalar>& v) { return v2412ScalarList(v, o); };
    label nCPs = 0;
    for (const auto& box : boxes_) nCPs += box.nCPs();
    std::vector<scalar> correction = correction_;
    if (correction.empty()) correction.assign(static_cast<std::size_t>(3 * nCPs), 0);
    std::string um;
    const std::size_t nVars = static_cast<std::size_t>(3 * nCPs);
    const auto orZero = [&](const std::vector<scalar>& v) { return v.empty() ? std::vector<scalar>(nVars, 0) : v; };
    const bool quasiNewton =
        updateMethod_ == "BFGS" || updateMethod_ == "DBFGS" || updateMethod_ == "SR1" || updateMethod_ == "SQP";
    if (quasiNewton) {
        // quasiNewton::writeData: the Hessian (or its inverse) by columns
        // over the active design variables, unit before the first update.
        const std::size_t na = activeDesignVars_.size();
        const bool have = hessianInvOld_.size() == na * na;
        for (std::size_t c = 0; c < na; ++c) {
            std::vector<scalar> col(na, 0);
            for (std::size_t r = 0; r < na; ++r) col[r] = have ? hessianInvOld_[r * na + c] : scalar(r == c);
            um += entry("Hessian" + std::to_string(c)) + scalarList(col) + ";\n";
        }
        um += entry("derivativesOld") + scalarList(orZero(derivativesOld_)) + ";\n";
        um += entry("correctionOld") + scalarList(orZero(correctionOld_)) + ";\n";
    }
    if (updateMethod_ == "conjugateGradient") {  // conjugateGradient::writeData
        um += entry("dxOld") + scalarList(dxOld_) + ";\n";
        um += entry("sOld") + scalarList(sOld_) + ";\n";
    }
    if (etaSet_) {
        um += entry("eta");
        io::appendScalar(um, eta_, o.precision);
        um += ";\n";
    }
    const label counter =
        quasiNewton || updateMethod_ == "LBFGS" || updateMethod_ == "conjugateGradient" ? bfgsCounter_ : 0;
    um += entry("counter") + std::to_string(counter) + ";\n" + entry("correction") + scalarList(correction) + ";\n";
    if (updateMethod_ == "SQP") {  // SQPBase::addToFile
        const label nConstraints = nConstraintValues();
        for (std::size_t c = 0; c < static_cast<std::size_t>(nConstraints); ++c)
            um += entry("constraintDerivativesOld" + std::to_string(c)) +
                  scalarList(c < constraintSensOld_.size() ? constraintSensOld_[c] : std::vector<scalar>()) + ";\n";
        um += entry("lamdas") + scalarList(lamdas_) + ";\n";
    }
    if (updateMethod_ == "ISQP") {  // ISQP::writeData (the whole dictionary)
        um = isqp_ ? isqp_->writeData(etaSet_, eta_, scalarList, [this](scalar v) { return num(v); })
                   : entry("counter") + "0;\n" + entry("correction") + scalarList(correction) + ";\n";
    }
    io::writeFileContents(base + "/updateMethodDict",
                          io::fileHeader(updateMethod_, tn + "/uniform", "updateMethodDict", o) + um + io::fileFooter(),
                          o.compress);
    std::vector<scalar> dv;
    for (const auto& box : boxes_) {
        for (const Vec3& c : box.controlPoints()) dv.insert(dv.end(), {c.x, c.y, c.z});
        writeBoxControlPointsV2412(box, base, tn, o);
    }
    std::string bounds;
    writeShapeBounds(bounds, o);
    io::writeFileContents(
        base + "/volumetricBSplinesDesignVariables",
        io::fileHeader("volumetricBSplines", tn + "/uniform", "volumetricBSplinesDesignVariables", o) +
            entry("designVariables") + scalarList(dv) + ";\n" + bounds + io::fileFooter(),
        o.compress);
}

void AdjointOptimisationSolver::writeObjectiveMeanValues() const {
    if (!parallel::master()) return;
    const std::string dir = case_.dataDir() + "/" + time_->timeName() + "/uniform";
    std::filesystem::create_directories(dir);
    io::WriteOptions o = case_.control().writeOptions();
    o.binary = false;
    for (const Objective& obj : objectives_) {
        const std::string name = "objectiveDict" + obj.name;
        io::writeFileContents(dir + "/" + name,
                              io::fileHeader("dictionary", time_->timeName() + "/uniform", name, o) +
                                  "JMean           0;\n" + io::fileFooter(),
                              o.compress);
    }
}

int AdjointOptimisationSolver::run() {
    if (sensitivitiesOnly_) return runSensitivitiesOnly();
    if (steadyOpt_) return runOptimisation();
    log_ << "\nStarting time loop\n\n" << std::flush;
    objectiveDir_ = case_.dir() + "/optimisation/objective/" + startTimeName_;
    if (parallel::master()) std::filesystem::create_directories(objectiveDir_);

    primalAverageIter_.assign(static_cast<std::size_t>(nPrimalSolvers()), 0);
    v2412Derivatives_.assign(static_cast<std::size_t>(nAdjointSolvers()), {});
    v2412DerivativesSet_.assign(static_cast<std::size_t>(nAdjointSolvers()), 0);
    // Primal solvers, one after the other.
    double t0 = 0;
    bool converged = false;
    for (label pi = 0; pi < nPrimalSolvers(); ++pi) {
        activatePrimal(pi);
        // simple::solve validates the model's fields first (the models of
        // renamed primal solvers are made unvalidated).
        // With adjointkOmegaSST this matters for every solver: the adjoint
        // model resets omega in the wall cells, and the mesh moves.
        if (!primalStates_.empty() || sst_) turbulence_->validate();
        t0 = time_->value();
        log_ << "Setting endTime to " << num(t0 + primalIters_) << "\n";
        time_->setEndTime(t0 + primalIters_);
        resetMean();
        converged = false;
        label nPrim = 0;
        while (true) {
            if (nPrim > 0 && criteriaSatisfied(primalResidualControl_)) {
                log_ << "\n" << primalName_ << " solution converged in " << time_->timeName() << " iterations\n\n";
                converged = true;
                break;
            }
            if (!time_->running()) break;
            storePrevIter();
            time_->increment();
            ctx_->registry().setTime(time_->value());
            ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
            log_ << "Time = " << time_->timeName() << "\n\n";
            ++mean_.iter;
            iterate();
            ++nIterations_;
            ++nPrim;
            if (time_->writeTime()) writeAll();
            log_ << "\n";
            allAdjointObjectives(time_->value());
            accumulateMean();
            logExecutionTime();
            if (nIterations_ == 1) reportNotices(true);
        }
        if (!converged)
            log_ << "\n" << primalName_ << " solution reached max. number of iterations " << primalIters_ << "\n\n";
        if (converged) warnEarlyConvergence(mean_.iter + 1);
        primalAverageIter_[static_cast<std::size_t>(pi)] = mean_.average ? mean_.averageIter : 0;
        writeInstantSeparatorV2412(pi);
        time_->forceWrite();
        writeAll();
    }  // primal solvers

    for (label k = 0; k < nAdjointSolvers(); ++k) {
        activateAdjoint(k);
        if (sst_) sst_->primalChanged = true;
        // Objectives and their boundary derivatives (the values from the
        // instantaneous fields, the derivatives from the mean ones).
        meanObjectives();
        {
            scalar total = 0;
            for (const Objective& o : objectives_) {
                log_ << o.type << " : " << num(JCycle(o)) << "\n";
                total += o.weight * JCycle(o);
            }
            log_ << "Objective function manager\n    Weighted Lagrangian  : " << num(total) << "\n\n";
            writeObjectiveFile(time_->value());
        }

        // Adjoint (v2412 adjointSimple::solve does nothing when inactive).
        adjointPhase_ = true;
        if (adjointInactive_) {
            // adjointSolver::computeObjectiveSensitivities, then the solver's
            // dictionary (only) at a write time.
            if (!noSensitivities_)
                computeSensitivities();
            else
                markNoSensitivities(k);
            if (time_->writeTime()) writeUniformV2412(true);
            continue;
        }
        t0 = time_->value();
        log_ << "Setting endTime to " << num(t0 + adjointIters_) << "\n";
        time_->setEndTime(t0 + adjointIters_);
        converged = false;
        label nAdj = 0;
        while (true) {
            if (nAdj > 0 && criteriaSatisfied(adjointResidualControl_)) {
                log_ << "\n" << adjointName_ << " solution converged in " << time_->timeName() << " iterations\n\n";
                converged = true;
                break;
            }
            if (!time_->running()) break;
            time_->increment();
            ctx_->registry().setTime(time_->value());
            ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
            log_ << "Time = " << time_->timeName() << "\n\n";
            adjointIterate();
            ++nAdj;
            if (time_->writeTime()) writeAll();
            logExecutionTime();
        }
        if (!converged)
            log_ << "\n" << adjointName_ << " solution reached max. number of iterations " << adjointIters_ << "\n\n";
        time_->forceWrite();
        writeAll();
        // v2412 computes each adjoint solver's sensitivities right after
        // its solution (written at that time).
        if (v2412Layout_) {
            if (!noSensitivities_)
                computeSensitivities();
            else
                markNoSensitivities(k);
            writeUniformV2412();
        }
    }
    if (!v2412Layout_)
        for (label k = 0; k < nAdjointSolvers(); ++k) {
            activateAdjoint(k);
            computeSensitivities();
        }
    activateAdjoint(0);
    reportNotices(true);
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

// ---- steadyOptimisation ----------------------------------------------------------------

void AdjointOptimisationSolver::subCycledSolve(bool adjoint) {
    const bool first = time_->timeIndex() == cycleStartIndex_ + 1;
    const label n =
        adjoint ? (first ? adjointInitialIters_ : adjointIters_) : (first ? primalInitialIters_ : primalIters_);
    const io::Dictionary* rc = adjoint ? adjointResidualControl_ : primalResidualControl_;
    const std::string& name = adjoint ? adjointName_ : primalName_;
    // subCycleTime: the cycle's step split into n iterations, from the
    // start of the cycle.
    const double T = time_->value();
    const std::string Tname = time_->timeName();
    const long long Tindex = time_->timeIndex();
    const double dtc = time_->deltaT();
    const double dts = dtc / static_cast<double>(n);
    double t = T - dtc;
    log_ << "Solving equations for solver " << name << "\n\n";
    // simple::solve validates the model first: a solve after the first one
    // (the solver's setup did that one) recomputes nut and its wall
    // functions, whose Spalding iteration starts from the current nut.
    // v2412's adjoint k-omega SST runs validate before every primal solve.
    if (!adjoint) resetMean();  // incoVars_.resetMeanFields(), before validate()
    if (!adjoint && (!primalStates_.empty() || sst_ || primalSolveCount_ > 0)) turbulence_->validate();
    if (!adjoint) ++primalSolveCount_;
    for (label k = 1;; ++k) {
        if (k > 1 && criteriaSatisfied(rc)) {
            log_ << "\n" << name << " solution converged in " << k << " iterations\n\n";
            if (!adjoint) warnEarlyConvergence(k);
            break;
        }
        if (k > n) {
            log_ << "\n" << name << " solution reached max. number of iterations " << n << "\n\n";
            break;
        }
        if (!adjoint) storePrevIter();
        t += dts;
        time_->setTime(t, io::timeName(t, case_.control()));
        ctx_->registry().setTime(t);
        ctx_->registry().setTimeStep(dts, dts, time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        if (adjoint) {
            adjointIterate();
        } else {
            mean_.iter = k;
            iterate();
            ++nIterations_;
            log_ << "\n";
            allAdjointObjectives(t);
            accumulateMean();
        }
        logExecutionTime();
        if (!adjoint && nIterations_ == 1) reportNotices(true);
    }
    // simple::postLoop: a blank line in the instantaneous objective files.
    if (!adjoint) writeInstantSeparatorV2412(activePrimal_);
    time_->setTime(T, Tname, Tindex);
    ctx_->registry().setTime(T);
    ctx_->registry().setTimeStep(dtc, dtc, Tindex, Tname);
    if (time_->writeTime()) writeAll();
}

void AdjointOptimisationSolver::primalObjectives() {
    meanObjectives();
    scalar total = 0;
    for (const Objective& o : objectives_) {
        log_ << o.type << " : " << num(JCycle(o)) << "\n";
        total += o.weight * JCycle(o);
    }
    log_ << "Objective function manager\n    Weighted Lagrangian  : " << num(total) << "\n\n";
    writeObjectiveFile(time_->value());
}

// A v2412 restart of a shape optimisation: the mesh points of the start
// time (<time>/polyMesh/points, written after every shape update), before
// the morphing boxes look for the points they hold.
void AdjointOptimisationSolver::applyRestartPoints() {
    if (restartPointsApplied_) return;
    restartPointsApplied_ = true;
    const std::string f = case_.dataDir() + "/" + startTimeName_ + "/polyMesh/points";
    if (!io::fileExists(f)) return;
    PolyMesh& pm = const_cast<PolyMesh&>(*polyMesh_);
    std::vector<Vec3> pts = io::readPoints(f);
    if (pts.size() != pm.points.size())
        throw std::runtime_error(f + ": " + std::to_string(pts.size()) + " points, the mesh has " +
                                 std::to_string(pm.points.size()));
    // (the solver read a static mesh's points from the start time already)
    if (std::equal(pts.begin(), pts.end(), pm.points.begin(),
                   [](const Vec3& a, const Vec3& b) { return a.x == b.x && a.y == b.y && a.z == b.z; }))
        return;
    const std::vector<Vec3> oldPoints = pm.points;
    pm.points = std::move(pts);
    moveDecomposable(pm, oldPoints);
    if (turbulence_) turbulence_->meshMoved();
    for (label k = 0; k < static_cast<label>(primalStates_.size()); ++k)
        if (k != activePrimal_ && primalStates_[k].turbulence) primalStates_[k].turbulence->meshMoved();
}

// The update method's state (updateMethod/quasiNewton/conjugateGradient/
// SQPBase readers of <time>/uniform/updateMethodDict), the objectives'
// normalisation factors and weights (<time>/uniform/objectives) and every
// adjoint solver's sensitivities (<time>/uniform/solvers), which the
// restart's first cycle uses to update the design.
void AdjointOptimisationSolver::readRestartState() {
    if (!v2412Layout_) {
        readRestartStateV1912();
        return;
    }
    const std::string base = case_.dataDir() + "/" + startTimeName_ + "/uniform";
    const io::Dictionary um = io::readDictionary(base + "/updateMethodDict");
    label nCPs = 0;
    for (const auto& box : boxes_) nCPs += box.nCPs();
    const std::size_t nVars = static_cast<std::size_t>(3 * nCPs), na = activeDesignVars_.size();
    const auto list = [&](const io::Dictionary& d, const std::string& key, std::size_t n) {
        std::vector<scalar> out(n, 0);
        if (!d.findEntry(key)) return out;
        const std::vector<double> v = io::readPatchEntry(d, key, 1, n);
        for (std::size_t i = 0; i < n; ++i) out[i] = static_cast<scalar>(v[i]);
        return out;
    };
    bfgsCounter_ = um.getOrDefault<label>("counter", 0);
    if (!etaSet_ && um.findEntry("eta")) {
        eta_ = um.get<scalar>("eta");
        etaSet_ = true;
    }
    correction_ = list(um, "correction", nVars);
    const bool quasiNewton =
        updateMethod_ == "BFGS" || updateMethod_ == "DBFGS" || updateMethod_ == "SR1" || updateMethod_ == "SQP";
    if (quasiNewton) {
        hessianInvOld_.assign(na * na, 0);
        for (std::size_t c = 0; c < na; ++c) {
            const std::string key = "Hessian" + std::to_string(c);
            if (!um.findEntry(key)) {
                hessianInvOld_[c * na + c] = 1;
                continue;
            }
            const std::vector<scalar> col = list(um, key, na);
            for (std::size_t r = 0; r < na; ++r) hessianInvOld_[r * na + c] = col[r];
        }
        hessianInv_ = hessianInvOld_;
        derivativesOld_ = list(um, "derivativesOld", nVars);
        correctionOld_ = list(um, "correctionOld", nVars);
    }
    if (updateMethod_ == "conjugateGradient") {
        dxOld_ = list(um, "dxOld", na);
        sOld_ = list(um, "sOld", na);
    }
    const label active = activeAdjoint_;
    if (updateMethod_ == "SQP") {
        const label nConstraints = nConstraintValues();
        constraintSensOld_.assign(static_cast<std::size_t>(nConstraints), {});
        for (label c = 0; c < nConstraints; ++c)
            constraintSensOld_[c] = list(um, "constraintDerivativesOld" + std::to_string(c), nVars);
        lamdas_ = list(um, "lamdas", static_cast<std::size_t>(nConstraints));
    }
    for (label k = 0; k < nAdjointSolvers(); ++k) {
        activateAdjoint(k);
        for (Objective& o : objectives_) {
            const std::string f = base + "/objectives/" + adjointName_ + "/" + adjointName_ + "_" + o.name;
            if (!io::fileExists(f)) continue;
            const io::Dictionary od = io::readDictionary(f);
            if (o.normalise && od.findEntry("normFactor")) {
                o.normFactor = od.get<scalar>("normFactor");
                o.hasNormFactor = true;
            }
            if (od.findEntry("weight")) o.weight = od.get<scalar>("weight");
        }
        // The objectives of the fields read, then the sensitivities stored.
        if (!isNullAdjoint_) {
            const std::string sf = base + "/solvers/" + adjointName_;
            const io::Dictionary sd = io::readDictionary(sf);
            if (!sd.findEntry("sensitivities"))
                throw std::runtime_error(sf + ": no sensitivities to restart the shape optimisation from");
            const std::vector<scalar> sens = list(sd, "sensitivities", nVars);
            solverSens_.assign(nVars, 0);
            for (std::size_t i = 0; i < nVars; ++i) solverSens_[i] = operatingPointWeight_ * sens[i];
        }
        meanObjectives();
    }
    activateAdjoint(active);
    aggregateSensitivities();
}

// A v1912 restart (continuation): the update method reads its state from
// <time>/uniform/updateMethodDict (updateMethod's eta, then the method's
// readFromDict; the correction itself starts from zero), and the first
// cycle's update takes the objectives and sensitivities of the fields read
// (adjointSolver::getObjectiveSensitivities computes them on demand: no
// adjoint solve).
void AdjointOptimisationSolver::readRestartStateV1912() {
    const std::string f = case_.dataDir() + "/" + startTimeName_ + "/uniform/updateMethodDict";
    const io::Dictionary um = io::readDictionary(f);
    label nCPs = 0;
    for (const auto& box : boxes_) nCPs += box.nCPs();
    const std::size_t nVars = static_cast<std::size_t>(3 * nCPs);
    // (every design variable unless the method lists the active ones, as
    // the first cycle's allocation would)
    if (updateMethod_ != "steepestDescent" && activeDesignVars_.empty())
        for (std::size_t i = 0; i < nVars; ++i) activeDesignVars_.push_back(static_cast<label>(i));
    const std::size_t na = activeDesignVars_.size();
    // The numbers of an entry ("n ( a b ... )", "n n ( ( ... ) ... )"),
    // sizes included.
    const auto numbers = [&](const std::string& key) {
        if (!um.findEntry(key)) throw std::runtime_error(f + ": no " + key);
        std::vector<double> nums;
        bool negate = false;
        for (const io::Token& tk : um.lookupStream(key)) {
            if (tk.type == io::Token::Type::Punctuation && tk.punct == '-') {
                negate = true;
                continue;
            }
            if (tk.type == io::Token::Type::Compound && tk.compound && !tk.compound->isLabel) {
                nums.insert(nums.end(), tk.compound->data.begin(), tk.compound->data.end());
            } else if (tk.type == io::Token::Type::Label || tk.type == io::Token::Type::Scalar) {
                const double v =
                    tk.type == io::Token::Type::Label ? static_cast<double>(tk.labelValue) : tk.scalarValue;
                nums.push_back(negate ? -v : v);
            }
            negate = false;
        }
        return nums;
    };
    const auto list = [&](const std::string& key, std::size_t n) {
        const std::vector<double> v = numbers(key);
        if (v.size() != n + 1 || static_cast<std::size_t>(v[0]) != n)
            throw std::runtime_error(f + ": " + key + " is not a list of " + std::to_string(n) + " values");
        return std::vector<scalar>(v.begin() + 1, v.end());
    };
    if (!etaSet_ && um.findEntry("eta")) {
        eta_ = um.get<scalar>("eta");
        etaSet_ = true;
    }
    if (updateMethod_ == "steepestDescent") {
        // (no state of its own)
    } else if (updateMethod_ == "conjugateGradient") {
        dxOld_ = list("dxOld", na);
        sOld_ = list("sOld", na);
        bfgsCounter_ = um.get<label>("counter");
        eta_ = um.get<scalar>("eta");
        etaSet_ = true;
    } else {
        // BFGS/SR1: HessianInvOld; DBFGS: HessianOld (the Hessian itself).
        const std::string hk = updateMethod_ == "DBFGS" ? "HessianOld" : "HessianInvOld";
        const std::vector<double> nums = numbers(hk);
        if (nums.size() != 2 + na * na || static_cast<std::size_t>(nums[0]) != na ||
            static_cast<std::size_t>(nums[1]) != na)
            throw std::runtime_error(f + ": " + hk + " is not a " + std::to_string(na) + " x " + std::to_string(na) +
                                     " matrix");
        const std::vector<scalar> h(nums.begin() + 2, nums.end());
        hessianInvOld_ = h;
        hessianInv_ = h;
        derivativesOld_ = list("derivativesOld", nVars);
        correctionOld_ = list("correctionOld", nVars);
        bfgsCounter_ = um.get<label>("counter");
        eta_ = um.get<scalar>("eta");
        etaSet_ = true;
    }
    restartSensitivitiesPending_ = true;
}

// The restart's first update asks the adjoint solvers for their
// sensitivities: they compute them from the fields read (in the first
// cycle's time, which names the derivative files they write).
void AdjointOptimisationSolver::restartSensitivitiesV1912() {
    restartSensitivitiesPending_ = false;
    const label active = activeAdjoint_;
    for (label k = 0; k < nAdjointSolvers(); ++k) {
        activateAdjoint(k);
        meanObjectives();
        if (isNullAdjoint_) continue;
        // (the adjoint turbulence model's primal-based fields, which its
        // construction computes from the fields read)
        if (sa_) {
            sa_->primalChanged = true;
            saUpdatePrimalRelatedFields();
        }
        computeSensitivities();
    }
    activateAdjoint(active);
    aggregateSensitivities();
}

int AdjointOptimisationSolver::runOptimisation() {
    log_ << "\nStarting time loop\n\n" << std::flush;
    objectiveDir_ = case_.dir() + "/optimisation/objective/" + startTimeName_;
    if (parallel::master()) {
        std::filesystem::create_directories(objectiveDir_);
        if (!v2412Layout_) std::filesystem::create_directories(case_.dir() + "/optimisation/correction");
    }
    if (v2412Layout_) writeCpuCostRow(0, true);
    primalAverageIter_.assign(static_cast<std::size_t>(nPrimalSolvers()), 0);
    v2412Derivatives_.assign(static_cast<std::size_t>(nAdjointSolvers()), {});
    v2412DerivativesSet_.assign(static_cast<std::size_t>(nAdjointSolvers()), 0);
    cycleStartIndex_ = time_->timeIndex();
    if (restartOpt_) readRestartState();
    while (time_->running()) {
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "\n* * * * * * * * * * * * * * * * *\nOptimisation cycle " << time_->timeName()
             << "\n* * * * * * * * * * * * * * * * *\n\n";
        // steadyOptimisation::update(): not in the run's first time index.
        // With a line search, the update solves the primal equations of
        // every trial step itself (steadyOptimisation::lineSearchUpdate).
        const bool update = time_->timeIndex() != 1;
        if (update && restartSensitivitiesPending_) restartSensitivitiesV1912();
        if (update) updateDesign();
        if (!update || lineSearchType_.empty())
            for (label pi = 0; pi < nPrimalSolvers(); ++pi) {
                activatePrimal(pi);
                subCycledSolve(false);
            }
        // fixedStepUpdate: the convergence check after the primal solutions.
        if (update && lineSearchType_.empty() && v2412Layout_ && !topO_)
            optimisationConverged_ = checkConvergenceV2412(correction_);
        if (optimisationConverged_) break;
        for (label k = 0; k < nAdjointSolvers(); ++k) {
            activateAdjoint(k);
            if (sa_) sa_->primalChanged = true;
            if (sst_) sst_->primalChanged = true;
        }
        adjointPhase_ = true;
        for (label k = 0; k < nAdjointSolvers(); ++k) {
            activateAdjoint(k);
            primalObjectives();
            if (!isNullAdjoint_)
                subCycledSolve(true);
            else if (time_->writeTime())
                // adjointNull::solve does nothing and writes no fields (a
                // field write here would show the sensitivities' da of the
                // solvers before it): only its uniform/solvers entry.
                v2412Layout_ ? writeUniformV2412() : writeAll();
            // v2412 adjointSolverManager::solveAdjointEquations: each
            // solver's sensitivities right after its solution, so a later
            // solver's write time sees this one's solved da.
            if (v2412Layout_) computeSensitivities();
        }
        if (!v2412Layout_)
            for (label k = 0; k < nAdjointSolvers(); ++k) {
                activateAdjoint(k);
                computeSensitivities();
            }
        activateAdjoint(0);
        // The topology sensitivities of this cycle go with its time.
        if (topO_ && time_->writeTime()) writeUniformV2412();
        aggregateSensitivities();
        log_ << std::flush;
    }
    reportNotices(true);
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

namespace {

// Dense helpers of OpenFOAM's updateMethod (row-major n x n matrices).
std::vector<scalar> leftMult(const std::vector<scalar>& v, const std::vector<scalar>& M) {
    const std::size_t n = v.size();
    std::vector<scalar> r(n, 0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) r[i] += v[j] * M[j * n + i];
    return r;
}

std::vector<scalar> rightMult(const std::vector<scalar>& M, const std::vector<scalar>& v) {
    const std::size_t n = v.size();
    std::vector<scalar> r(n, 0);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) r[i] += M[i * n + j] * v[j];
    return r;
}

scalar dot(const std::vector<scalar>& a, const std::vector<scalar>& b) {
    scalar r = 0;
    for (std::size_t i = 0; i < a.size(); ++i) r += a[i] * b[i];
    return r;
}

}  // namespace

// Inverse by LU decomposition with implicit partial pivoting (Crout) and
// one back-substitution per unit column, as OpenFOAM's updateMethod::inv.
std::vector<scalar> denseInverse(std::vector<scalar> a, std::size_t m) {
    std::vector<scalar> vv(m);
    std::vector<std::size_t> piv(m, 0);
    for (std::size_t i = 0; i < m; ++i) {
        scalar big = 0;
        for (std::size_t j = 0; j < m; ++j) big = std::max(big, std::abs(a[i * m + j]));
        if (big == 0) throw std::runtime_error("updateMethod::inv: singular matrix");
        vv[i] = scalar(1) / big;
    }
    for (std::size_t j = 0; j < m; ++j) {
        for (std::size_t i = 0; i < j; ++i) {
            scalar sum = a[i * m + j];
            for (std::size_t k = 0; k < i; ++k) sum -= a[i * m + k] * a[k * m + j];
            a[i * m + j] = sum;
        }
        std::size_t iMax = 0;
        scalar big = 0;
        for (std::size_t i = j; i < m; ++i) {
            scalar sum = a[i * m + j];
            for (std::size_t k = 0; k < j; ++k) sum -= a[i * m + k] * a[k * m + j];
            a[i * m + j] = sum;
            const scalar t = vv[i] * std::abs(sum);
            if (t >= big) {
                big = t;
                iMax = i;
            }
        }
        piv[j] = iMax;
        if (j != iMax) {
            for (std::size_t k = 0; k < m; ++k) std::swap(a[j * m + k], a[iMax * m + k]);
            vv[iMax] = vv[j];
        }
        if (a[j * m + j] == 0) a[j * m + j] = 1e-15;  // SMALL
        if (j != m - 1) {
            const scalar r = scalar(1) / a[j * m + j];
            for (std::size_t i = j + 1; i < m; ++i) a[i * m + j] *= r;
        }
    }
    std::vector<scalar> inv(m * m, 0), b(m);
    for (std::size_t c = 0; c < m; ++c) {
        std::fill(b.begin(), b.end(), scalar(0));
        b[c] = 1;
        std::size_t ii = 0;
        for (std::size_t i = 0; i < m; ++i) {
            const std::size_t ip = piv[i];
            scalar sum = b[ip];
            b[ip] = b[i];
            if (ii != 0) {
                for (std::size_t j = ii - 1; j < i; ++j) sum -= a[i * m + j] * b[j];
            } else if (sum != 0) {
                ii = i + 1;
            }
            b[i] = sum;
        }
        for (std::size_t i = m; i-- > 0;) {
            scalar sum = b[i];
            for (std::size_t j = i + 1; j < m; ++j) sum -= a[i * m + j] * b[j];
            b[i] = sum / a[i * m + i];
        }
        for (std::size_t i = 0; i < m; ++i) inv[i * m + c] = b[i];
    }
    return inv;
}

std::vector<scalar> AdjointOptimisationSolver::computeCorrection() {
    const std::size_t n = objectiveSens_.size();
    std::vector<scalar> corr(n, 0);
    const auto steepest = [&](const char* note) {
        log_ << note;
        for (std::size_t i = 0; i < n; ++i) corr[i] = -eta_ * objectiveSens_[i];
    };
    if (updateMethod_ == "steepestDescent") {
        steepest("");
        return corr;
    }
    const std::size_t nc = constraintSens_.size();
    if (updateMethod_ == "constraintProjection") {
        // constraintProjection::computeCorrection: the objective derivatives
        // minus their projection on the constraint derivatives, times -eta,
        // minus the non-linear correction that drives the constraints to 0.
        std::vector<scalar> MMT(nc * nc);
        for (std::size_t i = 0; i < nc; ++i)
            for (std::size_t j = 0; j < nc; ++j) MMT[i * nc + j] = dot(constraintSens_[i], constraintSens_[j]);
        const std::vector<scalar> invM = denseInverse(MMT, nc);
        std::vector<scalar> cc(n, 0), nl(n, 0);
        for (std::size_t i = 0; i < nc; ++i)
            for (std::size_t j = 0; j < nc; ++j) {
                const scalar gj = dot(constraintSens_[j], objectiveSens_);
                for (std::size_t k = 0; k < n; ++k) {
                    cc[k] += constraintSens_[i][k] * invM[i * nc + j] * gj;
                    if (useCorrection_) nl[k] += constraintSens_[i][k] * invM[i * nc + j] * constraintValues_[j];
                }
            }
        for (std::size_t k = 0; k < n; ++k) {
            corr[k] = -eta_ * (objectiveSens_[k] - cc[k]);
            if (useCorrection_) corr[k] -= nl[k];
        }
        return corr;
    }
    if (updateMethod_ == "SQP") return sqpCorrection();
    if (updateMethod_ == "ISQP") return shapeIsqpCorrection();
    if (bfgsCounter_ == 0 && activeDesignVars_.empty())
        for (std::size_t i = 0; i < n; ++i) activeDesignVars_.push_back(static_cast<label>(i));
    const std::size_t na = activeDesignVars_.size();
    // y = derivatives - old derivatives and s = the previous correction,
    // over the active design variables.
    std::vector<scalar> y(na), s(na), activeDerivs(na);
    for (std::size_t i = 0; i < na; ++i) {
        const label a = activeDesignVars_[i];
        activeDerivs[i] = objectiveSens_[a];
        if (bfgsCounter_ > 0 && updateMethod_ != "conjugateGradient") {
            y[i] = objectiveSens_[a] - derivativesOld_[a];
            s[i] = correctionOld_[a];
        }
    }
    const auto quasiNewton = [&](const std::vector<scalar>& Hinv) {
        const std::vector<scalar> c = rightMult(Hinv, activeDerivs);
        for (std::size_t i = 0; i < na; ++i) corr[activeDesignVars_[i]] = -etaHessian_ * c[i];
    };

    if (updateMethod_ == "conjugateGradient") {
        std::vector<scalar> dx(na);
        for (std::size_t i = 0; i < na; ++i) dx[i] = -activeDerivs[i];
        if (bfgsCounter_ == 0) {
            steepest("Using steepest descent for the first iteration\n");
            dxOld_ = dx;
            sOld_ = dxOld_;
        } else {
            const scalar dd = dot(dxOld_, dxOld_);
            scalar beta = 0;
            if (betaType_ == "FletcherReeves") {
                beta = dot(dx, dx) / dd;
            } else {
                scalar num = 0;
                for (std::size_t i = 0; i < na; ++i) num += dx[i] * (dx[i] - dxOld_[i]);
                beta = num / dd;
                if (betaType_ == "PolakRibiereRestarted") {
                    beta = std::max(scalar(0), beta);
                    if (beta == 0) log_ << "Computed negative beta. Resetting to zero\n";
                }
            }
            std::vector<scalar> sNew(na);
            for (std::size_t i = 0; i < na; ++i) sNew[i] = dx[i] + beta * sOld_[i];
            for (std::size_t i = 0; i < na; ++i) corr[activeDesignVars_[i]] = eta_ * sNew[i];
            dxOld_ = dx;
            sOld_ = sNew;
        }
        ++bfgsCounter_;
        return corr;
    }

    if (updateMethod_ == "LBFGS") {
        if (bfgsCounter_ == 0) {
            lbfgsY_.assign(nPrevSteps_, std::vector<scalar>(na, 0));
            lbfgsS_.assign(nPrevSteps_, std::vector<scalar>(na, 0));
        } else {
            // pivotFields: fill the next slot, then shift the oldest out.
            const auto pivot = [&](std::vector<std::vector<scalar>>& list, const std::vector<scalar>& f) {
                if (bfgsCounter_ > nPrevSteps_) {
                    std::rotate(list.begin(), list.begin() + 1, list.end());
                    list.back() = f;
                } else {
                    list[bfgsCounter_ - 1] = f;
                }
            };
            pivot(lbfgsY_, y);
            pivot(lbfgsS_, s);
        }
        if (bfgsCounter_ < nSteepestDescent_) {
            steepest("Using steepest descent to update design variables\n");
        } else {
            // Two-loop recursion. Inactive variables keep the previous
            // correction (OpenFOAM leaves them in correction_).
            if (correction_.size() == n) corr = correction_;
            const label nSteps = std::min(bfgsCounter_, nPrevSteps_);
            const label nLast = nSteps - 1;
            std::vector<scalar> q = activeDerivs, a(nSteps, 0), r(nSteps, 0);
            for (label i = nLast; i > -1; --i) {
                r[i] = scalar(1) / dot(lbfgsY_[i], lbfgsS_[i]);
                a[i] = r[i] * dot(lbfgsS_[i], q);
                for (std::size_t k = 0; k < na; ++k) q[k] -= a[i] * lbfgsY_[i][k];
            }
            const scalar gamma = dot(lbfgsY_[nLast], lbfgsS_[nLast]) / dot(lbfgsY_[nLast], lbfgsY_[nLast]);
            for (scalar& v : q) v *= gamma;
            for (label i = 0; i < nSteps; ++i) {
                const scalar b = r[i] * dot(lbfgsY_[i], q);
                for (std::size_t k = 0; k < na; ++k) q[k] += lbfgsS_[i][k] * (a[i] - b);
            }
            for (std::size_t i = 0; i < na; ++i) corr[activeDesignVars_[i]] = -etaHessian_ * q[i];
        }
        derivativesOld_ = objectiveSens_;
        correctionOld_ = corr;
        ++bfgsCounter_;
        return corr;
    }

    // BFGS (inverse Hessian), DBFGS (damped Hessian) and SR1 (inverse
    // Hessian) keep a dense matrix over the active design variables.
    if (bfgsCounter_ == 0) {
        hessianInvOld_.assign(na * na, 0);
        for (std::size_t i = 0; i < na; ++i) hessianInvOld_[i * na + i] = 1;
        hessianInv_ = hessianInvOld_;
    } else if (updateMethod_ == "BFGS") {
        const scalar ys = dot(s, y);
        if (bfgsCounter_ == 1 && scaleFirstHessian_) {
            // v2412 skips the scaling when y*s is not positive.
            if (!v2412Layout_ || ys > 0) {
                const scalar scaleFactor = ys / dot(y, y);
                log_ << "Scaling Hessian with factor " << num(scaleFactor) << "\n";
                for (std::size_t i = 0; i < na; ++i) hessianInvOld_[i * na + i] *= scaleFactor;
            } else {
                log_ << "\n--> FOAM Warning : \n    From virtual void Foam::BFGS::updateHessian()\n    y*s is "
                        "negative. Skipping the scaling of the first Hessian\n";
            }
        }
        if (ys < curvatureThreshold_) {
            log_
                << "\n--> FOAM Warning : \n    From void Foam::BFGS::updateHessian()\n     y*s is below threshold! y*s="
                << num(ys) << "\n";
        }
        const std::vector<scalar>& H = hessianInvOld_;
        const std::vector<scalar> yH = leftMult(y, H), Hy = rightMult(H, y);
        const scalar yHy = dot(yH, y);
        const scalar c = (ys + yHy) / (ys * ys);
        const scalar r = scalar(1) / ys;
        hessianInv_.assign(na * na, 0);
        for (std::size_t i = 0; i < na; ++i)
            for (std::size_t j = 0; j < na; ++j)
                hessianInv_[i * na + j] = H[i * na + j] + c * (s[i] * s[j]) - r * (Hy[i] * s[j] + s[i] * yH[j]);
    } else if (updateMethod_ == "DBFGS") {
        std::vector<scalar>& B = hessianInvOld_;  // the Hessian itself
        const scalar ys = dot(s, y);
        if (bfgsCounter_ == 1 && scaleFirstHessian_ && (!v2412Layout_ || ys > 0)) {
            const scalar scaleFactor = ys / dot(y, y);
            log_ << "Scaling Hessian with factor " << num(scaleFactor) << "\n";
            for (std::size_t i = 0; i < na; ++i) B[i * na + i] /= scaleFactor;
        }
        const scalar sBs = dot(leftMult(s, B), s);
        scalar theta = 1;
        if (ys < dampingGamma_ * sBs) {
            log_ << "\n--> FOAM Warning : \n    From void Foam::DBFGS::updateHessian()\n     y*s is below "
                    "threshold. Using damped form\n";
            theta = (scalar(1) - dampingGamma_) * sBs / (sBs - ys);
        }
        const std::vector<scalar> Bs = rightMult(B, s);
        std::vector<scalar> r(na);
        for (std::size_t i = 0; i < na; ++i) r[i] = theta * y[i] + (scalar(1) - theta) * Bs[i];
        std::vector<scalar> sScaled(na);
        for (std::size_t i = 0; i < na; ++i) sScaled[i] = s[i] / sBs;
        const std::vector<scalar> sB = leftMult(sScaled, B);
        const scalar sr = dot(s, r);
        std::vector<scalar> rScaled(na);
        for (std::size_t i = 0; i < na; ++i) rScaled[i] = r[i] / sr;
        hessianInv_.assign(na * na, 0);
        for (std::size_t i = 0; i < na; ++i)
            for (std::size_t j = 0; j < na; ++j)
                hessianInv_[i * na + j] = B[i * na + j] - Bs[i] * sB[j] + r[i] * rScaled[j];
    } else {  // SR1
        const std::vector<scalar> Hy = rightMult(hessianInvOld_, y);
        std::vector<scalar> temp(na);
        for (std::size_t i = 0; i < na; ++i) temp[i] = s[i] - Hy[i];
        const scalar tempMag = std::sqrt(dot(temp, temp));
        const scalar yMag = std::sqrt(dot(y, y));
        const scalar hessYMag = std::sqrt(dot(Hy, Hy));
        if (tempMag > ratioThreshold_ * yMag * hessYMag) {
            const scalar f = scalar(1) / dot(temp, y);
            hessianInv_.assign(na * na, 0);
            for (std::size_t i = 0; i < na; ++i)
                for (std::size_t j = 0; j < na; ++j)
                    hessianInv_[i * na + j] = hessianInvOld_[i * na + j] + f * (temp[i] * temp[j]);
        } else {
            log_ << "\n--> FOAM Warning : \n    From void Foam::SR1::updateHessian()\n     Denominator of update "
                    "too small. Keeping old Hessian\n";
            hessianInv_ = hessianInvOld_;
        }
    }
    if (bfgsCounter_ < nSteepestDescent_) {
        steepest(updateMethod_ == "SR1" ? "Using steepest descent to update design variables ... \n"
                                        : "Using steepest descent to update design variables\n");
    } else if (updateMethod_ == "DBFGS") {
        quasiNewton(denseInverse(hessianInv_, na));
    } else {
        quasiNewton(hessianInv_);
    }
    derivativesOld_ = objectiveSens_;
    correctionOld_ = corr;
    hessianInvOld_ = hessianInv_;
    ++bfgsCounter_;
    return corr;
}

std::vector<scalar> AdjointOptimisationSolver::sqpCorrection() {
    // SQP::computeCorrection: a damped BFGS approximation of the Hessian of
    // the Lagrangian (unit matrix first), then the Lagrange multipliers and
    // the correction from the linearised constraints.
    const std::size_t n = objectiveSens_.size(), nc = constraintSens_.size();
    if (bfgsCounter_ == 0) {
        if (activeDesignVars_.empty())
            for (std::size_t i = 0; i < n; ++i) activeDesignVars_.push_back(static_cast<label>(i));
        const std::size_t na = activeDesignVars_.size();
        hessianInvOld_.assign(na * na, 0);
        for (std::size_t i = 0; i < na; ++i) hessianInvOld_[i * na + i] = 1;
        hessianInv_ = hessianInvOld_;
        lamdas_.assign(nc, 0);
    }
    const std::size_t na = activeDesignVars_.size();
    const auto active = [&](const std::vector<scalar>& f) {
        std::vector<scalar> a(na);
        for (std::size_t i = 0; i < na; ++i) a[i] = f[activeDesignVars_[i]];
        return a;
    };
    std::vector<scalar> lagrangianDerivs = objectiveSens_;
    if (bfgsCounter_ != 0) {
        // updateHessian (the multipliers are the previous cycle's).
        std::vector<scalar> lagrangianOld = derivativesOld_;
        for (std::size_t c = 0; c < nc; ++c)
            for (std::size_t k = 0; k < n; ++k) {
                lagrangianDerivs[k] -= lamdas_[c] * constraintSens_[c][k];
                lagrangianOld[k] -= lamdas_[c] * constraintSensOld_[c][k];
            }
        std::vector<scalar> y(na), s = active(correctionOld_);
        for (std::size_t i = 0; i < na; ++i)
            y[i] = lagrangianDerivs[activeDesignVars_[i]] - lagrangianOld[activeDesignVars_[i]];
        std::vector<scalar>& B = hessianInvOld_;
        const scalar ys = dot(s, y);
        if (bfgsCounter_ == 1 && scaleFirstHessian_) {
            if (ys > 0) {
                const scalar scaleFactor = ys / dot(y, y);
                log_ << "Scaling Hessian with factor " << num(scaleFactor) << "\n";
                for (std::size_t i = 0; i < na; ++i) B[i * na + i] /= scaleFactor;
            } else {
                log_ << "\n--> FOAM Warning : \n    From void Foam::SQP::updateHessian()\n      y*s is negative. "
                        "Skipping the scaling of the first Hessian\n";
            }
        }
        const scalar sBs = dot(leftMult(s, B), s);
        scalar theta = 1;
        if (ys < dampingGamma_ * sBs) {
            log_ << "\n--> FOAM Warning : \n    From void Foam::SQP::updateHessian()\n     y*s is below threshold. "
                    "Using damped form\n";
            theta = (scalar(1) - dampingGamma_) * sBs / (sBs - ys);
        }
        const std::vector<scalar> Bs = rightMult(B, s);
        std::vector<scalar> r(na), sScaled(na), rScaled(na);
        for (std::size_t i = 0; i < na; ++i) r[i] = theta * y[i] + (scalar(1) - theta) * Bs[i];
        for (std::size_t i = 0; i < na; ++i) sScaled[i] = s[i] / sBs;
        const std::vector<scalar> sB = leftMult(sScaled, B);
        const scalar sr = dot(s, r);
        for (std::size_t i = 0; i < na; ++i) rScaled[i] = r[i] / sr;
        hessianInv_.assign(na * na, 0);
        for (std::size_t i = 0; i < na; ++i)
            for (std::size_t j = 0; j < na; ++j)
                hessianInv_[i * na + j] = B[i * na + j] - Bs[i] * sB[j] + r[i] * rScaled[j];
    }
    // computeLagrangeMultipliersAndCorrect.
    const std::vector<scalar> W = denseInverse(hessianInv_, na);
    const std::vector<scalar> WgradL = rightMult(W, active(lagrangianDerivs));
    std::vector<std::vector<scalar>> gradC(nc), WA(nc);
    std::vector<scalar> lamdaRHS(nc);
    for (std::size_t c = 0; c < nc; ++c) {
        gradC[c] = active(constraintSens_[c]);
        lamdaRHS[c] = dot(gradC[c], WgradL) - constraintValues_[c];
        WA[c] = rightMult(W, gradC[c]);
    }
    std::vector<scalar> AWA(nc * nc);
    for (std::size_t j = 0; j < nc; ++j)
        for (std::size_t i = 0; i < nc; ++i) AWA[i * nc + j] = dot(gradC[i], WA[j]);
    const std::vector<scalar> deltaLamda = rightMult(denseInverse(AWA, nc), lamdaRHS);
    for (std::size_t c = 0; c < nc; ++c) lamdas_[c] += deltaLamda[c];
    std::vector<scalar> activeCorr(na);
    for (std::size_t i = 0; i < na; ++i) activeCorr[i] = -WgradL[i];
    for (std::size_t c = 0; c < nc; ++c)
        for (std::size_t i = 0; i < na; ++i) activeCorr[i] += WA[c][i] * deltaLamda[c];
    std::vector<scalar> corr(n, 0);
    for (std::size_t i = 0; i < na; ++i) corr[activeDesignVars_[i]] = etaHessian_ * activeCorr[i];
    if (bfgsCounter_ == 0)
        for (scalar& c : corr) c *= eta_;
    // storeOldFields.
    derivativesOld_ = objectiveSens_;
    constraintSensOld_ = constraintSens_;
    correctionOld_ = corr;
    hessianInvOld_ = hessianInv_;
    ++bfgsCounter_;
    return corr;
}

std::vector<Vec3> AdjointOptimisationSolver::controlPointMovement(const std::vector<scalar>& correction) const {
    std::vector<Vec3> mv(correction.size() / 3);
    for (std::size_t i = 0; i < mv.size(); ++i)
        mv[i] = {correction[3 * i], correction[3 * i + 1], correction[3 * i + 2]};
    label passed = 0;
    for (const auto& box : boxes_) {
        box.boundMovement(mv.data() + passed);
        passed += box.nCPs();
    }
    return mv;
}

void AdjointOptimisationSolver::moveMesh(const std::vector<Vec3>& cpMovement) {
    const auto t0 = std::chrono::steady_clock::now();
    // The case's mesh itself moves (the turbulence models and the wall
    // distance hold it), as OpenFOAM's polyMesh::movePoints.
    PolyMesh& pm = const_cast<PolyMesh&>(*polyMesh_);
    const std::vector<Vec3> oldPoints = pm.points;
    std::vector<Vec3> newPoints = oldPoints;
    label passed = 0;
    for (auto& box : boxes_) {
        // NURBS3DVolume::computeNewPoints: move the control points, write
        // them, and place every parameterised point on the new volume.
        std::vector<Vec3> cps = box.controlPoints();
        for (label cp = 0; cp < box.nCPs(); ++cp) cps[cp] += cpMovement[passed + cp];
        box.setControlPoints(cps);
        log_ << "Writing control point positions to file\n";
        writeControlPoints(box, time_->timeName());
        const auto& u = box.parametricCoordinates();
        for (label p : box.map()) newPoints[p] += box.coordinates(u[p]) - oldPoints[p];
        passed += box.nCPs();
    }
    scalar maxMove = 0;
    for (std::size_t i = 0; i < newPoints.size(); ++i) maxMove = std::max(maxMove, mag(newPoints[i] - oldPoints[i]));
    log_ << "Max mesh movement magnitude " << num(parallel::max(maxMove)) << "\n";
    pm.points = std::move(newPoints);
    moveDecomposable(pm, oldPoints);
    // The wall functions keep their near-wall distances (v1912 recomputes
    // them only in a turbulence correct() while the mesh is changing, which
    // the design update does not flag); the models' wall distance follows.
    if (turbulence_) {
        turbulence_->deferNearWallDistance(true);
        turbulence_->meshMoved();
    }
    for (label k = 0; k < static_cast<label>(primalStates_.size()); ++k) {
        if (k != activePrimal_ && primalStates_[k].turbulence) {
            primalStates_[k].turbulence->deferNearWallDistance(true);
            primalStates_[k].turbulence->meshMoved();
        }
    }
    log_ << "Mesh movement took " << num(std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count())
         << " seconds\n";
}

scalar AdjointOptimisationSolver::objectiveAndConstraintValues() {
    // adjointSolverManager::objectiveValue (the objective solvers) then
    // constraintValues (the constraint solvers), each an objectiveManager
    // printout of the current objective values.
    const label active = activeAdjoint_;
    std::vector<scalar> constraints;
    scalar objective = 0;
    for (int pass = 0; pass < 3; ++pass)
        for (label k = 0; k < nAdjointSolvers(); ++k) {
            activateAdjoint(k);
            if (pass != (isDoubleSided_ ? 2 : isConstraint_ ? 1 : 0)) continue;
            for (bool negate : {false, true}) {
                if (negate && pass < 2) break;
                scalar total = 0;
                for (const Objective& o : objectives_) {
                    log_ << o.type << " : " << num(JCycle(o, negate)) << "\n";
                    total += o.weight * JCycle(o, negate);
                }
                log_ << "Objective function manager\n    Weighted Lagrangian  : " << num(total) << "\n\n";
                if (pass == 0)
                    objective += operatingPointWeight_ * total;
                else
                    constraints.push_back(operatingPointWeight_ * total);
            }
        }
    activateAdjoint(active);
    objectiveValue_ = objective;
    constraintValues_ = constraints;
    return objectiveValue_;
}

void AdjointOptimisationSolver::updateDesign() {
    if (topO_) {
        topOUpdateDesign();
        return;
    }
    // computeDirection: the objective and constraint values and the correction.
    objectiveAndConstraintValues();
    std::vector<scalar> direction = computeCorrection();
    if (!lineSearchType_.empty()) {
        lineSearchUpdate(direction);
        return;
    }
    // steadyOptimisation::fixedStepUpdate.
    objectiveOld_ = objectiveValue_;  // designVariablesUpdate::setOldObjectiveValue
    objectiveOldSet_ = true;
    computeEta(direction);
    applyCorrection(direction);
    writeUpdate(direction);
    if (v2412Layout_) writeCpuCostRow(1, false);
}

void AdjointOptimisationSolver::writeCpuCostRow(label lineSearchIters, bool header) {
    // v2412 designVariablesUpdate: optimisation/CPUcost, a header when the
    // loop starts and one row per design update. The totals start at one
    // cycle's solutions (the initial primal and adjoint solves).
    const label perPrimal = nPrimalSolvers();
    // (adjointNull solvers solve nothing and are not counted.)
    label perAdjoint = 0;
    for (label k = 0; k < nAdjointSolvers(); ++k)
        if (!(k == activeAdjoint_ ? isNullAdjoint_ : adjointStates_[static_cast<std::size_t>(k)].isNull)) ++perAdjoint;
    if (header) {
        cpuCostPrimalTotal_ = perPrimal;
        cpuCostAdjointTotal_ = perAdjoint;
        cpuCostLast_ = 0;
    }
    if (!parallel::master()) return;
    const int width = logPrecision() + 5;
    std::ofstream f(case_.dir() + "/optimisation/CPUcost", header ? std::ios::trunc : std::ios::app);
    auto col = [&](const std::string& v) { f << std::setw(width) << v << " "; };
    if (header) {
        for (const char* h : {"#Cycle", "LineSearchIters", "CycleCPUcost", "CyclePrimalSolutions",
                              "CycleAdjointSolutions", "TotalCPUcost", "TotalPrimalSolutions"})
            col(h);
        f << std::setw(width) << "TotalAdjointSolutions" << "\n";
        return;
    }
    const label cyclePrimal = perPrimal * lineSearchIters;
    const label cycleAdjoint = perAdjoint;
    cpuCostPrimalTotal_ += cyclePrimal;
    cpuCostAdjointTotal_ += cycleAdjoint;
    const scalar cpu = static_cast<scalar>(std::clock()) / CLOCKS_PER_SEC;
    const scalar cycleCost = cpu - cpuCostLast_;
    cpuCostLast_ = cpu;
    const int prec = logPrecision();
    col(time_->timeName());
    col(std::to_string(lineSearchIters));
    col(fmtG(cycleCost, prec));
    col(std::to_string(cyclePrimal));
    col(std::to_string(cycleAdjoint));
    col(fmtG(cpu, prec));
    col(std::to_string(cpuCostPrimalTotal_));
    f << std::setw(width) << cpuCostAdjointTotal_ << "\n";
}

void AdjointOptimisationSolver::computeEta(std::vector<scalar>& direction) {
    // shapeOptimisation::computeEta: the first step moves the boundary by
    // maxAllowedDisplacement.
    if (!etaSet_) {
        const std::vector<Vec3> mv = controlPointMovement(direction);
        scalar maxDisp = 0;
        const auto& patches = ctx_->patches();
        const label nIF = ctx_->view().m.nInternalFaces;
        (void)nIF;
        label passed = 0;
        for (const auto& box : boxes_) {
            adjoint::VolBSplinesBox moved = box;
            std::vector<Vec3> cps = box.controlPoints();
            for (label cp = 0; cp < box.nCPs(); ++cp) cps[cp] += mv[passed + cp];
            moved.setControlPoints(cps);
            const auto& u = box.parametricCoordinates();
            for (label pi : optPatches_)
                for (label i = 0; i < patches[pi].size; ++i) {
                    const label f = patches[pi].start + i;
                    const label* fv = polyMesh_->face(polyFaceOf(f));
                    for (label k = 0; k < polyMesh_->faceSize(polyFaceOf(f)); ++k) {
                        const label p = fv[k];
                        if (!box.parameterised(p)) continue;
                        maxDisp = std::max(maxDisp, mag(moved.coordinates(u[p]) - polyMesh_->points[p]));
                    }
                }
            passed += box.nCPs();
        }
        maxDisp = parallel::max(maxDisp);
        log_ << "maxAllowedDisplacement/maxDisplacement of boundary\t" << num(maxAllowedDisplacement_) << "/"
             << num(maxDisp) << "\n";
        const scalar eta = maxAllowedDisplacement_ / maxDisp;
        log_ << "Setting eta value to " << num(eta) << "\n";
        for (scalar& c : direction) c *= eta;
        eta_ = eta;
        etaSet_ = true;
    }
}

void AdjointOptimisationSolver::applyCorrection(const std::vector<scalar>& direction) {
    if (updateGeometry_) {
        moveMesh(controlPointMovement(direction));
        meshMoved_ = true;
        if (writeEachMesh_ && !v2412Layout_) {
            log_ << "  Writing new mesh points \n";
            const std::string tn = time_->timeName();
            io::writePoints(polyMesh_->points, case_.dataDir() + "/" + tn + "/polyMesh", tn + "/polyMesh",
                            case_.control().writeOptions());
        }
    }
}

void AdjointOptimisationSolver::writeUpdate(const std::vector<scalar>& direction) {
    // updateOldCorrection and write: the step actually taken.
    correction_ = direction;
    if (updateMethod_ == "conjugateGradient") {
        // conjugateGradient::updateOldCorrection: s = correction / eta.
        for (std::size_t i = 0; i < activeDesignVars_.size(); ++i) sOld_[i] = direction[activeDesignVars_[i]] / eta_;
    } else if (updateMethod_ != "steepestDescent") {
        correctionOld_ = direction;
    }
    if (!v2412Layout_) {
        // v1912 <time>/uniform/updateMethodDict, on every processor: the
        // method's own entries (its write()), then eta (when set) and the
        // correction (updateMethod::write). The entries are dictionary
        // tokens: one line each, negative zeros written as 0.
        const std::string tn = time_->timeName();
        const io::WriteOptions o = case_.control().writeOptions();
        const auto token = [this](scalar c) { return c == 0 ? std::string("0") : num(c); };
        const auto key = [](const std::string& k) { return k + std::string(k.size() < 16 ? 16 - k.size() : 1, ' '); };
        const auto list = [&](const std::vector<scalar>& v) {
            std::string r = std::to_string(v.size()) + " (";
            for (scalar c : v) r += " " + token(c);
            return r + " )";
        };
        std::string out = io::fileHeader("dictionary", tn + "/uniform", "updateMethodDict", o);
        const std::size_t na = activeDesignVars_.size();
        if (updateMethod_ == "BFGS" || updateMethod_ == "SR1" || updateMethod_ == "DBFGS") {
            out += key(updateMethod_ == "DBFGS" ? "HessianOld" : "HessianInvOld") + std::to_string(na) + " " +
                   std::to_string(na) + " (";
            for (std::size_t r = 0; r < na; ++r) {
                out += " (";
                for (std::size_t c = 0; c < na; ++c)
                    out += " " + token(hessianInvOld_.size() == na * na ? hessianInvOld_[r * na + c] : scalar(r == c));
                out += " )";
            }
            out += " );\n\n" + key("derivativesOld") + list(derivativesOld_) + ";\n\n" + key("correctionOld") +
                   list(correctionOld_) + ";\n\n" + key("counter") + std::to_string(bfgsCounter_) + ";\n\n";
        } else if (updateMethod_ == "conjugateGradient") {
            out += key("dxOld") + list(dxOld_) + ";\n\n" + key("sOld") + list(sOld_) + ";\n\n" + key("counter") +
                   std::to_string(bfgsCounter_) + ";\n\n" + key("nDVs") + std::to_string(correction_.size()) + ";\n\n";
        }
        if (etaSet_) out += key("eta") + token(eta_) + ";\n\n";
        out += key("correction") + list(correction_) + ";\n\n\n" + io::fileFooter();
        std::filesystem::create_directories(case_.dataDir() + "/" + tn + "/uniform");
        io::writeFileContents(case_.dataDir() + "/" + tn + "/uniform/updateMethodDict", out, o.compress);
    }
    if (parallel::master() && !v2412Layout_) {
        const std::string tn = time_->timeName();
        if (cumulativeCorrection_.empty()) cumulativeCorrection_.assign(correction_.size(), 0);
        std::string cf, ccf;
        for (std::size_t i = 0; i < correction_.size(); ++i) {
            cumulativeCorrection_[i] += correction_[i];
            cf += std::to_string(i) + " " + num(correction_[i]) + "\n";
            ccf += std::to_string(i) + " " + num(cumulativeCorrection_[i]) + "\n";
        }
        const std::string dir = case_.dir() + "/optimisation/correction/";
        io::writeFileContents(dir + "correction" + tn, cf, false);
        io::writeFileContents(dir + "cumulativeCorrection" + tn, ccf, false);
    }
    if (updateMethod_ == "SQP") writeMeritFunction();
    if (isqp_) {
        // ISQP::updateOldCorrection, then SQPBase::writeMeritFunction
        // (labelled with the cycle count).
        isqp_->setCorrection(direction);
        lamdas_ = isqp_->lamdas();
        writeMeritFunction(static_cast<double>(isqp_->counter()));
    }
    // volumetricBSplinesDesignVariables::evolveNumber.
    if (v2412Layout_) updateShapeBounds();
}

scalar AdjointOptimisationSolver::meritFunction() {
    // optimisationType::computeMeritFunction: the current (cycle) objective
    // and constraint values; SQP adds mu |constraints| (mu raised to
    // max|lamda| + 2 delta whenever it falls below max|lamda| + delta).
    objectiveAndConstraintValues();
    if (updateMethod_ == "ISQP") {
        // ISQP::computeMeritFunction: mu = max(pos(c) lamda) + delta, the
        // violated constraints only.
        const std::vector<scalar> lamdas = isqp_ ? isqp_->lamdas() : std::vector<scalar>(constraintValues_.size(), 1);
        scalar mx = -std::numeric_limits<scalar>::max(), sumC = 0;
        for (std::size_t c = 0; c < constraintValues_.size(); ++c) {
            const scalar pos = constraintValues_[c] >= 0 ? 1 : 0;
            mx = std::max(mx, pos * lamdas[c]);
            sumC += pos * constraintValues_[c];
        }
        mu_ = mx + sqpDelta_;
        return objectiveValue_ + mu_ * sumC;
    }
    if (updateMethod_ != "SQP") return objectiveValue_;
    scalar maxLamda = 0;
    for (scalar l : lamdas_) maxLamda = std::max(maxLamda, std::abs(l));
    if (mu_ < maxLamda + sqpDelta_) mu_ = maxLamda + 2 * sqpDelta_;
    scalar sumC = 0;
    for (scalar c : constraintValues_) sumC += std::abs(c);
    return objectiveValue_ + mu_ * sumC;
}

void AdjointOptimisationSolver::writeMeritFunction(double cycle) {
    // SQP::write: optimisation/objective/<start time>/meritFunction, one row
    // per update (labelled with the previous cycle).
    if (!parallel::master()) return;
    const int prec = logPrecision();
    const int width = prec + 6;
    const int cw = static_cast<int>(lamdas_.size()) * (width + 1) + 2;
    scalar constraintPart = 0;
    // (ISQP::meritFunctionConstraintPart: the violated constraints only)
    for (scalar c : constraintValues_) constraintPart += updateMethod_ == "ISQP" ? (c >= 0 ? c : 0) : std::abs(c);
    std::ofstream f(objectiveDir_ + "/meritFunction", meritFileStarted_ ? std::ios::app : std::ios::trunc);
    if (!meritFileStarted_)
        f << "#" << " " << std::setw(width) << "merit" << " " << std::setw(width) << "J" << " " << std::setw(cw)
          << "lamdas" << " " << std::setw(cw) << "constraints" << " " << std::setw(width) << "mu" << " "
          << std::setw(width) << "constraintContr" << "\n";
    f << fmtG(cycle >= 0 ? cycle : time_->value() - 1, prec) << " " << std::setw(width)
      << fmtG(objectiveValue_ + mu_ * constraintPart, prec) << " " << std::setw(width) << fmtG(objectiveValue_, prec)
      << " " << "(";
    for (scalar l : lamdas_) f << std::setw(width) << fmtG(l, prec) << " ";
    f << std::setw(3) << ")(";
    for (scalar c : constraintValues_) f << std::setw(width) << fmtG(c, prec) << " ";
    // (v2412 writes the constraint contribution mu*sum|c|; v1912 sum|c|.)
    f << std::setw(2) << ") " << std::setw(width) << fmtG(mu_, prec) << " " << std::setw(width)
      << fmtG(v2412Layout_ ? mu_ * constraintPart : constraintPart, prec) << "\n";
    meritFileStarted_ = true;
}

void AdjointOptimisationSolver::lineSearchUpdate(std::vector<scalar>& direction) {
    // steadyOptimisation::lineSearchUpdate with ArmijoConditions: store the
    // design, then try steps along the direction (each with a full primal
    // solve) until the Armijo condition holds or maxIters is reached.
    const std::vector<Vec3> pointsInit = polyMesh_->points;
    std::vector<std::vector<Vec3>> cpsInit;
    for (const auto& box : boxes_) cpsInit.push_back(box.controlPoints());
    // v2412 designVariablesUpdate::computeDirection scales the first
    // correction to maxInitChange before the line search starts.
    if (v2412Layout_) computeEta(direction);
    const scalar oldMerit = meritFunction();
    objectiveOld_ = objectiveValue_;  // designVariablesUpdate::setOldObjectiveValue
    objectiveOldSet_ = true;
    // updateMethod::meritFunctionDirectionalDerivative: the derivatives
    // times the update method's correction (v1912: before any eta scaling).
    scalar dirDeriv = 0;
    for (std::size_t i = 0; i < direction.size(); ++i) dirDeriv += objectiveSens_[i] * direction[i];
    if (updateMethod_ == "SQP") {  // SQP::meritFunctionDirectionalDerivative
        scalar sumC = 0;
        for (scalar c : constraintValues_) sumC += std::abs(c);
        dirDeriv -= mu_ * sumC;
    } else if (updateMethod_ == "ISQP") {  // ISQP: the violated constraints
        scalar sumC = 0;
        for (scalar c : constraintValues_) sumC += (c >= 0 ? 1 : 0) * c;
        dirDeriv -= mu_ * sumC;
    }
    // lineSearch::reset.
    if (extrapolateInitialStep_ && lineSearchIter_ != 0) {
        step_ = std::max(std::min(step_ * prevMeritDeriv_ / dirDeriv, scalar(1)), minStep_);
        log_ << "\n------- Computing initial step-------\nold dphi(0) " << num(prevMeritDeriv_) << "\ndphi(0) "
             << num(dirDeriv) << "\nSetting initial step value " << num(step_) << "\n\n";
    } else {
        step_ = initialStep_;
    }
    for (label iter = 0; iter < lineSearchMaxIters_; ++iter) {
        // (v2412 counts the iterations from 1)
        log_ << "\n- - - - - - - - - - - - - - -\nLine search iteration " << iter + (v2412Layout_ ? 1 : 0)
             << "\n- - - - - - - - - - - - - - -\n\n";
        // shapeOptimisation::update(direction): eta (first time only, in
        // place), then the step.
        computeEta(direction);
        std::vector<scalar> correction = direction;
        for (scalar& c : correction) c *= step_;
        applyCorrection(correction);
        for (label pi = 0; pi < nPrimalSolvers(); ++pi) {
            activatePrimal(pi);
            subCycledSolve(false);
        }
        const scalar newMerit = meritFunction();
        // ArmijoConditions::converged.
        const scalar extrapolated = oldMerit + c1_ * step_ * dirDeriv;
        log_ << "New merit function value " << num(newMerit) << "\nOld merit function value " << num(oldMerit)
             << "\nExtrapolated merit function value " << num(extrapolated) << "\n";
        const bool converged = newMerit < extrapolated;
        const bool last = iter == lineSearchMaxIters_ - 1;
        if (converged || last) {
            if (converged)
                log_ << "Line search converged in " << iter + 1 << " iterations.\n";
            else
                log_ << "Line search reached max. number of iterations.\nProceeding to the next optimisation "
                        "cycle\n";
            std::vector<scalar> scaled = direction;
            for (scalar& c : scaled) c *= step_;
            writeUpdate(scaled);
            if (v2412Layout_) writeCpuCostRow(iter + 1, false);
            // lineSearch::operator++: <time>/uniform/lineSearch.
            ++lineSearchIter_;
            prevMeritDeriv_ = dirDeriv;
            if (parallel::master()) {
                const std::string tn = time_->timeName();
                io::WriteOptions o = case_.control().writeOptions();
                o.binary = false;
                std::string out = io::fileHeader("dictionary", tn + "/uniform", "lineSearch", o);
                out += "prevMeritDeriv  " + num(prevMeritDeriv_) + ";\n\niter            " +
                       std::to_string(lineSearchIter_) + (v2412Layout_ ? ";\n" : ";\n\n\n") + io::fileFooter();
                std::filesystem::create_directories(case_.dataDir() + "/" + tn + "/uniform");
                io::writeFileContents(case_.dataDir() + "/" + tn + "/uniform/lineSearch", out, false);
            }
            if (v2412Layout_) optimisationConverged_ = checkConvergenceV2412(scaled);
            break;
        }
        // optMeshMovementVolumetricBSplines::resetDesignVariables.
        log_ << "optMeshMovement:: reseting mesh points\n";
        {
            PolyMesh& pm = const_cast<PolyMesh&>(*polyMesh_);
            const std::vector<Vec3> movedPoints = pm.points;
            pm.points = pointsInit;
            moveDecomposable(pm, movedPoints);
            if (turbulence_) {
                turbulence_->deferNearWallDistance(true);
                turbulence_->meshMoved();
            }
        }
        for (std::size_t b = 0; b < boxes_.size(); ++b) boxes_[b].setControlPoints(cpsInit[b]);
        // ArmijoConditions::updateStep.
        if (stepUpdateType_ == "bisection") {
            step_ *= stepRatio_;
        } else {
            log_ << "f(0)" << num(oldMerit) << "\nf(a0)" << num(newMerit) << "\ndf(0)" << num(dirDeriv) << "\na0 "
                 << num(step_) << "\n";
            const scalar coeff1 = (newMerit - dirDeriv * step_ - oldMerit) * (scalar(1) / (step_ * step_));
            const scalar tempStep = -0.5 * dirDeriv / coeff1;
            step_ = tempStep < stepRatio_ * step_ ? stepRatio_ * step_ : tempStep;
        }
        log_ << "Using step " << num(step_) << "\n";
    }
}

// ---- sensitivities ------------------------------------------------------------------------

namespace {

// Derivatives of a face's centre, area vector and unit normal with respect
// to its vertex k (deltaBoundary::makeFaceCentresAndAreas_d with p_d = I
// at k).
void pointDerivatives(const std::vector<Vec3>& p, std::size_t k, Tensor& dCf, Tensor& dSf, Tensor& dnf) {
    std::vector<Tensor> pd(p.size(), Tensor{});
    pd[k] = Tensor{1, 0, 0, 0, 1, 0, 0, 0, 1};
    adjoint::faceCentreAndAreaDerivatives(p, pd, dCf, dSf, dnf);
}

}  // namespace

void AdjointOptimisationSolver::computeSensitivities() {
    if (topO_) {
        topOSensitivities();
        return;
    }
    const fv::FvContext& ctx = *ctx_;
    const FvMeshView m = ctx.view().m;
    const label nc = ctx.nCells();
    const label nIF = m.nInternalFaces;
    const auto& patches = ctx.patches();
    const fv::volScalarField& nuEff = turbulence_->nuEff();
    const fv::volVectorField& U = *U_;
    const fv::volVectorField& Ua = *Ua_;
    const fv::volScalarField& pa = *pa_;

    auto gradU = fv::fvc::grad(U, schemes_.grad("grad(" + primalName(U.name()) + ")"));
    auto gradUa = fv::fvc::grad(Ua, schemes_.grad("grad(" + Ua.name() + ")"));
    auto gradp = fv::fvc::grad(*p_, schemes_.grad("grad(" + primalName(p_->name()) + ")"));
    mem::synchronize();
    const auto activePatch = [&](label pi) { return patches[pi].type != "empty" && patches[pi].size > 0; };
    // On walls grad(U) is nf*snGrad(U).
    for (label pi = 0; pi < static_cast<label>(patches.size()); ++pi) {
        if (!isWallPatchType(patches[pi].type)) continue;
        for (label i = 0; i < patches[pi].size; ++i) {
            const label f = patches[pi].start + i, b = f - nIF;
            const Vec3 sn = (U.boundary().data()[b] - U.internal().data()[m.owner[f]]) * m.deltaCoeffs[f];
            gradU.boundary().data()[b] = outer(unitNormal(m, f), sn);
        }
    }
    const Tensor* gUi = gradU.internal().data();
    const Tensor* gUb = gradU.boundary().data();
    const Tensor* gUai = gradUa.internal().data();
    const Tensor* gUab = gradUa.boundary().data();
    const scalar* nui = nuEff.internal().data();
    const scalar* nub = nuEff.boundary().data();

    // stressX/Y/Z: the rows of nuEff*(grad(U) + grad(U)^T), and their gradients.
    fv::volVectorField sX(ctx, "stressX", Vec3{}, "calculated"), sY(ctx, "stressY", Vec3{}, "calculated"),
        sZ(ctx, "stressZ", Vec3{}, "calculated");
    // nuEff*Ua & (grad(U) + grad(U)^T), for term 4.
    fv::volVectorField w(ctx, "((nuEff*Ua)&(grad(U)+grad(U).T()))", Vec3{}, "calculated");
    mem::synchronize();
    const auto rows = [](const Tensor& g, scalar nu, Vec3& x, Vec3& y, Vec3& z) {
        const Tensor s = nu * (g + transpose(g));
        x = {s.xx, s.xy, s.xz};
        y = {s.yx, s.yy, s.yz};
        z = {s.zx, s.zy, s.zz};
    };
    for (label c = 0; c < nc; ++c) {
        rows(gUi[c], nui[c], sX.internal().data()[c], sY.internal().data()[c], sZ.internal().data()[c]);
        w.internal().data()[c] = dot(nui[c] * Ua.internal().data()[c], gUi[c] + transpose(gUi[c]));
    }
    for (label pi = 0; pi < static_cast<label>(patches.size()); ++pi) {
        if (!activePatch(pi)) continue;
        for (label i = 0; i < patches[pi].size; ++i) {
            const label b = patches[pi].start + i - nIF;
            rows(gUb[b], nub[b], sX.boundary().data()[b], sY.boundary().data()[b], sZ.boundary().data()[b]);
            w.boundary().data()[b] = dot(nub[b] * Ua.boundary().data()[b], gUb[b] + transpose(gUb[b]));
        }
    }
    sX.updateGhosts();
    sY.updateGhosts();
    sZ.updateGhosts();
    w.updateGhosts();
    auto gSX = fv::fvc::grad(sX, schemes_.grad("grad(stressX)"));
    auto gSY = fv::fvc::grad(sY, schemes_.grad("grad(stressY)"));
    auto gSZ = fv::fvc::grad(sZ, schemes_.grad("grad(stressZ)"));
    auto gW = fv::fvc::grad(w, schemes_.grad("grad(" + w.name() + ")"));
    mem::synchronize();
    const Tensor* gpX = gSX.internal().data();
    (void)gpX;

    // The adjoint mesh movement source -div(flowTerm^T).
    const Vec3* Ui = U.internal().data();
    const Vec3* Ub = U.boundary().data();
    const Vec3* Uai = Ua.internal().data();
    const Vec3* Uab = Ua.boundary().data();
    const scalar* pai = pa.internal().data();
    const scalar* pab = pa.boundary().data();
    const Vec3* gpi = gradp.internal().data();
    const Vec3* gpb = gradp.boundary().data();
    const scalar* lim = atcLimiter_.data();
    const bool atc = atcModel_ == "standard";
    const auto flow = [&](const Tensor& gU, const Tensor& gUa, const Vec3& u, const Vec3& ua, const Vec3& gp, scalar nu,
                          scalar paV, scalar mask) {
        Tensor t{};
        if (atc) t = -(outer(dot(gU, ua), u) * mask);
        t = t - outer(gp, ua);
        t = t - nu * innerTT(gU, gUa + transpose(gUa));
        return std::make_pair(t, paV * gU);
    };
    // flowTerm^T (FIBase gradDxDbMult; the adjoint mesh movement source is
    // -div of it).
    // Term 6 of the flow term: the adjoint turbulence model's.
    std::vector<Tensor> turbTerm;
    if (sa_) turbTerm = saFISensitivityTerm();
    if (sst_) turbTerm = sstFISensitivityTerm();
    mem::synchronize();
    fv::volTensorField ft(ctx, "flowTerm.T()", Tensor{}, "calculated");
    mem::synchronize();
    for (label c = 0; c < nc; ++c) {
        auto [t, t5] = flow(gUi[c], gUai[c], Ui[c], Uai[c], gpi[c], nui[c], pai[c], lim[c]);
        const Tensor term4 = -(nui[c] * innerTT(gUai[c], gUi[c] + transpose(gUi[c]))) + gW.internal().data()[c];
        Tensor total = t + term4 + t5;
        if (!turbTerm.empty()) total = total + transpose(turbTerm[c]);
        ft.internal().data()[c] = transpose(total);
    }
    for (label pi = 0; pi < static_cast<label>(patches.size()); ++pi) {
        if (!activePatch(pi)) continue;
        for (label i = 0; i < patches[pi].size; ++i) {
            const label f = patches[pi].start + i, b = f - nIF;
            auto [t, t5] = flow(gUb[b], gUab[b], Ub[b], Uab[b], gpb[b], nub[b], pab[b], lim[m.owner[f]]);
            const Tensor term4 = Uab[b].x * gSX.boundary().data()[b] + Uab[b].y * gSY.boundary().data()[b] +
                                 Uab[b].z * gSZ.boundary().data()[b];
            Tensor total = t + term4 + t5;
            if (!turbTerm.empty()) total = total + transpose(turbTerm[nc + b]);
            ft.boundary().data()[b] = transpose(total);
        }
    }
    if (v2412Layout_) {
        // v2412 (incompressibleAdjointSolver::accumulateGradDxDbMultiplier):
        // term 4 is grad(Ua & stress) - (grad(Ua) & stress) in every cell,
        // stress = nuEff*twoSymm(grad(U)) with the wall-corrected grad(U),
        // and the flow term has zeroGradient patches.
        fv::volVectorField w2(ctx, "(Ua&stress)", Vec3{}, "calculated");
        mem::synchronize();
        for (label c = 0; c < nc; ++c) w2.internal().data()[c] = dot(Uai[c], nui[c] * (gUi[c] + transpose(gUi[c])));
        for (label pi = 0; pi < static_cast<label>(patches.size()); ++pi) {
            if (!activePatch(pi)) continue;
            for (label i = 0; i < patches[pi].size; ++i) {
                const label b = patches[pi].start + i - nIF;
                w2.boundary().data()[b] = dot(Uab[b], nub[b] * (gUb[b] + transpose(gUb[b])));
            }
        }
        w2.updateGhosts();
        auto gW2 = fv::fvc::grad(w2, schemes_.grad("grad(" + w2.name() + ")"));
        mem::synchronize();
        for (label c = 0; c < nc; ++c) {
            auto [t, t5] = flow(gUi[c], gUai[c], Ui[c], Uai[c], gpi[c], nui[c], pai[c], lim[c]);
            const Tensor stress = nui[c] * (gUi[c] + transpose(gUi[c]));
            const Tensor term4 = gW2.internal().data()[c] - innerTT(gUai[c], stress);
            Tensor total = t + term4 + t5;
            if (!turbTerm.empty()) total = total + transpose(turbTerm[c]);
            // Term 7: the objectives' gradDxDbMultiplier.
            for (const Objective& o : objectives_)
                if (!o.gradDxDbMultCell.empty()) total = total + o.weight * o.gradDxDbMultCell[c];
            ft.internal().data()[c] = transpose(total);
        }
        for (label pi = 0; pi < static_cast<label>(patches.size()); ++pi) {
            if (!activePatch(pi)) continue;
            for (label i = 0; i < patches[pi].size; ++i) {
                const label f = patches[pi].start + i;
                ft.boundary().data()[f - nIF] = ft.internal().data()[m.owner[f]];
            }
        }
    }
    ft.updateGhosts();
    // Each v2412 sensitivity type owns its gradDxDbMult: the adjoint eikonal
    // term one adds with its mesh movement must not reach the next (an SI
    // after an ESI). Every type starts from this copy.
    std::vector<Tensor> ftInit;
    mem::synchronize();
    ftInit.assign(ft.internal().data(), ft.internal().data() + nc);
    ftInit.insert(ftInit.end(), ft.boundary().data(), ft.boundary().data() + ctx.view().nBoundaryFaces);
    const auto resetFt = [&] {
        mem::synchronize();
        std::copy(ftInit.begin(), ftInit.begin() + nc, ft.internal().data());
        std::copy(ftInit.begin() + nc, ftInit.end(), ft.boundary().data());
        ft.updateGhosts();
    };

    // The initial ma and da: every sensitivity type solves them afresh.
    std::vector<Vec3> maInit;
    std::vector<scalar> daInit;
    mem::synchronize();
    if (ma_) {
        maInit.assign(ma_->internal().data(), ma_->internal().data() + nc);
        maInit.insert(maInit.end(), ma_->boundary().data(), ma_->boundary().data() + ctx.view().nBoundaryFaces);
    }
    if (da_) {
        daInit.assign(da_->internal().data(), da_->internal().data() + nc);
        daInit.insert(daInit.end(), da_->boundary().data(), da_->boundary().data() + ctx.view().nBoundaryFaces);
    }
    const auto resetMa = [&] {
        mem::synchronize();
        std::copy(maInit.begin(), maInit.begin() + nc, ma_->internal().data());
        std::copy(maInit.begin() + nc, maInit.end(), ma_->boundary().data());
        ma_->updateGhosts();
    };
    const label nb = ctx.view().nBoundaryFaces;
    // The adjoint eikonal equation (distance sensitivities).
    const auto solveEikonal = [&](const SensitivitySpec& sp) {
        mem::synchronize();
        std::copy(daInit.begin(), daInit.begin() + nc, da_->internal().data());
        std::copy(daInit.begin() + nc, daInit.end(), da_->boundary().data());
        da_->updateGhosts();
        eikonalIters_ = sp.eikonalIters;
        eikonalTolerance_ = sp.eikonalTolerance;
        eikonalEpsilon_ = sp.eikonalEpsilon;
        sensPatches_ = sp.surfacePatches;
        solveAdjointEikonal(saDistanceSensitivities());
        daWritten_ = true;
    };
    // sensitivitySurface / sensitivitySurfacePoints face sensitivities
    // (times the face area when includeSurfaceArea): the adjoint eikonal
    // and mesh movement equations first.
    const auto surfaceFaceSens = [&](const SensitivitySpec& sp) {
        if (v2412Layout_) resetFt();
        std::vector<Vec3> distanceSens;
        if (sp.includeDistance) {
            solveEikonal(sp);
            log_ << "Calculating distance sensitivities \n";
            distanceSens = eikonalDistanceSensitivities();
        }
        if (sp.includeMeshMovement) {
            resetMa();
            Array<Vec3> source(nc);
            if (v2412Layout_ && sp.includeDistance) {
                // v2412 adds the adjoint eikonal FI term to gradDxDbMult
                // itself (zeroGradient patches), so the face multipliers
                // see it too.
                const std::vector<Tensor> e = eikonalFISensitivityTerm();
                mem::synchronize();
                for (label c = 0; c < nc; ++c) ft.internal().data()[c] = ft.internal().data()[c] + transpose(e[c]);
                for (label pi = 0; pi < static_cast<label>(patches.size()); ++pi) {
                    if (!activePatch(pi)) continue;
                    for (label i = 0; i < patches[pi].size; ++i) {
                        const label f = patches[pi].start + i;
                        ft.boundary().data()[f - nIF] = ft.internal().data()[m.owner[f]];
                    }
                }
                ft.updateGhosts();
            }
            if (v2412Layout_) {
                // v2412: -div(Sf & reverseLinear(gradDxDbMult)).
                mem::synchronize();
                std::vector<Vec3> acc(static_cast<std::size_t>(nc), Vec3{});
                const Tensor* fi = ft.internal().data();
                const Tensor* fb = ft.boundary().data();
                for (label f = 0; f < nIF; ++f) {
                    const scalar w = m.weights[f];
                    const Tensor tf = (1 - w) * fi[m.owner[f]] + w * fi[m.neighbour[f]];
                    const Vec3 flux = dot(m.Sf[f], tf);
                    acc[static_cast<std::size_t>(m.owner[f])] += flux;
                    acc[static_cast<std::size_t>(m.neighbour[f])] -= flux;
                }
                for (label pi = 0; pi < static_cast<label>(patches.size()); ++pi) {
                    if (!activePatch(pi)) continue;
                    for (label i = 0; i < patches[pi].size; ++i) {
                        const label f = patches[pi].start + i;
                        acc[static_cast<std::size_t>(m.owner[f])] += dot(m.Sf[f], fb[f - nIF]);
                    }
                }
                for (label c = 0; c < nc; ++c) source.data()[c] = -acc[static_cast<std::size_t>(c)] / m.V[c];
            } else {
                auto divFt = fv::fvc::div(ft);
                mem::synchronize();
                for (label c = 0; c < nc; ++c) source.data()[c] = -divFt.internal().data()[c];
            }
            if (sp.includeDistance && !v2412Layout_) {
                // source -= div(adjointEikonalSolver::getFISensitivityTerm().T()).
                const std::vector<Tensor> e = eikonalFISensitivityTerm();
                fv::volTensorField eT(ctx, "distanceSensFI.T()", Tensor{}, "calculated");
                mem::synchronize();
                for (label c = 0; c < nc; ++c) eT.internal().data()[c] = transpose(e[c]);
                for (label pi = 0; pi < static_cast<label>(patches.size()); ++pi) {
                    if (!activePatch(pi)) continue;
                    for (label i = 0; i < patches[pi].size; ++i) {
                        const label b = patches[pi].start + i - nIF;
                        eT.boundary().data()[b] = transpose(e[nc + b]);
                    }
                }
                eT.updateGhosts();
                const auto divE = fv::fvc::div(eT);
                mem::synchronize();
                for (label c = 0; c < nc; ++c) source.data()[c] -= divE.internal().data()[c];
            }

            // laplacian(ma) + source = 0.
            fv::volVectorField& ma = *ma_;
            for (label iter = 0; iter < sp.meshMovementIters; ++iter) {
                log_ << "Adjoint Mesh Movement Iteration: " << iter << "\n";
                fv::fvVectorMatrix maEqn =
                    fv::fvm::laplacian(scalar(1), ma, schemes_.laplacian("laplacian(" + ma.name() + ")"),
                                       schemes_.grad("grad(" + ma.name() + ")"));
                maEqn.addSource(source, -1);
                const auto perf = maEqn.solve(linearSolver(v2412Layout_ ? std::string("ma") : ma.name()));
                logSolve(perf, false);
                scalar r2 = 0;
                for (const auto& sperf : perf) r2 += sperf.initialResidual * sperf.initialResidual;
                const scalar residual = std::sqrt(r2);
                mem::synchronize();
                scalar mx = 0;
                for (label c = 0; c < nc; ++c) mx = std::max(mx, mag(ma.internal().data()[c]));
                mx = parallel::max(mx);
                log_ << "Max ma " << num(mx) << "\n";
                logExecutionTime();
                if (residual < sp.meshMovementTolerance) {
                    log_ << "\n***Reached adjoint mesh movement convergence limit, iteration " << iter << "***\n\n";
                    break;
                }
            }

            maWritten_ = true;
            log_ << "Calculating mesh movement sensitivities \n";
        }
        const std::vector<Vec3> wallShape = sa_ ? saWallShapeSensitivities() : std::vector<Vec3>{};
        mem::synchronize();
        // sensitivitySurface::addGeometricSens: the objectives' d(Sf)/dx
        // terms summed at the patch points (over the point's faces of each
        // patch, then over the patches) and averaged back to the faces.
        std::vector<Vec3> geomFace;
        if (sp.type == "surface" && sp.includeObjective) {
            const PolyMesh& pm = *polyMesh_;
            std::vector<Vec3> global(static_cast<std::size_t>(pm.nPoints()), Vec3{}), patchVal(global.size());
            std::vector<char> touched(global.size(), 0);
            for (label pi : sp.patches) {
                std::vector<label> pts;
                for (label i = 0; i < patches[pi].size; ++i) {
                    const label f = patches[pi].start + i, b = f - nIF;
                    Vec3 mult{};
                    for (const Objective& o : objectives_)
                        if (!o.dSdbMult.empty()) mult += o.weight * o.dSdbMult[b];
                    const label* fv = pm.face(polyFaceOf(f));
                    const label n = pm.faceSize(polyFaceOf(f));
                    std::vector<Vec3> fp(n);
                    for (label k = 0; k < n; ++k) fp[k] = pm.points[fv[k]];
                    for (label k = 0; k < n; ++k) {
                        if (!touched[fv[k]]) {
                            touched[fv[k]] = 1;
                            patchVal[fv[k]] = Vec3{};
                            pts.push_back(fv[k]);
                        }
                        Tensor dCf, dSf, dnf;
                        pointDerivatives(fp, static_cast<std::size_t>(k), dCf, dSf, dnf);
                        patchVal[fv[k]] += dot(mult, dSf);
                    }
                }
                for (label p : pts) {
                    global[p] += patchVal[p];
                    touched[p] = 0;
                }
            }
            geomFace.assign(nb, Vec3{});
            for (label pi : sp.patches)
                for (label i = 0; i < patches[pi].size; ++i) {
                    const label f = patches[pi].start + i;
                    const label* fv = pm.face(polyFaceOf(f));
                    const label n = pm.faceSize(polyFaceOf(f));
                    Vec3 avg{};
                    for (label k = 0; k < n; ++k) avg += global[fv[k]];
                    avg /= scalar(n);
                    geomFace[f - nIF] = avg / m.magSf[f];
                }
        }
        std::vector<Vec3> faceSens(nb, Vec3{});
        for (label pi : sp.surfacePatches) {
            for (label i = 0; i < patches[pi].size; ++i) {
                const label f = patches[pi].start + i, b = f - nIF, c = m.owner[f];
                const Vec3 nf = unitNormal(m, f);
                const scalar dc = m.deltaCoeffs[f];
                const Vec3 snUa = (Uab[b] - Uai[c]) * dc;
                const Vec3 snU = (Ub[b] - Ui[c]) * dc;
                Vec3 stressTerm = -(dot(snUa, snU)) * nub[b] * nf;
                Vec3 gradStressTerm{};
                if (sp.includeGradStress) {
                    gradStressTerm = -(dot(Uab[b], nf) * gpb[b]);
                    const Tensor gs = Uab[b].x * gSX.boundary().data()[b] + Uab[b].y * gSY.boundary().data()[b] +
                                      Uab[b].z * gSZ.boundary().data()[b];
                    gradStressTerm += dot(gs, nf);
                }
                const scalar tt = dot(snUa, nf) * dot(nf, snU);
                if (sp.includeTransposeStresses) stressTerm -= nub[b] * tt * nf;
                if (sp.includeDivTerm) stressTerm += scalar(1. / 3.) * nub[b] * tt * nf;
                Vec3 pressureTerm{};
                if (sp.includePressure) pressureTerm = (pab[b] * dot(nf, snU)) * nf;
                Vec3 dxdbTot{};
                if (sp.includeObjective)
                    for (const Objective& o : objectives_)
                        if (!o.dxdbDirectMult.empty()) dxdbTot += o.weight * o.dxdbDirectMult[b];
                const Vec3 adjointTM = wallShape.empty() ? Vec3{} : wallShape[b];
                Vec3 fs = stressTerm + gradStressTerm + pressureTerm + adjointTM + dxdbTot;
                if (!geomFace.empty()) fs += geomFace[b] + Vec3{};
                if (sp.includeDistance) fs += distanceSens[b];
                if (sp.includeMeshMovement) {
                    const Vec3 snMa = (ma_->boundary().data()[b] - ma_->internal().data()[c]) * dc;
                    fs += -snMa;
                }
                faceSens[b] = sp.includeSurfaceArea ? fs * m.magSf[f] : fs;
            }
        }

        return faceSens;
    };

    // Objective multipliers of the parameterised types (SIBase/FIBase):
    // d(Sf)/db per face, dx/db (direct) times the face area.
    std::vector<Vec3> dSfdbMultCP(nb, Vec3{}), dxdbDirectMultCP(nb, Vec3{});
    for (label pi = 0; pi < static_cast<label>(patches.size()); ++pi)
        for (label i = 0; i < patches[pi].size; ++i) {
            const label f = patches[pi].start + i, b = f - nIF;
            for (const Objective& o : objectives_) {
                if (!o.dSdbMult.empty()) dSfdbMultCP[b] += o.weight * o.dSdbMult[b] * scalar(1);
                if (!o.dxdbDirectMult.empty()) dxdbDirectMultCP[b] += o.weight * o.dxdbDirectMult[b] * m.magSf[f];
            }
        }

    // Global control-point lists over the boxes.
    label nCPs = 0;
    for (const auto& box : boxes_) nCPs += box.nCPs();
    const PolyMesh& pmesh = *polyMesh_;
    // sum over the faces of mult & d(Cf)/db (or d(Sf)/db) of every control
    // point (NURBS3DVolume::computeControlPointSensitivities and
    // dndbBasedSensitivities).
    const auto cpFaceSensitivities = [&](const std::vector<Vec3>& mult, const std::vector<label>& sensPatches,
                                         bool areaDerivative) {
        std::vector<Vec3> out(static_cast<std::size_t>(nCPs), Vec3{});
        label passed = 0;
        for (const auto& box : boxes_) {
            const auto& u = box.parametricCoordinates();
            for (label cp = 0; cp < box.nCPs(); ++cp) {
                Vec3 sum{};
                for (label pi : sensPatches)
                    for (label i = 0; i < patches[pi].size; ++i) {
                        const label f = patches[pi].start + i, b = f - nIF;
                        const label* fv = pmesh.face(polyFaceOf(f));
                        const label n = pmesh.faceSize(polyFaceOf(f));
                        std::vector<Vec3> pts(n);
                        std::vector<Tensor> pd(n, Tensor{});
                        bool any = false;
                        for (label k = 0; k < n; ++k) {
                            pts[k] = pmesh.points[fv[k]];
                            if (box.parameterised(fv[k])) {
                                const scalar bk = box.cpDerivative(u[fv[k]], cp);
                                pd[k] = Tensor{bk, 0, 0, 0, bk, 0, 0, 0, bk};
                                any = any || bk != 0;
                            }
                        }
                        if (!any) continue;
                        Tensor dCf, dSf, dnf;
                        adjoint::faceCentreAndAreaDerivatives(pts, pd, dCf, dSf, dnf);
                        sum += dot(mult[b], areaDerivative ? dSf : dCf);
                    }
                out[passed + cp] = sum;
            }
            box.boundMovement(out.data() + passed);
            passed += box.nCPs();
        }
        return out;
    };
    // volumetricBSplinesFI: the volume integrals of gradDxDbMult (and of the
    // distance term) with grad(dx/db), dx/db interpolated from the points to
    // the cells (pointVolInterpolation: inverse-distance weights; boundary
    // faces take the mean of their points).
    std::vector<std::vector<label>> cellPoints;
    std::vector<std::vector<scalar>> cellWeights;
    // Volume-based objectives: sum of weight * divDxDbMultiplier per cell
    // (shapeDesignVariables: dVdb = sum(divDxDbMult * div(dx/db) V)).
    std::vector<scalar> divDxDbMult;
    for (const Objective& o : objectives_) {
        if (o.divDxDbMult.empty()) continue;
        if (divDxDbMult.empty()) divDxDbMult.assign(static_cast<std::size_t>(nc), 0);
        for (label c = 0; c < nc; ++c) divDxDbMult[c] += o.weight * o.divDxDbMult[c];
    }
    std::vector<Vec3> dVdbSens;
    const auto fiSensitivities = [&](const fv::volTensorField& gradDxDbMult, const std::vector<Tensor>& distanceFI,
                                     std::vector<Vec3>& flowSens, std::vector<Vec3>& distSens) {
        if (cellPoints.empty()) {
            cellPoints.assign(static_cast<std::size_t>(nc), {});
            for (label f = 0; f < pmesh.nFaces(); ++f) {
                const label* fv = pmesh.face(f);
                for (label k = 0; k < pmesh.faceSize(f); ++k) {
                    cellPoints[pmesh.owner[f]].push_back(fv[k]);
                    if (f < pmesh.nInternalFaces()) cellPoints[pmesh.neighbour[f]].push_back(fv[k]);
                }
            }
            cellWeights.assign(static_cast<std::size_t>(nc), {});
            for (label c = 0; c < nc; ++c) {
                auto& cp = cellPoints[c];
                std::sort(cp.begin(), cp.end());
                cp.erase(std::unique(cp.begin(), cp.end()), cp.end());
                auto& w = cellWeights[c];
                w.resize(cp.size());
                scalar sw = 0;
                for (std::size_t k = 0; k < cp.size(); ++k) w[k] = scalar(1.0) / mag(m.C[c] - pmesh.points[cp[k]]);
                for (std::size_t k = 0; k < cp.size(); ++k) sw += w[k];
                for (std::size_t k = 0; k < cp.size(); ++k) w[k] /= sw;
            }
        }
        flowSens.assign(static_cast<std::size_t>(nCPs), Vec3{});
        distSens.assign(static_cast<std::size_t>(nCPs), Vec3{});
        if (!divDxDbMult.empty()) dVdbSens.assign(static_cast<std::size_t>(nCPs), Vec3{});
        mem::synchronize();
        const Tensor* M = gradDxDbMult.internal().data();
        const fv::GradScheme gs = schemes_.grad("grad(dxdb)");
        std::vector<scalar> pb(static_cast<std::size_t>(pmesh.nPoints()));
        label passed = 0;
        for (const auto& box : boxes_) {
            const auto& u = box.parametricCoordinates();
            for (label cp = 0; cp < box.nCPs(); ++cp) {
                std::fill(pb.begin(), pb.end(), scalar(0));
                for (label p : box.map()) pb[p] = box.cpDerivative(u[p], cp);
                fv::volScalarField s(ctx, "dxdb", scalar(0), "calculated");
                mem::synchronize();
                for (label c = 0; c < nc; ++c) {
                    scalar v = 0;
                    for (std::size_t k = 0; k < cellPoints[c].size(); ++k)
                        v += cellWeights[c][k] * pb[cellPoints[c][k]];
                    s.internal().data()[c] = v;
                }
                for (label pi = 0; pi < static_cast<label>(patches.size()); ++pi) {
                    if (!activePatch(pi)) continue;
                    for (label i = 0; i < patches[pi].size; ++i) {
                        const label f = patches[pi].start + i;
                        const label* fv = pmesh.face(polyFaceOf(f));
                        const label n = pmesh.faceSize(polyFaceOf(f));
                        scalar v = 0;
                        for (label k = 0; k < n; ++k) v += pb[fv[k]];
                        s.boundary().data()[f - nIF] = v / scalar(n);
                    }
                }
                s.updateGhosts();
                const auto g = fv::fvc::grad(s, gs);
                mem::synchronize();
                const Vec3* gc = g.internal().data();
                // gradDxDb1..3: grad of (s,0,0), (0,s,0), (0,0,s).
                const auto ddot = [](const Tensor& A, const Tensor& B) {
                    scalar r = 0;
                    for (int k = 0; k < 9; ++k) r += A[k] * B[k];
                    return r;
                };
                Vec3 fl{}, di{}, dv{};
                for (int dir = 0; dir < 3; ++dir) {
                    scalar sf = 0, sd = 0, sv = 0;
                    for (label c = 0; c < nc; ++c) {
                        Tensor G{};
                        G[0 * 3 + dir] = gc[c].x;
                        G[1 * 3 + dir] = gc[c].y;
                        G[2 * 3 + dir] = gc[c].z;
                        sf += ddot(M[c], G) * m.V[c];
                        if (!distanceFI.empty()) sd += ddot(transpose(distanceFI[c]), G) * m.V[c];
                        // div(dx/db e_dir) = d(dx/db)/dx_dir
                        if (!divDxDbMult.empty())
                            sv += divDxDbMult[c] * (dir == 0 ? gc[c].x : dir == 1 ? gc[c].y : gc[c].z) * m.V[c];
                    }
                    (dir == 0 ? fl.x : dir == 1 ? fl.y : fl.z) = parallel::sum(sf);
                    (dir == 0 ? di.x : dir == 1 ? di.y : di.z) = parallel::sum(sd);
                    (dir == 0 ? dv.x : dir == 1 ? dv.y : dv.z) = parallel::sum(sv);
                }
                flowSens[passed + cp] = fl;
                distSens[passed + cp] = di;
                if (!dVdbSens.empty()) dVdbSens[passed + cp] = dv;
            }
            box.boundMovement(flowSens.data() + passed);
            box.boundMovement(distSens.data() + passed);
            if (!dVdbSens.empty()) box.boundMovement(dVdbSens.data() + passed);
            passed += box.nCPs();
        }
    };
    // The derivatives file of a parameterised type: one row per active
    // control point (sensitivityVolBSplines(FI)::write).
    const auto recordVolBSplinesSensitivities = [&](const SensitivitySpec& sp, const std::vector<Vec3>& flow,
                                                    const std::vector<Vec3>& dSdb, const std::vector<Vec3>& dndb,
                                                    const std::vector<Vec3>& dxdb, const std::vector<Vec3>& dist,
                                                    std::vector<std::pair<std::string, std::string>>& later) {
        const bool fi = sp.type == "volumetricBSplinesFI";
        const auto at = [](const std::vector<Vec3>& v, label i) { return v.empty() ? Vec3{} : v[i]; };
        std::vector<std::vector<Vec3>> cols;
        std::vector<std::string> names{"total", "flow", "dSdb", "dndb", "dxdbDirect"};
        if (fi) names.insert(names.end(), {"dVdb", "distance", "options"});
        std::vector<Vec3> total(static_cast<std::size_t>(nCPs));
        for (label i = 0; i < nCPs; ++i)
            total[i] =
                fi ? at(flow, i) + at(dSdb, i) + at(dndb, i) + at(dVdbSens, i) + at(dist, i) + at(dxdb, i) + Vec3{}
                   : at(flow, i) + at(dSdb, i) + at(dndb, i) + at(dxdb, i);
        const auto full = [&](const std::vector<Vec3>& v) {
            return v.empty() ? std::vector<Vec3>(static_cast<std::size_t>(nCPs), Vec3{}) : v;
        };
        cols = {total, full(flow), full(dSdb), full(dndb), full(dxdb)};
        if (fi) cols.insert(cols.end(), {full(dVdbSens), full(dist), full({})});
        if (v2412Layout_) {
            // shapeDesignVariables::writeSensitivities (active design
            // variables, the flow term under dxdbVol for FI and dxdbSurf for
            // E-SI) and morphingBoxConstraint::writeDVSensitivities.
            const int prec = logPrecision();
            const int width = prec + 7;
            const int widthDV = std::max(static_cast<int>(std::to_string(3 * nCPs).size()), 6);
            std::ostringstream d, c;
            d << std::setw(widthDV) << "#varID";
            for (const char* n :
                 {"total", "dxdbVol", "dxdbSurf", "dSdb", "dndb", "dxdbDirect", "dVdb", "distance", "options", "dvdb"})
                d << " " << std::setw(width) << n;
            d << "\n";
            c << std::setw(width) << "#varID" << " " << std::setw(width) << "adjointSensitivity" << "\n";
            const auto g = [](const Vec3& v, int k) { return k == 0 ? v.x : k == 1 ? v.y : v.z; };
            label passed = 0;
            for (const auto& box : boxes_) {
                const std::vector<char>& act = box.activeDesignVariables();
                for (label i = 0; i < 3 * box.nCPs(); ++i) {
                    if (!act[static_cast<std::size_t>(i)]) continue;
                    const label cp = passed + i / 3, var = 3 * passed + i;
                    const int k = static_cast<int>(i % 3);
                    const scalar fl = g(at(flow, cp), k);
                    d << std::setw(widthDV) << var;
                    for (scalar v : {g(total[cp], k), fi ? fl : scalar(0), fi ? scalar(0) : fl, g(at(dSdb, cp), k),
                                     g(at(dndb, cp), k), g(at(dxdb, cp), k), g(at(dVdbSens, cp), k), g(at(dist, cp), k),
                                     scalar(0), scalar(0)})
                        d << " " << std::setw(width) << num(v);
                    d << " \n";
                    c << std::setw(width) << var << " " << std::setw(width) << num(g(total[cp], k)) << "\n";
                }
                passed += box.nCPs();
            }
            (void)prec;
            log_ << "Writing control point sensitivities to file\n";
            derivativeFiles_.emplace_back(
                case_.dir() + "/optimisation/derivatives/volumetricBSplines" + adjointName_ + time_->timeName(),
                d.str());
            derivativeFiles_.emplace_back(
                case_.dir() + "/optimisation/morphingBoxConstraintDerivatives/" + adjointName_ + time_->timeName(),
                c.str());
        } else {
            const std::string content = volBSplinesDerivativeFile(cols, names);
            const std::string dir = case_.dir() + "/optimisation/" + sp.type + "Derivatives/";
            log_ << "Writing control point sensitivities to file\n";
            derivativeFiles_.emplace_back(dir + sp.type + adjointName_ + time_->timeName(), content);
            if (multipleSens_) later.emplace_back(dir + sp.name + adjointName_ + time_->timeName(), content);
        }
        if (v2412Layout_ && activeAdjoint_ < static_cast<label>(v2412Derivatives_.size())) {
            // adjointSolver::sensitivities_ (uniform/solvers/<name>): the
            // total derivative of every design variable.
            std::vector<scalar>& dv = v2412Derivatives_[static_cast<std::size_t>(activeAdjoint_)];
            dv.assign(static_cast<std::size_t>(3 * nCPs), 0);
            for (label i = 0; i < nCPs; ++i) {
                dv[3 * i] = total[i].x;
                dv[3 * i + 1] = total[i].y;
                dv[3 * i + 2] = total[i].z;
            }
            v2412DerivativesSet_[static_cast<std::size_t>(activeAdjoint_)] = 1;
        }
        if (steadyOpt_) {
            solverSens_.assign(static_cast<std::size_t>(3 * nCPs), 0);
            for (label i = 0; i < nCPs; ++i) {
                solverSens_[3 * i] = operatingPointWeight_ * total[i].x;
                solverSens_[3 * i + 1] = operatingPointWeight_ * total[i].y;
                solverSens_[3 * i + 2] = operatingPointWeight_ * total[i].z;
            }
        }
    };

    // Bezier (sensitivityBezier, sensitivityBezierFI): dx/db of the
    // control points comes from the dxidXj_<i> point fields; the design
    // variables are cp + dir*nBezier.
    const auto bezierFaceDerivatives = [&](label f, const auto& pointDeriv, Tensor& dCf, Tensor& dSf, Tensor& dnf) {
        const label* fv = pmesh.face(polyFaceOf(f));
        const label n = pmesh.faceSize(polyFaceOf(f));
        std::vector<Vec3> pts(n);
        std::vector<Tensor> pd(n);
        for (label k = 0; k < n; ++k) {
            pts[k] = pmesh.points[fv[k]];
            pd[k] = pointDeriv(fv[k]);
        }
        adjoint::faceCentreAndAreaDerivatives(pts, pd, dCf, dSf, dnf);
    };
    const auto comp = [](const Vec3& v, int d) { return d == 0 ? v.x : d == 1 ? v.y : v.z; };
    const auto vsum = [](Vec3 v) {
        parallel::sum(&v.x, 3);
        return v;
    };
    const auto ddotT = [](const Tensor& A, const Tensor& B) {
        scalar r = 0;
        for (int k = 0; k < 9; ++k) r += A[k] * B[k];
        return r;
    };
    const auto bezierSensitivities = [&](const SensitivitySpec& sp,
                                         std::vector<std::pair<std::string, std::string>>& later) {
        const bool fi = sp.type == "BezierFI";
        const label nB = nBezier_, nDV = 3 * nB;
        const auto confined = [&](label iDV) { return bezierConfine_[iDV / nB][iDV % nB] != 0; };
        std::vector<scalar> total(nDV, 0), flow(nDV, 0), dSdb(nDV, 0), dndb(nDV, 0), dxdb(nDV, 0), dVdb(nDV, 0),
            dist(nDV, 0);
        // Face derivatives of one design variable: row dir of dxidXj_<cp>
        // at the face's points (Bezier::dxdbFace / dndbBasedSensitivities).
        const auto dirFaceDerivs = [&](label cp, label dir, label f, Vec3& dCf, Vec3& dSf, Vec3& dnf) {
            const std::vector<Tensor>& T = dxidXj_[cp];
            const label* fv = pmesh.face(polyFaceOf(f));
            const label n = pmesh.faceSize(polyFaceOf(f));
            std::vector<Vec3> pts(n), pd(n);
            for (label k = 0; k < n; ++k) {
                pts[k] = pmesh.points[fv[k]];
                const Tensor& t = T[fv[k]];
                pd[k] = Vec3{t[3 * dir], t[3 * dir + 1], t[3 * dir + 2]};
            }
            adjoint::faceCentreAndAreaDerivatives(pts, pd, dCf, dSf, dnf);
        };
        if (!fi && v2412Layout_) {
            // v2412 sensitivityShapeESI + shapeDesignVariables: the face
            // multiplier -snGrad(ma)|Sf| (with mesh movement) + Sf &
            // gradDxDbMult on the sensitivity patches, dotted with d(Cf)/db
            // of every active variable; the objectives' d(Sf)/db and direct
            // dx/db terms in their own columns.
            (void)surfaceFaceSens(sp);  // the adjoint eikonal and mesh movement solves
            mem::synchronize();
            std::vector<Vec3> mult(static_cast<std::size_t>(nb), Vec3{});
            for (label pi : sp.patches)
                for (label i = 0; i < patches[pi].size; ++i) {
                    const label f = patches[pi].start + i, b = f - nIF, c = m.owner[f];
                    if (sp.includeMeshMovement)
                        mult[b] =
                            -(ma_->boundary().data()[b] - ma_->internal().data()[c]) * m.deltaCoeffs[f] * m.magSf[f];
                    mult[b] += dot(m.Sf[f], ft.boundary().data()[b]);
                }
            for (label iDV = 0; iDV < nDV; ++iDV) {
                if (confined(iDV)) continue;
                const label cp = iDV % nB, dir = iDV / nB;
                for (label pi : sp.patches) {
                    scalar pS = 0, pf = 0, px = 0;
                    for (label i = 0; i < patches[pi].size; ++i) {
                        const label f = patches[pi].start + i, b = f - nIF;
                        Vec3 dCf, dSf, dnf;
                        dirFaceDerivs(cp, dir, f, dCf, dSf, dnf);
                        pS += dot(dSfdbMultCP[b], dSf);
                        pf += dot(mult[b], dCf);
                        px += dot(dxdbDirectMultCP[b], dCf);
                    }
                    dSdb[iDV] += parallel::sum(pS);
                    flow[iDV] += parallel::sum(pf);
                    dxdb[iDV] += parallel::sum(px);
                }
                total[iDV] = flow[iDV] + dSdb[iDV] + dndb[iDV] + dxdb[iDV];
            }
        } else if (!fi) {
            const std::vector<Vec3> faceSens = surfaceFaceSens(sp);
            for (label cp = 0; cp < nB; ++cp) {
                const std::vector<Tensor>& T = dxidXj_[cp];
                const auto pointDeriv = [&](label p) { return T[p]; };
                Vec3 fl{}, sS{}, sn{}, sx{};
                for (label pi : sp.patches) {
                    Vec3 pf{}, pS{}, px{};
                    for (label i = 0; i < patches[pi].size; ++i) {
                        const label f = patches[pi].start + i, b = f - nIF;
                        Tensor dCf, dSf, dnf;
                        bezierFaceDerivatives(f, pointDeriv, dCf, dSf, dnf);
                        pf += dot(faceSens[b], dCf);
                        if (sp.cpObjective) {
                            pS += dot(dSfdbMultCP[b], dSf);
                            px += dot(dxdbDirectMultCP[b], dCf);
                        }
                    }
                    fl += vsum(pf);
                    if (sp.cpObjective) {
                        sS += vsum(pS);
                        sx += vsum(px);
                    }
                }
                const Vec3 sens = fl + sS + sn + sx;
                for (int dir = 0; dir < 3; ++dir) {
                    const label iDV = cp + dir * nB;
                    if (confined(iDV)) continue;
                    total[iDV] = comp(sens, dir);
                    flow[iDV] = comp(fl, dir);
                    dSdb[iDV] = comp(sS, dir);
                    dndb[iDV] = comp(sn, dir);
                    dxdb[iDV] = comp(sx, dir);
                }
            }
        } else {
            std::vector<Tensor> distanceFI;
            if (sp.includeDistance) {
                solveEikonal(sp);
                distanceFI = eikonalFISensitivityTerm();
            }
            const fv::GradScheme gs = schemes_.grad("grad(dxdb)");
            for (label iDV = 0; iDV < nDV; ++iDV) {
                if (confined(iDV)) continue;
                const label cp = iDV % nB, dir = iDV / nB;
                // Row dir of dxidXj as the derivative vector (the vector
                // overloads of Bezier::dxdbFace and dndbBasedSensitivities).
                const std::vector<Tensor>& T = dxidXj_[cp];
                const auto faceDerivs = [&](label f, Vec3& dCf, Vec3& dSf, Vec3& dnf) {
                    const label* fv = pmesh.face(polyFaceOf(f));
                    const label n = pmesh.faceSize(polyFaceOf(f));
                    std::vector<Vec3> pts(n), pd(n);
                    for (label k = 0; k < n; ++k) {
                        pts[k] = pmesh.points[fv[k]];
                        const Tensor& t = T[fv[k]];
                        pd[k] = Vec3{t[3 * dir], t[3 * dir + 1], t[3 * dir + 2]};
                    }
                    adjoint::faceCentreAndAreaDerivatives(pts, pd, dCf, dSf, dnf);
                };
                // dx/db in the domain: laplacian(m) = 0, m = dx/db on the
                // sensitivity patches and zero on the other patches.
                fv::volVectorField mF(ctx, "m", Vec3{}, "fixedValue");
                mem::synchronize();
                for (label pi : sp.patches) {
                    // operator== on the fixed-value patch.
                    auto* mp = dynamic_cast<fv::MixedPatchField<Vec3>*>(&mF.patchField(pi));
                    for (label i = 0; i < patches[pi].size; ++i) {
                        const label f = patches[pi].start + i;
                        Vec3 dCf, dSf, dnf;
                        faceDerivs(f, dCf, dSf, dnf);
                        mF.boundary().data()[f - nIF] = dCf;
                        if (mp) mp->refValue().data()[i] = dCf;
                    }
                }
                mF.updateGhosts();
                for (label iter = 0; iter < sp.dxdbIters; ++iter) {
                    log_ << "Mesh Movement Propagation(direction, CP), (" << dir << ", " << cp
                         << "), Iteration : " << iter << "\n";
                    fv::fvVectorMatrix mEqn =
                        fv::fvm::laplacian(scalar(1), mF, schemes_.laplacian("laplacian(m)"), schemes_.grad("grad(m)"));
                    const auto perf = mEqn.solve(linearSolver("m"));
                    logSolve(perf, false);
                    scalar r2 = 0;
                    for (const auto& sperf : perf) r2 += sperf.initialResidual * sperf.initialResidual;
                    const scalar residual = std::sqrt(r2);
                    mem::synchronize();
                    scalar mx = 0;
                    for (label c = 0; c < nc; ++c) mx = std::max(mx, mag(mF.internal().data()[c]));
                    mx = parallel::max(mx);
                    log_ << "Max dxdb " << num(mx) << "\n";
                    logExecutionTime();
                    if (residual < sp.dxdbTolerance) {
                        log_ << "\n***Reached dxdb convergence limit, iteration " << iter << "***\n\n";
                        break;
                    }
                }
                const auto g = fv::fvc::grad(mF, gs);
                mem::synchronize();
                const Tensor* G = g.internal().data();
                if (v2412Layout_) resetFt();  // FI: gradDxDbMult without another type's eikonal term
                const Tensor* M = ft.internal().data();
                scalar sf = 0, sd = 0;
                for (label c = 0; c < nc; ++c) {
                    sf += ddotT(G[c], M[c]) * m.V[c];
                    if (!distanceFI.empty()) sd += ddotT(transpose(distanceFI[c]), G[c]) * m.V[c];
                }
                flow[iDV] = parallel::sum(sf);
                for (label pi : sp.patches) {
                    scalar pS = 0, px = 0;
                    for (label i = 0; i < patches[pi].size; ++i) {
                        const label f = patches[pi].start + i, b = f - nIF;
                        Vec3 dCf, dSf, dnf;
                        faceDerivs(f, dCf, dSf, dnf);
                        pS += dot(dSfdbMultCP[b], dSf);
                        px += dot(dxdbDirectMultCP[b], dCf);
                    }
                    dSdb[iDV] += parallel::sum(pS);
                    dxdb[iDV] += parallel::sum(px);
                }
                // dVdb: the objectives' div(dx/db) multipliers are zero.
                if (sp.includeDistance) dist[iDV] = parallel::sum(sd);
            }
            for (label iDV = 0; iDV < nDV; ++iDV)
                total[iDV] = flow[iDV] + dSdb[iDV] + dndb[iDV] + dxdb[iDV] + dVdb[iDV] + dist[iDV] + scalar(0);
        }
        if (v2412Layout_) {
            // shapeDesignVariables::writeSensitivities:
            // optimisation/derivatives/Bezier<solver><suffix><time>, one row
            // per active variable (dxdbVol: FI, dxdbSurf: E-SI).
            const int widthDV = std::max(static_cast<int>(std::to_string(nDV).size()), 6);
            const int width = logPrecision() + 7;
            std::ostringstream d;
            d << std::setw(widthDV) << "#varID";
            for (const char* n :
                 {"total", "dxdbVol", "dxdbSurf", "dSdb", "dndb", "dxdbDirect", "dVdb", "distance", "options", "dvdb"})
                d << " " << std::setw(width) << n;
            d << "\n";
            for (label iDV = 0; iDV < nDV; ++iDV) {
                if (confined(iDV)) continue;
                d << std::setw(widthDV) << iDV;
                for (scalar v : {total[iDV], fi ? flow[iDV] : scalar(0), fi ? scalar(0) : flow[iDV], dSdb[iDV],
                                 dndb[iDV], dxdb[iDV], dVdb[iDV], dist[iDV], scalar(0), scalar(0)})
                    d << " " << std::setw(width) << num(v);
                d << " \n";
            }
            log_ << "Writing control point sensitivities to file\n";
            derivativeFiles_.emplace_back(case_.dir() + "/optimisation/derivatives/Bezier" + adjointName_ +
                                              (multipleSens_ ? sp.name : std::string()) + time_->timeName(),
                                          d.str());
            if (activeAdjoint_ < static_cast<label>(v2412Derivatives_.size())) {
                // sensitivityMultiple keeps no derivatives of its own.
                v2412Derivatives_[static_cast<std::size_t>(activeAdjoint_)] =
                    multipleSens_ ? std::vector<scalar>() : total;
                v2412DerivativesSet_[static_cast<std::size_t>(activeAdjoint_)] = 1;
            }
            return;
        }
        // sensitivityBezier(FI)::write: one row per free design variable.
        const int widthDV = std::max(static_cast<int>(std::to_string(fi ? nDV : nB).size()), 3);
        const int width = logPrecision() + 7;
        std::vector<std::string> names{"total", "flow", "dSdb", "dndb", "dxdbDirect"};
        std::vector<const std::vector<scalar>*> cols{&total, &flow, &dSdb, &dndb, &dxdb};
        if (fi) {
            names.insert(names.end(), {"dVdb", "distance"});
            cols.insert(cols.end(), {&dVdb, &dist});
        }
        std::ostringstream o;
        o << std::setw(widthDV) << "#dv";
        for (const std::string& n : names) o << " " << std::setw(width) << n;
        o << "\n";
        label lastActive = -1;
        for (label iDV = 0; iDV < nDV; ++iDV) {
            if (confined(iDV)) continue;
            if (iDV != lastActive + 1) o << "\n";
            lastActive = iDV;
            o << std::setw(widthDV) << iDV;
            for (const auto* c : cols) o << " " << std::setw(width) << num((*c)[iDV]);
            o << "\n";
        }
        const std::string dirName = case_.dir() + "/optimisation/" + sp.type + "Derivatives/";
        log_ << "Writing control point sensitivities to file\n";
        derivativeFiles_.emplace_back(dirName + sp.type + adjointName_ + time_->timeName(), o.str());
        if (multipleSens_) later.emplace_back(dirName + sp.name + adjointName_ + time_->timeName(), o.str());
    };

    derivativeFiles_.clear();
    faceSensFields_.clear();
    pointSensFields_.clear();
    std::vector<std::pair<std::string, std::string>> laterFiles;
    for (const SensitivitySpec& sp : sensSpecs_) {
        if (multipleSens_) log_ << "Computing sensitivities " << sp.name << "\n";
        if ((sp.type == "surfacePoints" || sp.type == "surface") && v2412Layout_) {
            // v2412 sensitivitySurfacePoints (an E-SI form): face multipliers
            // -snGrad(ma)|Sf| + Sf & gradDxDbMult (zeroGradient patches) and
            // the objectives' direct terms on every non-coupled,
            // non-empty, non-symmetry patch, taken to the points through
            // d(Cf)/dx (d(Sf)/dx for the objectives' area terms).
            SensitivitySpec spa = sp;
            spa.includeSurfaceArea = true;
            (void)surfaceFaceSens(spa);  // solves the adjoint mesh movement
            mem::synchronize();
            const PolyMesh& pm = *polyMesh_;
            const label np = pm.nPoints();
            const auto symmetryType = [](const std::string& t) { return t == "symmetry" || t == "symmetryPlane"; };
            std::vector<char> extended(patches.size(), 0);
            for (label pi = 0; pi < static_cast<label>(patches.size()); ++pi) {
                const std::string& t = patches[pi].type;
                extended[pi] = t != "empty" && !symmetryType(t) && t != "cyclic" && t != "cyclicAMI" &&
                               t != "processor" && t != "processorCyclic" && t != "cyclicSlip" &&
                               t != "cyclicPeriodicAMI" && t != "cyclicACMI" && t != "wedge";
            }
            // Symmetry points: point normal of the symmetry patch (area
            // weighted face normals, as PrimitivePatch::pointNormals).
            std::vector<char> symm(static_cast<std::size_t>(np), 0);
            std::vector<Vec3> symmN(static_cast<std::size_t>(np), Vec3{});
            for (label pi = 0; pi < static_cast<label>(patches.size()); ++pi) {
                if (!symmetryType(patches[pi].type)) continue;
                std::vector<Vec3> acc(static_cast<std::size_t>(np), Vec3{});
                std::vector<label> pts;
                for (label i = 0; i < patches[pi].size; ++i) {
                    const label f = patches[pi].start + i;
                    const label* fv = pm.face(polyFaceOf(f));
                    for (label k = 0; k < pm.faceSize(polyFaceOf(f)); ++k) {
                        if (!symm[fv[k]]) pts.push_back(fv[k]);
                        symm[fv[k]] = 1;
                        acc[fv[k]] += unitNormal(m, f);
                    }
                }
                for (label p : pts) symmN[p] = acc[p] / (mag(acc[p]) + vSmall);
            }
            const Tensor I{1, 0, 0, 0, 1, 0, 0, 0, 1};
            std::vector<Vec3> pointSens(static_cast<std::size_t>(np), Vec3{}),
                pointNormals(static_cast<std::size_t>(np), Vec3{});
            std::vector<scalar> pointMagSf(static_cast<std::size_t>(np), 0);
            for (label pi = 0; pi < static_cast<label>(patches.size()); ++pi) {
                if (!extended[pi]) continue;
                for (label i = 0; i < patches[pi].size; ++i) {
                    const label f = patches[pi].start + i, b = f - nIF, c = m.owner[f];
                    Vec3 fs = dot(m.Sf[f], ft.boundary().data()[b]);
                    if (sp.includeMeshMovement)
                        fs += -(ma_->boundary().data()[b] - ma_->internal().data()[c]) * m.deltaCoeffs[f] * m.magSf[f];
                    Vec3 dS{};
                    for (const Objective& o : objectives_) {
                        if (!o.dxdbDirectMult.empty()) fs += o.weight * o.dxdbDirectMult[b] * m.magSf[f];
                        if (!o.dSdbMult.empty()) dS += o.weight * o.dSdbMult[b];
                    }
                    const label* fv = pm.face(polyFaceOf(f));
                    const label n = pm.faceSize(polyFaceOf(f));
                    std::vector<Vec3> pts(n);
                    for (label k = 0; k < n; ++k) pts[k] = pm.points[fv[k]];
                    const Vec3 nf = unitNormal(m, f);
                    for (label k = 0; k < n; ++k) {
                        Tensor dCf, dSf, dnf;
                        pointDerivatives(pts, static_cast<std::size_t>(k), dCf, dSf, dnf);
                        if (symm[fv[k]]) {
                            const Vec3 sn = symmN[fv[k]];
                            const Tensor R = I - 2 * outer(sn, sn);
                            dCf = dCf + innerTT(innerTT(R, dCf), transpose(R));
                            dSf = dSf + innerTT(innerTT(R, dSf), transpose(R));
                        }
                        pointSens[fv[k]] += dot(fs, dCf) + dot(dS, dSf);
                        pointNormals[fv[k]] += nf;
                        pointMagSf[fv[k]] += m.magSf[f];
                    }
                }
            }
            std::vector<char> onPatch(static_cast<std::size_t>(np), 0);
            for (label pi : sp.patches)
                for (label i = 0; i < patches[pi].size; ++i) {
                    const label f = patches[pi].start + i;
                    const label* fv = pm.face(polyFaceOf(f));
                    for (label k = 0; k < pm.faceSize(polyFaceOf(f)); ++k) onPatch[fv[k]] = 1;
                }
            pointSensNormal_.assign(np, 0);
            if (writeAllSurfaceFiles_) {
                pointSensVec_.assign(np, Vec3{});
                pointSensNormalVec_.assign(np, Vec3{});
            }
            for (label pt = 0; pt < np; ++pt) {
                if (!onPatch[pt]) continue;
                const Vec3 n = pointNormals[pt] / (mag(pointNormals[pt]) + vSmall);
                Vec3 sv = pointSens[pt];
                if (!sp.includeSurfaceArea) sv = sv / pointMagSf[pt];
                pointSensNormal_[pt] = dot(sv, n);
                if (writeAllSurfaceFiles_) {
                    pointSensVec_[pt] = sv;
                    pointSensNormalVec_[pt] = pointSensNormal_[pt] * n;
                }
            }
            // sensitivitySurfacePoints::derivatives_ (uniform/solvers/<name>):
            // the point sensitivity vectors over the sensitivity patches in
            // patch order, each patch's points in order of first use by its
            // faces; empty directions zero.
            // sensitivitySurface (v2412): sensitivitySurfacePoints' point
            // sensitivities taken back to the patch faces by the adjoint of
            // volPointInterpolation's boundary weights.
            std::vector<Vec3> faceSens, rawFaceSens;
            std::vector<scalar> smoothedNormal;
            if (sp.type == "surface") {
                faceSens = v2412PointToFaceSens(sp, pointSens, pointMagSf);
                // The written faceSens* fields hold the unsmoothed values;
                // the smoothed ones become the derivatives.
                rawFaceSens = faceSens;
                if (sp.smooth) smoothedNormal = smoothSurfaceSens(sp, faceSens);
            }
            if (multipleSens_) {
                // sensitivityMultiple returns no sensitivities to the solver.
                v2412Derivatives_[static_cast<std::size_t>(activeAdjoint_)].clear();
                v2412DerivativesSet_[static_cast<std::size_t>(activeAdjoint_)] = 1;
            } else if (sp.type == "surface") {
                // sensitivitySurface::derivatives_: the face vectors over the
                // sensitivity patches in patch order; empty directions zero.
                std::vector<label> ids(sp.patches.begin(), sp.patches.end());
                std::sort(ids.begin(), ids.end());
                std::vector<scalar>& dv = v2412Derivatives_[static_cast<std::size_t>(activeAdjoint_)];
                dv.clear();
                for (label pi : ids)
                    for (label i = 0; i < patches[pi].size; ++i) {
                        const Vec3& fs = faceSens[patches[pi].start + i - nIF];
                        dv.push_back(ctx_->solveDirection(0) ? fs.x : scalar(0));
                        dv.push_back(ctx_->solveDirection(1) ? fs.y : scalar(0));
                        dv.push_back(ctx_->solveDirection(2) ? fs.z : scalar(0));
                    }
                v2412DerivativesSet_[static_cast<std::size_t>(activeAdjoint_)] = 1;
            } else {
                std::vector<label> ids(sp.patches.begin(), sp.patches.end());
                std::sort(ids.begin(), ids.end());
                std::vector<scalar>& dv = v2412Derivatives_[static_cast<std::size_t>(activeAdjoint_)];
                dv.clear();
                std::vector<label> seen(static_cast<std::size_t>(np), -1);
                for (label pi : ids) {
                    for (label i = 0; i < patches[pi].size; ++i) {
                        const label f = patches[pi].start + i;
                        const label* fv = pm.face(polyFaceOf(f));
                        for (label k = 0; k < pm.faceSize(polyFaceOf(f)); ++k) {
                            if (seen[fv[k]] == pi) continue;
                            seen[fv[k]] = pi;
                            Vec3 sv = pointSens[fv[k]];
                            if (!sp.includeSurfaceArea) sv = sv / pointMagSf[fv[k]];
                            dv.push_back(ctx_->solveDirection(0) ? sv.x : scalar(0));
                            dv.push_back(ctx_->solveDirection(1) ? sv.y : scalar(0));
                            dv.push_back(ctx_->solveDirection(2) ? sv.z : scalar(0));
                        }
                    }
                }
                v2412DerivativesSet_[static_cast<std::size_t>(activeAdjoint_)] = 1;
            }
            // v2412 sensitivityMultiple names each type's fields by its
            // entry in sensitivityTypes, without the solver name or (E)SI.
            pointSensSuffix_ =
                multipleSens_ ? sp.name : adjointName_ + (sp.includeMeshMovement ? "ESI" : "SI") + sp.suffix;
            if (sp.type == "surface") {
                FaceSensFields e;
                e.suffix = pointSensSuffix_;
                e.patches = sp.patches;
                e.normal.assign(nb, 0);
                if (sp.writeAll) {
                    e.vec.assign(nb, Vec3{});
                    e.normalVec.assign(nb, Vec3{});
                }
                for (label pi : sp.patches)
                    for (label i = 0; i < patches[pi].size; ++i) {
                        const label f = patches[pi].start + i, b = f - nIF;
                        const Vec3 nf = unitNormal(m, f);
                        e.normal[b] = dot(rawFaceSens[b], nf);
                        if (sp.writeAll) {
                            // (faceSensVec is written from the sensitivity
                            // vectors after the smoothing has replaced them.)
                            e.vec[b] = faceSens[b];
                            e.normalVec[b] = e.normal[b] * nf;
                        }
                    }
                faceSensFields_.push_back(std::move(e));
                if (sp.smooth) {
                    FaceSensFields sm;
                    sm.prefix = "smoothedSurfaceSens";
                    sm.suffix = pointSensSuffix_;
                    sm.patches = sp.patches;
                    sm.normal = std::move(smoothedNormal);
                    faceSensFields_.push_back(std::move(sm));
                }
            }
            if (multipleSens_) {
                PointSensFields ps;
                ps.suffix = pointSensSuffix_;
                ps.normal = std::move(pointSensNormal_);
                if (sp.writeAll) {
                    ps.vec = std::move(pointSensVec_);
                    ps.normalVec = std::move(pointSensNormalVec_);
                }
                pointSensNormal_.clear();
                pointSensFields_.push_back(std::move(ps));
            }
            continue;
        }
        if (sp.type == "surfacePoints") {
            SensitivitySpec spa = sp;
            spa.includeSurfaceArea = true;
            const std::vector<Vec3> faceSens = surfaceFaceSens(spa);
            // Point sensitivities: faceSens & dCf/dx over the faces around each point.
            const PolyMesh& pm = *polyMesh_;
            const label np = pm.nPoints();
            std::vector<Vec3> pointSens(np, Vec3{}), pointNormals(np, Vec3{});
            std::vector<scalar> pointMagSf(np, 0);
            std::vector<char> onPatch(np, 0);
            // Objective multipliers of d(Sf)/dx (the unit-normal multipliers of the
            // supported objectives are zero).
            std::vector<Vec3> dSfdbMult(nb, Vec3{});
            if (sp.includeObjective)
                for (label pi : sp.patches)
                    for (label i = 0; i < patches[pi].size; ++i) {
                        const label b = patches[pi].start + i - nIF;
                        for (const Objective& o : objectives_)
                            if (!o.dSdbMult.empty()) dSfdbMult[b] += o.weight * scalar(1) * o.dSdbMult[b];
                    }
            for (label pi : sp.patches) {
                for (label i = 0; i < patches[pi].size; ++i) {
                    const label f = patches[pi].start + i, b = f - nIF;
                    const label* fv = pm.face(polyFaceOf(f));
                    const label n = pm.faceSize(polyFaceOf(f));
                    std::vector<Vec3> pts(n);
                    for (label k = 0; k < n; ++k) pts[k] = pm.points[fv[k]];
                    const Vec3 nf = unitNormal(m, f);
                    for (label k = 0; k < n; ++k) {
                        Tensor dCf, dSf, dnf;
                        pointDerivatives(pts, static_cast<std::size_t>(k), dCf, dSf, dnf);
                        pointSens[fv[k]] += dot(faceSens[b], dCf);
                        if (sp.includeObjective) pointSens[fv[k]] += dot(dSfdbMult[b], dSf);
                        pointNormals[fv[k]] += nf;
                        pointMagSf[fv[k]] += m.magSf[f];
                        onPatch[fv[k]] = 1;
                    }
                }
            }
            pointSensNormal_.assign(np, 0);
            if (writeAllSurfaceFiles_) {
                pointSensVec_.assign(np, Vec3{});
                pointSensNormalVec_.assign(np, Vec3{});
            }
            for (label pt = 0; pt < np; ++pt) {
                if (!onPatch[pt]) continue;
                const Vec3 n = pointNormals[pt] / (mag(pointNormals[pt]) + vSmall);
                Vec3 sv = pointSens[pt];
                sv = sv / pointMagSf[pt];
                pointSensNormal_[pt] = dot(sv, n);
                if (writeAllSurfaceFiles_) {
                    pointSensVec_[pt] = sv;
                    pointSensNormalVec_[pt] = pointSensNormal_[pt] * n;
                }
            }
            pointSensSuffix_ = adjointName_ + (sp.includeMeshMovement ? "ESI" : "SI");
            continue;
        }
        if (sp.type == "Bezier" || sp.type == "BezierFI") {
            bezierSensitivities(sp, laterFiles);
            continue;
        }
        if (sp.type == "surface") {
            const std::vector<Vec3> fs = surfaceFaceSens(sp);
            FaceSensFields e;
            e.suffix = adjointName_ + (sp.includeMeshMovement ? "ESI" : "SI");
            e.patches = sp.patches;
            e.normal.assign(nb, 0);
            if (sp.writeAll) {
                e.vec.assign(nb, Vec3{});
                e.normalVec.assign(nb, Vec3{});
            }
            for (label pi : sp.patches)
                for (label i = 0; i < patches[pi].size; ++i) {
                    const label f = patches[pi].start + i, b = f - nIF;
                    const Vec3 nf = unitNormal(m, f);
                    e.normal[b] = dot(fs[b], nf);
                    if (sp.writeAll) {
                        e.vec[b] = fs[b];
                        e.normalVec[b] = e.normal[b] * nf;
                    }
                }
            faceSensFields_.push_back(std::move(e));
            continue;
        }
        // Volumetric B-splines: control-point sensitivities.
        std::vector<Vec3> flowSens, distSens;
        if (sp.type == "volumetricBSplines") {
            const std::vector<Vec3> faceSens = surfaceFaceSens(sp);
            flowSens = cpFaceSensitivities(faceSens, sp.patches, false);
        } else {
            std::vector<Tensor> distanceFI;
            if (sp.includeDistance) {
                solveEikonal(sp);
                distanceFI = eikonalFISensitivityTerm();
            }
            fiSensitivities(ft, distanceFI, flowSens, distSens);
        }
        const bool obj = sp.type == "volumetricBSplinesFI" || sp.cpObjective;
        std::vector<Vec3> dSdbSens, dndbSens, dxdbSens;
        if (obj) {
            dSdbSens = cpFaceSensitivities(dSfdbMultCP, sp.patches, true);
            dndbSens.assign(dSdbSens.size(), Vec3{});
            dxdbSens = cpFaceSensitivities(dxdbDirectMultCP, sp.patches, false);
        }
        recordVolBSplinesSensitivities(sp, flowSens, dSdbSens, dndbSens, dxdbSens, distSens, laterFiles);
    }
    if (multipleSens_)
        for (auto& f : laterFiles) {
            log_ << "Writing control point sensitivities to file\n";
            derivativeFiles_.push_back(std::move(f));
        }
    if (parallel::master())
        for (const auto& [path, content] : derivativeFiles_) {
            std::filesystem::create_directories(std::filesystem::path(path).parent_path());
            io::writeFileContents(path, content, false);
        }
    // ma and the point sensitivities go into the final time directory (in
    // an optimisation, the cycle's write time).
    if (!steadyOpt_) time_->forceWrite();
    if (time_->writeTime()) {
        // v2412 writes da with the time's fields, before the sensitivities
        // solve it (the solved da is written only in debug mode).
        std::vector<scalar> daSolved;
        if (v2412Layout_ && da_ && !daInit.empty()) {
            mem::synchronize();
            daSolved.assign(da_->internal().data(), da_->internal().data() + nc);
            daSolved.insert(daSolved.end(), da_->boundary().data(), da_->boundary().data() + nb);
            std::copy(daInit.begin(), daInit.begin() + nc, da_->internal().data());
            std::copy(daInit.begin() + nc, daInit.end(), da_->boundary().data());
        }
        writeAll();
        if (!daSolved.empty()) {
            std::copy(daSolved.begin(), daSolved.begin() + nc, da_->internal().data());
            std::copy(daSolved.begin() + nc, daSolved.end(), da_->boundary().data());
            da_->updateGhosts();
        }
    }
}

std::string AdjointOptimisationSolver::volBSplinesDerivativeFile(const std::vector<std::vector<Vec3>>& columns,
                                                                 const std::vector<std::string>& names) const {
    label nCPs = 0;
    for (const auto& box : boxes_) nCPs += box.nCPs();
    const int widthDV = std::max(static_cast<int>(std::to_string(3 * nCPs).size()), 3);
    const int width = logPrecision() + 7;
    std::ostringstream o;
    o << std::setw(widthDV) << "#cp";
    for (const std::string& n : names)
        for (const char* c : {"::x", "::y", "::z"}) o << " " << std::setw(width) << (n + c);
    o << "\n";
    label passed = 0, lastActive = -1;
    for (const auto& box : boxes_) {
        for (label cp = 0; cp < box.nCPs(); ++cp) {
            if (!box.activeControlPoint(cp)) continue;
            const label g = passed + cp;
            if (g != lastActive + 1) o << "\n";
            lastActive = g;
            o << std::setw(widthDV) << g;
            for (const auto& col : columns)
                for (scalar v : {col[g].x, col[g].y, col[g].z}) o << " " << std::setw(width) << num(v);
            o << "\n";
        }
        passed += box.nCPs();
    }
    return o.str();
}

void AdjointOptimisationSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    if (topO_) writeTopOFields(data);
    // v2412 laplacianMotionSolver (Bezier sensitivity runs never move the
    // mesh): pointMotionU and cellMotionU, zero with fixedValue patches.
    if (laplacianMotionFields_)
        for (const char* cls : {"pointVectorField", "volVectorField"}) {
            io::FieldData f;
            f.name = cls[0] == 'p' ? "pointMotionU" : "cellMotionU";
            f.className = cls;
            f.nComponents = 3;
            f.dimensions = dimensions(0, 0, 0);
            f.internalUniform = true;
            f.internal = {0, 0, 0};
            for (const auto& p : ctx_->patches()) {
                io::PatchFieldData pd;
                pd.name = p.name;
                pd.type = io::isConstraintPatchType(p.type) ? p.type : "fixedValue";
                pd.hasValue = pd.type == "fixedValue";
                pd.valueUniform = true;
                if (pd.hasValue) pd.value = {0, 0, 0};
                f.patches.push_back(std::move(pd));
            }
            data.push_back(std::move(f));
        }
    // v2412 writes the mesh flux of the last shape update (swept volume /
    // deltaT) once the mesh has moved.
    if (v2412Layout_ && meshMoved_) {
        fv::surfaceScalarField mp(*ctx_, "meshPhi", scalar(0));
        const std::vector<scalar> sv = mesh_->sweptVolumes().toHost();
        const fv::FvView v = ctx_->view();
        std::vector<scalar> host(static_cast<std::size_t>(ctx_->nFaces()), scalar(0));
        const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
        for (label f = 0; f < v.m.nFaces && f < static_cast<label>(sv.size()); ++f)
            host[f] = v.active(f) != 0 ? sv[f] * rDt : scalar(0);
        mp.values().assign(host);
        data.push_back(toFieldData(mp, dimensions(0, 3, -1)));
    }
    // The parked primal solvers' fields.
    for (label k = 0; k < static_cast<label>(primalStates_.size()); ++k) {
        if (k == activePrimal_) continue;
        const PrimalState& ps = primalStates_[k];
        data.push_back(toFieldData(*ps.U, ps.Udata));
        data.push_back(toFieldData(*ps.p, ps.pdata));
        data.push_back(toFieldData(*ps.phi, dimensions(0, 3, -1)));
        for (auto& d : ps.turbulence->writeData()) data.push_back(std::move(d));
    }
    // incompressibleVars::write: zero, calculated fields under the model's
    // base names (for continuation).
    if (!primalStates_.empty() && !primalSuffix_.empty()) {
        const fv::volScalarField zero(*ctx_, "zero", scalar(0), "calculated");
        for (const io::FieldData& d : turbulence_->writeData()) {
            const std::string& n = d.name;
            if (n.size() <= primalSuffix_.size() ||
                n.compare(n.size() - primalSuffix_.size(), primalSuffix_.size(), primalSuffix_) != 0)
                continue;
            io::FieldData z = toFieldData(zero, d.dimensions, "calculated");
            z.name = n.substr(0, n.size() - primalSuffix_.size());
            data.push_back(std::move(z));
        }
    }
    // Every adjoint solver's fields (the parked ones too).
    for (label k = 0; k < nAdjointSolvers(); ++k) {
        const bool act = k == activeAdjoint_;
        const AdjointState& st = adjointStates_[k];
        const bool maW = act ? maWritten_ : st.maWritten;
        const auto& ma = act ? ma_ : st.ma;
        if (maW)
            data.push_back((act ? maCreated_ : st.maCreated) ? toFieldData(*ma, dimensions(0, 3, -3), "fixedValue")
                                                             : toFieldData(*ma, act ? madata_ : st.madata));
        if (act ? isNullAdjoint_ : st.isNull) continue;  // adjointNull has no fields
        data.push_back(toFieldData(act ? *pa_ : *st.pa, act ? padata_ : st.padata));
        data.push_back(toFieldData(act ? *Ua_ : *st.Ua, act ? Uadata_ : st.Uadata));
        data.push_back(toFieldData(act ? *phia_ : *st.phia, dimensions(0, 3, -1)));
    }
    if (nuaTilda_) data.push_back(toFieldData(*nuaTilda_, nuaData_));
    if (ka_) data.push_back(toFieldData(*ka_, kaData_));
    if (wa_) data.push_back(toFieldData(*wa_, waData_));
    for (const io::FieldData& d : meanWriteData_) data.push_back(d);
    // shapeSensitivitiesBase::constructAndWriteSensitivityField: zero
    // dimensionless fields with the sensitivities on their patches.
    for (const FaceSensFields& e : faceSensFields_) {
        const auto addScalar = [&](const std::string& name, const std::vector<scalar>& v) {
            fv::volScalarField f(*ctx_, name, scalar(0), "calculated");
            mem::synchronize();
            for (label pi : e.patches)
                for (label i = 0; i < ctx_->patches()[pi].size; ++i) {
                    const label b = ctx_->patches()[pi].start + i - ctx_->view().m.nInternalFaces;
                    f.boundary().data()[b] = v[b];
                }
            data.push_back(toFieldData(f, dimensions(0, 0, 0), "calculated"));
        };
        const auto addVector = [&](const std::string& name, const std::vector<Vec3>& v) {
            fv::volVectorField f(*ctx_, name, Vec3{}, "calculated");
            mem::synchronize();
            for (label pi : e.patches)
                for (label i = 0; i < ctx_->patches()[pi].size; ++i) {
                    const label b = ctx_->patches()[pi].start + i - ctx_->view().m.nInternalFaces;
                    f.boundary().data()[b] = v[b];
                }
            data.push_back(toFieldData(f, dimensions(0, 0, 0), "calculated"));
        };
        addScalar(e.prefix + e.suffix, e.normal);
        if (!e.vec.empty()) {
            addVector("faceSensVec" + e.suffix, e.vec);
            addVector("faceSensNormalVec" + e.suffix, e.normalVec);
        }
    }
    for (label k = 0; k < nAdjointSolvers(); ++k)
        if (k != activeAdjoint_ && adjointStates_[k].nuaTilda)
            data.push_back(toFieldData(*adjointStates_[k].nuaTilda, adjointStates_[k].nuaData));
    const auto pushDa = [&](const fv::volScalarField& da, const io::FieldData& daData, bool created) {
        if (created) {
            io::FieldData fd = toFieldData(da, dimensions(0, 2, -3), "fixedValue");
            for (std::size_t i = 0; i < fd.patches.size() && i < ctx_->patches().size(); ++i)
                if (isWallPatchType(ctx_->patches()[i].type)) {
                    fd.patches[i].type = "zeroGradient";  // (writes no value)
                    fd.patches[i].hasValue = false;
                    fd.patches[i].value.clear();
                }
            data.push_back(std::move(fd));
        } else {
            data.push_back(toFieldData(da, daData));
        }
    };
    if (da_ && daWritten_) pushDa(*da_, daData_, daCreated_);
    // v2412: every adjoint solver's da<solver> is written (AUTO_WRITE).
    if (v2412Layout_)
        for (label k = 0; k < nAdjointSolvers(); ++k) {
            const AdjointState& st = adjointStates_[k];
            if (k != activeAdjoint_ && st.da && st.daWritten) pushDa(*st.da, st.daData, st.daCreated);
        }
}

const fv::volScalarField* AdjointOptimisationSolver::findExtraScalarField(const std::string& name) const {
    if (name == "pa" + fieldSuffix_) return pa_.get();
    return nullptr;
}

std::vector<scalar> AdjointOptimisationSolver::smoothSurfaceSens(const SensitivitySpec& sp,
                                                                 std::vector<Vec3>& faceSens) {
    // v2412 sensitivitySurface::smoothSensitivities: a Helmholtz filter of
    // the face sensitivity vectors on a finite-area mesh of the sensitivity
    // patches, sens = smoothed - (R/(2 sqrt 3))^2 laplacian(smoothed),
    // repeated (relaxed, with the faSolution solver) until the initial
    // residual drops below the tolerance.
    if (parallel::active()) io::refuse("smoothSensitivities", "smoothSensitivities in a decomposed run");
    namespace fs = std::filesystem;
    const std::string dir = case_.dir();
    if (fs::exists(dir + "/system/faMeshDefinition") || fs::exists(dir + "/system/finite-area/faMeshDefinition"))
        io::refuse("smoothSensitivities", "smoothSensitivities with a faMeshDefinition (only the sensitivity patches)");
    const auto& m = ctx_->view().m;
    const auto& patches = ctx_->patches();
    const label nIF = m.nInternalFaces;
    const PolyMesh& pm = *polyMesh_;
    std::vector<label> ids(sp.patches.begin(), sp.patches.end());
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    for (label pi : ids)
        if (patches[pi].type == "wedge") io::refuse("smoothSensitivities", "smoothSensitivities on a wedge patch");
    std::vector<label> fvFaces, faceLabels;
    std::vector<std::vector<label>> areaFaces;
    for (label pi : ids)
        for (label i = 0; i < patches[pi].size; ++i) {
            const label f = patches[pi].start + i, pf = polyFaceOf(f);
            fvFaces.push_back(f);
            faceLabels.push_back(pf);
            areaFaces.emplace_back(pm.face(pf), pm.face(pf) + pm.faceSize(pf));
        }
    std::unique_ptr<fa::FaMesh> am;
    if (fs::exists(dir + "/constant/finite-area/faMesh/faceLabels")) {
        log_ << "Loaded the existing faMesh\n";
        am = std::make_unique<fa::FaMesh>(fa::FaMesh::read(dir));
        if (am->faceLabels != faceLabels)
            io::refuse("smoothSensitivities", "smoothSensitivities on an faMesh other than the sensitivity patches");
    } else {
        log_ << "Create faMeshDefinition from sensitivity patches\n\n";
        // faMeshDefinition with the sensitivity patches and an empty
        // boundary: every boundary edge goes to the default patch
        // "undefined" (type patch).
        const utilities::PrimitivePatch pp(areaFaces);
        fa::FaPatch undef;
        undef.name = "undefined";
        undef.type = "patch";
        for (label e = pp.nInternalEdges; e < static_cast<label>(pp.edges.size()); ++e) undef.edgeLabels.push_back(e);
        std::vector<fa::FaPatch> faPatches;
        if (!undef.edgeLabels.empty()) faPatches.push_back(std::move(undef));
        std::vector<fa::P3> pts(pm.points.size());
        for (std::size_t i = 0; i < pts.size(); ++i) pts[i] = {pm.points[i].x, pm.points[i].y, pm.points[i].z};
        am = std::make_unique<fa::FaMesh>(pts, areaFaces, faceLabels, faPatches);
    }
    const fa::FaMesh& a = *am;
    // faSchemes / faSolution (system/finite-area).
    io::ParseOptions po;
    po.caseDir = dir;
    const io::Dictionary faSchemes = io::readDictionary(dir + "/system/finite-area/faSchemes", po);
    const io::Dictionary faSolution = io::readDictionary(dir + "/system/finite-area/faSolution", po);
    io::notices().watch(faSchemes, "system/finite-area/faSchemes", {});
    io::notices().watch(faSolution, "system/finite-area/faSolution", {});
    std::istringstream lap(fa::faScheme(faSchemes, "laplacianSchemes", "laplacian(RpdeSqr,smoothedSens)"));
    std::string w1, w2, rest, t;
    lap >> w1 >> w2;
    while (lap >> t) rest += (rest.empty() ? "" : " ") + t;
    const double limitCoeff = fa::lnGradLimitCoeff(rest);
    if (w1 != "Gauss" || w2 != "linear" || limitCoeff < 0)
        io::refuse("smoothSensitivities", "faSchemes laplacianSchemes other than Gauss linear <lnGrad scheme>");
    if (limitCoeff > 0 && fa::faScheme(faSchemes, "gradSchemes", "lnGradCorr(smoothedSens)") != "Gauss linear")
        io::refuse("smoothSensitivities", "faSchemes gradSchemes other than Gauss linear");
    linalg::SolverControls controls = fa::faSolverControls(faSolution, "smoothedSens");
    // The filter's few iterations follow v2412's: its serial DIC solves
    // the strip-like area matrices exactly in one sweep.
    if (controls.solver == "PCG" && (controls.preconditioner == "DIC" || controls.preconditioner == "diagonal" ||
                                     controls.preconditioner == "none"))
        controls.sequential = true;
    double relax = 0;
    if (const io::Dictionary* r = faSolution.findDict("relaxationFactors")) {
        const io::Dictionary* d = r->findDict("equations");
        if (!d && !r->findDict("fields")) d = r;
        if (d)
            relax = d->found("smoothedSens") ? d->get<double>("smoothedSens") : d->getOrDefault<double>("default", 0);
    }
    // computeRadius: meanRadiusMultiplier x (mean face area per unit length
    // of the empty directions)^(1/(nGeometricD - 1)).
    scalar R = sp.smoothRadius;
    if (R < 0) {
        double avg = 0;
        for (double x : a.S) avg += x;
        avg /= static_cast<double>(std::max<std::size_t>(a.S.size(), 1));
        int nD = 0;
        for (int d = 0; d < 3; ++d) {
            if (ctx_->solveDirection(d)) {
                ++nD;
                continue;
            }
            double lo = 1e300, hi = -1e300;
            for (const Vec3& q : pm.points) {
                const double c = d == 0 ? q.x : d == 1 ? q.y : q.z;
                lo = std::min(lo, c);
                hi = std::max(hi, c);
            }
            avg /= hi - lo;
        }
        R = sp.radiusMultiplier * std::pow(avg, 1.0 / (nD - 1));
        log_ << "Computed a mean radius of " << R << "\n";
    }
    const double RpdeSqr = (R / (2 * std::sqrt(3.0))) * (R / (2 * std::sqrt(3.0)));
    // sens: zeroGradient, its boundary values left at zero (v2412 sets only
    // the internal field); smoothedSens starts as a copy.
    fa::AreaField<fa::P3> sens(a, "sens", io::DimensionSet{}, fa::P3{0, 0, 0}, fa::BcKind::ZeroGradient);
    for (std::size_t i = 0; i < fvFaces.size(); ++i) {
        const Vec3& v = faceSens[static_cast<std::size_t>(fvFaces[i] - nIF)];
        sens.internal[i] = {v.x, v.y, v.z};
    }
    fa::AreaField<fa::P3> smoothed = sens;
    smoothed.name = "smoothedSens";
    const fa::EdgeField<double> gamma(static_cast<std::size_t>(a.nEdges()), RpdeSqr);
    const std::vector<double> one(static_cast<std::size_t>(a.nFaces()), 1.0);
    for (label iter = 0; iter < sp.smoothIters; ++iter) {
        log_ << "Sensitivity smoothing iteration " << iter << "\n";
        fa::FaMatrix<fa::P3> eqn(smoothed);
        eqn.addSp(one);
        eqn -= fa::famLaplacianLimited(gamma, smoothed, limitCoeff);
        eqn.addEqSu(sens.internal);
        eqn.relax(relax);
        const std::vector<linalg::SolverPerformance> perf = eqn.solve(controls);
        double r2 = 0;
        for (const auto& pf : perf) {
            log_ << pf.str(16) << "\n";
            r2 += pf.initialResidual * pf.initialResidual;
        }
        if (std::sqrt(r2) < sp.smoothTolerance) {
            log_ << "\n***Reached smoothing equation convergence limit, iteration " << iter << "***\n\n";
            break;
        }
    }
    const label nb = m.nFaces - nIF;
    std::vector<scalar> normal(static_cast<std::size_t>(nb), 0);
    for (std::size_t i = 0; i < fvFaces.size(); ++i) {
        const fa::P3& v = smoothed.internal[i];
        const std::size_t b = static_cast<std::size_t>(fvFaces[i] - nIF);
        faceSens[b] = Vec3{static_cast<scalar>(v[0]), static_cast<scalar>(v[1]), static_cast<scalar>(v[2])};
        const fa::P3& n = a.Nf[i];
        normal[b] = v[0] * n[0] + v[1] * n[1] + v[2] * n[2];
    }
    return normal;
}

std::vector<Vec3> AdjointOptimisationSolver::v2412PointToFaceSens(const SensitivitySpec& sp,
                                                                  const std::vector<Vec3>& pointSens,
                                                                  const std::vector<scalar>& pointMagSf) const {
    // volPointInterpolationAdjoint::interpolateSensitivitiesField: each point
    // value goes to the boundary faces around it with the normalised inverse
    // distance weights of volPointInterpolation (faces of non-empty,
    // non-coupled, non-symmetry patches), halved at symmetry points; the
    // face values are then divided by the face areas.
    const auto& m = ctx_->view().m;
    const auto& patches = ctx_->patches();
    const label nIF = m.nInternalFaces, nb = m.nFaces - nIF;
    const PolyMesh& pm = *polyMesh_;
    const label np = pm.nPoints();
    const auto symmetryType = [](const std::string& t) { return t == "symmetry" || t == "symmetryPlane"; };
    const auto coupledType = [](const std::string& t) {
        return t == "cyclic" || t == "cyclicAMI" || t == "processor" || t == "processorCyclic" || t == "cyclicSlip" ||
               t == "cyclicPeriodicAMI" || t == "cyclicACMI" || t == "nonConformalCyclic";
    };
    std::vector<char> symm(static_cast<std::size_t>(np), 0);
    std::vector<scalar> sumW(static_cast<std::size_t>(np), 0);
    for (const auto& p : patches) {
        const bool proper = p.type != "empty" && !coupledType(p.type) && !symmetryType(p.type);
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i;
            const label* fv = pm.face(polyFaceOf(f));
            for (label k = 0; k < pm.faceSize(polyFaceOf(f)); ++k) {
                if (symmetryType(p.type)) symm[fv[k]] = 1;
                if (proper) sumW[fv[k]] += 1 / mag(pm.points[fv[k]] - m.Cf[f]);
            }
        }
    }
    std::vector<char> onSens(static_cast<std::size_t>(np), 0);
    for (label pi : sp.patches)
        for (label i = 0; i < patches[pi].size; ++i) {
            const label f = patches[pi].start + i;
            const label* fv = pm.face(polyFaceOf(f));
            for (label k = 0; k < pm.faceSize(polyFaceOf(f)); ++k) onSens[fv[k]] = 1;
        }
    std::vector<Vec3> faceSens(static_cast<std::size_t>(nb), Vec3{});
    for (label pi : sp.patches)
        for (label i = 0; i < patches[pi].size; ++i) {
            const label f = patches[pi].start + i, b = f - nIF;
            const label* fv = pm.face(polyFaceOf(f));
            Vec3 v{};
            for (label k = 0; k < pm.faceSize(polyFaceOf(f)); ++k) {
                const label pt = fv[k];
                if (!onSens[pt]) continue;
                const scalar w = 1 / mag(pm.points[pt] - m.Cf[f]) / sumW[pt];
                const Vec3 ps = sp.includeSurfaceArea ? pointSens[pt] : pointSens[pt] / pointMagSf[pt];
                v += (symm[pt] ? scalar(0.5) : scalar(1)) * w * ps;
            }
            faceSens[b] = v / m.magSf[f];
        }
    return faceSens;
}

void AdjointOptimisationSolver::writeExtraFiles(const std::string& timeDir) const {
    // Point fields of the processor's own mesh: every processor writes its
    // own in a decomposed run.
    if (pointSensNormal_.empty() && pointSensFields_.empty() && boxes_.empty() && dxidXj_.empty()) return;
    const io::WriteOptions o = case_.control().writeOptions();
    // sensitivitySurfacePoints writes point fields with the values in the
    // internal field and calculated (empty) boundaries.
    auto writePointField = [&](const std::string& name, const std::vector<double>& v, int nc) {
        const char* cls = nc == 9 ? "pointTensorField" : nc == 3 ? "pointVectorField" : "pointScalarField";
        const char* elem = nc == 9 ? "tensor" : nc == 3 ? "vector" : "scalar";
        std::string out = io::fileHeader(cls, time_->timeName(), name, o);
        out += std::string("dimensions      [0 0 0 0 0 0 0];\n\n\ninternalField   nonuniform List<") + elem + "> \n";
        io::appendScalarList(out, v.data(), v.size() / static_cast<std::size_t>(nc), nc, o);
        out += ";\n\nboundaryField\n{\n";
        for (const auto& p : ctx_->patches()) {
            out += "    " + p.name + "\n    {\n        type            " +
                   std::string(p.type == "empty" || p.type == "processor" ? p.type : "calculated") + ";\n    }\n";
        }
        out += "}\n\n\n" + io::fileFooter();
        io::writeFileContents(timeDir + "/" + name, out, o.compress);
    };
    auto flatten = [](const std::vector<Vec3>& a) {
        std::vector<double> v;
        v.reserve(3 * a.size());
        for (const Vec3& x : a) {
            v.push_back(x.x);
            v.push_back(x.y);
            v.push_back(x.z);
        }
        return v;
    };
    // The parametric coordinates of the morphing boxes (AUTO_WRITE).
    for (const auto& box : boxes_) {
        std::vector<Vec3> pc = box.parametricCoordinates();
        writePointField("parametricCoordinates" + box.name(), flatten(pc), 3);
    }
    // The Bezier dxidXj_<i> point fields (AUTO_WRITE), unchanged.
    if (timeDir != case_.dataDir() + "/" + startTimeName_)
        for (std::size_t cp = 0; cp < dxidXj_.size(); ++cp) {
            std::vector<double> v;
            v.reserve(9 * dxidXj_[cp].size());
            for (const Tensor& t : dxidXj_[cp])
                for (int k = 0; k < 9; ++k) v.push_back(t[k]);
            writePointField("dxidXj_" + std::to_string(cp), v, 9);
        }
    for (const PointSensFields& ps : pointSensFields_) {
        writePointField("pointSensNormal" + ps.suffix, std::vector<double>(ps.normal.begin(), ps.normal.end()), 1);
        if (!ps.vec.empty()) {
            writePointField("pointSensVec" + ps.suffix, flatten(ps.vec), 3);
            writePointField("pointSensNormalVec" + ps.suffix, flatten(ps.normalVec), 3);
        }
    }
    if (pointSensNormal_.empty()) return;
    writePointField("pointSensNormal" + pointSensSuffix_,
                    std::vector<double>(pointSensNormal_.begin(), pointSensNormal_.end()), 1);
    if (writeAllSurfaceFiles_) {
        writePointField("pointSensVec" + pointSensSuffix_, flatten(pointSensVec_), 3);
        writePointField("pointSensNormalVec" + pointSensSuffix_, flatten(pointSensNormalVec_), 3);
    }
}

}  // namespace vela::solvers
