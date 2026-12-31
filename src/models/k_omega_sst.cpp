// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// k-omega SST, following OpenFOAM v1912 kOmegaSSTBase and
// omegaWallFunction. Blending functions, eddy viscosity and diffusivities
// are evaluated on cells and boundary faces, as OpenFOAM's volScalarField
// expressions are, because the boundary values enter the face diffusivities
// of the k and omega equations. All field work runs in device kernels.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <memory>
#include <stdexcept>
#include <string>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/models/ras.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::models {

using detail::assignBoundaryValues;
using detail::coeff;
using detail::devTwoSymmDdot;
using detail::maxS;
using detail::minS;
using detail::readModelField;

namespace {

VELA_HD inline scalar sqrS(scalar a) { return a * a; }

// 2*magSqr(symm(g)), with OpenFOAM's symmTensor magSqr.
VELA_HD inline scalar twoMagSqrSymm(const Tensor& g) {
    const scalar xy = scalar(0.5) * (g.xy + g.yx), xz = scalar(0.5) * (g.xz + g.zx), yz = scalar(0.5) * (g.yz + g.zy);
    return 2 * (sqrS(g.xx) + 2 * sqrS(xy) + 2 * sqrS(xz) + sqrS(g.yy) + 2 * sqrS(yz) + sqrS(g.zz));
}

struct SstCoeffs {
    scalar betaStar, alphaOmega2, nu;
    bool F3;
};

// kOmegaSSTBase::F1 for one cell or face.
VELA_HD inline scalar blendF1(const SstCoeffs& c, scalar k, scalar omega, scalar y, scalar CDkOmega) {
    const scalar CDkOmegaPlus = maxS(CDkOmega, scalar(1.0e-10));
    const scalar arg1 =
        minS(minS(maxS((scalar(1) / c.betaStar) * std::sqrt(k) / (omega * y), scalar(500) * c.nu / (sqrS(y) * omega)),
                  (4 * c.alphaOmega2) * k / (CDkOmegaPlus * sqrS(y))),
             scalar(10));
    return std::tanh(sqrS(sqrS(arg1)));
}

// kOmegaSSTBase::F23 (F2, times F3 if enabled) for one cell or face.
VELA_HD inline scalar blendF23(const SstCoeffs& c, scalar k, scalar omega, scalar y) {
    const scalar arg2 =
        minS(maxS((scalar(2) / c.betaStar) * std::sqrt(k) / (omega * y), scalar(500) * c.nu / (sqrS(y) * omega)),
             scalar(100));
    scalar f = std::tanh(sqrS(arg2));
    if (c.F3) {
        const scalar arg3 = minS(150 * c.nu / (omega * sqrS(y)), scalar(10));
        f *= 1 - std::tanh(sqrS(sqrS(arg3)));
    }
    return f;
}

}  // namespace

KOmegaSST::KOmegaSST(const ModelContext& mc, const io::Dictionary& coeffs) : KOmegaSST(mc, coeffs, "kOmegaSST", true) {}

KOmegaSST::KOmegaSST(const ModelContext& mc, const io::Dictionary& coeffs, const std::string& model, bool wallDistance)
    : EddyViscosity(mc), k_(readModelField(mc, "k", kData_)), omega_(readModelField(mc, "omega", omegaData_)) {
    // Boundary conditions such as turbulentMixingLengthFrequencyInlet read k.
    mc.U.context().registry().add(k_);
    mc.U.context().registry().add(omega_);

    alphaK1_ = coeff(coeffs, "alphaK1", alphaK1_);
    alphaK2_ = coeff(coeffs, "alphaK2", alphaK2_);
    alphaOmega1_ = coeff(coeffs, "alphaOmega1", alphaOmega1_);
    alphaOmega2_ = coeff(coeffs, "alphaOmega2", alphaOmega2_);
    gamma1_ = coeff(coeffs, "gamma1", gamma1_);
    gamma2_ = coeff(coeffs, "gamma2", gamma2_);
    beta1_ = coeff(coeffs, "beta1", beta1_);
    beta2_ = coeff(coeffs, "beta2", beta2_);
    betaStar_ = coeff(coeffs, "betaStar", betaStar_);
    a1_ = coeff(coeffs, "a1", a1_);
    b1_ = coeff(coeffs, "b1", b1_);
    c1_ = coeff(coeffs, "c1", c1_);
    F3_ = coeffs.getOrDefault<bool>("F3", false);
    // v2412's atmospheric fvOptions read C1 and C2 from these coefficients.
    atmC1_ = coeffs.findEntry("C1");
    atmC2_ = coeffs.findEntry("C2");
    if (coeffs.getOrDefault<bool>("decayControl", false)) {
        kInf_ = coeff(coeffs, "kInf", 0);
        omegaInf_ = coeff(coeffs, "omegaInf", 0);
    }

    readNutWallFunctions(model);
    const auto& patches = mc.U.context().patches();
    const label nIn = mc.U.context().nInternalFaces();  // fv numbering, like patches
    std::vector<bool> omegaWall(patches.size(), false);
    // Per fv boundary face: non-conformal couples add faces the poly mesh lacks.
    std::vector<scalar> beta1(static_cast<std::size_t>(mc.U.context().nBoundaryFaces()), 0);
    std::vector<scalar> blended(beta1.size(), 0);
    std::vector<scalar> blendN(beta1.size(), 2);
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const std::string& ot = omegaData_.patches[i].type;
        const std::string& kt = kData_.patches[i].type;
        if (ot == "omegaWallFunction" || (ot == "atmOmegaWallFunction" && io::esiSince(2006))) {
            omegaWall[i] = true;
            omegaWallPatches_.push_back(static_cast<label>(i));
            const io::Dictionary& d = omegaData_.patches[i].dict;
            // Older cases give Cmu, kappa and E here; v1912 never reads them.
            for (const char* key : {"Cmu", "kappa", "E"}) d.getOrDefault<double>(key, 0);
            const scalar b = coeff(d, "beta1", scalar(0.075));
            // v1912 blends by default; OpenFOAM 13 switches by yPlusLam.
            scalar bl = d.getOrDefault<bool>("blended", !foundation_) ? scalar(1) : scalar(0);
            scalar n = 2;
            if (io::esiSince(2206)) {
                // v2412 wallFunctionBlenders: `blending` (default binomial)
                // with exponent n (default 2) for binomial.
                const std::string bt = d.getOrDefault<std::string>("blending", "binomial");
                if (bt == "stepwise") {
                    bl = 0;
                } else if (bt == "binomial") {
                    bl = 5;
                    n = coeff(d, "n", scalar(2));
                } else if (bt == "max") {
                    bl = 2;
                } else if (bt == "exponential") {
                    bl = 3;
                } else if (bt == "tanh") {
                    bl = 4;
                } else {
                    io::refuse("omegaWallFunction", "blending " + bt + " on patch " + patches[i].name +
                                                        " (v2412 offers stepwise, binomial, max, exponential, tanh)");
                }
            }
            for (label f = patches[i].start; f < patches[i].start + patches[i].size; ++f) {
                beta1[f - nIn] = b;
                blended[f - nIn] = bl;
                blendN[f - nIn] = n;
            }
        } else if (ot.find("WallFunction") != std::string::npos) {
            throw std::runtime_error(model + ": omega boundary condition " + ot + " is not implemented");
        }
        if (kt.find("WallFunction") != std::string::npos && kt != "kqRWallFunction" && kt != "kLowReWallFunction") {
            throw std::runtime_error(model + ": k boundary condition " + kt + " is not implemented");
        }
        if (omegaWall[i] && !isWallPatchType(patches[i].type)) {
            throw std::runtime_error(model + ": wall function on patch " + patches[i].name +
                                     ", which is not of type wall");
        }
    }
    readEpsilonWallCoeffs(omegaData_, omegaWallPatches_, model, "omegaWallFunction");
    wallBeta1_.assign(beta1);
    wallBlended_.assign(blended);
    wallBlendN_.assign(blendN);
    const MeshGeometry& geom = mc.U.context().mesh().hostGeometry();
    wall_ = makeWallData(polyMesh_, geom.cellCentres, omegaWall, fixedInternalValuePatches(omegaData_), foundation_);
    setWallRoughness(wall_, omegaData_, mc.U.context(), omegaWallPatches_);
    if (foundation_) setFoundationWallFractions(wall_, polyMesh_, mc.U.context().mesh());
    if (wallDistance) {
        const WallDistance wd = caseWallDistance(mc, model);
        yCells_.assign(wd.cells);
        yBoundary_.assign(wd.boundary);
        setProcessorWallDistance(wd);
    }

    patchInternalStart(omega_, omegaWallPatches_);
    bound(k_, kMin_);
    if (!foundation_) bound(omega_, omegaMin_);  // OpenFOAM 13/14: boundOmega, in validate()
}

void KOmegaSST::meshMoved() {
    EddyViscosity::meshMoved();
    if (yCells_.size() > 0 && !wallDistMoveDue(mc_) && foundation_ &&
        !k_.context().mesh().couplings().stitchedPatchSize.empty()) {
        // The couple's faces across processors are stitched again at each
        // move: their processor forms follow, with the distances as they
        // are.
        WallDistance wd;
        wd.cells = yCells_.toHost();
        wd.boundary = yBoundary_.toHost();
        setProcessorWallDistance(wd);
        return;
    }
    if (yCells_.size() == 0 || !wallDistMoveDue(mc_)) return;
    const WallDistance wd = caseWallDistance(mc_, type(), false, nullptr, wall_.of13 ? movedPolyMesh() : nullptr);
    yCells_.assign(wd.cells);
    yBoundary_.assign(wd.boundary);
    setProcessorWallDistance(wd);
}

void KOmegaSST::setProcessorWallDistance(const WallDistance& wd) {
    // OpenFOAM v2412 has the serial forms on processor faces: its decomposed
    // windshieldDefrost (kOmegaSST) follows its serial run to 4e-9 in nut,
    // where the v1912 processor F1 would move nut by 5e-4 beside them.
    // VELA_SST_PROCESSOR_V1912=0 gives the serial forms, =1 v1912's, in
    // any dialect (validation only).
    const char* e = std::getenv("VELA_SST_PROCESSOR_V1912");
    const std::string forced = e ? e : "";
    if (forced == "0" || (forced != "1" && io::v2412Dialect())) return;
    const FvMesh& fm = k_.context().mesh();
    const Couplings& cp = fm.couplings();
    std::vector<label> faces;
    std::vector<scalar> y;
    for (std::size_t p = 0; p < cp.patchNeighbProc.size(); ++p) {
        if (cp.patchNeighbProc[p] < 0) continue;
        const Patch& pp = polyMesh_.patches[p];
        for (label i = 0; i < pp.size; ++i) {
            faces.push_back(fm.coupledFace(static_cast<label>(p), i));
            y.push_back(wd.boundary[static_cast<std::size_t>(pp.start + i - polyMesh_.nInternalFaces())]);
        }
    }
    // OpenFOAM 13/14 non-conformal couples across processors
    // (nonConformalProcessorCyclic, a processorCyclic) have the processor
    // forms too (their distance is set below, from the neighbour cell).
    const bool foundationProcessorY = foundation_ && forced != "1";
    const char* nccForms = std::getenv("VELA_NCC_PROCESSOR_FORMS");  // =0: not (validation only)
    if (foundationProcessorY && !cp.stitchedPatchSize.empty() && !(nccForms && std::string(nccForms) == "0"))
        for (std::size_t p = 0; p < polyMesh_.patches.size(); ++p) {
            if (polyMesh_.patches[p].type != "nonConformalProcessorCyclic" || cp.patchGhostStart[p] < 0) continue;
            for (label i = 0; i < cp.stitchedPatchSize[p]; ++i) {
                faces.push_back(fm.coupledFace(static_cast<label>(p), i));
                y.push_back(0);
            }
        }
    procFaces_.assign(faces);
    procY_.assign(y);
    // OpenFOAM 13/14 correct y's boundary after the wave
    // (y.correctBoundaryConditions()), so a processor face carries the
    // neighbour cell's distance (a processor patch's value), not its own
    // wall distance.
    if (foundationProcessorY && !faces.empty()) {
        fv::volScalarField yF(k_.context(), "yProcessor", scalar(0), "calculated");
        const label nC = yCells_.size();
        const scalar* yc = yCells_.data();
        scalar* yo = yF.internal().data();
        parallel_for(nC, VELA_LAMBDA(label c) { yo[c] = yc[c]; });
        yF.updateGhosts();
        const fv::FvView v = k_.context().view();
        const label* pf = procFaces_.data();
        const scalar* yi = yF.internal().data();
        scalar* py = procY_.data();
        parallel_for(procFaces_.size(), VELA_LAMBDA(label j) { py[j] = yi[v.m.neighbour[pf[j]]]; });
    }
}

void KOmegaSST::ghostValues(const fv::volScalarField& f, Array<scalar>& out) const {
    const label n = procFaces_.size();
    out.resize(n);
    const fv::FvView v = k_.context().view();
    const label* pf = procFaces_.data();
    const scalar* fi = f.internal().data();
    scalar* o = out.data();
    parallel_for(n, VELA_LAMBDA(label j) { o[j] = fi[v.m.neighbour[pf[j]]]; });
}

void KOmegaSST::processorDiffusivity(const Array<scalar>& omegaP, const Array<scalar>& cdP, scalar a1, scalar a2,
                                     Array<scalar>& out) const {
    const label n = procFaces_.size();
    if (out.size() != n) out.resize(n);
    const fv::FvView v = k_.context().view();
    const SstCoeffs sc{betaStar_, alphaOmega2_, nu_, F3_};
    const label* pf = procFaces_.data();
    const scalar* py = procY_.data();
    const scalar* ki = k_.internal().data();
    const scalar* wp = omegaP.data();
    const scalar* cp = cdP.data();
    const scalar* ni = nut_.internal().data();
    const scalar* vc = nuCells();
    const scalar nu = nu_, da = a1 - a2;
    scalar* o = out.data();
    parallel_for(
        n, VELA_LAMBDA(label j) {
            const label g = v.m.neighbour[pf[j]];
            SstCoeffs s = sc;
            const scalar nuG = vc ? vc[g] : nu;
            s.nu = nuG;
            const scalar f1 = blendF1(s, ki[g], wp[j], py[j], cp[j]);
            o[j] = (f1 * da + a2) * ni[g] + nuG;
        });
}

void KOmegaSST::validate() {
    // OpenFOAM 13 bounds omega when the model is constructed.
    if (foundation_) boundOmega13();
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    fv::volScalarField S2(k_.context(), "S2", scalar(0), "calculated");
    strainRate(gradU, S2);
    correctNut(S2);
}

void KOmegaSST::storeOldTimes() {
    k_.storeOldTime();
    // As KEpsilon::storeOldTimes: the first old level after the wall function.
    if (foundation_ && type() == "kOmegaSST" && omega_.nOldTimes() == 0 && !omega_.hasRestartOldTime() &&
        (!rebuiltOnChangedMesh_ || std::getenv("VELA_REBUILT_WALL_OLD_TIME") != nullptr))
        lazyOld_ = true;
    else
        omega_.storeOldTime();
}

void KOmegaSST::strainRate(const fv::volTensorField& gradU, fv::volScalarField& S2) const {
    const Tensor* gi = gradU.internal().data();
    const Tensor* gb = gradU.boundary().data();
    scalar* si = S2.internal().data();
    scalar* sb = S2.boundary().data();
    parallel_for(S2.internal().size(), VELA_LAMBDA(label c) { si[c] = twoMagSqrSymm(gi[c]); });
    parallel_for(S2.boundary().size(), VELA_LAMBDA(label b) { sb[b] = twoMagSqrSymm(gb[b]); });
}

void KOmegaSST::F1(const fv::volScalarField& CDkOmega, fv::volScalarField& F1) const {
    const fv::FvView v = k_.context().view();
    const SstCoeffs sc{betaStar_, alphaOmega2_, nu_, F3_};
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* wi = omega_.internal().data();
    const scalar* wb = omega_.boundary().data();
    const scalar* yi = yCells_.data();
    const scalar* yb = yBoundary_.data();
    const scalar* cdi = CDkOmega.internal().data();
    const scalar* cdb = CDkOmega.boundary().data();
    scalar* fi = F1.internal().data();
    scalar* fb = F1.boundary().data();
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            SstCoeffs s = sc;
            if (vc) s.nu = vc[c];
            fi[c] = blendF1(s, ki[c], wi[c], yi[c], cdi[c]);
        });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            SstCoeffs s = sc;
            if (vf) s.nu = vf[b];
            fb[b] = v.boundaryActive[b] != 0 ? blendF1(s, kb[b], wb[b], yb[b], cdb[b]) : scalar(0);
        });
}

void KOmegaSST::F23(fv::volScalarField& F23) const {
    const fv::FvView v = k_.context().view();
    const SstCoeffs sc{betaStar_, alphaOmega2_, nu_, F3_};
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* wi = omega_.internal().data();
    const scalar* wb = omega_.boundary().data();
    const scalar* yi = yCells_.data();
    const scalar* yb = yBoundary_.data();
    scalar* fi = F23.internal().data();
    scalar* fb = F23.boundary().data();
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            SstCoeffs s = sc;
            if (vc) s.nu = vc[c];
            fi[c] = blendF23(s, ki[c], wi[c], yi[c]);
        });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            SstCoeffs s = sc;
            if (vf) s.nu = vf[b];
            fb[b] = v.boundaryActive[b] != 0 ? blendF23(s, kb[b], wb[b], yb[b]) : scalar(0);
        });
}

fv::volScalarField KOmegaSST::blendedDiffusivity(const std::string& name, const fv::volScalarField& F1, scalar a1,
                                                 scalar a2) const {
    fv::volScalarField D(nut_.context(), name, scalar(0), "calculated");
    const scalar nu = nu_, da = a1 - a2;
    const scalar* ni = nut_.internal().data();
    const scalar* nb = nut_.boundary().data();
    const scalar* fi = F1.internal().data();
    const scalar* fb = F1.boundary().data();
    scalar* di = D.internal().data();
    scalar* db = D.boundary().data();
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    parallel_for(
        nut_.internal().size(), VELA_LAMBDA(label c) { di[c] = (fi[c] * da + a2) * ni[c] + (vc ? vc[c] : nu); });
    parallel_for(
        nut_.boundary().size(), VELA_LAMBDA(label b) { db[b] = (fb[b] * da + a2) * nb[b] + (vf ? vf[b] : nu); });
    return D;
}

void KOmegaSST::correctNut(const fv::volScalarField& S2, const fv::volScalarField* F23given) {
    const fv::FvView v = k_.context().view();
    fv::volScalarField F(k_.context(), "F23", scalar(0), "calculated");
    if (!F23given) F23(F);
    const fv::volScalarField& Fu = F23given ? *F23given : F;
    const scalar a1 = a1_, b1 = b1_;
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* wi = omega_.internal().data();
    const scalar* wb = omega_.boundary().data();
    const scalar* fi = Fu.internal().data();
    const scalar* fb = Fu.boundary().data();
    const scalar* si = S2.internal().data();
    const scalar* sb = S2.boundary().data();
    scalar* ni = nut_.internal().data();
    scalar* nb = nut_.boundary().data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) { ni[c] = a1 * ki[c] / maxS(a1 * wi[c], b1 * fi[c] * std::sqrt(si[c])); });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            nb[b] = v.boundaryActive[b] != 0 ? a1 * kb[b] / maxS(a1 * wb[b], b1 * fb[b] * std::sqrt(sb[b])) : scalar(0);
        });
    addNutExtra();
    nutWallFunctions(k_);
    fixNutPatchValues();
    nut_.correctBoundaryConditions();
    updateNuEff();
}

scalar KOmegaSST::epsilonCoeff() const { return io::esiSince(2112) ? scalar(0.09) : betaStar_; }

void KOmegaSST::deriveEpsilon(scalar* k, scalar* epsilon) {
    const scalar bs = epsilonCoeff();
    const scalar* ki = k_.internal().data();
    const scalar* wi = omega_.internal().data();
    parallel_for(
        k_.context().nCells(), VELA_LAMBDA(label c) {
            k[c] = ki[c];
            epsilon[c] = bs * ki[c] * wi[c];
        });
}

void KOmegaSST::omegaWallFunction(Array<scalar>& G) {
    // Decomposed runs (v1912, OpenFOAM 13 and 14): omega's processor values
    // stay those of its last evaluation while the wall function changes the
    // wall cells, so the omega equation (convection limiter, gradients)
    // sees the old ones; solve() thaws them. v2412 evaluates the coupled
    // patches after the wall function (evaluateCoupled<coupledFvPatch>).
    if (!io::v2412Dialect() && !omegaWallPatches_.empty()) {
        const Array<label> slots = processorGhostSlots();
        if (slots.size() > 0 && !omega_.ghostsFrozen()) omega_.freezeGhosts(slots);
    }
    // (A processor without wall faces holds them too: the exchange above is
    // with every neighbour, and it sees the old wall cells as well.)
    if (wall_.nWallCells == 0) return;
    // omega.boundaryFieldRef().updateCoeffs(): patch by patch, the first
    // omegaWallFunction patch setting the wall cells' omega for all of
    // them, so a mapped patch before it samples the cells as they were.
    if (!omegaWallPatches_.empty()) {
        const label first = *std::min_element(omegaWallPatches_.begin(), omegaWallPatches_.end());
        fv::PatchUpdateArgs args;
        args.internal = omega_.internal().data();
        args.boundary = omega_.boundary().data();
        for (label p = 0; p < first; ++p)
            if (omega_.patchField(p).type() == "mapped") omega_.patchField(p).update(args);
    }
    // (Only now: the freeze above exchanges the processor values, so every
    // process takes part, also one whose share of the wall patches is empty.)
    if (wall_.nWallCells == 0) return;
    if (foundation_) {
        foundationOmegaWallFunction(G);
        lazyWallOldTime(omega_);
        return;
    }
    const FvMeshView m = k_.context().mesh().view();
    const scalar nu0 = nu_, kappa = epsWf().kappa, ypl = epsWf().yPlusLam();
    const scalar* vf = nuFaces();
    const scalar Cmu25 = std::pow(epsWf().Cmu, scalar(0.25));
    const scalar* y = wall_.y.data();
    const scalar* bt = wallBeta1_.data();
    const scalar* bl = wallBlended_.data();
    const scalar* bn = wallBlendN_.data();
    const scalar* ki = k_.internal().data();
    const scalar* nutb = nut_.boundary().data();
    const Vec3* Ui = U_.internal().data();
    const Vec3* Ub = U_.boundary().data();
    const label* cells = wall_.wallCells.data();
    const label* off = wall_.wallOffsets.data();
    const label* faces = wall_.wallFaces.data();
    scalar* wi = omega_.internal().data();
    scalar* g = G.data();
    const scalar* fw = wall_.faceWeight.empty() ? nullptr : wall_.faceWeight.data();
    const scalar* z0 = wall_.z0.empty() ? nullptr : wall_.z0.data();
    parallel_for(
        wall_.nWallCells, VELA_LAMBDA(label i) {
            const label c = cells[i];
            const scalar w = scalar(1) / static_cast<scalar>(off[i + 1] - off[i]);
            const scalar sk = std::sqrt(ki[c]);
            scalar om = 0, gc = 0;
            for (label j = off[i]; j < off[i + 1]; ++j) {
                const label b = faces[j];
                const label f = m.nInternalFaces + b;
                const scalar nu = vf ? vf[b] : nu0;
                if (z0 && z0[b] > 0) {
                    // v2412 atmOmegaWallFunction: the log law at y + z0,
                    // no viscous branch.
                    const scalar yz = y[b] + z0[b];
                    const scalar magGradUw = mag(m.deltaCoeffs[f] * (Ub[b] - Ui[c]));
                    om += w * sk / (Cmu25 * kappa * yz);
                    gc += w * (nutb[b] + nu) * magGradUw * Cmu25 * sk / (kappa * yz);
                    continue;
                }
                const scalar yPlus = Cmu25 * y[b] * sk / nu;
                const scalar omegaVis = 6 * nu / (bt[b] * sqrS(y[b]));
                const scalar omegaLog = sk / (Cmu25 * kappa * y[b]);
                bool includeG = true;
                // Blending codes: 1 v1912 blended, 5 v2412 binomial (n),
                // 2 max, 3 exponential, 4 tanh, 0 stepwise.
                const scalar code = bl[b];
                if (code == 1) {
                    om += w * std::sqrt(sqrS(omegaVis) + sqrS(omegaLog));
                } else if (code == 5) {
                    const scalar n = bn[b];
                    om += w * std::pow(std::pow(omegaVis, n) + std::pow(omegaLog, n), scalar(1) / n);
                } else if (code == 2) {
                    om += w * (omegaVis > omegaLog ? omegaVis : omegaLog);
                } else if (code == 3) {
                    const scalar gam = scalar(0.01) * sqrS(sqrS(yPlus)) / (1 + 5 * yPlus);
                    const scalar invGam = scalar(1) / (gam + detail::kRootVSmall);
                    om += w * (omegaVis * std::exp(-gam) + omegaLog * std::exp(-invGam));
                } else if (code == 4) {
                    const scalar b1 = omegaVis + omegaLog;
                    const scalar b2 =
                        std::pow(std::pow(omegaVis, scalar(1.2)) + std::pow(omegaLog, scalar(1.2)), scalar(1.0 / 1.2));
                    const scalar ph = std::tanh(sqrS(sqrS(scalar(0.1) * yPlus)));
                    om += w * (ph * b1 + (1 - ph) * b2);
                } else if (ypl < yPlus) {
                    om += w * omegaLog;
                } else {
                    om += w * omegaVis;
                    includeG = false;
                }
                if (includeG) {
                    const scalar magGradUw = mag(m.deltaCoeffs[f] * (Ub[b] - Ui[c]));
                    gc += w * (nutb[b] + nu) * magGradUw * Cmu25 * sk / (kappa * y[b]);
                }
            }
            applyWallFaceWeights(fw, faces, off[i], off[i + 1], om, gc, wi[c], g[c]);
        });
    scalar* wb = omega_.boundary().data();
    for (label pi : omegaWallPatches_) {
        const Patch& p = k_.context().patches()[pi];
        const label start = p.start, bstart = p.start - m.nInternalFaces;
        parallel_for(
            p.size, VELA_LAMBDA(label i) {
                if (!fw || wallFunctionWeightTolerance < fw[bstart + i]) wb[bstart + i] = wi[m.owner[start + i]];
            });
        fixPatchValues(omega_, pi);
    }
}

// OpenFOAM 13's omegaWallFunction: per wall face, below yPlusLam the
// viscous omega and the cell's own G, above it the log-law omega and
// G = (u* |grad U_w| y/u+)^2/(nu kappa y+) (blended: both by exp(-Re_y/11));
// a wall cell takes the area-weighted average over its wall faces.
void KOmegaSST::foundationOmegaWallFunction(Array<scalar>& G) {
    if (!wall_.faceWeight.empty())
        io::refuse("omegaWallFunction", "OpenFOAM 13 wall functions on cyclicACMI walls are not supported");
    const FvMeshView m = k_.context().mesh().view();
    const scalar nu0 = nu_, kappa = wf_.kappa, E = wf_.E, ypl = wf_.yPlusLam();
    const scalar* vf = nuFaces();
    const scalar Cmu25 = std::pow(wf_.Cmu, scalar(0.25)), Cmu5 = std::sqrt(wf_.Cmu);
    const scalar* y = wall_.y.data();
    const scalar* bt = wallBeta1_.data();
    const scalar* bl = wallBlended_.data();
    const scalar* ki = k_.internal().data();
    const Vec3* Ui = U_.internal().data();
    const Vec3* Ub = U_.boundary().data();
    const label* cells = wall_.wallCells.data();
    const label* off = wall_.wallOffsets.data();
    const label* faces = wall_.wallFaces.data();
    scalar* wi = omega_.internal().data();
    scalar* g = G.data();
    // Stitched meshes: the fraction of each wall cell the wall functions
    // constrain (OpenFOAM 13 wallCellFraction).
    const scalar* fr = wall_.cellFraction.empty() ? nullptr : wall_.cellFraction.data();
    scalar* wv = wall_.wallCellValue.empty() ? nullptr : wall_.wallCellValue.data();
    parallel_for(
        wall_.nWallCells, VELA_LAMBDA(label i) {
            const label c = cells[i];
            const scalar kc = ki[c], Gc = g[c];
            scalar sumSw = 0, sumW = 0, sumG = 0;
            for (label j = off[i]; j < off[i + 1]; ++j) {
                const label b = faces[j];
                const label f = m.nInternalFaces + b;
                const scalar nu = vf ? vf[b] : nu0;
                const scalar Rey = y[b] * std::sqrt(kc) / nu;
                const scalar yPlus = Cmu25 * Rey;
                const scalar uPlus = (scalar(1) / kappa) * std::log(E * yPlus);
                const scalar magGradUw = mag(m.deltaCoeffs[f] * (Ub[b] - Ui[c]));
                scalar gf = 0, wf = 0;
                if (bl[b] != 0) {
                    const scalar lamFrac = std::exp(-Rey / 11);
                    const scalar turbFrac = 1 - lamFrac;
                    const scalar uStar = std::sqrt(lamFrac * nu * magGradUw + turbFrac * Cmu5 * kc);
                    const scalar omegaVis = 6 * nu / (bt[b] * (y[b] * y[b]));
                    const scalar omegaLog = uStar / (Cmu5 * kappa * y[b]);
                    const scalar t = uStar * magGradUw * y[b] / uPlus;
                    gf = lamFrac * Gc + turbFrac * (t * t) / (nu * kappa * yPlus);
                    wf = lamFrac * omegaVis + turbFrac * omegaLog;
                } else if (yPlus < ypl) {
                    wf = 6 * nu / (bt[b] * (y[b] * y[b]));
                    gf = Gc;
                } else {
                    const scalar uStar = std::sqrt(Cmu5 * kc);
                    wf = uStar / (Cmu5 * kappa * y[b]);
                    const scalar t = uStar * magGradUw * y[b] / uPlus;
                    gf = (t * t) / (nu * kappa * yPlus);
                }
                const scalar a = m.magSf[f];
                sumSw += a;
                sumW += a * wf;
                sumG += a * gf;
            }
            const scalar d = sumSw > scalar(1e-300) ? sumSw : scalar(1e-300);
            const scalar ov = sumW / d, gv = sumG / d;
            if (fr) {
                const scalar f = fr[i];
                wi[c] = (1 - f) * wi[c] + f * ov;
                g[c] = (1 - f) * g[c] + f * gv;
                wv[c] = ov;
            } else {
                wi[c] = ov;
                g[c] = gv;
            }
        });
    scalar* wb = omega_.boundary().data();
    for (label pi : omegaWallPatches_) {
        const Patch& p = k_.context().patches()[pi];
        const label start = p.start, bstart = p.start - m.nInternalFaces;
        parallel_for(p.size, VELA_LAMBDA(label i) { wb[bstart + i] = wi[m.owner[start + i]]; });
        fixPatchValues(omega_, pi);
    }
}

// OpenFOAM 13's boundOmega: omega >= k/(nutMaxCoeff nu) on the cells ...
void KOmegaSST::boundOmega13() {
    const label nc = k_.context().nCells();
    const scalar nutMax = nutMaxCoeff13_, nu0 = nu_;
    const scalar* ki = k_.internal().data();
    const scalar* nuc = nuCells();
    scalar* wi = omega_.internal().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar b = ki[c] / (nutMax * (nuc ? nuc[c] : nu0));
            if (wi[c] < b) wi[c] = b;
        });
    // ... and on the patches that take an assignment.
    const fv::FvView v = k_.context().view();
    const label nb = v.nBoundaryFaces;
    if (nb == 0) return;
    const scalar* kb = k_.boundary().data();
    const scalar* nub = nuFaces();
    const scalar* wb = omega_.boundary().data();
    Array<scalar> vals(nb);
    scalar* o = vals.data();
    parallel_for(
        nb, VELA_LAMBDA(label f) {
            const scalar b = kb[f] / (nutMax * (nub ? nub[f] : nu0));
            o[f] = wb[f] < b ? b : wb[f];
        });
    assignBoundaryValues(omega_, o);
}

void KOmegaSST::correct(bool finalIter) {
    const mem::MemOwner memOwner_("turbulence");
    const fv::FvView v = k_.context().view();
    const label nc = v.m.nCells;
    const fv::FvContext& ctx = k_.context();
    // omega_.boundaryFieldRef().updateCoeffs() (kOmegaSSTBase::correct):
    // mixed inlets such as turbulentMixingLengthFrequencyInlet take k's
    // current patch values now, and grad(omega) below sees their
    // coefficients (OpenFOAM's mixed snGrad) rather than the stale values.
    omega_.updateCoeffs();

    const auto divU = this->divU();
    fv::volScalarField S2(ctx, "S2", scalar(0), "calculated");
    Array<scalar> GbyNu0(nc), G(nc);
    auto gradUp = std::make_unique<fv::volTensorField>(fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")")));
    {
        const fv::volTensorField& gradU = *gradUp;
        strainRate(gradU, S2);
        const bool sigma = sigmaS2(gradU, S2);
        const Tensor* gu = gradU.internal().data();
        const scalar* ni = nut_.internal().data();
        const scalar* s2 = S2.internal().data();
        scalar* g0 = GbyNu0.data();
        scalar* g = G.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                g0[c] = sigma ? s2[c] : devTwoSymmDdot(gu[c]);
                g[c] = ni[c] * g0[c];
            });
    }
    if (!epsilonBykUsesGradU()) gradUp.reset();
    // Decomposed runs: omega's processor-patch values as v1912 has them
    // here, from the last solve (the wall function below changes the wall
    // cells without updating them).
    const bool procD = procFaces_.size() > 0 && type() == "kOmegaSST";
    Array<scalar> wOld;
    if (procD) {
        omega_.updateGhosts();
        ghostValues(omega_, wOld);
    }
    omegaWallFunction(G);
    detail::evaluateCoupledAfterWallUpdate(omega_);
    if (lazyOld_) {
        omega_.storeOldTime();
        lazyOld_ = false;
    }
    // omega_.boundaryFieldRef().updateCoeffs(): the other patches take their
    // new coefficients (not values) now, so a mixed inlet's snGrad in
    // grad(omega) below comes from them (turbulentMixingLengthFrequencyInlet
    // at the first step, whose stored value is still the file's).
    {
        fv::PatchUpdateArgs args;
        args.phiBoundary = phi_.boundaryData();
        args.phiName = phi_.name().c_str();
        omega_.updateCoeffs(args);
    }

    // CDkOmega = 2 alphaOmega2 (grad k & grad omega)/omega, then F1 and F23.
    fv::volScalarField CDkOmega(ctx, "CDkOmega", scalar(0), "calculated");
    Array<scalar> cdProc;  // CDkOmega's processor-patch values
    // Decomposed runs: grad(omega) as v1912 has it, kept for the omega
    // equation's non-orthogonal correction.
    const fv::GradScheme gws = schemes_.grad("grad(" + omega_.name() + ")");
    std::shared_ptr<fv::volVectorField> gwKeep;
    {
        const auto gk = fv::fvc::grad(k_, schemes_.grad("grad(" + k_.name() + ")"));
        gwKeep = std::make_shared<fv::volVectorField>(fv::fvc::grad(omega_, gws));
        fv::volVectorField& gw = *gwKeep;
        if (procD) {
            // v1912 interpolates omega on the processor faces with the stale
            // patch value (Gauss linear: this side's face sums corrected).
            if (gws.kind == fv::GradScheme::Kind::gaussLinear && !gws.cellLimited) {
                const fv::FvView v = ctx.view();
                const label* pf = procFaces_.data();
                const scalar* wo = wOld.data();
                const scalar* wn = omega_.internal().data();
                Vec3* g = gw.internal().data();
                const label n = procFaces_.size();
                parallel_for(
                    1, VELA_LAMBDA(label) {
                        for (label j = 0; j < n; ++j) {
                            const label fi = pf[j];
                            const label o = v.m.owner[fi];
                            const scalar d = (scalar(1) - v.m.weights[fi]) * (wo[j] - wn[v.m.neighbour[fi]]);
                            g[o] = g[o] + v.m.Sf[fi] * (d / v.m.V[o]);
                        }
                    });
            }
            // The patch value 2 alphaOmega2 (grad k & grad omega)/omega from
            // the neighbour's gradients and the stale omega.
            gk.updateGhosts();
            gw.updateGhosts();
            const fv::FvView v = ctx.view();
            const label n = procFaces_.size();
            cdProc.resize(n);
            const label* pf = procFaces_.data();
            const scalar* wo = wOld.data();
            const Vec3* gki = gk.internal().data();
            const Vec3* gwi = gw.internal().data();
            scalar* cp = cdProc.data();
            const scalar ao2 = 2 * alphaOmega2_;
            parallel_for(
                n, VELA_LAMBDA(label j) {
                    const label gc = v.m.neighbour[pf[j]];
                    cp[j] = ao2 * dot(gki[gc], gwi[gc]) / wo[j];
                });
        }
        const scalar ao2 = 2 * alphaOmega2_;
        const Vec3* gki = gk.internal().data();
        const Vec3* gkb = gk.boundary().data();
        const Vec3* gwi = gw.internal().data();
        const Vec3* gwb = gw.boundary().data();
        const scalar* wi = omega_.internal().data();
        const scalar* wb = omega_.boundary().data();
        scalar* ci = CDkOmega.internal().data();
        scalar* cb = CDkOmega.boundary().data();
        parallel_for(nc, VELA_LAMBDA(label c) { ci[c] = ao2 * dot(gki[c], gwi[c]) / wi[c]; });
        parallel_for(
            v.nBoundaryFaces,
            VELA_LAMBDA(label b) { cb[b] = v.boundaryActive[b] != 0 ? ao2 * dot(gkb[b], gwb[b]) / wb[b] : scalar(0); });
    }
    if (!procD) gwKeep.reset();  // kept only for the decomposed omega equation
    fv::volScalarField F1f(ctx, "F1", scalar(0), "calculated");
    fv::volScalarField F23f(ctx, "F23", scalar(0), "calculated");
    F1(CDkOmega, F1f);
    F23(F23f);
    // Decomposed runs: v1912's processor-patch values of DomegaEff and DkEff
    // (F1 there takes the face's wall distance, not the neighbour cell's).
    Array<scalar> procDw, procDk;
    if (procD) {
        k_.updateGhosts();
        nut_.updateGhosts();
        processorDiffusivity(wOld, cdProc, alphaOmega1_, alphaOmega2_, procDw);
        processorDiffusivity(wOld, cdProc, alphaK1_, alphaK2_, procDk);
    }

    const scalar* dU = divU.internal().data();
    const scalar* f1 = F1f.internal().data();
    const scalar* cd = CDkOmega.internal().data();
    Array<scalar> sp(nc), susp(nc), susp2(nc), su(nc);
    scalar* spp = sp.data();
    scalar* susv = susp.data();
    scalar* susv2 = susp2.data();
    scalar* sup = su.data();

    // Turbulent frequency equation.
    {
        const auto D = blendedDiffusivity("DomegaEff", F1f, alphaOmega1_, alphaOmega2_);
        fv::fvScalarMatrix eqn = [&] {
            if (!procD) return transportMatrix(omega_, D);
            const fv::fvc::GradReuse reuse({&omega_});
            const_cast<fv::fvc::GradReuse&>(reuse).add(&omega_, gws, gwKeep);
            return transportMatrix(omega_, D, &procFaces_, &procDw);
        }();
        const scalar g1 = gamma1_, g2 = gamma2_, be1 = beta1_, be2 = beta2_, bs = betaStar_;
        const scalar a1 = a1_, b1 = b1_, c1 = c1_, wInf = omegaInf_;
        const bool limit = limitGbyNu_;
        const scalar* wi = omega_.internal().data();
        const scalar* f23 = F23f.internal().data();
        const scalar* s2 = S2.internal().data();
        const scalar* g0 = GbyNu0.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar gamma = f1[c] * (g1 - g2) + g2;
                const scalar beta = f1[c] * (be1 - be2) + be2;
                const scalar w = wi[c];
                const scalar GbyNu =
                    limit ? minS(g0[c], (c1 / a1) * bs * w * maxS(a1 * w, b1 * f23[c] * std::sqrt(s2[c]))) : g0[c];
                sup[c] = gamma * GbyNu + beta * sqrS(wInf);
                susv[c] = (scalar(2) / scalar(3)) * gamma * dU[c];
                spp[c] = beta * w;
                susv2[c] = (f1[c] - scalar(1)) * cd[c] / w;
            });
        // v2412 atmospheric fvOptions read kOmegaSST:GbyNu (limited), gamma
        // and beta.
        if (type() == "kOmegaSST" && !foundation_) {
            if (auto t = std::dynamic_pointer_cast<fv::TurbulenceSourceTerms>(
                    ctx.registry().object(fv::TurbulenceSourceTerms::registryName))) {
                t->model = "kOmegaSST";
                t->epsilon = false;
                t->Cmu = betaStar_;
                if (atmC1_) atmC1_->markUsed();
                if (atmC2_) atmC2_->markUsed();
                t->GbyNu.resize(nc);
                t->gamma.resize(nc);
                t->beta.resize(nc);
                scalar* tg = t->GbyNu.data();
                scalar* tga = t->gamma.data();
                scalar* tb = t->beta.data();
                parallel_for(
                    nc, VELA_LAMBDA(label c) {
                        const scalar w = wi[c];
                        tga[c] = f1[c] * (g1 - g2) + g2;
                        tb[c] = f1[c] * (be1 - be2) + be2;
                        tg[c] = limit ? minS(g0[c], (c1 / a1) * bs * w * maxS(a1 * w, b1 * f23[c] * std::sqrt(s2[c])))
                                      : g0[c];
                    });
            }
        }
        // Compressible: alpha*rho*(...) sources.
        rhoScale(su);
        rhoScale(susp);
        rhoScale(sp);
        rhoScale(susp2);
        eqn.addSuSp(susp);
        eqn.addSp(sp);
        eqn.addSuSp(susp2);
        eqn.addSource(su, 1);
        {
            Array<scalar> q(nc);
            if (omegaExtraSource(S2, F1f, q)) {
                rhoScale(q);
                eqn.addSource(q, 1);
            }
        }
        freshOldTimeWallCells(omega_, wall_);
        relaxWallCells(eqn, finalIter, omega_);
        solve(eqn, finalIter);
        if (foundation_)
            boundOmega13();
        else
            bound(omega_, omegaMin_);
    }

    // Turbulent kinetic energy equation.
    {
        const auto D = blendedDiffusivity("DkEff", F1f, alphaK1_, alphaK2_);
        fv::fvScalarMatrix eqn = procD ? transportMatrix(k_, D, &procFaces_, &procDk) : transportMatrix(k_, D);
        const scalar kwInf = betaStar_ * omegaInf_ * kInf_;
        Pk(G, su);
        epsF23_ = &F23f;
        epsilonByk(F1f, gradUp.get(), sp);
        epsF23_ = nullptr;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                sup[c] += kwInf;
                susv[c] = (scalar(2) / scalar(3)) * dU[c];
            });
        rhoScale(su);
        rhoScale(susp);
        rhoScale(sp);
        eqn.addSuSp(susp);
        eqn.addSp(sp);
        eqn.addSource(su, 1);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(k_, kMin_);
    }
    if (foundation_) boundOmega13();

    correctNut(S2, foundation_ ? &F23f : nullptr);
}

void KOmegaSST::Pk(const Array<scalar>& G, Array<scalar>& out) const {
    const scalar bs = betaStar_, c1 = c1_;
    const scalar* ki = k_.internal().data();
    const scalar* wi = omega_.internal().data();
    const scalar* g = G.data();
    scalar* o = out.data();
    parallel_for(out.size(), VELA_LAMBDA(label c) { o[c] = minS(g[c], (c1 * bs) * ki[c] * wi[c]); });
}

void KOmegaSST::epsilonByk(const fv::volScalarField&, const fv::volTensorField*, Array<scalar>& out) const {
    const scalar bs = betaStar_;
    const scalar* wi = omega_.internal().data();
    scalar* o = out.data();
    parallel_for(out.size(), VELA_LAMBDA(label c) { o[c] = bs * wi[c]; });
}

// ============================================================ kOmega

KOmega::KOmega(const ModelContext& mc, const io::Dictionary& coeffs) : KOmegaSST(mc, coeffs, "kOmega", false) {
    betaStar_ = coeff(coeffs, "betaStar", 0.09);
    beta_ = coeff(coeffs, "beta", beta_);
    gamma_ = coeff(coeffs, "gamma", gamma_);
    alphaK_ = coeff(coeffs, "alphaK", alphaK_);
    alphaOmega_ = coeff(coeffs, "alphaOmega", alphaOmega_);
}

void KOmega::validate() {
    // OpenFOAM 13/14 bound omega when the model is constructed.
    if (foundation_) boundOmega13();
    correctNutKOmega();
}

void KOmega::correctNutKOmega() {
    const fv::FvView v = k_.context().view();
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* wi = omega_.internal().data();
    const scalar* wb = omega_.boundary().data();
    scalar* ni = nut_.internal().data();
    scalar* nb = nut_.boundary().data();
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ni[c] = ki[c] / wi[c]; });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) { nb[b] = v.boundaryActive[b] != 0 ? kb[b] / wb[b] : scalar(0); });
    nutWallFunctions(k_);
    fixNutPatchValues();
    nut_.correctBoundaryConditions();
    updateNuEff();
}

void KOmega::correct(bool finalIter) {
    const fv::FvView v = k_.context().view();
    const label nc = v.m.nCells;
    const fv::FvContext& ctx = k_.context();
    // omega_.boundaryFieldRef().updateCoeffs() (kOmegaSSTBase::correct):
    // mixed inlets such as turbulentMixingLengthFrequencyInlet take k's
    // current patch values now, and grad(omega) below sees their
    // coefficients (OpenFOAM's mixed snGrad) rather than the stale values.
    omega_.updateCoeffs();

    const auto divU = this->divU();
    Array<scalar> GbyNu(nc), G(nc);
    {
        const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
        const Tensor* gu = gradU.internal().data();
        const scalar* ni = nut_.internal().data();
        scalar* g0 = GbyNu.data();
        scalar* g = G.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                g0[c] = devTwoSymmDdot(gu[c]);
                g[c] = ni[c] * g0[c];
            });
    }
    omegaWallFunction(G);
    detail::evaluateCoupledAfterWallUpdate(omega_);

    // alpha*nut + nu, through the blended diffusivity with equal coefficients.
    const fv::volScalarField F1f(ctx, "F1", scalar(0), "calculated");
    const scalar* dU = divU.internal().data();
    Array<scalar> sp(nc), susp(nc), su(nc);
    scalar* spp = sp.data();
    scalar* susv = susp.data();
    scalar* sup = su.data();

    // Specific dissipation rate equation.
    {
        const auto D = blendedDiffusivity("DomegaEff", F1f, alphaOmega_, alphaOmega_);
        fv::fvScalarMatrix eqn = transportMatrix(omega_, D);
        const scalar gamma = gamma_, beta = beta_;
        const scalar* wi = omega_.internal().data();
        const scalar* ki = k_.internal().data();
        // OpenFOAM 13/14 write the production as gamma G omega/k (G from the
        // nut before this step); v1912/v2412 as gamma G/nut.
        const bool f13 = foundation_;
        const scalar* g0 = f13 ? G.data() : GbyNu.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                sup[c] = f13 ? gamma * g0[c] * wi[c] / ki[c] : gamma * g0[c];
                susv[c] = ((scalar(2) / scalar(3)) * gamma) * dU[c];
                spp[c] = beta * wi[c];
            });
        rhoScale(su);
        rhoScale(susp);
        rhoScale(sp);
        eqn.addSuSp(susp);
        eqn.addSp(sp);
        eqn.addSource(su, 1);
        relax(eqn, finalIter);
        freshOldTimeWallCells(omega_, wall_);
        // OpenFOAM 13 wall functions on stitched (non-conformal) walls set
        // only the wall fraction of each wall cell.
        if (foundation_)
            setWallValues(eqn, finalIter);
        else if (wall_.nMaskedCells > 0)
            eqn.setValues(wall_.wallCellMask, omega_.internal());
        solve(eqn, finalIter);
        // OpenFOAM 13/14 replace bound(omega, omegaMin) by boundOmega.
        if (foundation_)
            boundOmega13();
        else
            bound(omega_, omegaMin_);
    }

    // Turbulent kinetic energy equation.
    {
        const auto D = blendedDiffusivity("DkEff", F1f, alphaK_, alphaK_);
        fv::fvScalarMatrix eqn = transportMatrix(k_, D);
        const scalar Cmu = betaStar_;
        const scalar* wi = omega_.internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                susv[c] = scalar(2) / scalar(3) * dU[c];
                spp[c] = Cmu * wi[c];
            });
        rhoScale(susp);
        rhoScale(sp);
        rhoScale(G);
        eqn.addSuSp(susp);
        eqn.addSp(sp);
        eqn.addSource(G, 1);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(k_, kMin_);
    }
    if (foundation_) boundOmega13();

    correctNutKOmega();
}

// ============================================================ kOmega2006

namespace {
// mag(dev(symm(g))) as OpenFOAM evaluates it (symmTensor magSqr).
VELA_HD inline scalar magDevSymm(const Tensor& g) {
    const scalar xy = scalar(0.5) * (g.xy + g.yx), xz = scalar(0.5) * (g.xz + g.zx), yz = scalar(0.5) * (g.yz + g.zy);
    const scalar t = (scalar(1) / scalar(3)) * (g.xx + g.yy + g.zz);
    const scalar xx = g.xx - t, yy = g.yy - t, zz = g.zz - t;
    return std::sqrt(xx * xx + 2 * (xy * xy) + 2 * (xz * xz) + yy * yy + 2 * (yz * yz) + zz * zz);
}

// fBeta = (1 + 85 ChiOmega)/(1 + 100 ChiOmega), ChiOmega =
// |(Omega & Omega) && (S - tr(S)/2 I)| / (betaStar omega)^3.
VELA_HD inline scalar fBeta2006(const Tensor& g, scalar betaStar, scalar omega) {
    const scalar sxy = scalar(0.5) * (g.xy + g.yx), sxz = scalar(0.5) * (g.xz + g.zx),
                 syz = scalar(0.5) * (g.yz + g.zy);
    const scalar h = scalar(0.5) * (g.xx + g.yy + g.zz);
    const scalar sxx = g.xx - h, syy = g.yy - h, szz = g.zz - h;
    const Tensor w = detail::skew(g);
    Tensor ww;
    ww.xx = w.xx * w.xx + w.xy * w.yx + w.xz * w.zx;
    ww.xy = w.xx * w.xy + w.xy * w.yy + w.xz * w.zy;
    ww.xz = w.xx * w.xz + w.xy * w.yz + w.xz * w.zz;
    ww.yx = w.yx * w.xx + w.yy * w.yx + w.yz * w.zx;
    ww.yy = w.yx * w.xy + w.yy * w.yy + w.yz * w.zy;
    ww.yz = w.yx * w.xz + w.yy * w.yz + w.yz * w.zz;
    ww.zx = w.zx * w.xx + w.zy * w.yx + w.zz * w.zx;
    ww.zy = w.zx * w.xy + w.zy * w.yy + w.zz * w.zy;
    ww.zz = w.zx * w.xz + w.zy * w.yz + w.zz * w.zz;
    const scalar dd = ww.xx * sxx + ww.xy * sxy + ww.xz * sxz + ww.yx * sxy + ww.yy * syy + ww.yz * syz + ww.zx * sxz +
                      ww.zy * syz + ww.zz * szz;
    const scalar bw = betaStar * omega;
    const scalar chi = std::fabs(dd) / (bw * bw * bw);
    return (1 + 85 * chi) / (1 + 100 * chi);
}
}  // namespace

KOmega2006::KOmega2006(const ModelContext& mc, const io::Dictionary& coeffs)
    : KOmegaSST(mc, coeffs, "kOmega2006", false) {
    if (!io::foundationLibraries())
        io::refuse("kOmega2006", "kOmega2006 is an OpenFOAM 13/14 model (OpenFOAM.com has none)");
    betaStar_ = coeff(coeffs, "betaStar", 0.09);
    beta0_ = coeff(coeffs, "beta0", beta0_);
    gamma_ = coeff(coeffs, "gamma", gamma_);
    Clim_ = coeff(coeffs, "Clim", Clim_);
    sigmaDo_ = coeff(coeffs, "sigmaDo", sigmaDo_);
    alphaK_ = coeff(coeffs, "alphaK", alphaK_);
    alphaOmega_ = coeff(coeffs, "alphaOmega", alphaOmega_);
}

void KOmega2006::validate() {
    // OpenFOAM 13/14: bound(k, kMin) and boundOmega at construction, then nut.
    bound(k_, kMin_);
    boundOmega13();
    correctNut2006(fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")")));
}

void KOmega2006::correctNut2006(const fv::volTensorField& gradU) {
    const fv::FvView v = k_.context().view();
    const scalar cl = Clim_ * std::sqrt(2 / betaStar_);
    const Tensor* gi = gradU.internal().data();
    const Tensor* gb = gradU.boundary().data();
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* wi = omega_.internal().data();
    const scalar* wb = omega_.boundary().data();
    scalar* ni = nut_.internal().data();
    scalar* nb = nut_.boundary().data();
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { ni[c] = ki[c] / maxS(wi[c], cl * magDevSymm(gi[c])); });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            nb[b] = v.boundaryActive[b] != 0 ? kb[b] / maxS(wb[b], cl * magDevSymm(gb[b])) : scalar(0);
        });
    nutWallFunctions(k_);
    fixNutPatchValues();
    nut_.correctBoundaryConditions();
    updateNuEff();
}

void KOmega2006::correct(bool finalIter) {
    const fv::FvView v = k_.context().view();
    const label nc = v.m.nCells;
    const fv::FvContext& ctx = k_.context();
    const auto divU = this->divU();
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    Array<scalar> G(nc);
    {
        const Tensor* gu = gradU.internal().data();
        const scalar* ni = nut_.internal().data();
        scalar* g = G.data();
        parallel_for(nc, VELA_LAMBDA(label c) { g[c] = ni[c] * devTwoSymmDdot(gu[c]); });
    }
    // omega_.boundaryFieldRef().updateCoeffs(): wall functions set G and the
    // wall cells' omega.
    omega_.updateCoeffs();
    omegaWallFunction(G);
    detail::evaluateCoupledAfterWallUpdate(omega_);

    // max(sigmaDo (grad k & grad omega)/omega, 0) and beta0 fBeta, from the
    // k and omega before the solves.
    Array<scalar> cd(nc), betaC(nc);
    {
        const auto gk = fv::fvc::grad(k_, schemes_.grad("grad(" + k_.name() + ")"));
        const auto gw = fv::fvc::grad(omega_, schemes_.grad("grad(" + omega_.name() + ")"));
        const Vec3* gki = gk.internal().data();
        const Vec3* gwi = gw.internal().data();
        const Tensor* gu = gradU.internal().data();
        const scalar* wi = omega_.internal().data();
        const scalar sd = sigmaDo_, b0 = beta0_, bs = betaStar_;
        scalar* cp = cd.data();
        scalar* bp = betaC.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                cp[c] = maxS(sd * dot(gki[c], gwi[c]) / wi[c], scalar(0));
                bp[c] = b0 * fBeta2006(gu[c], bs, wi[c]);
            });
    }

    const fv::volScalarField F1f(ctx, "F1", scalar(0), "calculated");
    const scalar* dU = divU.internal().data();
    Array<scalar> sp(nc), susp(nc), su(nc);
    scalar* spp = sp.data();
    scalar* susv = susp.data();
    scalar* sup = su.data();

    // Specific dissipation rate equation.
    {
        const auto D = blendedDiffusivity("DomegaEff", F1f, alphaOmega_, alphaOmega_);
        fv::fvScalarMatrix eqn = transportMatrix(omega_, D);
        const scalar gamma = gamma_;
        const scalar* wi = omega_.internal().data();
        const scalar* ki = k_.internal().data();
        const scalar* g0 = G.data();
        const scalar* bp = betaC.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                sup[c] = gamma * g0[c] * wi[c] / ki[c];
                susv[c] = ((scalar(2) / scalar(3)) * gamma) * dU[c];
                spp[c] = bp[c] * wi[c];
            });
        rhoScale(su);
        rhoScale(susp);
        rhoScale(sp);
        rhoScale(cd);
        eqn.addSuSp(susp);
        eqn.addSp(sp);
        eqn.addSource(su, 1);
        eqn.addSource(cd, 1);
        relax(eqn, finalIter);
        freshOldTimeWallCells(omega_, wall_);
        setWallValues(eqn, finalIter);  // OpenFOAM 13/14: the wall fraction of each wall cell
        solve(eqn, finalIter);
        boundOmega13();
    }

    // Turbulent kinetic energy equation.
    {
        const auto D = blendedDiffusivity("DkEff", F1f, alphaK_, alphaK_);
        fv::fvScalarMatrix eqn = transportMatrix(k_, D);
        const scalar bs = betaStar_;
        const scalar* wi = omega_.internal().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                susv[c] = scalar(2) / scalar(3) * dU[c];
                spp[c] = bs * wi[c];
            });
        rhoScale(susp);
        rhoScale(sp);
        rhoScale(G);
        eqn.addSuSp(susp);
        eqn.addSp(sp);
        eqn.addSource(G, 1);
        relax(eqn, finalIter);
        solve(eqn, finalIter);
        bound(k_, kMin_);
    }
    boundOmega13();
    correctNut2006(gradU);
}

std::vector<io::FieldData> KOmegaSST::writeData() const {
    io::FieldData omega = solvers::toFieldData(omega_, omegaData_);
    // v2412 omegaWallFunction writes its blender (default binomial, n 2,
    // which is v1912's sqrt(omegaVis^2 + omegaLog^2)) before the value.
    if (io::esiSince(2206))
        for (io::PatchFieldData& pd : omega.patches)
            if (pd.type == "omegaWallFunction" && !pd.dict.findEntry("blending", false, false)) {
                pd.dict.setText("blending", "binomial");
                if (!pd.dict.findEntry("n", false, false)) pd.dict.setText("n", "2");
            }
    return {solvers::toFieldData(nut_, nutData_), solvers::toFieldData(k_, kData_), std::move(omega)};
}

KOmegaSSTSato::KOmegaSSTSato(const ModelContext& mc, const io::Dictionary& coeffs)
    : KOmegaSST(mc, coeffs, "kOmegaSSTSato", true) {
    Cmub_ = coeff(coeffs, "Cmub", Cmub_);
}

void KOmegaSSTSato::addNutExtra() {
    if (!nutExtra) throw std::logic_error("kOmegaSSTSato: the solver did not set the coupling");
    fv::volScalarField extra(k_.context(), "nutExtra", scalar(0), "calculated");
    nutExtra(extra);
    const fv::FvView v = k_.context().view();
    const scalar c = Cmub_, bs = std::pow(betaStar_, scalar(0.25)), nu = nu_;
    const scalar* vc = nuCells();
    const scalar* vf = nuFaces();
    const scalar* ki = k_.internal().data();
    const scalar* kb = k_.boundary().data();
    const scalar* yi = yCells_.data();
    const scalar* yb = yBoundary_.data();
    const scalar* ei = extra.internal().data();
    const scalar* eb = extra.boundary().data();
    scalar* ni = nut_.internal().data();
    scalar* nb = nut_.boundary().data();
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label i) {
            const scalar yPlus = bs * yi[i] * std::sqrt(ki[i]) / (vc ? vc[i] : nu);
            const scalar f = 1 - std::exp(-yPlus / 16);
            ni[i] += f * f * c * ei[i];
        });
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            if (v.boundaryActive[b] == 0) return;
            const scalar yPlus = bs * yb[b] * std::sqrt(kb[b]) / (vf ? vf[b] : nu);
            const scalar f = 1 - std::exp(-yPlus / 16);
            nb[b] += f * f * c * eb[b];
        });
}

}  // namespace vela::models
