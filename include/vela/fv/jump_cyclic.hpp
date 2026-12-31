// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// Jump cyclics (OpenFOAM v1912's jumpCyclic family) on scalar fields:
// fixedJump, uniformJump, fan and porousBafflePressure, and energyJump (the
// energy's condition on a fixedJump temperature cyclic, whose jump the
// thermo sets: he(p, T jump) with the face cells' composition, as v1912's
// energyJump). A cyclic patch pair
// whose field jumps across the coupling: seen from the owner patch (the
// lower patch index) the neighbour value is psi_nbr - jump, seen from the
// other patch psi_nbr + jump, where jump is the owner patch's.
//
// With VelaCFD's ghost cells this is a shift of the ghost values (applied
// by VolField whenever it fills them), so interpolation, gradients and the
// fluxes see the jump as OpenFOAM's patchNeighbourField() does; in a solve
// of the field the jump is a source (OpenFOAM's updateInterfaceMatrix adds
// it to A psi), see addJumpSource().
#include <memory>
#include <string>
#include <vector>

#include "vela/fv/function1.hpp"
#include "vela/fv/patch_fields.hpp"

namespace vela::linalg {
class LduMatrix;
}

namespace vela::fv {

template <class T>
class VolField;

class JumpCyclicPatchField : public CoupledPatchField<scalar> {
public:
    // fanPressureJump: OpenFOAM Foundation's fan, the jump a function of the
    // total volumetric flow rate (fanCurve) or, as `fan`, of the face
    // velocity (jumpTable); negative jumps clip to zero.
    //
    // prghCyclicPressure (OpenFOAM 13): the p_rgh jump of a periodic pipe
    // with buoyancy. Each side has its own jump, computed from the pressure
    // solution: seen from patch P the neighbour value is psi_nbr + jump_P,
    //   jump_P = (rho_P - rhoInf)(ghf_N - ghf_P)
    //          + (phiHbyA_P/rAUf_P/|Sf_P| + phiHbyA_N/rAUf_N/|Sf_N|) w_P/deltaCoeffs_P
    // with rho, rhoInf of the owner patch and the p_rgh snGrad scheme's
    // delta coefficients. The owner object handles both sides.
    enum class Kind {
        fixedJump,
        uniformJump,
        fan,
        porousBafflePressure,
        energyJump,
        fanPressureJump,
        prghCyclicPressure
    };
    // ami: fixedJumpAMI / uniformJumpAMI on a cyclicAMI pair (fixedJump or
    // uniformJump kinds): the neighbour side's jump is the owner's jump
    // interpolated with the AMI weights.
    JumpCyclicPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec, Kind kind,
                         bool ami = false);

    Kind kind() const { return kind_; }
    // OpenFOAM cyclicPolyPatch::owner(): the patch of the pair with the
    // lower index. The owner's jump applies to both sides.
    bool owner() const { return owner_; }
    label neighbourPatch() const { return nbrPatch_; }

    void updateCoeffs(const PatchUpdateArgs& args) override;

    // Owner only (no-op on the other side): shifts the ghost values of both
    // patches of the pair by the jump (internal holds nCells + nGhosts).
    void applyToGhosts(scalar* internal) const;
    // Owner only: the jump terms of the pair's coupled rows for a solve of
    // A x = b, where the ghost columns refer to the donor cells: b gets
    // a_f jumpEff_f and shift (LduMatrix::setNormShift) -a_f jumpEff_f.
    void addJumpSource(const linalg::LduMatrix& A, scalar* b, scalar* shift) const;

    // The owner's jump per face (device, size()).
    const Array<scalar>& jump() const { return jump_; }
    // energyJump: the jump the thermo computes (owner only).
    Array<scalar>& energyJump() { return jump_; }
    // energyJump(AMI): after the thermo wrote energyJump(), recomputes the
    // neighbour side's interpolated jump (AMI pairs; nothing on cyclics).
    void refreshNeighbourJump() { updateNeighbourJump(); }
    bool ami() const { return ami_; }
    // The written jump (OpenFOAM's fixedJump::write): the owner writes its
    // current jump, the other side none (fixedJump, uniformJump, fan,
    // porousBafflePressure on cyclics; OpenFOAM 13/14 fanPressureJump; with
    // v2412's relax also jump0).
    std::vector<std::pair<std::string, std::string>> stateEntries() const override;
    std::vector<std::string> droppedEntries() const override;
    // Each side's ghosts take their own jump (AMI pairs, prghCyclicPressure).
    bool perSide() const { return ami_ || kind_ == Kind::prghCyclicPressure; }
    // prghCyclicPressure: the owner takes over the neighbour side's jump
    // read from its file (`jump`), once both conditions exist.
    void adoptNeighbourJump(const JumpCyclicPatchField& nbr);

private:
    void updatePrghJump();
    // Per-face host values of the flux, divided by the face area (and the
    // density for a mass flux).
    std::vector<double> faceVelocity(const PatchUpdateArgs& args, bool& massFlux) const;
    void setJump(const std::vector<double>& j, bool clamp = true);
    // OpenFOAM 13/14 fanPressureJump and v2412 with relax: the owner writes
    // its jump (and jump0 with relax), which a restart reads back.
    std::vector<std::pair<std::string, std::string>> relaxOrFanState() const;
    // OpenFOAM v2412 relax (false without one): clamps and relaxes j.
    bool relaxJump(std::vector<double>& j);
    void updateV2412Fan(const PatchUpdateArgs& args);
    // The neighbour side's jump (AMI: interpolated from the owner's).
    void updateNeighbourJump();

    Kind kind_;
    bool ami_ = false;
    bool owner_ = false;
    label nbrSize_ = 0;
    // Coupled faces of this side: the patch size, or the stitched faces of
    // an OpenFOAM 13 nonConformalCyclic patch.
    label nFaces_ = 0;
    // AMI: per neighbour face, CSR over the owner faces it interpolates.
    std::vector<label> nbrOffsets_, nbrFaces_;
    std::vector<scalar> nbrWeights_;
    Array<scalar> jumpNbr_;
    label nbrPatch_ = -1;
    label nbrCstart_ = 0;
    Array<scalar> jump_;
    // Owner: the pair's coupled faces grouped by their cell (CSR, faces in
    // patch order), so that a cell with several faces sums its jump terms
    // in order and without write races. A: this side, B: the neighbour's.
    Array<label> cellsA_, offA_, idxA_, cellsB_, offB_, idxB_;
    std::unique_ptr<Function1<scalar>> table_;  // jumpTable (uniformJump, fan)
    std::unique_ptr<Function1<scalar>> D_, I_;  // porousBafflePressure
    double length_ = 0;
    double rhoInf_ = 0;             // prghCyclicPressure (owner)
    std::vector<scalar> fileJump_;  // prghCyclicPressure: the file's `jump` (neighbour side)
    std::string fieldName_;
    std::string phiName_ = "phi", rhoName_ = "rho";
    bool uniformJump_ = false, nonDimensional_ = false;
    bool fanCurve_ = false, reverse_ = false;  // fanPressureJump
    double rpm_ = 0, dm_ = 0;
    // OpenFOAM v2412 fan operating mode (v1912: the switches above).
    enum class FanMode { v1912, velocity, uniformVelocity, volumeFlowRate, nonDimensional };
    FanMode fanMode_ = FanMode::v1912;
    std::unique_ptr<Function1<scalar>> rpmFn_, dmFn_;
    // OpenFOAM v2412 minJump / relax (jump0, the time index it was set at).
    double minJump_ = -1e300, relax_ = -1;
    std::vector<double> jump0_;
    double relaxTime_ = -1e300;  // (time-step key: the time)
};

// Vector jump cyclics: fixedJump and uniformJump on vector fields, and
// swirlFanVelocity (a fixedJump whose jump is the tangential velocity a fan
// of the given rpm and efficiency gives the flow from the pressure jump
// across it). As OpenFOAM v1912's segregated vector solve, the jump enters
// the equation as a source only (its updateInterfaceMatrix never sees the
// original field), so the residual normalisation has no shift.
class JumpCyclicVectorPatchField : public CoupledPatchField<Vec3> {
public:
    enum class Kind { fixedJump, uniformJump, swirlFan };
    JumpCyclicVectorPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec, Kind kind);

    Kind kind() const { return kind_; }
    bool owner() const { return owner_; }
    label neighbourPatch() const { return nbrPatch_; }

    void updateCoeffs(const PatchUpdateArgs& args) override;
    // Owner only: as JumpCyclicPatchField's, per vector.
    void applyToGhosts(Vec3* internal) const;
    // Owner only: b += a_f jumpEff_f (component cmpt) on the pair's rows.
    void addJumpSource(const linalg::LduMatrix& A, int cmpt, scalar* b) const;
    const Array<Vec3>& jump() const { return jump_; }

private:
    void calcSwirlFanJump();

    Kind kind_;
    bool owner_ = false;
    label nbrPatch_ = -1;
    label nbrCstart_ = 0;
    // Owner only: the pair's faces grouped by cell (see JumpCyclicPatchField).
    Array<label> cellsA_, offA_, idxA_, cellsB_, offB_, idxB_;
    Array<Vec3> jump_;
    std::unique_ptr<Function1<Vec3>> table_;  // uniformJump
    std::unique_ptr<Function1<scalar>> rpm_;  // swirlFanVelocity
    std::string phiName_ = "phi", pName_ = "p", rhoName_ = "rho";
    Vec3 origin_{};
    double rEff_ = 0, fanEff_ = 1, rInner_ = 0, rOuter_ = 0;
    bool useRealRadius_ = false;
};

// The owner patches of the field's jump cyclics; empty for other fields.
// validate: check that both patches of each pair are jump cyclics of the
// same type (OpenFOAM fails otherwise).
template <class T>
std::vector<label> jumpCyclicOwners(const std::vector<std::unique_ptr<PatchField<T>>>& patches, bool validate);

// Explicit field relaxation of a field with jump cyclics (p.relax()). OpenFOAM
// blends the boundary values too, and a coupled patch is then not evaluated
// again before the values are used or written. v1912 and the Foundation
// releases keep the blend of the two jump cyclic values; v2412 re-evaluates
// the coupled patches of the blended field as plain cyclics (the arithmetic's
// result has cyclic, not jump cyclic, patches), so the values are the cyclic
// interpolation of the relaxed cells without the jump.
//   saveJumpCyclicValues: before VolField::evaluateCoupled(), the blended
//   values of the jump cyclic patches; restoreJumpCyclicValues puts back
//   either those (v1912, Foundation) or, plain, the evaluated values with
//   the jump taken out (v2412).
std::vector<scalar> saveJumpCyclicValues(const VolField<scalar>& f);
void restoreJumpCyclicValues(VolField<scalar>& f, const std::vector<scalar>& saved, bool plain);

}  // namespace vela::fv
