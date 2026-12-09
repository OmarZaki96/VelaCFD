// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// Jump cyclics (OpenFOAM v1912's jumpCyclic family) on scalar fields:
// fixedJump, uniformJump, fan and porousBafflePressure. A cyclic patch pair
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

class JumpCyclicPatchField : public CoupledPatchField<scalar> {
public:
    enum class Kind { fixedJump, uniformJump, fan, porousBafflePressure };
    JumpCyclicPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec, Kind kind);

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

private:
    // Per-face host values of the flux, divided by the face area (and the
    // density for a mass flux).
    std::vector<double> faceVelocity(const PatchUpdateArgs& args, bool& massFlux) const;
    void setJump(const std::vector<double>& j);

    Kind kind_;
    bool owner_ = false;
    label nbrPatch_ = -1;
    label nbrCstart_ = 0;
    Array<scalar> jump_;
    std::unique_ptr<Function1<scalar>> table_;  // jumpTable (uniformJump, fan)
    std::unique_ptr<Function1<scalar>> D_, I_;  // porousBafflePressure
    double length_ = 0;
    std::string phiName_ = "phi", rhoName_ = "rho";
    bool uniformJump_ = false, nonDimensional_ = false;
    double rpm_ = 0, dm_ = 0;
};

// The owner patches of the field's jump cyclics; empty for other fields.
// validate: check that both patches of each pair are jump cyclics of the
// same type (OpenFOAM fails otherwise).
template <class T>
std::vector<label> jumpCyclicOwners(const std::vector<std::unique_ptr<PatchField<T>>>& patches, bool validate);

}  // namespace vela::fv
