// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Synthetic-turbulence inlet conditions of OpenFOAM v1912, reproduced so
// that a case draws the same random eddies and gets the same inlet values.
//
// turbulentDFSEMInlet (divergence-free synthetic eddy method, Poletto et
// al.): eddies seeded in a box of half-width maxSigmaX around the patch are
// convected with the area-mean velocity; leaving the box, an eddy is
// re-seeded at a random point of the patch. The face value is the mean
// profile U plus the eddies' fluctuations, rescaled to the mean flow rate.
// The random stream is v1912's (seed 123456, Foam::Random).

#include <array>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "vela/fv/patch_fields.hpp"

namespace vela::fv {

class TurbulentDfsemInletPatchField : public MixedPatchField<Vec3> {
public:
    TurbulentDfsemInletPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    ~TurbulentDfsemInletPatchField() override;
    void updateCoeffs(const PatchUpdateArgs& args) override;

    struct State;

private:
    std::unique_ptr<State> s_;
    label curTimeIndex_ = -1;
};

}  // namespace vela::fv

namespace vela::fv {

// turbulentDigitalFilterInlet (digital-filter method of Klein et al., and
// the forward-stepwise variant of Xie and Castro): Gaussian random numbers
// on a virtual planeDivisions grid over the patch, filtered in time and in
// the two plane directions, correlated with the Lund-Wu-Squires transform
// of R and added to UMean, then rescaled to UMean's flow rate. The random
// stream is v1912's (seed 1234 with isFixedSeed).
class TurbulentDigitalFilterInletPatchField : public MixedPatchField<Vec3> {
public:
    TurbulentDigitalFilterInletPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    ~TurbulentDigitalFilterInletPatchField() override;
    void updateCoeffs(const PatchUpdateArgs& args) override;
    std::vector<std::pair<std::string, std::string>> stateEntries() const override;

    struct State;

private:
    std::unique_ptr<State> s_;
    label curTimeIndex_ = -1;
};

}  // namespace vela::fv
