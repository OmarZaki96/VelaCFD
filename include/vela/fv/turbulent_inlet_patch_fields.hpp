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

// turbulentDigitalFilterInlet as v2412 rewrote it (IntegralScaleBox): n,
// L (time scales over deltaT, length scales over the virtual-patch
// spacing), kernelType Gaussian or exponential, fsm, mean and R as
// PatchFunction1 entries (value or mappedFile). Random numbers come from
// Foam::Random seeded with time(0), as in v2412, so runs are not
// repeatable. The box is convolved each time step and mapped to the faces
// by area-weighted overlaps with the virtual nx x ny patch
// (faceAreaWeightAMI), followed by the forward-stepwise blend (fsm), the
// Lund-Wu-Squires transform of R, the mean and the flow-rate correction.
// A scalar field takes one time and two plane scales in L, R as its
// variance (the fluctuation scaled by sqrt(R)) and the mean added with no
// flow-rate correction, as v2412 does.
template <class T>
class TurbulentDigitalFilterInlet2412PatchField : public MixedPatchField<T> {
public:
    TurbulentDigitalFilterInlet2412PatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec);
    ~TurbulentDigitalFilterInlet2412PatchField() override;
    void updateCoeffs(const PatchUpdateArgs& args) override;

    struct State;

private:
    std::unique_ptr<State> s_;
    label curTimeIndex_ = -1;
};

extern template class TurbulentDigitalFilterInlet2412PatchField<scalar>;
extern template class TurbulentDigitalFilterInlet2412PatchField<Vec3>;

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

namespace vela::fv {

// turbulentInlet: once per time step every face value relaxes towards
// referenceField plus a uniform random fluctuation,
//   v = (1 - alpha) v + alpha (ref + rmsCorr cmptMultiply(r - 0.5, scale) |ref|),
// rmsCorr = sqrt(12 (2 alpha - alpha^2))/alpha, r in [0,1) per component
// from v1912's Foam::Random with seed 0 (one generator per patch, faces in
// order, components x, y, z). Scalar and vector fields.
template <class T>
class RandomTurbulentInletPatchField : public MixedPatchField<T> {
public:
    RandomTurbulentInletPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec);
    ~RandomTurbulentInletPatchField() override;
    void updateCoeffs(const PatchUpdateArgs& args) override;

    struct State;

private:
    void relax();
    std::unique_ptr<State> s_;
    label curTimeIndex_ = -1;
};

extern template class RandomTurbulentInletPatchField<scalar>;
extern template class RandomTurbulentInletPatchField<Vec3>;

}  // namespace vela::fv
