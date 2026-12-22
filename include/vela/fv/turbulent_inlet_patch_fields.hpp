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

namespace vela::fv {

// turbulentDigitalFilterInlet in OpenFOAM v2412's form (cases with a v2412
// banner; scalar and vector fields): `mean` and `R` are PatchFunction1
// entries evaluated each step, the random numbers live on a virtual
// n.x x n.y grid spanning the patch's bounding box in local axes (e1 the
// inward patch normal), and the filtered numbers reach the patch faces by
// faceAreaWeightAMI (overlap areas, normalised) or nearestFaceAMI. `fsm`
// correlates each step with the last one (C1 = exp(-pi/4/L), C2 =
// sqrt(1 - exp(-pi/2/L)), L the time scale in steps). A vector field is
// rescaled to the flow rate of its mean. v2412 seeds its random generator
// with the wall-clock time, so no two runs agree; VELA_DIGITAL_FILTER_SEED
// fixes the seed (for comparisons with an OpenFOAM build seeded the same).
template <class T>
class DigitalFilterInlet2412PatchField : public MixedPatchField<T> {
public:
    DigitalFilterInlet2412PatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec);
    ~DigitalFilterInlet2412PatchField() override;
    void updateCoeffs(const PatchUpdateArgs& args) override;

    struct State;

private:
    void initialise();
    std::unique_ptr<State> s_;
    label curTimeIndex_ = -1;
};

extern template class DigitalFilterInlet2412PatchField<scalar>;
extern template class DigitalFilterInlet2412PatchField<Vec3>;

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
