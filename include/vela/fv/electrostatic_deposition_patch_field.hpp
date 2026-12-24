// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v2412's electrostaticDeposition: the electric potential of a
// wall on which a coating builds up (electrostatic painting). Once per time
// step the current density jn = max(-sigma snGrad(V), 0) (sigma from the
// patch's phase fractions, rounded to 8 decimals) adds Ceff (jn - jMin) dt
// (at least 0; none while the cumulative charge is below qMin) to the
// coating thickness h, the film voltage grows by r Ceff (jn - jMin) dt jn
// (capped at Vanode) and the wall value is min(Vi + Vfilm + jn Rbody,
// Vanode). h, qCumulative and Vfilm are written back with the field.
// CoulombicEfficiency and resistivity: uniform or nonuniform values.
#pragma once

#include <string>
#include <vector>

#include "vela/fv/patch_fields.hpp"

namespace vela::fv {

class ElectrostaticDepositionPatchField : public MixedPatchField<scalar> {
public:
    ElectrostaticDepositionPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;
    std::vector<std::pair<std::string, std::string>> stateEntries() const override;
    std::vector<std::string> droppedEntries() const override;
    bool initialValueFromFile() const override { return true; }
    const std::vector<double>& thickness() const { return h_; }
    const std::vector<std::string>& phases() const { return phases_; }

private:
    std::vector<double> h_, qcum_, Vfilm_, Ceff_, resistivity_;
    double jMin_ = 0, qMin_ = 0, Rbody_ = 0, Vi_ = 0, Vanode_ = 1e300;
    std::vector<std::string> phases_;
    std::vector<double> sigmas_;
    double sigma_ = 1;
    long long timeIndex_ = -1;
};

}  // namespace vela::fv
