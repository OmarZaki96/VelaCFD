// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Wave generation and absorption models of OpenFOAM's waveModels library
// (constant/waveProperties), shared by the waveVelocity and waveAlpha
// boundary conditions of one patch: StokesI, StokesII, StokesV, cnoidal,
// streamFunction, Boussinesq, Grimshaw, McCowan, irregularMultiDirectional
// and shallowWaterAbsorption.
//
// A patch's model works in a local frame: x along the inward patch normal
// (the average face area vector, reversed), z up (against gravity), y = z x
// x. The patch is split into nPaddle paddles along y. Each update gives the
// face velocities (global frame) and phase fractions of the patch for one
// time; active absorption corrects the velocity by the difference between
// the model's water level and the level measured from the cells next to the
// patch. The models are evaluated on the host in double precision (a patch
// has few faces) and the boundary conditions upload the result.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "vela/core/tensor.hpp"
#include "vela/fv/fv_context.hpp"

namespace vela::fv::waves {

struct D3 {
    double x = 0, y = 0, z = 0;
};

class WaveModel : public RegistryObject {
public:
    // The model of patch `patchi`, created from the patch's entry of
    // constant/<dictName> on first use and shared by the boundary
    // conditions of the patch (OpenFOAM's waveModel::lookupOrCreate).
    static std::shared_ptr<WaveModel> lookupOrCreate(const FvContext& ctx, label patchi, const std::string& dictName);

    ~WaveModel() override;

    // Recomputes the face velocities and phase fractions for time t, once
    // per time index (alpha sub-cycles have their own indices).
    void correct(double t);
    const std::vector<D3>& U() const;
    const std::vector<double>& alpha() const;
    const std::string& type() const;

    // <time>/uniform/waveProperties.<patch> (read back on restart).
    void write(const std::string& timeDir, const std::string& timeName, int precision) const override;

    struct Impl;

    explicit WaveModel(std::unique_ptr<Impl> impl);

private:
    std::unique_ptr<Impl> impl_;
};

// Model type names, for diagnostics.
std::vector<std::string> availableWaveModels();

}  // namespace vela::fv::waves
