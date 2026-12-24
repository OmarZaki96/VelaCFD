// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v2412's KirchhoffShell (regionFaModels vibrationShellModel): a
// thin elastic plate on a finite-area mesh made of wall faces of the gas
// mesh, evolved by the vibrationShell acoustic-pressure condition each time
// that condition updates. Fields ws_<region> (displacement), as_<region>
// (acceleration), h_<region> (thickness) and ps_<region> (pressure load,
// read if present, never updated). Each evolve runs nNonOrthCorr + 1 solves
// of nSubCycles sub-steps of
//   d2dt2(w) + D/(rho h) laplacian(laplacian(w))
//     == ps/(rho h) + faOptions - f0 sqrt(D/(rho h)) ddt(laplacian(w))
//        - f1 ddt(w) - f2 D/(rho h) ddt(laplacian(laplacian(w)))
// with D = E h^3/(12 (1 - nu^2)), the laplacians explicit, the Euler d2dt2
// and ddt schemes and a diagonal solve. The old time levels follow
// OpenFOAM's rules (a field stores its old level when first written at a
// new time index; sub-cycles have their own indices) together with the
// model's own save and restore of them, so repeated evolves within one gas
// step and the sub-cycling give OpenFOAM's values. Finite-area options
// (constant/faOptions, else system/faOptions): externalFileSource. Host-side,
// double precision. Refused: other finite-area options, non-orthogonal
// meshes with a gradient scheme other than Gauss linear, decomposed runs.
#pragma once

#include <array>
#include <memory>
#include <string>
#include <vector>

#include "vela/fa/fa_mesh.hpp"
#include "vela/io/dictionary.hpp"

namespace vela::fa {

class KirchhoffShell {
public:
    // `dataDir`: the case directory; `startTime`: the start time's name;
    // `dict`: the vibrationShell entry; `faceCentres`: the volume mesh face
    // centres of the area faces (for sampled finite-area options); `where`:
    // for messages.
    KirchhoffShell(const std::string& dataDir, const std::string& startTime, const io::Dictionary& dict,
                   const std::vector<std::array<double, 3>>& faceCentres, const std::string& where);
    ~KirchhoffShell();
    KirchhoffShell(const KirchhoffShell&) = delete;
    KirchhoffShell& operator=(const KirchhoffShell&) = delete;

    const FaMesh& mesh() const;
    // regionFaModel::evolve at the gas time `time` (time index `timeIndex`,
    // steps deltaT and deltaT0); messages go to `log`.
    void evolve(double time, long long timeIndex, double deltaT, double deltaT0, std::ostream& log);
    // The plate acceleration on the area faces.
    const std::vector<double>& acceleration() const;
    // Writes the plate fields into <timeDir>/finite-area.
    void write(const std::string& timeDir, const std::string& timeName, int precision) const;

    struct Impl;

private:
    std::unique_ptr<Impl> d_;
};

}  // namespace vela::fa
