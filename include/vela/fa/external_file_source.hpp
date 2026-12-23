// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v2412's externalFileSource finite-area option: a pressure load
// pExt on the area faces, read from sampled surface data and added to the
// plate equation as pExt/solidMass once per time index (sub-cycles have
// their own indices; a second solve at the same index adds nothing, as
// OpenFOAM). pExt comes from a MappedFile PatchFunction1 per polyPatch of
// the area mesh: an ensight surface series (sampleFormat ensight,
// sampleFile <case>) read as OpenFOAM's ensightSurfaceReader (one part;
// tria3, quad4 and nsided blocks; ascii or C binary), optionally smoothed
// by its FilterField (filterRadius, filterSweeps: linear radial weights
// times the face areas, as v2412 indexes them), mapped to the face centres
// by pointToPointPlanarInterpolation and interpolated linearly in time
// between the bracketing samples. Active between timeStart and
// timeStart + duration (always without timeStart). Refused: other sample
// formats (boundaryData), setAverage, offset, selection modes other than
// all, transient single-file ensight data.
#pragma once

#include <array>
#include <memory>
#include <string>
#include <vector>

#include "vela/fa/fa_mesh.hpp"
#include "vela/io/dictionary.hpp"

namespace vela::fa {

class ExternalFileSource {
public:
    // `caseDir`: the case directory; `dict`: the option's dictionary;
    // `faceCentres`: the volume mesh face centres of the area faces.
    ExternalFileSource(const std::string& caseDir, const std::string& name, const io::Dictionary& dict,
                       const FaMesh& mesh, const std::vector<std::array<double, 3>>& faceCentres,
                       const std::string& where);
    ~ExternalFileSource();
    ExternalFileSource(const ExternalFileSource&) = delete;
    ExternalFileSource& operator=(const ExternalFileSource&) = delete;

    const std::string& fieldName() const;
    // faceSetOption::isActive at the time value `t`.
    bool isActive(double t) const;
    // addSup(solidMass, eqn): at a new time index, pExt at `t` is mapped and
    // eqn += pExt/solidMass, i.e. src[i] -= S[i]*(pExt[i]/solidMass[i]).
    void addSup(long long timeIndex, double t, const std::vector<double>& solidMass, const std::vector<double>& S,
                std::vector<double>& src);

    struct Impl;

private:
    std::unique_ptr<Impl> d_;
};

}  // namespace vela::fa
