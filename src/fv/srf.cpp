// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/srf.hpp"

#include <cmath>
#include <optional>
#include <stdexcept>

#include "vela/io/parser.hpp"

namespace vela::fv {

namespace {
std::optional<SrfFrame>& frameStore() {
    static thread_local std::optional<SrfFrame> f;
    return f;
}
}  // namespace

const SrfFrame* srfFrame() { return frameStore() ? &*frameStore() : nullptr; }
void setSrfFrame(const SrfFrame& frame) { frameStore() = frame; }

SrfFrame readSrfFrame(const std::string& caseDir) {
    const std::string file = caseDir + "/constant/SRFProperties";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    io::ParseOptions po;
    po.caseDir = caseDir;
    static thread_local io::Dictionary d;  // kept: read once per run
    d = io::readDictionary(file, po);
    const std::string model = d.get<std::string>("SRFModel");
    if (model != "rpm") throw std::runtime_error(file + ": SRFModel " + model + " is not supported (rpm)");
    SrfFrame f;
    f.origin = d.get<Vec3>("origin");
    Vec3 a = d.get<Vec3>("axis");
    const scalar m = mag(a);
    f.axis = m > 0 ? a / m : Vec3{};
    const io::Dictionary* c = d.findDict("rpmCoeffs");
    const double rpm = (c ? *c : d).get<double>("rpm");
    // OpenFOAM rpmToRads: (pi/30) rpm.
    f.omega = f.axis * static_cast<scalar>((M_PI / 30.0) * rpm);
    return f;
}

}  // namespace vela::fv
