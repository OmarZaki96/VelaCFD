// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// OpenFOAM's externalCoupled function object (multi-region cases, and
// single-region solvers through the function object list):
// file-based coupling of boundary values with an external program through
// a communications directory and a lock file (OpenFOAM.lock).
//
// On the first execution the patch geometry is written to patchPoints and
// patchFaces in each group directory (when missing). Every calcFrequency-th
// execution (the first one included) the selected fields of the selected
// patches are written to
//   <commsDir>/<region1_region2...>/<patch group>/<field>.out
// one line per face ("value snGrad" on a fixedValue patch, "value snGrad
// refValue refGradient valueFraction" on a mixed or externalCoupled one,
// "area T qDot htc" after a header line on an externalCoupledTemperature
// one), the lock file is
// removed, and the run waits until the external program creates it again;
// the values in <field>.in are then applied: a fixedValue patch reads
// "refValue refGradient valueFraction" and takes refValue, a mixed patch
// reads the five columns of its .out line and takes the last three (an
// externalCoupledTemperature patch reads refValue refGradient
// valueFraction). With
// initByExternal the first execution waits for the lock and reads
// <field>.in before writing. A lock file containing action=writeNow (write
// and stop), action=nextWrite (stop at the next write time) or
// action=noWriteNow (stop without writing) ends the run. At the end the
// data files are removed and the lock file reads status=done.

#include <iosfwd>
#include <memory>
#include <string>
#include <vector>

#include "vela/core/config.hpp"

namespace vela::io {
class Case;
class Dictionary;
}  // namespace vela::io
namespace vela::fv {
class FvContext;
template <class T>
class VolField;
}  // namespace vela::fv

namespace vela::solvers {

class ExternalCoupled {
public:
    // A region the object may couple: its name, mesh context, polyMesh
    // directory (patch groups) and a lookup of its scalar fields.
    struct RegionAccess {
        std::string name;
        const fv::FvContext* ctx = nullptr;
        std::string polyMeshDir;
        fv::VolField<scalar>* (*field)(void* owner, const std::string& name) = nullptr;
        void* owner = nullptr;
        // Wall heat flux alphaEff snGrad(he) on a patch (externalCoupled-
        // Temperature's qDot); null where the region cannot report it.
        void (*heatFlux)(void* owner, label patchi, std::vector<scalar>& q) = nullptr;
    };
    enum class Stop { none, writeNow, nextWrite, noWriteNow };

    ExternalCoupled(const io::Case& c, const std::string& name, const io::Dictionary& dict,
                    const std::vector<RegionAccess>& regions, std::ostream& log, int precision,
                    bool timeControlled = false);
    // OpenFOAM 13's externalCoupledTemperature conditions, which exchange
    // their values themselves: the patches (in patch order) of field `field`
    // that share commsDir and file write one <commsDir>/<file>.out (header
    // "# Values: magSf value qDot htc") and read <commsDir>/<file>.in
    // (refValue refGradient valueFraction); with initByExternal the first
    // exchange waits for the lock and reads first. Call performCoupling
    // before the energy equation, once per time step.
    ExternalCoupled(const io::Case& c, const std::string& commsDir, const std::string& file, bool initByExternal,
                    bool logOn, const std::string& field, const std::vector<label>& patches,
                    const RegionAccess& region, std::ostream& log, int precision);
    ~ExternalCoupled();

    // After each time step (OpenFOAM's functionObject execute).
    void execute();
    // The same with OpenFOAM's trigger rule on the time index: couple when
    // not yet initialised or timeIndex >= last coupling + calcFrequency.
    void execute(label timeIndex);
    // One exchange now (OpenFOAM's execute(subIndex), fired by the
    // energyCoupling loops), remembered as the last coupling.
    void performCoupling(label timeIndex);
    const std::string& name() const { return name_; }
    // Once after the last step.
    void end();
    // A stop the external program asked for through the lock file.
    Stop stopRequest() const { return stop_; }

    struct Group;

private:
    void writeGeometry();
    void writeData();
    void readData();
    void removeLock();
    void waitForLock();
    void waitForLockHere();
    void removeFiles(const char* ext, const char* who);
    std::string lockFile() const;

    std::ostream& log_;
    std::string name_;
    label lastTrigger_ = -1;
    bool logOn_ = false;
    int precision_ = 8;
    std::string commsDir_;
    std::string statusDone_ = "done";
    double waitInterval_ = 1, timeOut_ = 100;
    bool initByExternal_ = false;
    label calcFrequency_ = 1;
    long long calls_ = 0;
    bool initialised_ = false;
    bool foundation_ = false;  // the OpenFOAM 13 condition-driven form
    Stop stop_ = Stop::none;
    std::vector<RegionAccess> regions_;
    std::vector<std::unique_ptr<Group>> groups_;
};

}  // namespace vela::solvers
