// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM.com's coded PatchFunction1: the case's code returns the values
// of a patch as a function of x (the time, where a condition evaluates it).
// The code is compiled like the coded conditions (docs/coded.md) and runs
// on the host; it sees the patch's face centres and areas, the time, its
// dictionary and the Function1 entries of that dictionary.
#pragma once

#include <memory>
#include <string>
#include <vector>

namespace vela::io {
class Dictionary;
}

namespace vela::fv {

// True when entry `key` of `d` selects a coded (Patch)Function1
// (`key coded;` or `key { type coded; ... }`).
bool isCodedFunction1Entry(const io::Dictionary& d, const std::string& key);

template <class T>
class CodedPatchFunction1 {
public:
    // `owner` holds entry `key` (and, for `key coded;`, the code entries);
    // it must outlive this object. Cf and Sf: 3 doubles per face.
    CodedPatchFunction1(std::shared_ptr<const io::Dictionary> owner, const std::string& key, std::string patchName,
                        int patchIndex, std::vector<double> Cf, std::vector<double> Sf);
    ~CodedPatchFunction1();
    CodedPatchFunction1(const CodedPatchFunction1&) = delete;
    CodedPatchFunction1& operator=(const CodedPatchFunction1&) = delete;

    // The boundary's patch names and types (for the code's lookupObject;
    // the patch's own entry is at patchIndex).
    void setBoundary(std::vector<std::string> names, std::vector<std::string> types);
    // The condition's own field, which the code may look up
    // (patch_.boundaryMesh().mesh().lookupObject<volScalarField>(name)): its
    // current values on this patch and its 7 dimension exponents.
    void setOwnField(std::string name, std::vector<double> patchValues, std::vector<double> dims);

    // The patch values at x; the time members are what `this->time()`
    // gives the code.
    std::vector<T> value(double x, double time, double deltaT, double deltaT0, long long timeIndex,
                         const std::string& timeName) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}  // namespace vela::fv
