// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM's scalar limits as the mesh utilities use them. v1912 (the
// default): SMALL 1e-15, GREAT 1e15, VSMALL 1e-300, VGREAT 1e300, ROOTSMALL
// 3e-8, ROOTVSMALL 1e-150. OpenFOAM 13 derives them from the double type:
// small = DBL_EPSILON, great = 1/small, vSmall = DBL_MIN, vGreat = DBL_MAX/10,
// rootSmall/rootVSmall their square roots. snappyHexMesh switches to the
// OpenFOAM 13 values for Foundation cases (round-off and threshold matches).
#pragma once

#include <cfloat>
#include <cmath>

namespace vela::utilities::fk {

struct Values {
    double small = 1e-15, great = 1e15, vSmall = 1e-300, vGreat = 1e300, rootSmall = 3.0e-8, rootVSmall = 1e-150;
};

inline Values& values() {
    static Values v;
    return v;
}

inline void setFoundation(bool on) {
    Values& v = values();
    if (on) {
        v.small = DBL_EPSILON;
        v.great = 1.0 / DBL_EPSILON;
        v.vSmall = DBL_MIN;
        v.vGreat = DBL_MAX / 10;
        v.rootSmall = std::sqrt(DBL_EPSILON);
        v.rootVSmall = std::sqrt(DBL_MIN);
    } else {
        v = Values{};
    }
}

inline double small() { return values().small; }
inline double great() { return values().great; }
inline double vSmall() { return values().vSmall; }
inline double vGreat() { return values().vGreat; }
inline double rootSmall() { return values().rootSmall; }
inline double rootVSmall() { return values().rootVSmall; }

}  // namespace vela::utilities::fk
