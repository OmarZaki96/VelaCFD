// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "ami_log.hpp"

#include <algorithm>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "vela/io/notices.hpp"
#include "vela/mesh/coupling.hpp"

namespace vela::utilities {

namespace {

std::string vecText(const Vec3& v) {
    std::ostringstream os;
    os.precision(std::cout.precision());
    os << '(' << v.x << ' ' << v.y << ' ' << v.z << ')';
    return os.str();
}

}  // namespace

void logAmiCreation(const PolyMesh& mesh, const MeshGeometry& geo, std::size_t i, std::size_t j, bool esi24,
                    const std::string& utility, std::vector<double>* src, std::vector<double>* tgt) {
    const Patch& p = mesh.patches[i];
    const Patch& nb = mesh.patches[j];
    if (esi24) {
        std::cout << "AMI: Creating AMI for source:" << p.name << " and target:" << nb.name << "\n"
                  << "AMI: Patch source faces: " << p.size << "\nAMI: Patch target faces: " << nb.size << "\n";
    } else {
        std::cout << "AMI: Creating addressing and weights between " << p.size << " source faces and " << nb.size
                  << " target faces\n";
    }
    // advancingFrontAMI::checkPatches (requireMatch): the target patch's
    // box, inflated by 0.05 of its diagonal, must hold the source patch's.
    // (cyclicACMI switches requireMatch off.)
    const bool acmi = p.type == "cyclicACMI";
    if (p.coupling.AMIRequireMatch && !acmi) {
        const auto box = [&](const Patch& q, Vec3& lo, Vec3& hi) {
            const scalar big = std::numeric_limits<scalar>::max();
            lo = Vec3{big, big, big};
            hi = Vec3{-big, -big, -big};
            for (label f = q.start; f < q.start + q.size; ++f)
                for (label k = 0; k < mesh.faceSize(f); ++k) {
                    const Vec3& x = mesh.points[mesh.face(f)[k]];
                    lo = Vec3{std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z)};
                    hi = Vec3{std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z)};
                }
        };
        Vec3 sLo, sHi, tLo, tHi;
        box(p, sLo, sHi);
        box(nb, tLo, tHi);
        const scalar ext = static_cast<scalar>(0.05 * mag(tHi - tLo));
        const Vec3 iLo = tLo - Vec3{ext, ext, ext}, iHi = tHi + Vec3{ext, ext, ext};
        const bool inside =
            sLo.x >= iLo.x && sLo.y >= iLo.y && sLo.z >= iLo.z && sHi.x <= iHi.x && sHi.y <= iHi.y && sHi.z <= iHi.z;
        if (!inside) {
            if (!esi24)
                io::refuse(utility, "AMI patches " + p.name + " and " + nb.name +
                                        " with dissimilar bounding boxes (v1912 warning)");
            std::cout << "--> FOAM Warning : \n    From void Foam::advancingFrontAMI::checkPatches() const\n"
                      << "    in file AMIInterpolation/AMIInterpolation/advancingFrontAMI/advancingFrontAMI.C"
                         " at line 107\n    Source and target patch bounding boxes are not similar\n"
                      << "    source box span     : " << vecText(sHi - sLo)
                      << "\n    target box span     : " << vecText(tHi - tLo)
                      << "\n    source box          : " << vecText(sLo) << ' ' << vecText(sHi)
                      << "\n    target box          : " << vecText(tLo) << ' ' << vecText(tHi)
                      << "\n    inflated target box : " << vecText(iLo) << ' ' << vecText(iHi) << "\n";
        }
    }
    const AmiFaceStats srcStats = amiFaceStats(mesh, geo, static_cast<label>(i));
    const AmiFaceStats tgtStats = amiFaceStats(mesh, geo, static_cast<label>(j));
    // v2412's faceAreaWeightAMI intersects faces differently from v1912's
    // where the two sides do not conform (curved 3-D patches: weight sums
    // above 1); only the v1912 overlaps are known.
    if (esi24)
        for (const AmiFaceStats* st : {&srcStats, &tgtStats})
            for (const double w : st->weightSum)
                if (w > 1 + 1e-9)
                    io::refuse(utility, "AMI weights of patches " + p.name + " and " + nb.name +
                                            " (faces overlapping more than their area; OpenFOAM v2412's "
                                            "faceAreaWeightAMI overlaps are not matched there)");
    const double tol = p.coupling.lowWeightCorrection;
    // Faces without any overlap (sum 0) are not counted as low.
    const auto report = [&](const char* side, const AmiFaceStats& st) {
        const std::vector<double>& w = st.weightSum;
        if (w.empty()) return;
        double mn = 1e300, mx = -1e300, sum = 0;
        label nLow = 0;
        for (std::size_t k = 0; k < w.size(); ++k) {
            const double x = w[k];
            mn = std::min(mn, x);
            mx = std::max(mx, x);
            sum += x;
            if (st.nNeighbours[k] > 0 && x < tol) ++nLow;
        }
        std::cout << "AMI: Patch " << side << " sum(weights) min:" << mn << " max:" << mx
                  << " average:" << sum / static_cast<double>(w.size()) << "\n";
        if (nLow > 0)
            std::cout << "AMI: Patch " << side << " identified " << nLow << " faces with weights less than " << tol
                      << "\n";
    };
    report("source", srcStats);
    report("target", tgtStats);
    if (acmi && esi24) {
        // cyclicACMIPolyPatch::reportCoverage (tolerance 1e-10).
        const auto coverage = [](const char* side, const std::vector<double>& w) {
            const double tolerance = 1e-10;
            label nUncovered = 0, nCovered = 0;
            for (const double x : w) {
                if (x < tolerance)
                    ++nUncovered;
                else if (x > 1 - tolerance)
                    ++nCovered;
            }
            std::cout << "ACMI: Patch " << side << " uncovered/blended/covered = " << nUncovered << ", "
                      << static_cast<label>(w.size()) - nUncovered - nCovered << ", " << nCovered << "\n";
        };
        coverage("source", srcStats.weightSum);
        coverage("target", tgtStats.weightSum);
    }
    if (src) *src = srcStats.weightSum;
    if (tgt) *tgt = tgtStats.weightSum;
}

void logAllAmiCreation(const PolyMesh& mesh, const MeshGeometry& geo, const std::string& utility, bool acmiOnly) {
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        const Patch& p = mesh.patches[i];
        if (acmiOnly && p.type != "cyclicACMI") continue;
        if (p.type == "cyclicPeriodicAMI" || (p.type == "cyclicAMI" && !p.coupling.periodicPatch.empty()))
            io::refuse(utility, "AMI creation log of " + p.type + " patch " + p.name + " (OpenFOAM v2412)");
        if (p.type != "cyclicAMI" && p.type != "cyclicACMI") continue;
        const auto it = std::find_if(mesh.patches.begin(), mesh.patches.end(),
                                     [&](const Patch& q) { return q.name == p.coupling.neighbourPatch; });
        if (it == mesh.patches.end()) throw std::runtime_error("patch " + p.name + ": neighbourPatch not found");
        const std::size_t j = static_cast<std::size_t>(it - mesh.patches.begin());
        if (j < i || p.size == 0) continue;
        logAmiCreation(mesh, geo, i, j, true, utility);
    }
}

void readPatchCouplings(PolyMesh& mesh, const std::vector<const io::Dictionary*>& dicts) {
    for (std::size_t p = 0; p < mesh.patches.size() && p < dicts.size(); ++p) {
        const io::Dictionary& d = *dicts[p];
        PatchCoupling& c = mesh.patches[p].coupling;
        d.readIfPresent("neighbourPatch", c.neighbourPatch);
        d.readIfPresent("lowWeightCorrection", c.lowWeightCorrection);
        d.readIfPresent("requireMatch", c.AMIRequireMatch);
        d.readIfPresent("nonOverlapPatch", c.nonOverlapPatch);
        d.readIfPresent("periodicPatch", c.periodicPatch);
        d.readIfPresent("transform", c.transform);
        if (d.readIfPresent("separationVector", c.separation)) c.hasSeparation = true;
        d.readIfPresent("rotationAxis", c.rotationAxis);
        d.readIfPresent("rotationCentre", c.rotationCentre);
        if (d.readIfPresent("rotationAngle", c.rotationAngle)) c.hasRotationAngle = true;
    }
}

}  // namespace vela::utilities
