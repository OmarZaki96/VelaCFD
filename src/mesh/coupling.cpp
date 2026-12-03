// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/coupling.hpp"

#include <cmath>
#include <stdexcept>

#include "vela/io/notices.hpp"

namespace vela {

namespace {

constexpr scalar pi = 3.14159265358979323846;

Tensor identity() { return Tensor(1, 0, 0, 0, 1, 0, 0, 0, 1); }

scalar maxDiff(const Tensor& a, const Tensor& b) {
    scalar m = 0;
    for (int k = 0; k < 9; ++k) m = std::max(m, std::abs(a[k] - b[k]));
    return m;
}

// Tensor whose rows are a, b, c (OpenFOAM tensor(vector, vector, vector)).
Tensor rows(const Vec3& a, const Vec3& b, const Vec3& c) { return Tensor(a.x, a.y, a.z, b.x, b.y, b.z, c.x, c.y, c.z); }

Tensor mul(const Tensor& A, const Tensor& B) {
    Tensor r;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            scalar s = 0;
            for (int k = 0; k < 3; ++k) s += A[3 * i + k] * B[3 * k + j];
            r[3 * i + j] = s;
        }
    return r;
}

Vec3 normalised(const Vec3& v) {
    const scalar m = mag(v);
    return m > 0 ? v / m : v;
}

// (Cf - centre) ^ axis of the patch face furthest from the axis (OpenFOAM
// cyclicPolyPatch::findFaceMaxRadius).
Vec3 faceNormalMaxRadius(const MeshGeometry& g, const Patch& p, const Vec3& centre, const Vec3& axis) {
    Vec3 best{};
    scalar bestR = -1;
    for (label i = 0; i < p.size; ++i) {
        const Vec3 n = cross(g.faceCentres[p.start + i] - centre, axis);
        const scalar r = magSqr(n);
        if (r > bestR) {
            bestR = r;
            best = n;
        }
    }
    return best;
}

// Rotation taking the neighbour side onto this side (OpenFOAM forwardT),
// or identity for translational / collocated couplings. `isIdentity` tells
// which.
Tensor forwardTransform(const PolyMesh& mesh, const MeshGeometry& g, const Patch& p, const Patch& nbr,
                        bool& isIdentity) {
    const PatchCoupling& c = p.coupling;
    isIdentity = true;
    if (c.transform == "translational") return identity();
    if (c.transform == "rotational") {
        isIdentity = false;
        const Vec3 axis = normalised(c.rotationAxis);
        if (mag(axis) == 0) throw std::runtime_error("patch " + p.name + ": rotational transform without rotationAxis");
        if (p.type == "cyclicAMI" && c.hasRotationAngle) {
            // cyclicAMIPolyPatch: both signs of the angle are tried and the
            // one that makes the transformed areas cancel is kept.
            const scalar ang = c.rotationAngle * pi / 180;
            const Tensor T = outer(axis, axis);
            const Tensor S(0, -axis.z, axis.y, axis.z, 0, -axis.x, -axis.y, axis.x, 0);
            const Tensor I = identity();
            const Tensor pos = T + std::cos(ang) * (I - T) + std::sin(ang) * S;
            const Tensor neg = T + std::cos(-ang) * (I - T) + std::sin(-ang) * S;
            Vec3 a0{}, a1p{}, a1n{};
            for (label i = 0; i < p.size; ++i) a0 += g.faceAreas[p.start + i];
            for (label i = 0; i < nbr.size; ++i) {
                a1p += dot(g.faceAreas[nbr.start + i], pos);
                a1n += dot(g.faceAreas[nbr.start + i], neg);
            }
            const Tensor revT = mag(a1p + a0) > mag(a1n + a0) ? neg : pos;
            return transpose(revT);
        }
        const Vec3 n0 = normalised(faceNormalMaxRadius(g, p, c.rotationCentre, axis));
        const Vec3 n1 = normalised(-faceNormalMaxRadius(g, nbr, c.rotationCentre, axis));
        const Tensor E0 = rows(axis, cross(n0, axis), n0);
        const Tensor E1 = rows(axis, cross(-n1, axis), -n1);
        const Tensor revT = mul(transpose(E1), E0);
        return transpose(revT);
    }
    if (p.type == "cyclicAMI") return identity();  // collocated (OpenFOAM default)

    // cyclic with transform unknown/coincidentFullMatch/noOrdering: from the
    // face normals (coupledPolyPatch::calcTransformTensors). Opposed normals
    // mean a translation (or none); otherwise a single rotation.
    (void)mesh;
    Tensor R0 = identity();
    bool first = true;
    scalar dev = 0;
    for (label i = 0; i < p.size; ++i) {
        const Vec3 nf = normalised(g.faceAreas[p.start + i]);
        const Vec3 nr = normalised(g.faceAreas[nbr.start + i]);
        const Tensor R = rotationOnto(-nr, nf);
        if (first) {
            R0 = R;
            first = false;
        } else {
            dev = std::max(dev, maxDiff(R, R0));
        }
    }
    if (dev > 1e-6) {
        io::refuse("cyclicNonuniformTransform",
                   "patch " + p.name +
                       ": the faces of this cyclic need different rotations; give transform "
                       "rotational with rotationAxis/rotationCentre, or translational");
    }
    if (maxDiff(R0, identity()) < 1e-10) return identity();
    isIdentity = false;
    return R0;
}

}  // namespace

bool Couplings::weighted() const {
    for (label g = 0; g < nGhosts; ++g) {
        const label n = donorOffsets[g + 1] - donorOffsets[g];
        if (n > 1) return true;
        if (n == 1 && donorWeights[donorOffsets[g]] != scalar(1)) return true;
    }
    return false;
}

bool isCoupledPatchType(const std::string& t) { return t == "cyclic"; }

Tensor rotationAbout(const Vec3& axisIn, scalar angle) {
    const Vec3 a = normalised(axisIn);
    const scalar c = std::cos(angle), s = std::sin(angle);
    const Tensor T = outer(a, a);
    const Tensor S(0, -a.z, a.y, a.z, 0, -a.x, -a.y, a.x, 0);
    return T + c * (identity() - T) + s * S;
}

Tensor rotationOnto(const Vec3& n1, const Vec3& n2) {
    const scalar s = dot(n1, n2);
    const Vec3 n3 = cross(n1, n2);
    const scalar m = magSqr(n3);
    if (m > scalar(1e-15)) {
        return s * identity() + (1 - s) * outer(n3, n3) / m + (outer(n2, n1) - outer(n1, n2));
    }
    if (s < 0) return identity() + 2 * outer(n1, n2);
    return identity();
}

Couplings buildCouplings(const PolyMesh& mesh, const MeshGeometry& g) {
    Couplings cp;
    const label np = static_cast<label>(mesh.patches.size());
    cp.patchGhostStart.assign(np, -1);
    cp.donorOffsets.push_back(0);

    auto findPatch = [&](const std::string& name) -> label {
        for (label i = 0; i < np; ++i)
            if (mesh.patches[i].name == name) return i;
        return -1;
    };

    for (const Patch& p : mesh.patches) {
        for (const char* t : {"cyclicAMI", "cyclicACMI", "cyclicSlip", "cyclicRepeatAMI", "nonuniformTransformCyclic",
                              "nonConformalCyclic", "processor", "processorCyclic", "overset"}) {
            if (p.type == t) {
                io::refuse(p.type,
                           "patch " + p.name + " is of type " + p.type + ", which is not supported yet (cyclic is)");
            }
        }
    }

    for (label pi = 0; pi < np; ++pi) {
        const Patch& p = mesh.patches[pi];
        if (!isCoupledPatchType(p.type)) continue;
        const label ni = findPatch(p.coupling.neighbourPatch);
        if (ni < 0) {
            throw std::runtime_error("patch " + p.name + " (" + p.type + "): neighbourPatch '" +
                                     p.coupling.neighbourPatch + "' not found");
        }
        const Patch& nb = mesh.patches[ni];
        if (nb.type != p.type || nb.coupling.neighbourPatch != p.name) {
            throw std::runtime_error("patch " + p.name + ": neighbour patch " + nb.name + " is not a matching " +
                                     p.type + " patch");
        }
        if (p.size != nb.size) {
            throw std::runtime_error("cyclic patch " + p.name + " has " + std::to_string(p.size) +
                                     " faces but its neighbour " + nb.name + " has " + std::to_string(nb.size));
        }
        bool isIdentity = true;
        const Tensor R = forwardTransform(mesh, g, p, nb, isIdentity);
        label tIndex = -1;
        if (!isIdentity) {
            // The ghost values would be rotated, but the implicit coupling of
            // vector equations does not rotate yet.
            io::refuse("cyclicRotational",
                       "patch " + p.name + ": rotational cyclic patches are not supported yet (translational are)");
            tIndex = static_cast<label>(cp.transforms.size());
            cp.transforms.push_back(R);
        }

        cp.patchGhostStart[pi] = cp.nGhosts;
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i, fn = nb.start + i;
            const label o = mesh.owner[f], on = mesh.owner[fn];
            const Vec3 nf = g.faceAreas[f] / mag(g.faceAreas[f]);
            const Vec3 nn = g.faceAreas[fn] / mag(g.faceAreas[fn]);
            const Vec3 d = g.faceCentres[f] - g.cellCentres[o];     // coupledFvPatch::delta
            const Vec3 dn = g.faceCentres[fn] - g.cellCentres[on];  // neighbour's
            // cyclicFvPatch::makeWeights and ::delta
            const scalar di = dot(nf, d), dni = dot(nn, dn);
            cp.weight.push_back(dni / (di + dni));
            cp.delta.push_back(isIdentity ? d - dn : d - dot(R, dn));
            cp.ghostFace.push_back(f);
            cp.ghostTransform.push_back(tIndex);
            cp.donorCells.push_back(on);
            cp.donorWeights.push_back(1);
            cp.donorOffsets.push_back(static_cast<label>(cp.donorCells.size()));
            ++cp.nGhosts;
        }
    }
    return cp;
}

}  // namespace vela
