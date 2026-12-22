// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// fvc::reconstruct (vela/fv/fvc.hpp): face fluxes to cell vectors.
#include <string>

#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/overset.hpp"
#include "vela/io/case.hpp"

namespace vela::fv::fvc {

namespace {

VELA_HD inline scalar detT(const Tensor& t) {
    return t.xx * t.yy * t.zz + t.xy * t.yz * t.zx + t.xz * t.yx * t.zy - t.xx * t.yz * t.zy - t.xy * t.yx * t.zz -
           t.xz * t.yy * t.zx;
}

// Inverse by cofactors, as OpenFOAM's inv(tensor).
VELA_HD inline Tensor invT(const Tensor& t) {
    const scalar d = detT(t);
    return Tensor(t.yy * t.zz - t.zy * t.yz, t.xz * t.zy - t.xy * t.zz, t.xy * t.yz - t.xz * t.yy,
                  t.zx * t.yz - t.yx * t.zz, t.xx * t.zz - t.xz * t.zx, t.yx * t.xz - t.xx * t.yz,
                  t.yx * t.zy - t.yy * t.zx, t.xy * t.zx - t.xx * t.zy, t.xx * t.yy - t.yx * t.xy) /
           d;
}

}  // namespace

volVectorField reconstruct(const surfaceScalarField& ssf, bool v1912Aliasing, bool envAliasing) {
    const FvContext& ctx = ssf.context();
    const FvView v = ctx.view();
    volVectorField out(ctx, "volIntegrate(" + ssf.name() + ")", Vec3{}, "zeroGradient");
    const scalar* phi = ssf.values().data();
    Vec3* r = out.internal().data();
#ifdef VELA_SINGLE_PRECISION
    const scalar small = 1e-6f;
#else
    const scalar small = 1e-15;
#endif
    // Validation only: VELA_EMULATE_V1912_ALIASING reproduces the Debian
    // OpenFOAM v1912 build's `tmp<tensorField> & tmp<vectorField>`, which
    // writes into the vector's storage while reading it. 1 (or odd): in every
    // odd cell, y and z use the already-updated x (and y); even: the same in
    // even cells (seen on deforming meshes). tensor: z uses the new x and y
    // in even cells, y and z the new x (z the old y) in odd cells, the last
    // cell of an odd count exact (fitted on a static polyhedral mesh,
    // MPPICFoam's cyclone). It matters where the faces are not aligned with
    // the axes.
    const char* aliasEnv = std::getenv("VELA_EMULATE_V1912_ALIASING");
    // multiphaseEulerFoam's MRF validation asks for it with v1912Aliasing.
    const bool envOn = envAliasing && aliasEnv && *aliasEnv && std::string(aliasEnv) != "0";
    const bool alias = v1912Aliasing || envOn;
    const bool tensorMode = envOn && std::string(aliasEnv) == "tensor";
    const label parity = aliasEnv && std::string(aliasEnv) == "even" ? 0 : 1;
    // VELA_EMULATE_V1912_ALIASING=3d: the pattern of the v1912 build on
    // three-dimensional deforming meshes (floatingObject): y uses the
    // updated x in odd cells; z uses the updated x in odd cells and the
    // updated x and y in even cells.
    const bool alias3d = aliasEnv && std::string(aliasEnv) == "3d";
    // Overset (overInterDyMFoam): the two surfaceSum fields interpolate their
    // interpolated cells (correctBoundaryConditions). v1912 also logs an
    // interpolation of the result, but the result it returns is the
    // uninterpolated inv(T) & b (seen where acceptors are each other's donors).
    const Overset* ov = ctx.overset();
    const bool overset = ov && !ov->solving();
    Array<Tensor> sumT(overset ? v.m.nCells : 0);
    Array<Vec3> sumB(overset ? v.m.nCells : 0);
    Tensor* sT = sumT.data();
    Vec3* sB = sumB.data();
    if (overset) {
        parallel_for(
            v.m.nCells, VELA_LAMBDA(label c) {
                Tensor T;
                Vec3 b{};
                for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                    const label f = v.m.cellFaces[k];
                    if (v.active(f) == 0) continue;
                    const Vec3 S = v.m.Sf[f];
                    const Vec3 n = S / v.m.magSf[f];
                    T += Tensor(n.x * S.x, n.x * S.y, n.x * S.z, n.y * S.x, n.y * S.y, n.y * S.z, n.z * S.x, n.z * S.y,
                                n.z * S.z);
                    b += n * phi[f];
                }
                sT[c] = T;
                sB[c] = b;
            });
        ov->interpolate(sT);
        ov->interpolate(sB);
    }
    // OpenFOAM v2412 overset: inv(...) and the & product are field results
    // too, interpolated at the acceptors (the caller's
    // correctBoundaryConditions pass on the result is left to it).
    if (overset && io::v2412Dialect()) {
        Array<Tensor> inv(v.m.nCells);
        Tensor* ip = inv.data();
        parallel_for(
            v.m.nCells, VELA_LAMBDA(label c) {
                Tensor T = sT[c];
                scalar scale = 0;
                for (int i = 0; i < 9; ++i) scale += T[i] * T[i];
                const bool rx = T.xx * T.xx / scale < small, ry = T.yy * T.yy / scale < small,
                           rz = T.zz * T.zz / scale < small;
                if (rx) T.xx += 1;
                if (ry) T.yy += 1;
                if (rz) T.zz += 1;
                Tensor I = invT(T);
                if (rx) I.xx -= 1;
                if (ry) I.yy -= 1;
                if (rz) I.zz -= 1;
                ip[c] = I;
            });
        ov->interpolate(ip);
        parallel_for(
            v.m.nCells, VELA_LAMBDA(label c) {
                const Tensor& I = ip[c];
                const Vec3 b = sB[c];
                r[c] = Vec3{I.xx * b.x + I.xy * b.y + I.xz * b.z, I.yx * b.x + I.yy * b.y + I.yz * b.z,
                            I.zx * b.x + I.zy * b.y + I.zz * b.z};
            });
        ov->interpolate(r);
        out.correctBoundaryConditions();
        return out;
    }
    parallel_for(
        v.m.nCells, VELA_LAMBDA(label c) {
            Tensor T;
            Vec3 b{};
            if (overset) {
                T = sT[c];
                b = sB[c];
            } else {
                for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                    const label f = v.m.cellFaces[k];
                    const scalar a = v.active(f);
                    if (a == 0) continue;
                    const Vec3 S = v.m.Sf[f];
                    const Vec3 n = S / v.m.magSf[f];
                    T += Tensor(n.x * S.x, n.x * S.y, n.x * S.z, n.y * S.x, n.y * S.y, n.y * S.z, n.z * S.x, n.z * S.y,
                                n.z * S.z);
                    b += n * phi[f];
                }
            }
            // Directions without faces (2D/1D cases): invert with a unit
            // diagonal entry there and remove it again, as OpenFOAM's
            // inv(tensorField) (which decides from the first cell).
            scalar scale = 0;
            for (int i = 0; i < 9; ++i) scale += T[i] * T[i];
            const bool rx = T.xx * T.xx / scale < small, ry = T.yy * T.yy / scale < small,
                       rz = T.zz * T.zz / scale < small;
            if (rx) T.xx += 1;
            if (ry) T.yy += 1;
            if (rz) T.zz += 1;
            Tensor I = invT(T);
            if (rx) I.xx -= 1;
            if (ry) I.yy -= 1;
            if (rz) I.zz -= 1;
            if (alias3d) {
                const bool odd = c % 2 == 1;
                const scalar x = I.xx * b.x + I.xy * b.y + I.xz * b.z;
                const scalar y = I.yx * (odd ? x : b.x) + I.yy * b.y + I.yz * b.z;
                const scalar z = I.zx * x + I.zy * (odd ? b.y : y) + I.zz * b.z;
                r[c] = Vec3{x, y, z};
                return;
            }
            if (tensorMode && !(c == v.m.nCells - 1 && v.m.nCells % 2 == 1)) {
                const scalar x = I.xx * b.x + I.xy * b.y + I.xz * b.z;
                if (c % 2 == 0) {
                    const scalar y = I.yx * b.x + I.yy * b.y + I.yz * b.z;
                    r[c] = Vec3{x, y, I.zx * x + I.zy * y + I.zz * b.z};
                } else {
                    r[c] = Vec3{x, I.yx * x + I.yy * b.y + I.yz * b.z, I.zx * x + I.zy * b.y + I.zz * b.z};
                }
                return;
            }
            if (alias && !tensorMode && c % 2 == parity) {
                const scalar x = I.xx * b.x + I.xy * b.y + I.xz * b.z;
                const scalar y = I.yx * x + I.yy * b.y + I.yz * b.z;
                r[c] = Vec3{x, y, I.zx * x + I.zy * y + I.zz * b.z};
                return;
            }
            r[c] = Vec3{I.xx * b.x + I.xy * b.y + I.xz * b.z, I.yx * b.x + I.yy * b.y + I.yz * b.z,
                        I.zx * b.x + I.zy * b.y + I.zz * b.z};
        });
    out.correctBoundaryConditions();
    return out;
}

}  // namespace vela::fv::fvc
