// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Batched overset cellVolumeWeight overlaps on the backend (see
// overset_overlap_device.hpp). Built with --fmad=false in CUDA builds.
#include "vela/mesh/overset_overlap_device.hpp"

#include <algorithm>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/core/memory.hpp"
#include "vela/mesh/overset_overlap_kernels.hpp"

namespace vela::overset {

namespace {

struct DeviceCells {
    Array<label> cellFaceOffsets, cellFaces, faceOffsets, faceVertices, owner;
    Array<Vec3> points, cellCentres;
    explicit DeviceCells(const OverlapMeshHost& h)
        : cellFaceOffsets(*h.cellFaceOffsets),
          cellFaces(*h.cellFaces),
          faceOffsets(*h.faceOffsets),
          faceVertices(*h.faceVertices),
          owner(*h.owner),
          points(*h.points),
          cellCentres(*h.cellCentres) {}
    kernels::CellsView view() const {
        return kernels::CellsView{cellFaceOffsets.data(), cellFaces.data(), faceOffsets.data(), faceVertices.data(),
                                  owner.data(),           points.data(),    cellCentres.data()};
    }
};

// Pairs per launch: each takes 2 kMaxTets tets of scratch (38 KB).
constexpr label kChunk = 2048;

// A free function: nvcc refuses device lambdas in some enclosing contexts.
void overlapChunk(const kernels::CellsView A, const kernels::CellsView B, const label* ps, const label* pt,
                  kernels::Tet* scratch, scalar* vol, scalar* maxPartial, int* overflow, label n) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            kernels::TetList l1, l2;
            l1.tets = scratch + static_cast<std::size_t>(2 * i) * kernels::kMaxTets;
            l2.tets = l1.tets + kernels::kMaxTets;
            const kernels::Overlap r = kernels::cellOverlap(A, ps[i], B, pt[i], -1, l1, l2);
            vol[i] = r.vol;
            maxPartial[i] = r.maxPartial;
            overflow[i] = r.overflow ? 1 : 0;
        });
}

}  // namespace

void backendCellOverlaps(const OverlapMeshHost& src, const OverlapMeshHost& tgt, const std::vector<label>& pairSrc,
                         const std::vector<label>& pairTgt, std::vector<scalar>& vol, std::vector<scalar>& maxPartial) {
    const label n = static_cast<label>(pairSrc.size());
    vol.assign(pairSrc.size(), 0);
    maxPartial.assign(pairSrc.size(), 0);
    if (n == 0) return;
    const DeviceCells A(src), B(tgt);
    const Array<label> ps(pairSrc), pt(pairTgt);
    const label chunk = std::min(n, kChunk);
    Array<kernels::Tet> scratch(2 * chunk * kernels::kMaxTets);
    Array<scalar> v(n), m(n);
    Array<int> of(n);
    for (label start = 0; start < n; start += chunk) {
        const label len = std::min(chunk, n - start);
        overlapChunk(A.view(), B.view(), ps.data() + start, pt.data() + start, scratch.data(), v.data() + start,
                     m.data() + start, of.data() + start, len);
    }
    const std::vector<int> o = of.toHost();
    if (std::find(o.begin(), o.end(), 1) != o.end())
        throw std::runtime_error("overset cellVolumeWeight: tet clipping overflow");
    vol = v.toHost();
    maxPartial = m.toHost();
}

}  // namespace vela::overset
