// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Decomposed-run building blocks, run with 2 MPI ranks (mpirun -np 2):
// deterministic reductions and the processor-patch halo exchange. Each rank
// holds one half of a 4x2x1 box (2x2x1 cells) with a processor patch on the
// shared side. Without MPI (or with one rank) only the reductions are checked.

#include <string>
#include <vector>

#include "test_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/memory.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/box_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"

using namespace vela;

namespace {

void testReductions() {
    const int r = parallel::myRank(), n = parallel::nRanks();
    // Values whose sum depends on the order of addition in floating point.
    const scalar mine = r == 0 ? scalar(1e16) : scalar(1.0 + r);
    scalar expected = 0;
    for (int k = 0; k < n; ++k) expected += k == 0 ? scalar(1e16) : scalar(1.0 + k);
    const scalar s = parallel::sum(mine);
    CHECK(s == expected);  // rank order, bit for bit
    CHECK(parallel::max(scalar(r)) == scalar(n - 1));
    CHECK(parallel::min(scalar(r)) == scalar(0));
    CHECK(parallel::sum(static_cast<long long>(r + 1)) == static_cast<long long>(n) * (n + 1) / 2);
    CHECK(parallel::any(r == n - 1));
    CHECK(!parallel::any(false));
    scalar v[2] = {scalar(r), scalar(2 * r)};
    parallel::sum(v, 2);
    CHECK(v[0] == scalar(n * (n - 1) / 2) && v[1] == scalar(n * (n - 1)));
    const auto all = parallel::allGather(static_cast<long long>(10 * r));
    CHECK(static_cast<int>(all.size()) == n);
    for (int k = 0; k < n; ++k) CHECK(all[static_cast<std::size_t>(k)] == 10 * k);
}

struct Two {
    scalar a, b;
    VELA_HD Two operator+(const Two& o) const { return {a + o.a, b + o.b}; }
};

// The linear solvers' device sums (parallel_sum_to_global): over NCCL they
// stay on the device; either way they equal the host's rank-ordered sum.
void testDeviceSums() {
    const int r = parallel::myRank(), n = parallel::nRanks();
    std::vector<scalar> h = {r == 0 ? scalar(1e16) : scalar(1.0 + r), scalar(0.1) * r};
    Array<scalar> d(h);
    Array<scalar> out(2);
    const scalar* pd = d.data();
    parallel_sum_to_global<Two>(
        1, VELA_LAMBDA(label) { return Two{pd[0], pd[1]}; }, reinterpret_cast<Two*>(out.data()));
    std::vector<scalar> got(2);
    mem::copyBackendToHost(got.data(), out.data(), sizeof(scalar) * 2);
    scalar ea = 0, eb = 0;
    for (int k = 0; k < n; ++k) {
        ea += k == 0 ? scalar(1e16) : scalar(1.0 + k);
        eb += scalar(0.1) * k;
    }
    CHECK(got[0] == ea && got[1] == eb);  // rank order, bit for bit
}

void testHalo() {
    const int r = parallel::myRank();
    PolyMesh m = makeBoxMesh(2, 2, 1, {1, 1, 1}, {scalar(r), 0, 0});
    // Patch 0 is x-min, patch 1 x-max (box_mesh order).
    const label shared = r == 0 ? 1 : 0;
    m.patches[static_cast<std::size_t>(shared)].type = "processor";
    m.patches[static_cast<std::size_t>(shared)].name = r == 0 ? "procBoundary0to1" : "procBoundary1to0";
    io::MeshExtras extras;
    for (const auto& p : m.patches) {
        io::PatchInfo pi;
        pi.name = p.name;
        pi.type = p.type;
        if (p.type == "processor") {
            pi.dict = io::parseDictionary(
                "type processor; myProcNo " + std::to_string(r) + "; neighbProcNo " + std::to_string(1 - r) + ";",
                "boundary");
        }
        extras.patches.push_back(pi);
    }
    const auto patches = parallel::processorPatches(m, extras);
    CHECK(patches.size() == 1);
    CHECK(patches[0].size == 2 && patches[0].ghostStart == 0 && patches[0].neighbProcNo == 1 - r);

    const MeshGeometry g = computeGeometry(m);
    const auto nc = parallel::neighbourCellCentres(m, g, patches);
    CHECK(nc.size() == 2);
    // Neighbouring cell centres: x = 1.25 on rank 1 seen from rank 0, 0.75 the other way.
    for (std::size_t k = 0; k < nc.size(); ++k) {
        CHECK_NEAR(nc[k].x, r == 0 ? 1.25 : 0.75, 1e-14);
        CHECK_NEAR(nc[k].y, g.cellCentres[m.owner[patches[0].start + static_cast<label>(k)]].y, 1e-14);
    }

    std::vector<label> faceCells;
    for (label k = 0; k < patches[0].size; ++k) faceCells.push_back(m.owner[patches[0].start + k]);
    parallel::ProcessorHalo halo(patches, faceCells, m.nCells);
    CHECK(halo.nGhosts() == 2);

    // Scalar cell field = 100*rank + cell, ghosts filled from the neighbour.
    std::vector<scalar> hx(static_cast<std::size_t>(m.nCells + 2), scalar(-1));
    for (label c = 0; c < m.nCells; ++c) hx[static_cast<std::size_t>(c)] = scalar(100 * r + c);
    Array<scalar> x(hx);
    halo.update(x.data());
    const auto back = x.toHost();
    // The neighbour's face cells: on rank 0 the x-max cells are 1 and 3; on
    // rank 1 the x-min cells are 0 and 2.
    const label nbrCells[2][2] = {{0, 2}, {1, 3}};
    for (label k = 0; k < 2; ++k) {
        const label expectCell = nbrCells[r == 0 ? 0 : 1][k];
        CHECK(back[static_cast<std::size_t>(m.nCells + k)] == scalar(100 * (1 - r) + expectCell));
        CHECK(back[static_cast<std::size_t>(k)] == scalar(100 * r + k));  // own cells untouched
    }

    // Vector cells, with a ghost offset (another coupling's slots first).
    std::vector<Vec3> hv(static_cast<std::size_t>(m.nCells + 3), Vec3{-1, -1, -1});
    for (label c = 0; c < m.nCells; ++c) hv[static_cast<std::size_t>(c)] = Vec3{scalar(r), scalar(c), scalar(7)};
    Array<Vec3> v(hv);
    halo.update(v.data(), 1);
    const auto vb = v.toHost();
    CHECK(vb[static_cast<std::size_t>(m.nCells)].x == -1);
    for (label k = 0; k < 2; ++k) {
        const Vec3 g2 = vb[static_cast<std::size_t>(m.nCells + 1 + k)];
        CHECK(g2.x == scalar(1 - r) && g2.y == scalar(nbrCells[r == 0 ? 0 : 1][k]) && g2.z == 7);
    }

    // Setup exchange of labels.
    const auto lab = parallel::exchangeFaceLabels(patches, {10 * r, 10 * r + 1});
    CHECK(lab.size() == 2 && lab[0] == 10 * (1 - r) && lab[1] == 10 * (1 - r) + 1);
}

}  // namespace

int main(int argc, char** argv) {
    parallel::init(argc, argv, true);
    mem::selectDevice(parallel::localRank());  // one GPU per rank
    const std::string ex = parallel::initDeviceComm();
    if (parallel::master() && !ex.empty()) std::printf("%s\n", ex.c_str());
    testReductions();
    testDeviceSums();
    if (parallel::active() && parallel::nRanks() == 2) testHalo();
    const int fails = static_cast<int>(parallel::sum(static_cast<long long>(vela::test::failures())));
    if (parallel::master()) std::printf("%s\n", fails ? "FAILED" : "passed");
    parallel::finalize();
    return fails ? 1 : 0;
}
