// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/box_mesh.hpp"

#include <array>
#include <stdexcept>

namespace vela {

PolyMesh makeBoxMesh(label nx, label ny, label nz, Vec3 size, Vec3 origin) {
    if (nx < 1 || ny < 1 || nz < 1) throw std::invalid_argument("makeBoxMesh: cell counts must be >= 1");

    PolyMesh m;
    m.nCells = nx * ny * nz;
    const label px = nx + 1, py = ny + 1, pz = nz + 1;
    m.points.reserve(static_cast<std::size_t>(px) * py * pz);
    for (label k = 0; k < pz; ++k)
        for (label j = 0; j < py; ++j)
            for (label i = 0; i < px; ++i)
                m.points.push_back({origin.x + size.x * scalar(i) / scalar(nx),
                                    origin.y + size.y * scalar(j) / scalar(ny),
                                    origin.z + size.z * scalar(k) / scalar(nz)});

    auto pt = [&](label i, label j, label k) { return i + px * (j + py * k); };
    auto cell = [&](label i, label j, label k) { return i + nx * (j + ny * k); };
    m.faceOffsets.push_back(0);
    auto addFace = [&](std::array<label, 4> v, label own, label nei) {
        m.faceVertices.insert(m.faceVertices.end(), v.begin(), v.end());
        m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
        m.owner.push_back(own);
        if (nei >= 0) m.neighbour.push_back(nei);
    };

    // Faces at the +x / +y / +z side of cell (i,j,k), vertices ordered so that
    // the right-hand normal points in the + direction.
    auto faceXp = [&](label i, label j, label k) -> std::array<label, 4> {
        return {pt(i + 1, j, k), pt(i + 1, j + 1, k), pt(i + 1, j + 1, k + 1), pt(i + 1, j, k + 1)};
    };
    auto faceYp = [&](label i, label j, label k) -> std::array<label, 4> {
        return {pt(i, j + 1, k), pt(i, j + 1, k + 1), pt(i + 1, j + 1, k + 1), pt(i + 1, j + 1, k)};
    };
    auto faceZp = [&](label i, label j, label k) -> std::array<label, 4> {
        return {pt(i, j, k + 1), pt(i + 1, j, k + 1), pt(i + 1, j + 1, k + 1), pt(i, j + 1, k + 1)};
    };
    auto reversed = [](std::array<label, 4> v) -> std::array<label, 4> { return {v[0], v[3], v[2], v[1]}; };

    // Internal faces in upper-triangular order: for each owner (increasing),
    // neighbours c+1, c+nx, c+nx*ny are increasing.
    for (label k = 0; k < nz; ++k)
        for (label j = 0; j < ny; ++j)
            for (label i = 0; i < nx; ++i) {
                const label c = cell(i, j, k);
                if (i + 1 < nx) addFace(faceXp(i, j, k), c, cell(i + 1, j, k));
                if (j + 1 < ny) addFace(faceYp(i, j, k), c, cell(i, j + 1, k));
                if (k + 1 < nz) addFace(faceZp(i, j, k), c, cell(i, j, k + 1));
            }

    auto beginPatch = [&](const char* name) {
        m.patches.push_back({name, "patch", static_cast<label>(m.owner.size()), 0, {}, {}});
    };
    auto endPatch = [&]() { m.patches.back().size = static_cast<label>(m.owner.size()) - m.patches.back().start; };

    beginPatch("xMin");
    for (label k = 0; k < nz; ++k)
        for (label j = 0; j < ny; ++j) addFace(reversed(faceXp(-1, j, k)), cell(0, j, k), -1);
    endPatch();
    beginPatch("xMax");
    for (label k = 0; k < nz; ++k)
        for (label j = 0; j < ny; ++j) addFace(faceXp(nx - 1, j, k), cell(nx - 1, j, k), -1);
    endPatch();
    beginPatch("yMin");
    for (label k = 0; k < nz; ++k)
        for (label i = 0; i < nx; ++i) addFace(reversed(faceYp(i, -1, k)), cell(i, 0, k), -1);
    endPatch();
    beginPatch("yMax");
    for (label k = 0; k < nz; ++k)
        for (label i = 0; i < nx; ++i) addFace(faceYp(i, ny - 1, k), cell(i, ny - 1, k), -1);
    endPatch();
    beginPatch("zMin");
    for (label j = 0; j < ny; ++j)
        for (label i = 0; i < nx; ++i) addFace(reversed(faceZp(i, j, -1)), cell(i, j, 0), -1);
    endPatch();
    beginPatch("zMax");
    for (label j = 0; j < ny; ++j)
        for (label i = 0; i < nx; ++i) addFace(faceZp(i, j, nz - 1), cell(i, j, nz - 1), -1);
    endPatch();

    return m;
}

}  // namespace vela
