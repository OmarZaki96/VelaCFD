// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Reciprocal-time-step smoothing for local time stepping (OpenFOAM's
// fvc::smooth, fvc::spread and fvc::sweep). They propagate values across
// faces in a face-cell wave whose visiting order fixes the result where an
// update is smaller than the 1% propagation tolerance. The waves run on
// the host in the same order as OpenFOAM's: changed faces in the order
// they changed, each updating its owner then its neighbour; then changed
// cells in order, each updating its faces in cell order (owned faces,
// then neighbour faces, each ascending).
#include "vela/fv/fvc_smooth.hpp"

#include <cmath>
#include <stdexcept>

namespace vela::fv::fvc {

namespace {

constexpr scalar kPropagationTol = scalar(0.01);
constexpr double kSmall = 1e-15, kVSmall = 1e-300, kGreat = 1e15;

// One value per cell or face (smoothData).
struct SmoothInfo {
    double value = -kGreat;
    bool valid() const { return value > -kSmall; }
    bool equal(const SmoothInfo& o) const { return value == o.value; }
    // Takes the neighbour's value divided by scale if it is more than
    // (1 + tol) scale times larger, or if this one is unset.
    bool update(const SmoothInfo& n, double scale, double tol) {
        if (!valid() || value < kVSmall) {
            value = n.value / scale;
            return true;
        }
        if (n.value > (1 + tol) * scale * value) {
            value = n.value / scale;
            return true;
        }
        return false;
    }
};

// A value and the face centre it came from (sweepData).
struct SweepInfo {
    double value = -kGreat;
    Vec3 origin{kGreat, kGreat, kGreat};
    bool valid() const { return value > -kSmall; }
    bool equal(const SweepInfo& o) const {
        return value == o.value && origin.x == o.origin.x && origin.y == o.origin.y && origin.z == o.origin.z;
    }
    // Takes the neighbour's information when this one is unset, when it is
    // at its own origin and the neighbour's value is larger, or when the
    // neighbour's origin is nearer.
    bool update(const SweepInfo& n, const Vec3& position) {
        if (!valid()) {
            *this = n;
            return true;
        }
        const Vec3 d = position - origin;
        const double myDist2 = double(dot(d, d));
        if (myDist2 < kSmall) {
            if (n.value > value) {
                *this = n;
                return true;
            }
            return false;
        }
        const Vec3 dn = position - n.origin;
        if (double(dot(dn, dn)) < myDist2) {
            *this = n;
            return true;
        }
        return false;
    }
};

// Cell -> face lists in OpenFOAM's cell order.
std::vector<std::vector<label>> cellFaces(const PolyMesh& m) {
    std::vector<std::vector<label>> cf(static_cast<std::size_t>(m.nCells));
    for (label f = 0; f < m.nFaces(); ++f) cf[m.owner[f]].push_back(f);
    for (label f = 0; f < m.nInternalFaces(); ++f) cf[m.neighbour[f]].push_back(f);
    return cf;
}

void checkUncoupled(const PolyMesh& m) {
    for (const auto& p : m.patches) {
        if (p.type == "cyclic" || p.type == "cyclicAMI" || p.type == "cyclicACMI" || p.type == "cyclicPeriodicAMI" ||
            p.type == "processor" || p.type == "processorCyclic")
            throw std::runtime_error("local time stepping with coupled patches (" + p.name + ") is not supported yet");
    }
}

// FaceCellWave: Info holds the per-element state; cellUpdate/faceUpdate
// apply the element's update rule.
template <class Info, class CellUpdate, class FaceUpdate>
void wave(const PolyMesh& m, const std::vector<std::vector<label>>& cf, std::vector<Info>& cells,
          std::vector<Info>& faces, const std::vector<label>& changedFaces, const std::vector<Info>& changedInfo,
          label maxIter, CellUpdate cellUpdate, FaceUpdate faceUpdate) {
    const label nf = m.nFaces(), nc = m.nCells, ni = m.nInternalFaces();
    std::vector<char> faceChanged(static_cast<std::size_t>(nf), 0), cellChanged(static_cast<std::size_t>(nc), 0);
    std::vector<label> fList, cList;
    for (std::size_t i = 0; i < changedFaces.size(); ++i) {
        const label f = changedFaces[i];
        faces[f] = changedInfo[i];
        faceChanged[f] = 1;
        fList.push_back(f);
    }
    for (label iter = 0; iter < maxIter; ++iter) {
        // faceToCell
        for (const label f : fList) {
            const Info info = faces[f];
            const label cells2[2] = {m.owner[f], f < ni ? m.neighbour[f] : -1};
            for (const label c : cells2) {
                if (c < 0) continue;
                if (!cells[c].equal(info) && cellUpdate(cells[c], c, info)) {
                    if (!cellChanged[c]) {
                        cellChanged[c] = 1;
                        cList.push_back(c);
                    }
                }
            }
            faceChanged[f] = 0;
        }
        fList.clear();
        const label nCellsChanged = static_cast<label>(cList.size());
        if (nCellsChanged == 0) break;
        // cellToFace
        for (const label c : cList) {
            const Info info = cells[c];
            for (const label f : cf[c]) {
                if (!faces[f].equal(info) && faceUpdate(faces[f], f, info)) {
                    if (!faceChanged[f]) {
                        faceChanged[f] = 1;
                        fList.push_back(f);
                    }
                }
            }
            cellChanged[c] = 0;
        }
        cList.clear();
        if (fList.empty()) break;
    }
}

}  // namespace

void smooth(const PolyMesh& m, std::vector<scalar>& field, scalar coeff) {
    checkUncoupled(m);
    const double maxRatio = 1 + double(coeff);
    std::vector<label> changed;
    std::vector<SmoothInfo> info;
    for (label f = 0; f < m.nInternalFaces(); ++f) {
        const double o = field[m.owner[f]], n = field[m.neighbour[f]];
        if (o > maxRatio * n) {
            changed.push_back(f);
            info.push_back({o});
        } else if (n > maxRatio * o) {
            changed.push_back(f);
            info.push_back({n});
        }
    }
    std::vector<SmoothInfo> cells(field.size()), faces(static_cast<std::size_t>(m.nFaces()));
    for (std::size_t c = 0; c < field.size(); ++c) cells[c].value = field[c];
    const auto cf = cellFaces(m);
    const double tol = kPropagationTol;
    wave(
        m, cf, cells, faces, changed, info, m.nCells,
        [&](SmoothInfo& c, label, const SmoothInfo& n) { return c.update(n, maxRatio, tol); },
        [&](SmoothInfo& f, label, const SmoothInfo& n) { return f.update(n, 1.0, tol); });
    for (std::size_t c = 0; c < field.size(); ++c) field[c] = static_cast<scalar>(cells[c].value);
}

void spread(const PolyMesh& m, std::vector<scalar>& field, const std::vector<scalar>& alpha, label nLayers,
            scalar alphaDiff) {
    checkUncoupled(m);
    std::vector<label> changed;
    std::vector<SmoothInfo> info;
    for (label f = 0; f < m.nInternalFaces(); ++f) {
        const label o = m.owner[f], n = m.neighbour[f];
        if (std::abs(alpha[o] - alpha[n]) > alphaDiff) {
            changed.push_back(f);
            info.push_back({double(field[o] > field[n] ? field[o] : field[n])});
        }
    }
    std::vector<SmoothInfo> cells(field.size()), faces(static_cast<std::size_t>(m.nFaces()));
    for (std::size_t c = 0; c < field.size(); ++c) cells[c].value = field[c];
    const auto cf = cellFaces(m);
    const double tol = kPropagationTol;
    wave(
        m, cf, cells, faces, changed, info, nLayers,
        [&](SmoothInfo& c, label, const SmoothInfo& n) { return c.update(n, 1.0, tol); },
        [&](SmoothInfo& f, label, const SmoothInfo& n) { return f.update(n, 1.0, tol); });
    for (std::size_t c = 0; c < field.size(); ++c) field[c] = static_cast<scalar>(cells[c].value);
}

void sweep(const PolyMesh& m, const MeshGeometry& g, std::vector<scalar>& field, const std::vector<scalar>& alpha,
           label nLayers, scalar alphaDiff) {
    checkUncoupled(m);
    std::vector<label> changed;
    std::vector<SweepInfo> info;
    for (label f = 0; f < m.nInternalFaces(); ++f) {
        const label o = m.owner[f], n = m.neighbour[f];
        if (std::abs(alpha[o] - alpha[n]) > alphaDiff) {
            changed.push_back(f);
            info.push_back({double(field[o] > field[n] ? field[o] : field[n]), g.faceCentres[f]});
        }
    }
    std::vector<SweepInfo> cells(field.size()), faces(static_cast<std::size_t>(m.nFaces()));
    const auto cf = cellFaces(m);
    wave(
        m, cf, cells, faces, changed, info, nLayers,
        [&](SweepInfo& c, label ci, const SweepInfo& n) { return c.update(n, g.cellCentres[ci]); },
        [&](SweepInfo& f, label fi, const SweepInfo& n) { return f.update(n, g.faceCentres[fi]); });
    for (std::size_t c = 0; c < field.size(); ++c) {
        if (cells[c].valid() && cells[c].value > field[c]) field[c] = static_cast<scalar>(cells[c].value);
    }
}

}  // namespace vela::fv::fvc
