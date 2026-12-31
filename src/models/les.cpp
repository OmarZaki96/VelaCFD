// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// LES eddy-viscosity models following OpenFOAM v1912: Smagorinsky, WALE and
// the one-equation kEqn model, with the cubeRootVol, maxDeltaxyz and Prandtl
// filter widths. The filter width is a property of the mesh (plus the wall
// distance for Prandtl), so it is built once on the host; all field work
// runs in device kernels.
#include "vela/models/les.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::models {

using detail::coeff;
using detail::devTwoSymmDdot;
using detail::maxS;
using detail::minS;
using detail::readModelField;
using detail::sqr;

namespace {

// OpenFOAM VSMALL.
constexpr scalar kVSmall = sizeof(scalar) == 4 ? scalar(1e-37) : scalar(1e-300);

// Directions of the mesh that empty patches remove (OpenFOAM geometricD).
std::array<bool, 3> emptyDirections(const PolyMesh& mesh, const MeshGeometry& geom) {
    Vec3 sum{0, 0, 0}, all{0, 0, 0};
    for (const Patch& p : mesh.patches) {
        for (label i = 0; i < p.size; ++i) {
            const Vec3& s = geom.faceAreas[p.start + i];
            const Vec3 a{std::abs(s.x), std::abs(s.y), std::abs(s.z)};
            all = all + a;
            if (p.type == "empty") sum = sum + a;
        }
    }
    const scalar m = mag(sum);
    std::array<bool, 3> e{false, false, false};
    if (m > 0) {
        const Vec3 n = sum / m;
        e[0] = n.x > scalar(1e-3);
        e[1] = n.y > scalar(1e-3);
        e[2] = n.z > scalar(1e-3);
    }
    // OpenFOAM's polyMesh::geometricD: wedge patches (with faces) replace
    // the directions by those of their normals (|normal| summed), so an
    // axisymmetric case is geometrically 2-D, its thickness the span of
    // the mesh along the wedge normals.
    Vec3 wedgeSum{0, 0, 0};
    bool anyWedge = false;
    for (const Patch& p : mesh.patches) {
        if (p.type != "wedge" || p.size == 0) continue;
        // wedgePolyPatch::centreNormal: the coordinate axis nearest the
        // patch normal (its first face's).
        const Vec3 a = geom.faceAreas[p.start];
        const scalar ma = mag(a);
        if (ma == 0) continue;
        const Vec3 n = a / ma;
        const auto c = [](scalar x) { return std::max(std::abs(x), scalar(0.5)) - scalar(0.5); };
        Vec3 cn{c(n.x), c(n.y), c(n.z)};
        const scalar mc = mag(cn);
        if (mc == 0) continue;
        cn = cn / mc;
        wedgeSum = wedgeSum + cn;
        anyWedge = true;
    }
    if (anyWedge) {
        const Vec3 n = wedgeSum / mag(wedgeSum);
        e[0] = n.x > scalar(1e-6);
        e[1] = n.y > scalar(1e-6);
        e[2] = n.z > scalar(1e-6);
    }
    return e;
}

// OpenFOAM 14 reads delta coefficients from <type> { } (optionalTypeDict).
const io::Dictionary& coeffsOf(const io::Dictionary& d, const std::string& type) { return io::modelTypeDict(d, type); }
const io::Dictionary* requiredCoeffs(const io::Dictionary& d, const std::string& type) {
    const io::Dictionary& c = io::modelTypeDict(d, type);
    return &c == &d ? nullptr : &c;
}

// Face geometry in PolyMesh numbering (FvMesh puts the coupled faces after
// the internal ones), for the delta functions that walk PolyMesh faces.
MeshGeometry polyNumberedGeometry(const FvMesh& fvm, const PolyMesh& pm) {
    const MeshGeometry& g = fvm.hostGeometry();
    MeshGeometry pg;
    pg.cellCentres = g.cellCentres;
    pg.cellVolumes = g.cellVolumes;
    pg.faceCentres.resize(static_cast<std::size_t>(pm.nFaces()));
    pg.faceAreas.resize(pg.faceCentres.size());
    for (label f = 0; f < pm.nFaces(); ++f) {
        const label ff = f < pm.nInternalFaces() ? f : f + fvm.nGhosts();
        pg.faceCentres[f] = g.faceCentres[ff];
        pg.faceAreas[f] = g.faceAreas[ff];
    }
    return pg;
}

std::vector<scalar> geometricDelta(const ModelContext& mc, const io::Dictionary& dict, const std::string& model) {
    const std::string type = dict.get<std::string>("delta");
    const io::Dictionary& c = coeffsOf(dict, type);
    const MeshGeometry geom = polyNumberedGeometry(mc.U.context().mesh(), mc.polyMesh);
    if (type == "cubeRootVol") return cubeRootVolDelta(mc.polyMesh, geom, coeff(c, "deltaCoeff", 1));
    // deltaCoeff defaults to 2 (OpenFOAM 13/14: 1).
    if (type == "maxDeltaxyz")
        return maxDeltaxyzDelta(mc.polyMesh, geom, coeff(c, "deltaCoeff", io::foundationDialect() ? 1 : 2));
    if (type == "maxDeltaxyzCubeRoot") {
        // max(maxDeltaxyz, cubeRootVol), both read from the (required)
        // maxDeltaxyzCubeRootCoeffs dictionary, also as IDDESDelta's hmax.
        if (!dict.findDict("maxDeltaxyzCubeRootCoeffs"))
            throw std::runtime_error(model +
                                     ": delta maxDeltaxyzCubeRoot needs a maxDeltaxyzCubeRootCoeffs dictionary");
        std::vector<scalar> d =
            maxDeltaxyzDelta(mc.polyMesh, geom, coeff(coeffsOf(c, "maxDeltaxyz"), "deltaCoeff", scalar(2)));
        const std::vector<scalar> r =
            cubeRootVolDelta(mc.polyMesh, geom, coeff(coeffsOf(c, "cubeRootVol"), "deltaCoeff", scalar(1)));
        for (std::size_t i = 0; i < d.size(); ++i) d[i] = std::max(d[i], r[i]);
        return d;
    }
    io::refuse("LESdelta", model + ": delta " + type +
                               " is not implemented (available: cubeRootVol, maxDeltaxyz, maxDeltaxyzCubeRoot, "
                               "Prandtl, IDDESDelta, vanDriest, smooth)");
}

// A copy of d whose `delta` entry is the delta named by `key` (IDDESDelta's
// hmax), so that geometricDelta reads it and its coefficients.
io::Dictionary renamedDelta(const io::Dictionary& d, const std::string& key) {
    io::Dictionary r = d;
    r.setText("delta", d.get<std::string>(key));
    return r;
}

// Smagorinsky subgrid k for one cell.
VELA_HD inline scalar smagorinskyK(const Tensor& g, scalar delta, scalar Ce, scalar Ck) {
    const Tensor D = detail::symm(g);
    const scalar a = Ce / delta;
    const scalar b = (scalar(2) / scalar(3)) * tr(D);
    const scalar c = 2 * Ck * delta * detail::ddot(detail::dev(D), D);
    return sqr((-b + std::sqrt(sqr(b) + 4 * a * c)) / (2 * a));
}

// WALE subgrid k for one cell.
// `small` is the dimensioned guard in the denominator: SMALL (1e-15) in
// v1912, `small` (DBL_EPSILON) in OpenFOAM 13.
VELA_HD inline scalar waleK(const Tensor& g, scalar delta, scalar Ck, scalar Cw, scalar small) {
    const scalar magSqrSd = magSqr(detail::dev(detail::symm(detail::dot(g, g))));
    const scalar magSqrS = magSqr(detail::symm(g));
    const scalar den = std::pow(magSqrS, scalar(2.5)) + std::pow(magSqrSd, scalar(1.25));
    return sqr(sqr(Cw) * delta / Ck) * magSqrSd * magSqrSd * magSqrSd / (sqr(den) + small);
}

// 2 |nVort x (Cf - C)|, the largest over the cell's faces; nVort the unit
// curl of U (2 *skew(grad U)).
VELA_HD inline scalar vorticityDeltaMax(const Tensor& t, const label* fo, const Vec3* rel, label i) {
    constexpr scalar small = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
    const Vec3 w{t.yz - t.zy, -(t.xz - t.zx), t.xy - t.yx};
    const Vec3 nv = w / maxS(std::sqrt(magSqr(w)), small);
    scalar m = 0;
    for (label k = fo[i]; k < fo[i + 1]; ++k) {
        const scalar v = scalar(2.0) * std::sqrt(magSqr(cross(nv, rel[k])));
        if (v > m) m = v;
    }
    return m;
}

}  // namespace

std::vector<scalar> cubeRootVolDelta(const PolyMesh& mesh, const MeshGeometry& geom, scalar deltaCoeff) {
    const std::array<bool, 3> e = emptyDirections(mesh, geom);
    const int nEmpty = int(e[0]) + int(e[1]) + int(e[2]);
    std::vector<scalar> d(geom.cellVolumes.size());
    if (nEmpty == 0) {
        // v1912 takes cbrt(V), OpenFOAM 13 pow(V, 1.0/3.0) (they differ in
        // the last bit).
        const bool of13 = io::foundationDialect();
        for (std::size_t c = 0; c < d.size(); ++c)
            d[c] =
                deltaCoeff * (of13 ? std::pow(geom.cellVolumes[c], scalar(1.0 / 3.0)) : std::cbrt(geom.cellVolumes[c]));
    } else if (nEmpty == 1) {
        // 2-D: sqrt(V/thickness), with the thickness the span of the mesh
        // in the empty direction.
        const int dir = e[0] ? 0 : e[1] ? 1 : 2;
        scalar lo = std::numeric_limits<scalar>::max(), hi = -std::numeric_limits<scalar>::max();
        for (const Vec3& p : mesh.points) {
            const scalar x = dir == 0 ? p.x : dir == 1 ? p.y : p.z;
            lo = std::min(lo, x);
            hi = std::max(hi, x);
        }
        // (mesh.bounds() spans the whole decomposed mesh)
        if (parallel::active()) {
            lo = parallel::min(lo);
            hi = parallel::max(hi);
        }
        const scalar t = hi - lo;
        for (std::size_t c = 0; c < d.size(); ++c) d[c] = deltaCoeff * std::sqrt(geom.cellVolumes[c] / t);
    } else {
        io::refuse("LESdelta", "cubeRootVol: the case is not 3-D or 2-D");
    }
    return d;
}

std::vector<scalar> maxDeltaxyzDelta(const PolyMesh& mesh, const MeshGeometry& geom, scalar deltaCoeff) {
    // Largest distance from the cell centre to the plane of one of its faces
    // (OpenFOAM 13/14: to the face centre itself).
    std::vector<scalar> d(static_cast<std::size_t>(mesh.nCells), 0);
    const bool f13 = io::foundationDialect();
    auto visit = [&](label c, label f) {
        scalar t;
        if (f13) {
            t = mag(geom.faceCentres[f] - geom.cellCentres[c]);
        } else {
            const Vec3 n = geom.faceAreas[f] / mag(geom.faceAreas[f]);
            t = std::abs(dot(n, geom.faceCentres[f] - geom.cellCentres[c]));
        }
        if (t > d[c]) d[c] = t;
    };
    for (label f = 0; f < mesh.nFaces(); ++f) {
        visit(mesh.owner[f], f);
        if (f < mesh.nInternalFaces()) visit(mesh.neighbour[f], f);
    }
    for (scalar& x : d) x *= deltaCoeff;
    const std::array<bool, 3> e = emptyDirections(mesh, geom);
    if (int(e[0]) + int(e[1]) + int(e[2]) > 1) io::refuse("LESdelta", "maxDeltaxyz: the case is not 3-D or 2-D");
    return d;
}

IDDESDeltaFields iddesDelta(const ModelContext& mc, const io::Dictionary& lesDict, const std::string& model) {
    const std::string type = "IDDESDelta";
    const io::Dictionary& c = coeffsOf(lesDict, type);
    const scalar Cw = coeff(c, "Cw", scalar(0.15));
    const MeshGeometry geom = polyNumberedGeometry(mc.U.context().mesh(), mc.polyMesh);
    IDDESDeltaFields out;
    // hmax: a delta named by `hmax`, by default maxDeltaxyz (deltaCoeff 2),
    // with its coefficients read from IDDESDeltaCoeffs.
    // OpenFOAM 13/14: always maxDeltaxyz, read from the LES dictionary's
    // maxDeltaxyzCoeffs (deltaCoeff 1).
    if (io::foundationDialect())
        out.hmax = maxDeltaxyzDelta(mc.polyMesh, geom, coeff(coeffsOf(lesDict, "maxDeltaxyz"), "deltaCoeff", 1));
    else
        out.hmax = c.found("hmax")
                       ? geometricDelta(mc, renamedDelta(c, "hmax"), model)
                       : maxDeltaxyzDelta(mc.polyMesh, geom, coeff(coeffsOf(c, "maxDeltaxyz"), "deltaCoeff", 2));
    const WallDistance wd = caseWallDistance(mc, model, true);
    const label nC = mc.polyMesh.nCells, nF = mc.polyMesh.nFaces(), nIn = mc.polyMesh.nInternalFaces();
    std::vector<label> off(static_cast<std::size_t>(nC) + 1, 0), faces(static_cast<std::size_t>(nF + nIn));
    for (label f = 0; f < nF; ++f) ++off[mc.polyMesh.owner[f] + 1];
    for (label f = 0; f < nIn; ++f) ++off[mc.polyMesh.neighbour[f] + 1];
    for (label i = 0; i < nC; ++i) off[i + 1] += off[i];
    {
        std::vector<label> fill(off.begin(), off.end() - 1);
        for (label f = 0; f < nF; ++f) faces[fill[mc.polyMesh.owner[f]]++] = f;
        for (label f = 0; f < nIn; ++f) faces[fill[mc.polyMesh.neighbour[f]]++] = f;
    }
    out.delta.resize(static_cast<std::size_t>(nC));
    for (label i = 0; i < nC; ++i) {
        // Largest wall-normal distance between two face centres of the cell.
        const Vec3 n = wd.normals[i];
        scalar faceToFace = 0;
        for (label a = off[i]; a < off[i + 1]; ++a) {
            const Vec3& fa = geom.faceCentres[faces[a]];
            for (label b = off[i]; b < off[i + 1]; ++b) {
                faceToFace = std::max(faceToFace, dot(n, geom.faceCentres[faces[b]] - fa));
            }
        }
        const scalar h = out.hmax[i];
        out.delta[i] = std::min(std::max(std::max(Cw * wd.cells[i], Cw * h), faceToFace), h);
    }
    return out;
}

VorticityDelta::VorticityDelta(const ModelContext& mc, const io::Dictionary& lesDict, const std::string& model) {
    const std::string type = lesDict.get<std::string>("delta");
    sla_ = type == "SLADelta";
    const io::Dictionary& c = coeffsOf(lesDict, type);
    deltaCoeff_ = coeff(c, "deltaCoeff", scalar(1.035));
    c.getOrDefault<bool>("requireUpdate", true);
    if (sla_) {
        shielding_ = c.getOrDefault<bool>("shielding", true);
        FKHmin_ = coeff(c, "FKHmin", FKHmin_);
        FKHmax_ = coeff(c, "FKHmax", FKHmax_);
        a1_ = coeff(c, "a1", a1_);
        a2_ = coeff(c, "a2", a2_);
        epsilon_ = coeff(c, "epsilon", epsilon_);
        kappa_ = coeff(c, "kappa", kappa_);
        Cd1_ = coeff(c, "Cd1", Cd1_);
        Cd2_ = coeff(c, "Cd2", Cd2_);
        if (std::abs(a2_ - a1_) < detail::kSmall)
            throw std::runtime_error(model + ": SLADelta coefficients a1 = a2 cannot be equal");
        for (const Patch& p : mc.polyMesh.patches) {
            if (p.type != "cyclic" &&
                (p.type.find("cyclic") != std::string::npos || p.type.find("processor") != std::string::npos))
                io::refuse("LESdelta", model + ": delta SLADelta with " + p.type + " patches (only cyclic)");
        }
    }
    // hmax (a delta of its own, maxDeltaxyz by default) is built by
    // OpenFOAM but never used by these deltas: only its entries are read.
    if (c.found("hmax")) (void)c.get<std::string>("hmax");
    if (const io::Dictionary* h = requiredCoeffs(lesDict, "hmax")) (void)coeff(*h, "deltaCoeff", scalar(2));
    const PolyMesh& pm = mc.polyMesh;
    const MeshGeometry g = polyNumberedGeometry(mc.U.context().mesh(), pm);
    const label nC = pm.nCells, nF = pm.nFaces(), nIn = pm.nInternalFaces();
    nCells_ = nC;
    std::vector<label> off(static_cast<std::size_t>(nC) + 1, 0);
    for (label f = 0; f < nF; ++f) ++off[pm.owner[f] + 1];
    for (label f = 0; f < nIn; ++f) ++off[pm.neighbour[f] + 1];
    for (label i = 0; i < nC; ++i) off[i + 1] += off[i];
    std::vector<Vec3> rel(static_cast<std::size_t>(off[nC]));
    {
        std::vector<label> fill(off.begin(), off.end() - 1);
        for (label f = 0; f < nF; ++f) {
            const label o = pm.owner[f];
            rel[fill[o]++] = g.faceCentres[f] - g.cellCentres[o];
            if (f < nIn) {
                const label n = pm.neighbour[f];
                rel[fill[n]++] = g.faceCentres[f] - g.cellCentres[n];
            }
        }
    }
    faceOff_.assign(off);
    rel_.assign(rel);
    if (sla_) {
        // OpenFOAM sumNeighbours: internal faces in order, each adding the
        // other cell to both of its cells.
        std::vector<label> noff(static_cast<std::size_t>(nC) + 1, 0);
        // Then the coupled (cyclic) faces, patch by patch: the cell across.
        std::vector<std::pair<label, label>> cyc;
        for (const Patch& p : pm.patches) {
            if (p.type != "cyclic") continue;
            const Patch* q = nullptr;
            for (const Patch& o : pm.patches)
                if (o.name == p.coupling.neighbourPatch) q = &o;
            if (!q || q->size != p.size) throw std::runtime_error(model + ": cyclic " + p.name + " has no partner");
            for (label i = 0; i < p.size; ++i) cyc.emplace_back(pm.owner[p.start + i], pm.owner[q->start + i]);
        }
        for (label f = 0; f < nIn; ++f) {
            ++noff[pm.owner[f] + 1];
            ++noff[pm.neighbour[f] + 1];
        }
        for (const auto& cn : cyc) ++noff[cn.first + 1];
        for (label i = 0; i < nC; ++i) noff[i + 1] += noff[i];
        std::vector<label> nbr(static_cast<std::size_t>(noff[nC]));
        std::vector<label> fill(noff.begin(), noff.end() - 1);
        for (label f = 0; f < nIn; ++f) {
            nbr[fill[pm.owner[f]]++] = pm.neighbour[f];
            nbr[fill[pm.neighbour[f]]++] = pm.owner[f];
        }
        for (const auto& cn : cyc) nbr[fill[cn.first]++] = cn.second;
        nbrOff_.assign(noff);
        nbr_.assign(nbr);
    }
}

void VorticityDelta::compute(const fv::volTensorField& gradCurl, const fv::volTensorField& gradU, const scalar* nut,
                             scalar nu0, const scalar* nuCells, const scalar* y, Array<scalar>& delta) const {
    const label nC = nCells_;
    if (delta.size() != nC) delta.assign(std::vector<scalar>(static_cast<std::size_t>(nC)));
    constexpr scalar small = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
    constexpr scalar rootSmall = sizeof(scalar) == 4 ? scalar(1e-3) : scalar(3.1622776601683794e-08);
    const Tensor* gc = gradCurl.internal().data();
    const Tensor* gu = gradU.internal().data();
    const label* fo = faceOff_.data();
    const Vec3* rel = rel_.data();
    const scalar dc = deltaCoeff_;
    scalar* d = delta.data();
    if (!sla_) {
        parallel_for(nC, VELA_LAMBDA(label i) { d[i] = dc * vorticityDeltaMax(gc[i], fo, rel, i); });
        return;
    }
    // Vortex tilting measure.
    Array<scalar> vtm(static_cast<std::size_t>(nC));
    scalar* vt = vtm.data();
    parallel_for(
        nC, VELA_LAMBDA(label i) {
            const scalar nu = nuCells ? nuCells[i] : nu0;
            const Tensor& t = gc[i];
            const Vec3 w{t.yz - t.zy, -(t.xz - t.zx), t.xy - t.yx};
            const SymmTensor S = symm(gu[i]);
            const Vec3 Sw{S.xx * w.x + S.xy * w.y + S.xz * w.z, S.xy * w.x + S.yy * w.y + S.yz * w.z,
                          S.xz * w.x + S.yz * w.y + S.zz * w.z};
            const scalar trS = tr(S);
            const scalar den = maxS(magSqr(w) * std::sqrt(3 * magSqr(S) - trS * trS), small);
            vt[i] = maxS(scalar(1), scalar(0.2) * nu / maxS(nut[i], small)) * std::sqrt(scalar(6.0)) *
                    std::sqrt(magSqr(cross(Sw, w))) / den;
        });
    const label* no = nbrOff_.data();
    const label* nb = nbr_.data();
    const scalar FKHmin = FKHmin_, FKHmax = FKHmax_, a1 = a1_, a2 = a2_, eps = epsilon_, kappa = kappa_, Cd1 = Cd1_,
                 Cd2 = Cd2_;
    const bool shielding = shielding_;
    parallel_for(
        nC, VELA_LAMBDA(label i) {
            scalar sum = 0, w = 0;
            for (label k = no[i]; k < no[i + 1]; ++k) {
                sum += vt[nb[k]];
                w = w + 1;
            }
            const scalar ave = (sum + vt[i]) / (w + 1);
            const scalar nu = nuCells ? nuCells[i] : nu0;
            const scalar rd = minS(
                (nut[i] + nu) / (maxS(std::sqrt(magSqr(gu[i])), small) * sqr(kappa * y[i]) + rootSmall), scalar(10));
            const scalar fd = scalar(1.0) - std::tanh(std::pow(Cd1 * rd, Cd2));
            scalar FKH = maxS(FKHmin, minS(FKHmax, FKHmin + (FKHmax - FKHmin) * (ave - a1) / (a2 - a1)));
            if (shielding && fd < scalar(1.0) - eps) FKH = 1;
            d[i] = dc * vorticityDeltaMax(gc[i], fo, rel, i) * FKH;
        });
}

std::vector<scalar> lesDelta(const ModelContext& mc, const io::Dictionary& lesDict, const std::string& model) {
    const std::string type = lesDict.get<std::string>("delta");
    if (type == "IDDESDelta") return iddesDelta(mc, lesDict, model).delta;
    if (type == "Prandtl") {
        // min(geometric delta, kappa/Cdelta y).
        const io::Dictionary& c = coeffsOf(lesDict, type);
        std::vector<scalar> d = geometricDelta(mc, c, model);
        const scalar kappa = coeff(lesDict, "kappa", scalar(0.41));
        const scalar Cdelta = coeff(c, "Cdelta", scalar(0.158));
        const WallDistance y = caseWallDistance(mc, model);
        for (std::size_t i = 0; i < d.size(); ++i) d[i] = std::min(d[i], kappa / Cdelta * y.cells[i]);
        return d;
    }
    if (type == "vanDriest") {
        // The initial filter width is the geometric delta; LESEddyViscosity
        // applies the van Driest damping in correct() (VanDriestDelta).
        const io::Dictionary* c = requiredCoeffs(lesDict, "vanDriest");
        if (!c) throw std::runtime_error(model + ": delta vanDriest needs a vanDriestCoeffs dictionary");
        return lesDelta(mc, *c, model);
    }
    if (type == "smooth") {
        const io::Dictionary* c = requiredCoeffs(lesDict, "smooth");
        if (!c) throw std::runtime_error(model + ": delta smooth needs a smoothCoeffs dictionary");
        const scalar ratio = c->get<scalar>("maxDeltaRatio");
        return smoothDelta(mc.polyMesh, &mc.U.context().mesh().couplings(), lesDelta(mc, *c, model), ratio, model);
    }
    return geometricDelta(mc, lesDict, model);
}

std::vector<scalar> smoothDelta(const PolyMesh& mesh, const Couplings* couplings, const std::vector<scalar>& geometric,
                                scalar maxDeltaRatio, const std::string& model) {
    // OpenFOAM FaceCellWave of smoothDelta::deltaData: a cell takes over
    // delta/maxDeltaRatio from a face whose delta exceeds (1 + tol)
    // maxDeltaRatio times its own; a face takes over a cell's delta when it
    // exceeds (1 + tol) times the face's. Faces start unset (-GREAT). The
    // seeds are the internal faces with a large jump and every face of a
    // coupled patch (own cell's delta); changed faces of a cyclic go to the
    // partner patch's face of the same index, those of a processor patch to
    // the neighbouring process (handleCyclicPatches, handleProcPatches).
    constexpr scalar great = sizeof(scalar) == 4 ? scalar(1e6) : scalar(1e15);
    constexpr scalar small = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
    constexpr scalar vSmall = kVSmall;
    const scalar tol = scalar(0.01);
    const label nC = mesh.nCells, nF = mesh.nFaces(), nIn = mesh.nInternalFaces();
    // Coupled patches: plain cyclics (in-process partner) and processor
    // patches; AMI and non-conformal couples are refused.
    std::vector<std::pair<label, label>> cyclics;  // (patch, neighbour patch)
    std::vector<parallel::ProcessorPatch> procs;
    std::vector<char> coupledPatch(mesh.patches.size(), 0);
    {
        label slot = 0;
        for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
            const Patch& p = mesh.patches[pi];
            const bool proc = couplings && !couplings->patchNeighbProc.empty() && couplings->patchNeighbProc[pi] >= 0;
            if (proc) {
                parallel::ProcessorPatch pp;
                pp.patchi = static_cast<label>(pi);
                pp.neighbProcNo = couplings->patchNeighbProc[pi];
                pp.start = p.start;
                pp.size = p.size;
                pp.ghostStart = slot;
                if (!couplings->patchProcTag.empty()) pp.tag = couplings->patchProcTag[pi];
                slot += pp.size;
                procs.push_back(pp);
                coupledPatch[pi] = 1;
                continue;
            }
            if (p.type.find("cyclic") == std::string::npos && p.type.find("nonConformal") == std::string::npos)
                continue;
            if (p.type != "cyclic" && p.type != "cyclicSlip") {
                if (p.size == 0) continue;
                io::refuse("LESdelta",
                           model + ": delta smooth is not implemented across " + p.type + " patches (" + p.name + ")");
            }
            label nbr = -1;
            for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                if (mesh.patches[q].name == p.coupling.neighbourPatch) nbr = static_cast<label>(q);
            if (nbr < 0 || mesh.patches[nbr].size != p.size)
                io::refuse("LESdelta", model + ": delta smooth: cyclic patch " + p.name + " has no matching neighbour");
            cyclics.emplace_back(static_cast<label>(pi), nbr);
            coupledPatch[pi] = 1;
        }
    }
    std::vector<label> cOff(static_cast<std::size_t>(nC) + 1, 0), cFaces(static_cast<std::size_t>(nF + nIn));
    for (label f = 0; f < nF; ++f) ++cOff[mesh.owner[f] + 1];
    for (label f = 0; f < nIn; ++f) ++cOff[mesh.neighbour[f] + 1];
    for (label c = 0; c < nC; ++c) cOff[c + 1] += cOff[c];
    {
        std::vector<label> fill(cOff.begin(), cOff.end() - 1);
        for (label f = 0; f < nF; ++f) cFaces[fill[mesh.owner[f]]++] = f;
        for (label f = 0; f < nIn; ++f) cFaces[fill[mesh.neighbour[f]]++] = f;
    }
    auto valid = [&](scalar d) { return d > -small; };
    // update(w2, scale): deltaData::update.
    auto update = [&](scalar& d, scalar w2, scalar scale) {
        if (!valid(d) || d < vSmall) {
            d = w2 / scale;
            return true;
        }
        if (w2 > (1 + tol) * scale * d) {
            d = w2 / scale;
            return true;
        }
        return false;
    };
    std::vector<scalar> cellInfo(geometric.begin(), geometric.end());
    std::vector<scalar> faceInfo(static_cast<std::size_t>(nF), -great);
    std::vector<char> faceChanged(static_cast<std::size_t>(nF), 0), cellChanged(static_cast<std::size_t>(nC), 0);
    std::vector<label> changedFaces, changedCells;
    auto seed = [&](label f, scalar v) {
        faceInfo[f] = v;
        if (!faceChanged[f]) {
            faceChanged[f] = 1;
            changedFaces.push_back(f);
        }
    };
    for (label f = 0; f < nIn; ++f) {
        const scalar own = cellInfo[mesh.owner[f]], nei = cellInfo[mesh.neighbour[f]];
        if (own > maxDeltaRatio * nei) {
            seed(f, own);
        } else if (nei > maxDeltaRatio * own) {
            seed(f, nei);
        }
    }
    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
        if (!coupledPatch[pi]) continue;
        const Patch& p = mesh.patches[pi];
        for (label f = p.start; f < p.start + p.size; ++f) seed(f, cellInfo[mesh.owner[f]]);
    }
    // FaceCellWave::mergeFaceInfo: a received face value updates the face
    // (scale 1) unless it is equal.
    auto merge = [&](label f, scalar v) {
        if (faceInfo[f] == v) return;
        if (update(faceInfo[f], v, 1) && !faceChanged[f]) {
            faceChanged[f] = 1;
            changedFaces.push_back(f);
        }
    };
    auto handleCoupled = [&]() {
        for (const auto& [pi, ni] : cyclics) {
            const Patch& p = mesh.patches[pi];
            const Patch& nb = mesh.patches[ni];
            std::vector<std::pair<label, scalar>> sent;
            for (label i = 0; i < nb.size; ++i)
                if (faceChanged[nb.start + i]) sent.emplace_back(p.start + i, faceInfo[nb.start + i]);
            for (const auto& [f, v] : sent) merge(f, v);
        }
        if (procs.empty()) return;
        std::vector<Vec3> out;
        for (const auto& p : procs)
            for (label i = 0; i < p.size; ++i)
                out.push_back(Vec3{faceInfo[p.start + i], faceChanged[p.start + i] ? scalar(1) : scalar(0), 0});
        const std::vector<Vec3> in = parallel::exchangeFaceVectors(procs, out);
        for (const auto& p : procs)
            for (label i = 0; i < p.size; ++i) {
                const Vec3& r = in[static_cast<std::size_t>(p.ghostStart + i)];
                if (r.y > 0) merge(p.start + i, r.x);
            }
    };
    const bool distributed = parallel::active() && parallel::nRanks() > 1;
    auto anyLeft = [&](bool local) { return distributed ? parallel::any(local) : local; };
    const label maxIter = (distributed ? static_cast<label>(parallel::sum(static_cast<long long>(nC))) : nC) + 1;
    handleCoupled();
    for (label iter = 0; iter < maxIter; ++iter) {
        for (label f : changedFaces) {
            const scalar info = faceInfo[f];
            const label cs[2] = {mesh.owner[f], f < nIn ? mesh.neighbour[f] : label(-1)};
            for (label c : cs) {
                if (c < 0 || cellInfo[c] == info) continue;
                if (update(cellInfo[c], info, maxDeltaRatio) && !cellChanged[c]) {
                    cellChanged[c] = 1;
                    changedCells.push_back(c);
                }
            }
            faceChanged[f] = 0;
        }
        changedFaces.clear();
        if (!anyLeft(!changedCells.empty())) break;
        for (label c : changedCells) {
            const scalar info = cellInfo[c];
            for (label k = cOff[c]; k < cOff[c + 1]; ++k) {
                const label f = cFaces[k];
                if (faceInfo[f] == info) continue;
                if (update(faceInfo[f], info, 1) && !faceChanged[f]) {
                    faceChanged[f] = 1;
                    changedFaces.push_back(f);
                }
            }
            cellChanged[c] = 0;
        }
        changedCells.clear();
        handleCoupled();
        if (!anyLeft(!changedFaces.empty())) break;
    }
    return cellInfo;
}

// ======================================================= VanDriestDelta

VanDriestDelta::VanDriestDelta(const ModelContext& mc, const io::Dictionary& lesDict, const std::string& model)
    : polyMesh_(mc.polyMesh),
      fvMesh_(mc.U.context().mesh()),
      geom_(polyNumberedGeometry(mc.U.context().mesh(), mc.polyMesh)) {
    const io::Dictionary* cp = requiredCoeffs(lesDict, "vanDriest");
    if (!cp) throw std::runtime_error(model + ": delta vanDriest needs a vanDriestCoeffs dictionary");
    const io::Dictionary& c = *cp;
    geometric_ = lesDelta(mc, c, model);
    kappa_ = coeff(lesDict, "kappa", kappa_);
    Aplus_ = coeff(c, "Aplus", Aplus_);
    Cdelta_ = coeff(c, "Cdelta", Cdelta_);
    c.readIfPresent("calcInterval", calcInterval_);
    if (io::foundationDialect()) {
        yPlusCutOff_ = coeff(c, "yPlusCutOff", yPlusCutOff_);
        c.readIfPresent("minWallFaceFraction", minWallFaceFraction_);  // non-conformal walls only
    }
    if (calcInterval_ < 1) throw std::runtime_error(model + ": vanDriest calcInterval must be at least 1");
    const label nIn = polyMesh_.nInternalFaces();
    std::vector<label> bnd, cells;
    for (const Patch& p : polyMesh_.patches) {
        if (!isWallPatchType(p.type)) continue;
        for (label f = p.start; f < p.start + p.size; ++f) {
            wallFaces_.push_back(f);
            bnd.push_back(f - nIn);
            cells.push_back(polyMesh_.owner[f]);
        }
    }
    wallBoundary_.assign(bnd);
    wallCells_.assign(cells);
}

std::vector<scalar> VanDriestDelta::compute(const fv::volVectorField& U, const fv::volScalarField& nut, scalar nu0,
                                            const fv::volScalarField* nuField) const {
    // y* = nu_w/sqrt((nu_w + nut_w) |snGrad(U)| + VSMALL) on the wall faces.
    // Only the values at the wall faces and their cells come to the host.
    const label nIn = polyMesh_.nInternalFaces();
    const label nw = static_cast<label>(wallFaces_.size());
    if (gatherU_.size() != nw) {
        gatherU_.resize(nw);
        gatherUb_.resize(nw);
        gatherNut_.resize(nw);
        gatherNu_.resize(nuField ? nw : 0);
    }
    if (nuField && gatherNu_.size() != nw) gatherNu_.resize(nw);
    {
        const label* wb = wallBoundary_.data();
        const label* wc = wallCells_.data();
        const Vec3* ui = U.internal().data();
        const Vec3* ub = U.boundary().data();
        const scalar* nbd = nut.boundary().data();
        const scalar* vbd = nuField ? nuField->boundary().data() : nullptr;
        Vec3* gu = gatherU_.data();
        Vec3* gub = gatherUb_.data();
        scalar* gn = gatherNut_.data();
        scalar* gv = nuField ? gatherNu_.data() : nullptr;
        parallel_for(
            nw, VELA_LAMBDA(label i) {
                gu[i] = ui[wc[i]];
                gub[i] = ub[wb[i]];
                gn[i] = nbd[wb[i]];
                if (gv) gv[i] = vbd[wb[i]];
            });
    }
    const std::vector<Vec3> Ui = gatherU_.toHost(), Ub = gatherUb_.toHost();
    const std::vector<scalar> nb = gatherNut_.toHost();
    const std::vector<scalar> vb = nuField ? gatherNu_.toHost() : std::vector<scalar>();
    std::vector<scalar> ystar(static_cast<std::size_t>(polyMesh_.nFaces() - nIn), 0);
    for (label i = 0; i < nw; ++i) {
        const label f = wallFaces_[static_cast<std::size_t>(i)], b = f - nIn, c = polyMesh_.owner[f];
        const scalar nu = nuField ? vb[i] : nu0;
        // OpenFOAM fvPatch deltaCoeffs: 1/|patch-normal part of Cf - C|.
        const Vec3 n = geom_.faceAreas[f] / mag(geom_.faceAreas[f]);
        const Vec3 d = n * dot(n, geom_.faceCentres[f] - geom_.cellCentres[c]);
        const scalar deltaCoeff = 1 / std::max(mag(d), kVSmall);
        const scalar magSnGrad = mag(deltaCoeff * (Ub[i] - Ui[i]));
        ystar[b] = nu / std::sqrt((nu + nb[i]) * magSnGrad + kVSmall);
    }
    // v1912 (wallDistData<wallPointYPlus>): the wave stops where y/y* > 500.
    // v2412 (wallDistAddressing): every cell takes the y* of its nearest
    // wall face, and y+ = y/y* above 500 (or an unreached cell) counts as
    // y* = GREAT, i.e. no damping.
    // OpenFOAM 13/14 (fvPatchDistWave::calculateAndCorrect<WallLocationYPlus>):
    // the plain wave with the cut-off yPlusCutOff, then two layers of exact
    // distances to the wall polygons, carrying their y*.
    const bool v2412 = io::v2412Dialect();
    const bool f13 = io::foundationDialect();
    constexpr scalar great = sizeof(scalar) == 4 ? scalar(1e6) : scalar(1e15);  // OpenFOAM GREAT
    WallDistance w = meshWaveWallDistance(polyMesh_, geom_, !f13, &fvMesh_.couplings(), false, &ystar,
                                          v2412 ? scalar(0) : (f13 ? yPlusCutOff_ : scalar(500)));
    if (f13) foundationCorrectWallDistance(polyMesh_, geom_, 2, w, &fvMesh_.couplings(), nullptr, &ystar, yPlusCutOff_);
    std::vector<scalar> d(geometric_.size());
    const scalar small = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
    for (std::size_t i = 0; i < d.size(); ++i) {
        const scalar y = w.cells[i];
        scalar yPlus = y / w.data[i];
        if (v2412 && (y > great / 2 || yPlus > 500)) yPlus = great;
        d[i] = std::min(geometric_[i], ((kappa_ / Cdelta_) * ((1 + small) - std::exp(-yPlus / Aplus_))) * y);
    }
    return d;
}

// ===================================================== LESEddyViscosity

LESEddyViscosity::LESEddyViscosity(const ModelContext& mc, const io::TurbulenceProperties& props,
                                   const std::string& model)
    : EddyViscosity(mc), model_(model) {
    const io::Dictionary& les = props.dict.subDict("LES");
    les_ = les;
    // v2412 LESModel reads Ce from the LES dictionary itself (a Ce in
    // <model>Coeffs is not read there); v1912 and OpenFOAM 13/14
    // LESeddyViscosity read it from <model>Coeffs.
    if (io::v2412Dialect() && !io::foundationDialect()) {
        Ce_ = coeff(les, "Ce", Ce_);
        // v2412 leaves a <model>Coeffs Ce unread (its tutorials keep one,
        // at the default): accepted, and said when it differs.
        if (const io::Entry* e = props.coeffs.findEntry("Ce", false, false, false)) {
            e->markUsed();
            if (props.coeffs.get<scalar>("Ce") != Ce_)
                svc_.log() << model << ": " << model << "Coeffs/Ce is not read by v2412 (Ce = " << Ce_
                           << " from the LES dictionary)\n";
        }
    } else {
        Ce_ = coeff(props.coeffs, "Ce", Ce_);
    }
    // OpenFOAM 13 LESModel kMin default: small (DBL_EPSILON); v1912 SMALL.
    if (foundation_ && sizeof(scalar) == 8) kMin_ = std::numeric_limits<scalar>::epsilon();
    kMin_ = coeff(les, "kMin", kMin_);
    delta_.assign(lesDelta(mc, les, model));
    if (les.get<std::string>("delta") == "vanDriest") vanDriest_ = std::make_unique<VanDriestDelta>(mc, les, model);
    readNutWallFunctions(model);
    wall_ = makeWallData(polyMesh_, mc.U.context().mesh().hostGeometry().cellCentres,
                         std::vector<bool>(mc.U.context().patches().size(), false), {}, foundation_);
}

LESEddyViscosity::~LESEddyViscosity() = default;

void LESEddyViscosity::meshMoved() {
    EddyViscosity::meshMoved();
    delta_.assign(lesDelta(mc_, les_, model_));
    if (vanDriest_) vanDriest_ = std::make_unique<VanDriestDelta>(mc_, les_, model_);
}

void LESEddyViscosity::correctDelta() {
    if (vanDriest_ && svc_.timeIndex() % vanDriest_->calcInterval() == 0) {
        delta_.assign(vanDriest_->compute(U_, nut_, nu_, nuField()));
    }
}

void LESEddyViscosity::finishNut(const fv::volScalarField& k, const Array<scalar>* boundaryValues) {
    const fv::FvView v = nut_.context().view();
    scalar* nb = nut_.boundary().data();
    const scalar* bv = boundaryValues ? boundaryValues->data() : nullptr;
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            if (v.boundaryActive[b] != 0) nb[b] = bv ? bv[b] : scalar(0);
        });
    nutWallFunctions(k);
    fixNutPatchValues();
    nut_.correctBoundaryConditions();
    updateNuEff();
}

// ========================================================== Smagorinsky

Smagorinsky::Smagorinsky(const ModelContext& mc, const io::TurbulenceProperties& props)
    : LESEddyViscosity(mc, props, "Smagorinsky"), k_(mc.U.context(), "k", scalar(0), "calculated") {
    hasK_ = true;
    Ck_ = coeff(props.coeffs, "Ck", Ck_);
}

void LESEddyViscosity::kNow(scalar* k) const {
    const scalar* ki = findField("k")->internal().data();
    parallel_for(nut_.context().nCells(), VELA_LAMBDA(label c) { k[c] = ki[c]; });
}

void LESEddyViscosity::deriveEpsilon(scalar* k, scalar* epsilon) {
    kNow(k);
    const scalar Ce = Ce_;
    const scalar* d = delta_.data();
    parallel_for(nut_.context().nCells(), VELA_LAMBDA(label c) { epsilon[c] = Ce * k[c] * std::sqrt(k[c]) / d[c]; });
}

void Smagorinsky::kNow(scalar* k) const {
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    const scalar Ce = Ce_, Ck = Ck_;
    const Tensor* g = gradU.internal().data();
    const scalar* d = delta_.data();
    parallel_for(k_.context().nCells(), VELA_LAMBDA(label c) { k[c] = smagorinskyK(g[c], d[c], Ce, Ck); });
}

void Smagorinsky::correctNut() {
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    const scalar Ce = Ce_, Ck = Ck_;
    const Tensor* g = gradU.internal().data();
    const scalar* d = delta_.data();
    scalar* ki = k_.internal().data();
    scalar* ni = nut_.internal().data();
    parallel_for(
        k_.context().nCells(), VELA_LAMBDA(label c) {
            const scalar k = smagorinskyK(g[c], d[c], Ce, Ck);
            ki[c] = k;
            ni[c] = Ck * d[c] * std::sqrt(k);
        });
    // k is written on the owned cells only (delta has no ghost values).
    k_.updateGhosts();
    finishNut(k_);
}

std::vector<io::FieldData> Smagorinsky::writeData() const { return {solvers::toFieldData(nut_, nutData_)}; }

SmagorinskyZhang::SmagorinskyZhang(const ModelContext& mc, const io::TurbulenceProperties& props)
    : Smagorinsky(mc, props) {
    if (!mc.services.volumetricFlux())
        io::refuse("SmagorinskyZhang", "SmagorinskyZhang is a two-phase model (twoPhaseEulerFoam phases only)");
    Cmub_ = coeff(props.coeffs, "Cmub", Cmub_);
}

void SmagorinskyZhang::correctNut() {
    if (!nutExtra) throw std::logic_error("SmagorinskyZhang: the solver did not set the coupling");
    fv::volScalarField extra(k_.context(), "nutExtra", scalar(0), "calculated");
    nutExtra(extra);
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    const scalar Ce = Ce_, Ck = Ck_;
    const Tensor* g = gradU.internal().data();
    const scalar* d = delta_.data();
    const scalar* ec = extra.internal().data();
    scalar* ki = k_.internal().data();
    scalar* ni = nut_.internal().data();
    parallel_for(
        k_.context().nCells(), VELA_LAMBDA(label c) {
            const scalar k = smagorinskyK(g[c], d[c], Ce, Ck);
            ki[c] = k;
            ni[c] = Ck * std::sqrt(k) * d[c] + ec[c];
        });
    // k is written on the owned cells only (delta has no ghost values).
    k_.updateGhosts();
    finishNut(k_, &extra.boundary());
}

// ================================================================= WALE

WALE::WALE(const ModelContext& mc, const io::TurbulenceProperties& props)
    : LESEddyViscosity(mc, props, "WALE"), k_(mc.U.context(), "k", scalar(0), "calculated") {
    hasK_ = true;
    Ck_ = coeff(props.coeffs, "Ck", Ck_);
    Cw_ = coeff(props.coeffs, "Cw", Cw_);
}

void WALE::kNow(scalar* k) const {
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    const scalar Ck = Ck_, Cw = Cw_;
    const scalar small = foundation_ && sizeof(scalar) == 8 ? std::numeric_limits<scalar>::epsilon() : detail::kSmall;
    const Tensor* g = gradU.internal().data();
    const scalar* d = delta_.data();
    parallel_for(k_.context().nCells(), VELA_LAMBDA(label c) { k[c] = waleK(g[c], d[c], Ck, Cw, small); });
}

void WALE::correctNut() {
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    const scalar Ck = Ck_, Cw = Cw_;
    const scalar small = foundation_ && sizeof(scalar) == 8 ? std::numeric_limits<scalar>::epsilon() : detail::kSmall;
    const Tensor* g = gradU.internal().data();
    const scalar* d = delta_.data();
    scalar* ki = k_.internal().data();
    scalar* ni = nut_.internal().data();
    parallel_for(
        k_.context().nCells(), VELA_LAMBDA(label c) {
            const scalar k = waleK(g[c], d[c], Ck, Cw, small);
            ki[c] = k;
            ni[c] = Ck * d[c] * std::sqrt(k);
        });
    // k is written on the owned cells only (delta has no ghost values).
    k_.updateGhosts();
    finishNut(k_);
}

std::vector<io::FieldData> WALE::writeData() const { return {solvers::toFieldData(nut_, nutData_)}; }

// ================================================================= kEqn

KEqn::KEqn(const ModelContext& mc, const io::TurbulenceProperties& props)
    : LESEddyViscosity(mc, props, "kEqn"), k_(readModelField(mc, "k", kData_)) {
    hasK_ = true;
    mc.U.context().registry().add(k_);
    Ck_ = coeff(props.coeffs, "Ck", Ck_);
    bound(k_, kMin_);
}

void KEqn::correctNut() {
    const scalar Ck = Ck_;
    const scalar* ki = k_.internal().data();
    const scalar* d = delta_.data();
    scalar* ni = nut_.internal().data();
    parallel_for(k_.context().nCells(), VELA_LAMBDA(label c) { ni[c] = Ck * std::sqrt(ki[c]) * d[c]; });
    finishNut(k_);
}

void KEqn::correct(bool finalIter) {
    correctDelta();
    const label nc = k_.context().nCells();
    const auto divU = this->divU();
    Array<scalar> G(nc), sp(nc), susp(nc);
    {
        const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
        const Tensor* gu = gradU.internal().data();
        const scalar* ni = nut_.internal().data();
        const scalar* ki = k_.internal().data();
        const scalar* dU = divU.internal().data();
        const scalar* d = delta_.data();
        const scalar Ce = Ce_;
        scalar* g = G.data();
        scalar* spp = sp.data();
        scalar* sus = susp.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                g[c] = ni[c] * devTwoSymmDdot(gu[c]);
                sus[c] = (scalar(2) / scalar(3)) * dU[c];
                spp[c] = Ce * std::sqrt(ki[c]) / d[c];
            });
    }
    const auto D = diffusivity("DkEff", 1);
    fv::fvScalarMatrix eqn = transportMatrix(k_, D);
    rhoScale(susp);
    rhoScale(sp);
    rhoScale(G);
    eqn.addSuSp(susp);
    eqn.addSp(sp);
    eqn.addSource(G, 1);
    addKSource(eqn);
    relax(eqn, finalIter);
    solve(eqn, finalIter);
    bound(k_, kMin_);
    correctNut();
}

fv::volScalarField KEqn::epsilon() const {
    const fv::FvContext& ctx = k_.context();
    const scalar small = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);  // OpenFOAM SMALL
    fv::volScalarField d(ctx, "delta", small, "calculated");
    mem::copyBackendToBackend(d.internal().data(), delta_.data(), sizeof(scalar) * std::size_t(ctx.nCells()));
    d.evaluateCoupled();
    fv::volScalarField eps(ctx, "epsilon", scalar(0), "calculated");
    const scalar Ce = Ce_;
    for (int pass = 0; pass < 2; ++pass) {
        const bool cells = pass == 0;
        const scalar* k = cells ? k_.internal().data() : k_.boundary().data();
        const scalar* dl = cells ? d.internal().data() : d.boundary().data();
        scalar* e = cells ? eps.internal().data() : eps.boundary().data();
        parallel_for(
            cells ? ctx.nCells() : ctx.nBoundaryFaces(),
            VELA_LAMBDA(label i) { e[i] = Ce * k[i] * std::sqrt(k[i]) / dl[i]; });
    }
    eps.updateGhosts();
    return eps;
}

std::vector<io::FieldData> KEqn::writeData() const {
    return {solvers::toFieldData(nut_, nutData_), solvers::toFieldData(k_, kData_)};
}

// ===================================================== two-phase kEqn

PhaseKEqn::PhaseKEqn(const ModelContext& mc, const io::TurbulenceProperties& props, std::string type)
    : KEqn(mc, props), type_(std::move(type)) {
    if (!mc.services.volumetricFlux())
        io::refuse(type_, type_ + " is a two-phase model (twoPhaseEulerFoam phases only)");
    alphaInversion_ = coeff(props.coeffs, "alphaInversion", niceno() ? scalar(0.3) : scalar(0.7));
    if (niceno()) {
        Cp_ = coeff(props.coeffs, "Cp", Ck_);
        Cmub_ = coeff(props.coeffs, "Cmub", Cmub_);
    }
}

void PhaseKEqn::addKSource(fv::fvScalarMatrix& eqn) {
    if (!kSource) throw std::logic_error(type_ + ": the solver did not set the coupling");
    const label nc = k_.context().nCells();
    Array<scalar> su(nc), sp(nc);
    kSource(su, sp);
    eqn.addSource(su, 1);
    eqn.addSp(sp);
}

void PhaseKEqn::correctNut() {
    // nut = Ck sqrt(k) delta (+ Niceno's term); delta is 0 on the boundary
    // faces, so they take the added term alone.
    const scalar Ck = Ck_;
    const scalar* ki = k_.internal().data();
    const scalar* d = delta_.data();
    scalar* ni = nut_.internal().data();
    if (!niceno()) {
        parallel_for(k_.context().nCells(), VELA_LAMBDA(label c) { ni[c] = Ck * std::sqrt(ki[c]) * d[c]; });
        finishNut(k_);
        return;
    }
    if (!nutExtra) throw std::logic_error(type_ + ": the solver did not set the coupling");
    fv::volScalarField extra(k_.context(), "nutExtra", scalar(0), "calculated");
    nutExtra(extra);
    const scalar* ec = extra.internal().data();
    parallel_for(k_.context().nCells(), VELA_LAMBDA(label c) { ni[c] = Ck * std::sqrt(ki[c]) * d[c] + ec[c]; });
    finishNut(k_, &extra.boundary());
}

}  // namespace vela::models
