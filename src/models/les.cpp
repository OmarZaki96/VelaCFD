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
#include <stdexcept>

#include "ras_util.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::models {

using detail::coeff;
using detail::devTwoSymmDdot;
using detail::maxS;
using detail::minS;
using detail::readModelField;
using detail::sqr;

namespace {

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
    if (m == 0) return e;
    const Vec3 n = sum / m;
    e[0] = n.x > scalar(1e-3);
    e[1] = n.y > scalar(1e-3);
    e[2] = n.z > scalar(1e-3);
    return e;
}

const io::Dictionary& coeffsOf(const io::Dictionary& d, const std::string& type) {
    const io::Dictionary* c = d.findDict(type + "Coeffs");
    return c ? *c : d;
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
    if (type == "maxDeltaxyz") return maxDeltaxyzDelta(mc.polyMesh, geom, coeff(c, "deltaCoeff", 2));
    io::refuse("LESdelta", model + ": delta " + type +
                               " is not implemented (available: cubeRootVol, maxDeltaxyz, Prandtl, IDDESDelta)");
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
VELA_HD inline scalar waleK(const Tensor& g, scalar delta, scalar Ck, scalar Cw) {
    const scalar magSqrSd = magSqr(detail::dev(detail::symm(detail::dot(g, g))));
    const scalar magSqrS = magSqr(detail::symm(g));
    const scalar den = std::pow(magSqrS, scalar(2.5)) + std::pow(magSqrSd, scalar(1.25));
    return sqr(sqr(Cw) * delta / Ck) * magSqrSd * magSqrSd * magSqrSd / (sqr(den) + detail::kSmall);
}

}  // namespace

std::vector<scalar> cubeRootVolDelta(const PolyMesh& mesh, const MeshGeometry& geom, scalar deltaCoeff) {
    const std::array<bool, 3> e = emptyDirections(mesh, geom);
    const int nEmpty = int(e[0]) + int(e[1]) + int(e[2]);
    std::vector<scalar> d(geom.cellVolumes.size());
    if (nEmpty == 0) {
        for (std::size_t c = 0; c < d.size(); ++c) d[c] = deltaCoeff * std::cbrt(geom.cellVolumes[c]);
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
        const scalar t = hi - lo;
        for (std::size_t c = 0; c < d.size(); ++c) d[c] = deltaCoeff * std::sqrt(geom.cellVolumes[c] / t);
    } else {
        io::refuse("LESdelta", "cubeRootVol: the case is not 3-D or 2-D");
    }
    return d;
}

std::vector<scalar> maxDeltaxyzDelta(const PolyMesh& mesh, const MeshGeometry& geom, scalar deltaCoeff) {
    // Largest distance from the cell centre to the plane of one of its faces.
    std::vector<scalar> d(static_cast<std::size_t>(mesh.nCells), 0);
    auto visit = [&](label c, label f) {
        const Vec3 n = geom.faceAreas[f] / mag(geom.faceAreas[f]);
        const scalar t = std::abs(dot(n, geom.faceCentres[f] - geom.cellCentres[c]));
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
    if (type == "vanDriest" || type == "smooth" || type == "maxDeltaxyzCubeRoot") {
        io::refuse("LESdelta", model + ": delta " + type +
                                   " is not implemented (available: cubeRootVol, maxDeltaxyz, Prandtl, IDDESDelta)");
    }
    return geometricDelta(mc, lesDict, model);
}

// ===================================================== LESEddyViscosity

LESEddyViscosity::LESEddyViscosity(const ModelContext& mc, const io::TurbulenceProperties& props,
                                   const std::string& model)
    : EddyViscosity(mc), model_(model) {
    const io::Dictionary& les = props.dict.subDict("LES");
    Ce_ = coeff(props.coeffs, "Ce", Ce_);
    kMin_ = coeff(les, "kMin", kMin_);
    delta_.assign(lesDelta(mc, les, model));
    readNutWallFunctions(model);
    wall_ = makeWallData(polyMesh_, mc.U.context().mesh().hostGeometry().cellCentres,
                         std::vector<bool>(mc.U.context().patches().size(), false));
}

void LESEddyViscosity::finishNut(const fv::volScalarField& k) {
    const fv::FvView v = nut_.context().view();
    scalar* nb = nut_.boundary().data();
    parallel_for(
        v.nBoundaryFaces, VELA_LAMBDA(label b) {
            if (v.boundaryActive[b] != 0) nb[b] = 0;
        });
    nutWallFunctions(k);
    for (label i = 0; i < nut_.nPatches(); ++i) fixPatchValues(nut_, i);
    nut_.correctBoundaryConditions();
    updateNuEff();
}

// ========================================================== Smagorinsky

Smagorinsky::Smagorinsky(const ModelContext& mc, const io::TurbulenceProperties& props)
    : LESEddyViscosity(mc, props, "Smagorinsky"), k_(mc.U.context(), "k", scalar(0), "calculated") {
    Ck_ = coeff(props.coeffs, "Ck", Ck_);
}

void Smagorinsky::correctNut() {
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    const scalar Ce = Ce_, Ck = Ck_;
    const Tensor* g = gradU.internal().data();
    const scalar* d = delta_.data();
    scalar* ki = k_.internal().data();
    scalar* ni = nut_.internal().data();
    parallel_for(
        k_.internal().size(), VELA_LAMBDA(label c) {
            const scalar k = smagorinskyK(g[c], d[c], Ce, Ck);
            ki[c] = k;
            ni[c] = Ck * d[c] * std::sqrt(k);
        });
    finishNut(k_);
}

std::vector<io::FieldData> Smagorinsky::writeData() const { return {solvers::toFieldData(nut_, nutData_)}; }

// ================================================================= WALE

WALE::WALE(const ModelContext& mc, const io::TurbulenceProperties& props)
    : LESEddyViscosity(mc, props, "WALE"), k_(mc.U.context(), "k", scalar(0), "calculated") {
    Ck_ = coeff(props.coeffs, "Ck", Ck_);
    Cw_ = coeff(props.coeffs, "Cw", Cw_);
}

void WALE::correctNut() {
    const auto gradU = fv::fvc::grad(U_, schemes_.grad("grad(" + U_.name() + ")"));
    const scalar Ck = Ck_, Cw = Cw_;
    const Tensor* g = gradU.internal().data();
    const scalar* d = delta_.data();
    scalar* ki = k_.internal().data();
    scalar* ni = nut_.internal().data();
    parallel_for(
        k_.internal().size(), VELA_LAMBDA(label c) {
            const scalar k = waleK(g[c], d[c], Ck, Cw);
            ki[c] = k;
            ni[c] = Ck * d[c] * std::sqrt(k);
        });
    finishNut(k_);
}

std::vector<io::FieldData> WALE::writeData() const { return {solvers::toFieldData(nut_, nutData_)}; }

// ================================================================= kEqn

KEqn::KEqn(const ModelContext& mc, const io::TurbulenceProperties& props)
    : LESEddyViscosity(mc, props, "kEqn"), k_(readModelField(mc, "k", kData_)) {
    mc.U.context().registry().add(k_);
    Ck_ = coeff(props.coeffs, "Ck", Ck_);
    bound(k_, kMin_);
}

void KEqn::correctNut() {
    const scalar Ck = Ck_;
    const scalar* ki = k_.internal().data();
    const scalar* d = delta_.data();
    scalar* ni = nut_.internal().data();
    parallel_for(k_.internal().size(), VELA_LAMBDA(label c) { ni[c] = Ck * std::sqrt(ki[c]) * d[c]; });
    finishNut(k_);
}

void KEqn::correct(bool finalIter) {
    const label nc = k_.context().nCells();
    const auto divU = fv::fvc::div(phi_);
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
    eqn += fv::fvm::SuSp(susp, k_);
    eqn += fv::fvm::Sp(sp, k_);
    eqn.addSource(G, 1);
    relax(eqn, finalIter);
    solve(eqn, finalIter);
    bound(k_, kMin_);
    correctNut();
}

std::vector<io::FieldData> KEqn::writeData() const {
    return {solvers::toFieldData(nut_, nutData_), solvers::toFieldData(k_, kData_)};
}

}  // namespace vela::models
