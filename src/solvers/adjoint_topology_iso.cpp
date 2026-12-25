// SPDX-License-Identifier: LicenseRef-VelaCFD
//
// The fluid-solid interface of a topology optimisation, written as OpenFOAM
// v2412 does after every design update (topOVariablesBase::
// writeFluidSolidInterface): the -0.5 iso-surface of the point-interpolated
// -beta field, cut cell by cell, plus the parts of the boundary that lie in
// the fluid, to optimisation/topOIsoSurfaces/topOIsoSurface<time>.vtp (a
// zoneIds cell array) and .stl (one solid per boundary patch and one for the
// iso-surface).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "../functionObjects/point_interpolation.hpp"
#include "../functionObjects/vtk_xml.hpp"
#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/adjoint_topology.hpp"

namespace vela::solvers {

namespace {

#ifdef VELA_SINGLE_PRECISION
constexpr scalar kSmall = 1e-6f;
constexpr scalar kVSmall = 1e-37f;
constexpr scalar kRootVSmall = 1e-18f;
constexpr scalar kGreatIso = 1e6f;
#else
constexpr scalar kSmall = 1e-15;
constexpr scalar kVSmall = 1e-300;
constexpr scalar kRootVSmall = 1e-150;
constexpr scalar kGreatIso = 1e15;
#endif

inline std::size_t sz(label i) { return static_cast<std::size_t>(i); }
inline scalar signOf(scalar x) { return x >= 0 ? scalar(1) : scalar(-1); }

bool isCoupledType(const std::string& t) {
    return t == "cyclic" || t == "cyclicAMI" || t == "cyclicACMI" || t == "cyclicSlip" || t == "processor" ||
           t == "processorCyclic" || t == "nonConformalCyclic" || t == "cyclicPeriodicAMI";
}

// Sub-face of a polygon cut by a point field (cutFace::calcSubFace with
// cutFaceIso's point status): status -1 (in the fluid), 1 (none of it) or
// 0 (cut: the sub-face points, the points on the surface, the sub-face
// centre and area).
struct IsoFaceCut {
    int status = 1;
    Vec3 centre{}, area{};
    std::vector<Vec3> sub, surface;
};

void subFaceCentreAndArea(const std::vector<Vec3>& p, Vec3& centre, Vec3& area) {
    const std::size_t n = p.size();
    if (n == 3) {
        centre = scalar(1.0 / 3.0) * (p[0] + p[1] + p[2]);
        area = scalar(0.5) * cross(p[1] - p[0], p[2] - p[0]);
        return;
    }
    Vec3 fc = p[0];
    for (std::size_t i = 1; i < n; ++i) fc = fc + p[i];
    fc = fc / static_cast<scalar>(n);
    Vec3 sumN{}, sumAc{};
    scalar sumA = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3& next = p[(i + 1) % n];
        const Vec3 c = p[i] + next + fc;
        const Vec3 nv = cross(next - p[i], fc - p[i]);
        const scalar a = mag(nv);
        sumN = sumN + nv;
        sumA += a;
        sumAc = sumAc + a * c;
    }
    if (sumA < kRootVSmall) {
        centre = fc;
        area = Vec3{};
    } else {
        centre = scalar(1.0 / 3.0) * sumAc / sumA;
        area = scalar(0.5) * sumN;
    }
}

class IsoCutter {
public:
    IsoCutter(const PolyMesh& m, const MeshGeometry& g, const std::vector<scalar>& pointValues)
        : mesh_(m), geo_(g), f_(pointValues) {}

    // cutFaceIso::calcSubFace.
    int cutFace(label face, scalar iso, IsoFaceCut& r) const {
        r.sub.clear();
        r.surface.clear();
        r.centre = r.area = Vec3{};
        const label n = mesh_.faceSize(face);
        const label* v = mesh_.face(face);
        st_.resize(sz(n));
        label inLiquid = 0, first = -1;
        for (label i = 0; i < n; ++i) {
            scalar s = f_[sz(v[i])] - iso;
            if (std::abs(s) < 10 * kSmall) s = 0;
            st_[sz(i)] = s;
            if (s > 10 * kSmall) {
                ++inLiquid;
                if (first == -1) first = i;
            }
        }
        if (inLiquid == n) {
            r.centre = geo_.faceCentres[sz(face)];
            r.area = geo_.faceAreas[sz(face)];
            return r.status = -1;
        }
        if (inLiquid == 0) return r.status = 1;
        for (label i = first; i < first + n; ++i) {
            const label idx = i % n, next = (i + 1) % n;
            const Vec3& P = mesh_.points[sz(v[idx])];
            const scalar a = st_[sz(idx)], b = st_[sz(next)];
            if (a > 0) {
                r.sub.push_back(P);
            } else if (a == 0) {
                r.sub.push_back(P);
                r.surface.push_back(P);
            }
            if ((a < 0 && b > 0) || (a > 0 && b < 0)) {
                const scalar w = (scalar(0.0) - a) / (b - a);
                const Vec3 q = P + w * (mesh_.points[sz(v[next])] - P);
                r.sub.push_back(q);
                r.surface.push_back(q);
            }
        }
        if (r.sub.size() >= 3) {
            subFaceCentreAndArea(r.sub, r.centre, r.area);
            return r.status = 0;
        }
        return r.status = -1;
    }

    // cutCellIso::calcSubCell (the iso-face only): 0 when the cell is cut,
    // with the iso-face centre, area and edges.
    int cutCell(const std::vector<label>& cellFaces, scalar iso) {
        centres_.clear();
        edges_.clear();
        facePoints_.clear();
        faceCentre_ = faceArea_ = Vec3{};
        bool below = true, above = true;
        label nBelow = 0;
        IsoFaceCut r;
        for (label f : cellFaces) {
            const int s = cutFace(f, iso, r);
            if (s == 0) {
                centres_.push_back(r.centre);
                edges_.push_back(r.surface);
                below = above = false;
            } else if (s == -1) {
                centres_.push_back(r.centre);
                above = false;
                ++nBelow;
            } else {
                below = false;
            }
        }
        if (below || above) return below ? -1 : 1;
        // calcGeomDataCutFace about the average of the cut face centres.
        Vec3 subEst{};
        for (const Vec3& c : centres_) subEst = subEst + c;
        subEst = subEst / static_cast<scalar>(centres_.size());
        Vec3 fCentre{};
        label nEdgePoints = 0;
        for (const auto& e : edges_)
            for (const Vec3& q : e) {
                fCentre = fCentre + q;
                ++nEdgePoints;
            }
        if (nEdgePoints > 0) fCentre = fCentre / static_cast<scalar>(nEdgePoints);
        Vec3 sumN{}, sumAc{};
        scalar sumA = 0;
        for (const auto& e : edges_)
            for (std::size_t k = 0; k + 1 < e.size(); ++k) {
                const Vec3& next = e[k + 1];
                const Vec3 c = e[k] + next + fCentre;
                const Vec3 nv = cross(next - e[k], fCentre - e[k]);
                const scalar a = mag(nv);
                sumN = sumN + signOf(dot(nv, sumN)) * nv;
                sumA += a;
                sumAc = sumAc + a * c;
            }
        if (sumA < kRootVSmall) {
            faceCentre_ = fCentre;
        } else {
            faceCentre_ = scalar(1.0 / 3.0) * sumAc / sumA;
            faceArea_ = scalar(0.5) * sumN;
        }
        if (dot(faceArea_, faceCentre_ - subEst) >= 0) faceArea_ = scalar(-1) * faceArea_;
        if (mag(faceArea_) < kRootVSmall) return nBelow == 0 ? 1 : -1;
        return 0;
    }

    const Vec3& faceCentre() const { return faceCentre_; }
    const Vec3& faceArea() const { return faceArea_; }

    // cutCell::calcIsoFacePointsFromEdges: the edge points ordered by angle
    // about the face centre, repeats (within 1e-8 rad) dropped.
    const std::vector<Vec3>& facePoints() {
        if (!facePoints_.empty() || mag(faceArea_) < kVSmall) return facePoints_;
        const Vec3 zhat = faceArea_ / mag(faceArea_);
        Vec3 xhat = edges_[0][0] - faceCentre_;
        xhat = xhat - dot(xhat, zhat) * zhat;
        if (mag(xhat) < kVSmall) return facePoints_;
        xhat = xhat / mag(xhat);
        // normalised(zhat ^ xhat), then normalised again (as v2412: the
        // second pass changes the last bits, which decide angles of +-pi).
        Vec3 yhat = cross(zhat, xhat);
        if (mag(yhat) < kVSmall) return facePoints_;
        yhat = yhat / mag(yhat);
        yhat = yhat / mag(yhat);
        std::vector<Vec3> pts;
        std::vector<scalar> angles;
        for (const auto& e : edges_)
            for (const Vec3& p : e) {
                pts.push_back(p);
                angles.push_back(std::atan2(dot(p - faceCentre_, yhat), dot(p - faceCentre_, xhat)));
            }
        std::vector<std::size_t> order(pts.size());
        for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
        std::stable_sort(order.begin(), order.end(),
                         [&](std::size_t a, std::size_t b) { return angles[a] < angles[b]; });
        facePoints_.push_back(pts[order[0]]);
        for (std::size_t i = 1; i < order.size(); ++i)
            if (std::abs(angles[order[i]] - angles[order[i - 1]]) > 1e-8) facePoints_.push_back(pts[order[i]]);
        return facePoints_;
    }

private:
    const PolyMesh& mesh_;
    const MeshGeometry& geo_;
    const std::vector<scalar>& f_;
    mutable std::vector<scalar> st_;
    std::vector<Vec3> centres_;
    std::vector<std::vector<Vec3>> edges_;
    std::vector<Vec3> facePoints_;
    Vec3 faceCentre_{}, faceArea_{};
};

// The iso-surface being assembled (points merged with those of the faces
// cutting the neighbouring mesh faces, as v2412 does).
struct IsoSurface {
    std::vector<Vec3> points;
    std::vector<std::vector<label>> faces;
    std::vector<std::int32_t> zones;
    std::vector<std::vector<label>> cuttingFaces;  // per mesh face

    // addCuttingFaceToIsoline.
    bool add(const std::vector<Vec3>& facePoints, label zone, const std::vector<label>& nearMeshFaces) {
        if (facePoints.size() <= 2) return false;
        std::vector<label> ids(facePoints.size(), -1);
        std::vector<Vec3> added;
        for (std::size_t pi = 0; pi < facePoints.size(); ++pi) {
            bool found = false;
            for (label mf : nearMeshFaces) {
                for (label cf : cuttingFaces[sz(mf)]) {
                    for (label q : faces[sz(cf)])
                        if (mag(facePoints[pi] - points[sz(q)]) < kSmall) {
                            ids[pi] = q;
                            found = true;
                            break;
                        }
                    if (found) break;
                }
                if (found) break;
            }
            if (!found) {
                ids[pi] = static_cast<label>(points.size() + added.size());
                added.push_back(facePoints[pi]);
            }
        }
        points.insert(points.end(), added.begin(), added.end());
        faces.push_back(std::move(ids));
        zones.push_back(static_cast<std::int32_t>(zone));
        return true;
    }
};

void writeStlTriangle(std::ostream& os, const Vec3& n, const Vec3& a, const Vec3& b, const Vec3& c) {
    os << " facet normal " << n.x << ' ' << n.y << ' ' << n.z << '\n'
       << "  outer loop\n"
       << "   vertex " << a.x << ' ' << a.y << ' ' << a.z << '\n'
       << "   vertex " << b.x << ' ' << b.y << ' ' << b.z << '\n'
       << "   vertex " << c.x << ' ' << c.y << ' ' << c.z << '\n'
       << "  endloop\n"
       << " endfacet\n";
}

}  // namespace

void AdjointOptimisationSolver::writeTopOIsoSurface(std::vector<TopOSeed>* seeds) const {
    const TopO& t = *topO_;
    const PolyMesh& pm = *polyMesh_;
    if (parallel::nRanks() > 1) {
        io::notices().ignored("system/optimisationDict", "optimisation/designVariables",
                              "the fluid-solid interface files (optimisation/topOIsoSurfaces) of a decomposed run are "
                              "not written");
        return;
    }
    // Porosity designs: -beta at -0.5; level-set designs: aTilda at 0.
    const scalar isoValue = t.levelSet ? scalar(0) : scalar(-0.5);
    const label nFaces = pm.nFaces(), nInternal = pm.nInternalFaces();
    const label nCells = static_cast<label>(t.alpha.size());

    // pointY: the point interpolation of -beta.
    const functionObjects::CellPointInterpolation interp(pm);
    std::vector<scalar> pointY = interp.pointValues(t.levelSet ? *t.aTilda : *t.beta);
    if (!t.levelSet)
        for (scalar& v : pointY) v = -v;
    const MeshGeometry& geo = interp.geometry();

    // Cell faces in OpenFOAM's order (owned faces, then neighbour faces).
    std::vector<std::vector<label>> cellFaces(sz(nCells));
    for (label f = 0; f < nFaces; ++f) cellFaces[sz(pm.owner[sz(f)])].push_back(f);
    for (label f = 0; f < nInternal; ++f) cellFaces[sz(pm.neighbour[sz(f)])].push_back(f);

    // Patch of each boundary face, and its kind.
    std::vector<label> facePatch(sz(nFaces - nInternal), -1);
    for (label pi = 0; pi < static_cast<label>(pm.patches.size()); ++pi) {
        const auto& p = pm.patches[sz(pi)];
        for (label i = 0; i < p.size; ++i) facePatch[sz(p.start + i - nInternal)] = pi;
    }
    const auto patchOf = [&](label f) { return facePatch[sz(f - nInternal)]; };
    const auto isEmptyPatch = [&](label pi) { return pm.patches[sz(pi)].type == "empty"; };
    label nSerialPatches = 0;
    for (const auto& p : pm.patches)
        if (p.type != "processor" && p.type != "processorCyclic") ++nSerialPatches;

    // faceFaces: the boundary faces (not on empty patches) sharing an edge
    // with a boundary face, by the face's edges in order.
    std::map<std::pair<label, label>, std::vector<label>> edgeBoundaryFaces;
    for (label f = nInternal; f < nFaces; ++f) {
        const label n = pm.faceSize(f);
        const label* v = pm.face(f);
        for (label k = 0; k < n; ++k) {
            const auto e = std::minmax(v[k], v[(k + 1) % n]);
            edgeBoundaryFaces[{e.first, e.second}].push_back(f);
        }
    }
    const auto faceFaces = [&](label f) {
        std::vector<label> out;
        if (f < nInternal) return out;
        const label n = pm.faceSize(f);
        const label* v = pm.face(f);
        for (label k = 0; k < n; ++k) {
            const auto e = std::minmax(v[k], v[(k + 1) % n]);
            for (label g : edgeBoundaryFaces[{e.first, e.second}])
                if (g != f && !isEmptyPatch(patchOf(g))) out.push_back(g);
        }
        return out;
    };

    IsoSurface surf;
    surf.cuttingFaces.assign(sz(nFaces), {});
    // meshFaceToChangedFace, and the origins of the distance wave (the
    // point of each cut face's plane nearest to it on the cutting face of
    // a cut cell, the nearest such when several cut cells share it).
    std::map<label, label> visited;
    std::vector<TopOSeed> seedList;
    IsoCutter cutter(pm, geo, pointY);
    IsoFaceCut fcut;
    for (label c = 0; c < nCells; ++c) {
        if (cutter.cutCell(cellFaces[sz(c)], isoValue) != 0) continue;
        const Vec3 cuttingCf = cutter.faceCentre();
        Vec3 cuttingNf = cutter.faceArea();
        {
            const scalar mn = mag(cuttingNf);
            cuttingNf = mn < kRootVSmall ? Vec3{} : cuttingNf / mn;
        }
        std::vector<label> cellCutFaces;
        for (label f : cellFaces[sz(c)]) {
            if (cutter.cutFace(f, isoValue, fcut) != 0) continue;
            const Vec3& Cf = geo.faceCentres[sz(f)];
            const scalar dn = dot(Cf - cuttingCf, cuttingNf);
            const scalar distSqr = dn * dn;
            const Vec3 lsPoint = Cf + dot(cuttingCf - Cf, cuttingNf) * cuttingNf;
            cellCutFaces.push_back(f);
            if (const auto it = visited.find(f); it != visited.end()) {
                TopOSeed& sd = seedList[sz(it->second)];
                if (distSqr < sd.distSqr) {
                    sd.origin = lsPoint;
                    sd.distSqr = distSqr;
                }
                continue;
            }
            // addCutBoundaryFaceToIsoline.
            bool added = false;
            if (f >= nInternal) {
                const label pi = patchOf(f);
                const std::string& type = pm.patches[sz(pi)].type;
                if (!isCoupledType(type) && type != "empty" && surf.add(fcut.sub, pi, faceFaces(f))) {
                    surf.cuttingFaces[sz(f)].push_back(static_cast<label>(surf.faces.size()) - 1);
                    added = true;
                }
            }
            if (f < nInternal || added) {
                visited[f] = static_cast<label>(seedList.size());
                seedList.push_back({f, lsPoint, distSqr});
            }
        }
        if (surf.add(cutter.facePoints(), nSerialPatches, cellCutFaces))
            for (label f : cellCutFaces) surf.cuttingFaces[sz(f)].push_back(static_cast<label>(surf.faces.size()) - 1);
    }
    // addBoundaryFacesToIsoline: boundary faces with every point in the fluid.
    for (label pi = 0; pi < static_cast<label>(pm.patches.size()); ++pi) {
        const auto& p = pm.patches[sz(pi)];
        if (p.type == "empty" || isCoupledType(p.type)) continue;
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i;
            const label n = pm.faceSize(f);
            const label* v = pm.face(f);
            bool fluid = true;
            for (label k = 0; k < n; ++k) fluid = fluid && pointY[sz(v[k])] >= isoValue;
            if (!fluid || visited.count(f)) continue;
            // Wall faces of the domain in the fluid: distance origins too.
            if (isWallPatchType(p.type)) {
                visited[f] = static_cast<label>(seedList.size());
                seedList.push_back({f, geo.faceCentres[sz(f)], scalar(0)});
            }
            std::vector<Vec3> fp;
            for (label k = 0; k < n; ++k) fp.push_back(pm.points[sz(v[k])]);
            if (surf.add(fp, pi, faceFaces(f)))
                surf.cuttingFaces[sz(f)].push_back(static_cast<label>(surf.faces.size()) - 1);
        }
    }

    if (seeds) *seeds = std::move(seedList);

    // writeSurfaceFiles.
    const std::string dir = case_.dataDir() + "/optimisation/topOIsoSurfaces";
    std::filesystem::create_directories(dir);
    const std::string base = dir + "/topOIsoSurface" + time_->timeName();
    {
        std::ofstream os(base + ".vtp", std::ios::binary);
        os << "<?xml version='1.0'?>\n<!-- surface -->\n"
           << "<VTKFile type='PolyData' version='0.1' byte_order='LittleEndian' header_type='UInt64'>\n"
           << "  <PolyData>\n"
           << "    <Piece NumberOfPoints='" << surf.points.size() << "' NumberOfPolys='" << surf.faces.size() << "'>\n";
        functionObjects::vtkxml::writePoints(os, surf.points, false, 0);
        std::vector<std::int32_t> conn, offsets;
        for (const auto& f : surf.faces) {
            for (label q : f) conn.push_back(static_cast<std::int32_t>(q));
            offsets.push_back(static_cast<std::int32_t>(conn.size()));
        }
        os << "      <Polys>\n";
        functionObjects::vtkxml::openArray(os, "Int32", "connectivity", 1, false);
        functionObjects::vtkxml::writeData(os, conn, false, 0, sizeof(std::int32_t));
        os << "        </DataArray>\n";
        functionObjects::vtkxml::openArray(os, "Int32", "offsets", 1, false);
        functionObjects::vtkxml::writeData(os, offsets, false, 0);
        os << "        </DataArray>\n      </Polys>\n      <CellData>\n";
        functionObjects::vtkxml::openArray(os, "Int32", "zoneIds", 1, false);
        functionObjects::vtkxml::writeData(os, surf.zones, false, 0);
        os << "        </DataArray>\n      </CellData>\n    </Piece>\n  </PolyData>\n</VTKFile>\n";
    }
    {
        // Faces ordered by zone id (the faces' patch index, the iso-surface
        // last); the solids are the non-coupled, non-empty patches in turn.
        const std::size_t nz = sz(nSerialPatches + 1);
        std::vector<label> zoneSizes(nz, 0), zoneStart(nz, 0);
        for (std::int32_t z : surf.zones) ++zoneSizes[sz(z)];
        for (std::size_t z = 1; z < nz; ++z) zoneStart[z] = zoneStart[z - 1] + zoneSizes[z - 1];
        std::vector<label> faceMap(surf.faces.size(), -1), passed(nz, 0);
        for (std::size_t f = 0; f < surf.faces.size(); ++f) {
            const std::size_t z = sz(surf.zones[f]);
            faceMap[sz(zoneStart[z] + passed[z]++)] = static_cast<label>(f);
        }
        std::vector<std::string> names;
        for (const auto& p : pm.patches)
            if (!isCoupledType(p.type) && p.type != "empty") names.push_back(p.name);
        names.push_back("topOPatch");
        std::ofstream os(base + ".stl");
        os.precision(static_cast<std::streamsize>(case_.control().writeOptions().precision));
        std::size_t faceIndex = 0;
        for (std::size_t zi = 0; zi < names.size(); ++zi) {
            os << "solid " << names[zi] << '\n';
            // The iso-surface zone takes the size of zone id nSerialPatches, the
            // patch zones those of ids 0, 1, ... in turn (as v2412).
            const label zoneSize = zi + 1 == names.size() ? zoneSizes[sz(nSerialPatches)] : zoneSizes[zi];
            for (label k = 0; k < zoneSize && faceIndex < faceMap.size(); ++k, ++faceIndex) {
                const auto& f = surf.faces[sz(faceMap[faceIndex])];
                const auto P = [&](std::size_t i) { return surf.points[sz(f[i])]; };
                Vec3 nrm = scalar(0.5) * cross(P(1) - P(0), P(2) - P(0));
                const scalar m = mag(nrm);
                nrm = m < kRootVSmall ? Vec3{} : nrm / m;
                for (std::size_t q = 1; q + 1 < f.size(); ++q) writeStlTriangle(os, nrm, P(0), P(q), P(q + 1));
            }
            os << "endsolid " << names[zi] << '\n';
        }
    }
}

std::vector<scalar> AdjointOptimisationSolver::topOSeedWave(const std::vector<TopOSeed>& seeds) const {
    const PolyMesh& pm = *polyMesh_;
    const MeshGeometry geo = computeGeometry(pm);
    const label nC = pm.nCells, nF = pm.nFaces(), nIn = pm.nInternalFaces();
    // wallPoint: origin and squared distance (invalid below -SMALL).
    struct Info {
        Vec3 origin{};
        scalar distSqr = -kGreatIso;
        bool valid() const { return distSqr > -kSmall; }
        bool same(const Info& o) const {
            return valid() == o.valid() && origin.x == o.origin.x && origin.y == o.origin.y && origin.z == o.origin.z;
        }
        // wallPoint::update with FaceCellWave's propagation tolerance 0.01.
        bool update(const Vec3& pt, const Info& w2) {
            const scalar dist2 = magSqr(pt - w2.origin);
            if (valid()) {
                const scalar diff = distSqr - dist2;
                if (diff < 0) return false;
                if (diff < kSmall || (distSqr > kSmall && diff / distSqr < scalar(0.01))) return false;
            }
            distSqr = dist2;
            origin = w2.origin;
            return true;
        }
    };
    std::vector<std::vector<label>> cellFaces(sz(nC));
    for (label f = 0; f < nF; ++f) cellFaces[sz(pm.owner[sz(f)])].push_back(f);
    for (label f = 0; f < nIn; ++f) cellFaces[sz(pm.neighbour[sz(f)])].push_back(f);
    std::vector<Info> faceInfo(sz(nF)), cellInfo(sz(nC));
    std::vector<char> faceChanged(sz(nF), 0), cellChanged(sz(nC), 0);
    std::vector<label> changedFaces, changedCells;
    for (const TopOSeed& s : seeds) {
        faceInfo[sz(s.face)].origin = s.origin;
        faceInfo[sz(s.face)].distSqr = s.distSqr;
        if (!faceChanged[sz(s.face)]) {
            faceChanged[sz(s.face)] = 1;
            changedFaces.push_back(s.face);
        }
    }
    for (label iter = 0; iter <= nC; ++iter) {
        for (label f : changedFaces) {
            const Info& info = faceInfo[sz(f)];
            const label cs[2] = {pm.owner[sz(f)], f < nIn ? pm.neighbour[sz(f)] : label(-1)};
            for (label c : cs) {
                if (c < 0 || cellInfo[sz(c)].same(info)) continue;
                if (cellInfo[sz(c)].update(geo.cellCentres[sz(c)], info) && !cellChanged[sz(c)]) {
                    cellChanged[sz(c)] = 1;
                    changedCells.push_back(c);
                }
            }
            faceChanged[sz(f)] = 0;
        }
        changedFaces.clear();
        if (changedCells.empty()) break;
        for (label c : changedCells) {
            const Info& info = cellInfo[sz(c)];
            for (label f : cellFaces[sz(c)]) {
                if (faceInfo[sz(f)].same(info)) continue;
                if (faceInfo[sz(f)].update(geo.faceCentres[sz(f)], info) && !faceChanged[sz(f)]) {
                    faceChanged[sz(f)] = 1;
                    changedFaces.push_back(f);
                }
            }
            cellChanged[sz(c)] = 0;
        }
        changedCells.clear();
        if (changedFaces.empty()) break;
    }
    std::vector<scalar> d(sz(nC));
    for (label c = 0; c < nC; ++c) d[sz(c)] = cellInfo[sz(c)].valid() ? cellInfo[sz(c)].distSqr : scalar(-1);
    return d;
}

}  // namespace vela::solvers
