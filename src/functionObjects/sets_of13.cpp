// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// sets in OpenFOAM 13's form (foamPostProcess and Foundation cases): the
// sample points are found by tracking a particle along the line through
// the tetrahedral decomposition of the cells, as OpenFOAM 13's
// sampledSetParticle does, and every set is written to one raw file
// postProcessing/<name>/<time>/<set>.xy with a header line.
// Written from OpenFOAM 13's documented behaviour (tracking, sampledSet,
// setWriter); no OpenFOAM code is copied.
//  - lineUniform: nPoints points evenly along start-end; a particle starts
//    at the first point found in a cell and is tracked from point to point,
//    storing each one it reaches; it stops at walls, symmetry, wedge and
//    cyclic patches, and is lost on other patches (a new segment starts at
//    the next point found in a cell). Distance: |x - start|.
//  - lineFace / lineCell / lineCellFace: candidate points (start, end and
//    the midpoints between pairs of boundary intersections of the line, in
//    that order); from each candidate a particle is tracked back to start
//    and on to end, storing the face crossings (lineFace), the midpoints
//    between consecutive crossings (lineCell) or both; candidates on a
//    tracked segment are dropped.
//  - interpolationScheme cell (the cell's value) or cellPoint (linear on
//    the tet holding the point, or on the face triangle for points on a
//    face).
//  - The tracking reproduces OpenFOAM 13's arithmetic (tolerances small =
//    DBL_EPSILON, vSmall = DBL_MIN, tet base points with minTetQuality =
//    small^2), so the printed positions keep its round-off.

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <tuple>
#include <unordered_map>

#include "cell_point_face.hpp"
#include "point_interpolation.hpp"
#include "types.hpp"
#include "vela/functionObjects/tet_base_points13.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/lagrangian/random13.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/lagrangian/tracking.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/parallel/shared_points.hpp"

namespace vela::functionObjects {

namespace fs = std::filesystem;
namespace lg = vela::lagrangian;

namespace {

const double kSmall = DBL_EPSILON;
const double kVSmall = DBL_MIN;
const double kRootSmall = std::sqrt(DBL_EPSILON);
const double kRootVSmall = std::sqrt(DBL_MIN);
const double kVGreat = DBL_MAX / 10;
const double kGreat = 1.0 / DBL_EPSILON;
constexpr label kMaxTracksBehind = 48;

[[noreturn]] void refuse(const std::string& msg) { io::refuse("sets", msg); }

// ---------------------------------------------------------------- tets

double tetQuality13(const Vec3& a0, const Vec3& b0, const Vec3& c0, const Vec3& d0) {
    const Vec3 a = b0 - a0, b = c0 - a0, c = d0 - a0;
    const Vec3 ba = lg::crossOF(b, a), ca = lg::crossOF(c, a);
    const double lambda = lg::dotOF(c, c) - lg::dotOF(a, c);
    const double mu = lg::dotOF(b, b) - lg::dotOF(a, b);
    const Vec3 num = static_cast<scalar>(lambda) * ba - static_cast<scalar>(mu) * ca;
    const double denom = lg::dotOF(c, ba);
    double r;
    if (std::abs(denom) < kRootVSmall) {
        r = std::sqrt(3.0) * kGreat;
    } else {
        const Vec3 v = (a + num / static_cast<scalar>(denom)) / scalar(2);
        r = std::sqrt(lg::dotOF(v, v));
    }
    const double mag = (1.0 / 6.0) * lg::dotOF(lg::crossOF(b0 - a0, c0 - a0), d0 - a0);
    const double rr = std::min(r, kGreat);
    return mag / ((8.0 / 27.0) * std::sqrt(3.0) * (rr * rr * rr) + kRootVSmall);
}

double minQuality13(const PolyMesh& m, const Vec3& cC, label fI, bool isOwner, label base) {
    const label* f = m.face(fI);
    const label n = m.faceSize(fI);
    const Vec3& bp = m.points[static_cast<std::size_t>(f[base])];
    double q = kVGreat;
    for (label t = 1; t < n - 1; ++t) {
        const label fp = (t + base) % n;
        const label op = fp == n - 1 ? 0 : fp + 1;
        const label pa = isOwner ? f[fp] : f[op];
        const label pb = isOwner ? f[op] : f[fp];
        const double tq =
            tetQuality13(cC, bp, m.points[static_cast<std::size_t>(pa)], m.points[static_cast<std::size_t>(pb)]);
        if (tq < q) q = tq;
    }
    return q;
}

// polyMeshTetDecomposition::findFaceBasePts (OpenFOAM 13 tolerance).
std::vector<label> tetBasePts13(const PolyMesh& m, const MeshGeometry& g) {
    const double tol = kSmall * kSmall;
    const label nf = m.nFaces(), ni = m.nInternalFaces();
    std::vector<label> out(static_cast<std::size_t>(nf), -1);
    for (label f = 0; f < nf; ++f) {
        const Vec3& oC = g.cellCentres[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])];
        for (label b = 0; b < m.faceSize(f); ++b) {
            double q = minQuality13(m, oC, f, true, b);
            if (f < ni) {
                const Vec3& nC = g.cellCentres[static_cast<std::size_t>(m.neighbour[static_cast<std::size_t>(f)])];
                q = std::min(q, minQuality13(m, nC, f, false, b));
            }
            if (q > tol) {
                out[static_cast<std::size_t>(f)] = b;
                break;
            }
        }
    }
    return out;
}

// ---------------------------------------------------------------- tracking

// A particle (OpenFOAM 13's particle): barycentric coordinates in the tet
// (cell, tet face, face triangle), the face it is on, the step fractions.
struct Particle {
    lg::TrackState s;  // y, cell, tetFace, tetPt; s.face: on-face flag
    double stepFraction = 1, behind = 0;
    label nBehind = 0;
};

// tracking::toStationaryTri: returns the tet face hit (-1: none) and the
// fraction of the displacement not done.
std::pair<int, double> toTri(const lg::TrackMeshView& m, Particle& p, const Vec3& x1, double fraction) {
    const lg::Bary y0 = p.s.y;
    Vec3 A, B, C, D;
    lg::tetGeometry(m, p.s, A, B, C, D);
    const Vec3 ab = B - A, ac = C - A, ad = D - A, bc = C - B, bd = D - B;
    const double detA = lg::dotOF(ab, lg::crossOF(ac, ad));
    const Vec3 T[4] = {lg::crossOF(bd, bc), lg::crossOF(ac, ad), lg::crossOF(ad, ab), lg::crossOF(ab, ac)};
    double Tx1[4];
    for (int i = 0; i < 4; ++i) Tx1[i] = lg::dotOF(x1, T[i]);
    int iH = -1;
    double muH = detA > kVSmall ? 1 / detA : kVGreat;
    for (int i = 0; i < 4; ++i) {
        if (Tx1[i] < -kVSmall && Tx1[i] < -std::abs(detA) * kSmall) {
            const double mu = -y0[i] / Tx1[i];
            if (0 <= mu && mu < muH) {
                iH = i;
                muH = mu;
            }
        }
    }
    if (iH == -1 && muH == kVGreat) {
        p.stepFraction += fraction;
        return {-1, 0.0};
    }
    double yH[4];
    for (int i = 0; i < 4; ++i) yH[i] = y0[i] + muH * Tx1[i];
    for (int i = 0; i < 4; ++i) yH[i] = i == iH ? 0.0 : std::max(0.0, yH[i]);
    if (iH == -1) {
        double s = yH[0];
        s += yH[1];
        s += yH[2];
        s += yH[3];
        for (double& v : yH) v /= s;
    }
    for (int i = 0; i < 4; ++i) p.s.y.set(i, static_cast<scalar>(yH[i]));
    p.stepFraction += fraction * muH * detA;
    if (muH * detA < kSmall || p.nBehind > 0) {
        p.behind += (fraction != 0 ? fraction : 1.0) * muH * detA;
        if (p.behind > kRootSmall) {
            p.behind = 0;
            p.nBehind = 0;
        } else {
            ++p.nBehind;
        }
    }
    return {iH, iH != -1 ? 1 - muH * detA : 0.0};
}

// tracking::toFace: (on a face, fraction not done). A track stuck behind
// the step (48 tracks short of a root-small fraction) is refused, or, with
// stuckLog, OpenFOAM 13's warning is written there and the step is taken as
// done in the current tet.
std::pair<bool, double> toFace(const lg::TrackMeshView& m, Particle& p, const Vec3& disp, double fraction,
                               std::ostream* stuckLog = nullptr) {
    double f = 1;
    while (p.nBehind < kMaxTracksBehind) {
        const auto [tetTri, g] = toTri(m, p, static_cast<scalar>(f) * disp, f * fraction);
        f *= g;
        if (tetTri == -1) return {false, 0.0};
        if (tetTri == 0) return {true, f};
        if (!lg::changeTet(m, p.s, tetTri)) refuse("particle tracking found a broken mesh topology");
    }
    if (!stuckLog) refuse("particle tracking along a set stalled (OpenFOAM 13 warns and abandons the track)");
    const Vec3 x = lg::position(m, p.s);
    *stuckLog << io::foamWarningHead() << "\n    Track got stuck at (" << x.x << ' ' << x.y << ' ' << x.z << ")\n";
    p.stepFraction += f * fraction;
    p.behind = 0;
    p.nBehind = 0;
    return {false, 0.0};
}

// particle::trackToFace: sets the on-face label.
double trackToFace(const lg::TrackMeshView& m, Particle& p, const Vec3& disp, double fraction,
                   std::ostream* stuckLog = nullptr) {
    const auto [on, f] = toFace(m, p, disp, fraction, stuckLog);
    p.s.face = on ? p.s.tetFace : -1;
    return f;
}

std::pair<bool, double> toBoundary(const lg::TrackMeshView& m, Particle& p, const Vec3& disp, double fraction) {
    double f = 1;
    while (true) {
        const auto [on, g] = toFace(m, p, static_cast<scalar>(f) * disp, f * fraction);
        f *= g;
        if (on && p.s.tetFace < m.nInternalFaces) {
            lg::changeCell(m, p.s);
        } else {
            return {on, on ? f : 0.0};
        }
    }
}

// tracking::locate from the cell centre; false if a boundary was hit.
bool locate(const lg::TrackMeshView& m, const lg::TrackMesh& tm, Particle& p, const Vec3& x, label cell) {
    p.s.cell = cell;
    const Vec3 disp = x - m.cellCentres[cell];
    double minF = kVGreat;
    label minFace = -1, minTri = -1;
    const auto& co = tm.cellOffsets();
    const auto& cf = tm.cellFaces();
    for (label k = co[static_cast<std::size_t>(cell)]; k < co[static_cast<std::size_t>(cell) + 1]; ++k) {
        const label face = cf[static_cast<std::size_t>(k)];
        const label n = m.faceOffsets[face + 1] - m.faceOffsets[face];
        for (label t = 1; t < n - 1; ++t) {
            Particle q = p;
            q.s.y = lg::Bary{1, 0, 0, 0};
            q.s.tetFace = face;
            q.s.tetPt = t;
            q.behind = 0;
            q.nBehind = 0;
            const auto [tetTri, g] = toTri(m, q, disp, 0);
            if (tetTri == -1) {
                p.s.y = q.s.y;
                p.s.tetFace = face;
                p.s.tetPt = t;
                return true;
            }
            if (g < minF) {
                minF = g;
                minFace = face;
                minTri = t;
            }
        }
    }
    Particle q = p;
    q.s.y = lg::Bary{1, 0, 0, 0};
    q.s.tetFace = minFace;
    q.s.tetPt = minTri;
    q.behind = 0;
    q.nBehind = 0;
    const auto [onB, g] = toBoundary(m, q, disp, 0);
    (void)g;
    p.s.y = q.s.y;
    p.s.cell = q.s.cell;
    p.s.tetFace = q.s.tetFace;
    p.s.tetPt = q.s.tetPt;
    return !onB;
}

Particle makeParticle(const lg::TrackMeshView& m, const lg::TrackMesh& tm, const Vec3& x, label cell) {
    Particle p;
    locate(m, tm, p, x, cell);
    return p;
}

// ---------------------------------------------------------------- mesh

// The sampling mesh: tracking view, geometry, cell bounding boxes.
struct SampleMesh {
    const PolyMesh& mesh;
    MeshGeometry geo;
    std::vector<label> tetBase;
    std::unique_ptr<lg::TrackMesh> tm;
    lg::TrackMeshView v;
    std::vector<Vec3> bbMin, bbMax;
    std::vector<int> patchKind;  // per boundary face: 0 basic, 1 stop, 2 processor (sent on)
    // A decomposed run's processor part (streamlines): the cells this
    // processor tracks in (null: all); a particle reaching another cell goes
    // on to that cell's processor. symmetryNormal: per patch, the whole
    // symmetryPlane patch's normal (empty: from the faces here).
    const std::vector<char>* own = nullptr;
    std::vector<Vec3> symmetryNormal;

    // procMode: 0 refuses processor patches; 1 ends a track at them (a
    // decomposed run's local part of a line, the caller combining the
    // processors' parts); 2 carries particles across them (the sets'
    // decomposed tracking).
    explicit SampleMesh(const PolyMesh& pm, int procMode = 0) : mesh(pm), geo(computeGeometry(pm)) {
        tetBase = tetBasePts13(pm, geo);
        tm = std::make_unique<lg::TrackMesh>(pm, geo, &tetBase);
        v = tm->hostView();
        const label nc = pm.nCells;
        bbMin.assign(static_cast<std::size_t>(nc), Vec3(1e300, 1e300, 1e300));
        bbMax.assign(static_cast<std::size_t>(nc), Vec3(-1e300, -1e300, -1e300));
        const auto& co = tm->cellOffsets();
        const auto& cf = tm->cellFaces();
        for (label c = 0; c < nc; ++c) {
            for (label k = co[static_cast<std::size_t>(c)]; k < co[static_cast<std::size_t>(c) + 1]; ++k) {
                const label f = cf[static_cast<std::size_t>(k)];
                for (label i = 0; i < pm.faceSize(f); ++i) {
                    const Vec3& x = pm.points[static_cast<std::size_t>(pm.face(f)[i])];
                    Vec3& lo = bbMin[static_cast<std::size_t>(c)];
                    Vec3& hi = bbMax[static_cast<std::size_t>(c)];
                    lo = Vec3(std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z));
                    hi = Vec3(std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z));
                }
            }
        }
        patchKind.assign(static_cast<std::size_t>(pm.nFaces() - pm.nInternalFaces()), 0);
        for (const Patch& p : pm.patches) {
            const std::string& t = p.type;
            int kind = 0;
            if (t == "wall" || t == "mappedWall" || t == "wedge" || t == "symmetryPlane" || t == "symmetry" ||
                t == "cyclic" || t == "cyclicSlip") {
                kind = 1;
            } else if (t == "processor" && procMode == 1) {
                kind = 0;
            } else if (t == "processor" && procMode == 2) {
                kind = 2;
            } else if (t == "processor" || t == "processorCyclic" || t.rfind("nonConformal", 0) == 0) {
                if (p.size > 0) refuse("sets crossing " + t + " patches are not implemented");
            }
            for (label k = 0; k < p.size; ++k)
                patchKind[static_cast<std::size_t>(p.start + k - pm.nInternalFaces())] = kind;
        }
    }

    Vec3 position(const Particle& p) const { return lg::position(v, p.s); }

    // tetrahedron::inside (OpenFOAM 13 tolerance).
    static bool insideTet(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d, const Vec3& x) {
        auto area = [](const Vec3& p, const Vec3& q, const Vec3& r) { return scalar(0.5) * lg::crossOF(q - p, r - p); };
        auto out = [&](Vec3 n, const Vec3& base) {
            const double mg = std::sqrt(lg::dotOF(n, n)) + kVSmall;
            n /= static_cast<scalar>(mg);
            return lg::dotOF(x - base, n) > kSmall;
        };
        if (out(area(b, c, d), b)) return false;
        if (out(area(a, d, c), c)) return false;
        if (out(area(a, b, d), b)) return false;
        if (out(area(a, c, b), b)) return false;
        return true;
    }

    // meshSearch::findCell (tets): the lowest cell whose tets hold x.
    label findCell(const Vec3& x) const {
        const auto& co = tm->cellOffsets();
        const auto& cf = tm->cellFaces();
        for (label c = 0; c < mesh.nCells; ++c) {
            if (own && !(*own)[static_cast<std::size_t>(c)]) continue;
            const Vec3& lo = bbMin[static_cast<std::size_t>(c)];
            const Vec3& hi = bbMax[static_cast<std::size_t>(c)];
            const scalar e = scalar(1e-9) * std::max({hi.x - lo.x, hi.y - lo.y, hi.z - lo.z, scalar(1e-300)});
            if (x.x < lo.x - e || x.y < lo.y - e || x.z < lo.z - e || x.x > hi.x + e || x.y > hi.y + e ||
                x.z > hi.z + e)
                continue;
            for (label k = co[static_cast<std::size_t>(c)]; k < co[static_cast<std::size_t>(c) + 1]; ++k) {
                const label f = cf[static_cast<std::size_t>(k)];
                const label n = mesh.faceSize(f);
                for (label t = 1; t < n - 1; ++t) {
                    label tri[3];
                    lg::faceTriIs(v, c, f, t, tri);
                    if (insideTet(v.cellCentres[c], v.points[tri[0]], v.points[tri[1]], v.points[tri[2]], x)) return c;
                }
            }
        }
        return -1;
    }

    // Boundary faces the segment s-e crosses, nearest first, as
    // meshBoundarySearch::intersections (a face next to a hit face, facing
    // the same way along the line, is the same crossing).
    std::vector<std::pair<Vec3, label>> boundaryHits(const Vec3& s, const Vec3& e) const {
        const Vec3 d = e - s;
        struct H {
            double t;
            label f;
            Vec3 x;
        };
        std::vector<H> hits;
        for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f) {
            const Vec3 Sf = geo.faceAreas[static_cast<std::size_t>(f)];
            const Vec3 Cf = geo.faceCentres[static_cast<std::size_t>(f)];
            const double denom = lg::dotOF(d, Sf);
            if (std::abs(denom) <= 1e-15 * mag(d) * mag(Sf)) continue;
            const double t = lg::dotOF(Cf - s, Sf) / denom;
            if (t < -1e-12 || t > 1 + 1e-12) continue;
            const Vec3 x = s + static_cast<scalar>(t) * d;
            const label n = mesh.faceSize(f);
            const label* fv = mesh.face(f);
            const double tol = -1e-10 * lg::dotOF(Sf, Sf);
            bool in = false;
            for (label i = 0; i < n && !in; ++i) {
                const Vec3 a = mesh.points[static_cast<std::size_t>(fv[i])];
                const Vec3 b = mesh.points[static_cast<std::size_t>(fv[(i + 1) % n])];
                const double e1 = lg::dotOF(lg::crossOF(a - Cf, x - Cf), Sf);
                const double e2 = lg::dotOF(lg::crossOF(b - a, x - a), Sf);
                const double e3 = lg::dotOF(lg::crossOF(Cf - b, x - b), Sf);
                in = e1 >= tol && e2 >= tol && e3 >= tol;
            }
            if (in) hits.push_back({t, f, x});
        }
        std::sort(hits.begin(), hits.end(),
                  [](const H& a, const H& b) { return a.t < b.t || (a.t == b.t && a.f < b.f); });
        std::vector<std::pair<Vec3, label>> out;
        for (const H& h : hits) {
            bool skip = false;
            const double nd = lg::dotOF(geo.faceAreas[static_cast<std::size_t>(h.f)], d);
            for (const auto& [x, o] : out) {
                const double od = lg::dotOF(geo.faceAreas[static_cast<std::size_t>(o)], d);
                if (o == h.f) skip = true;
                if (!skip && nd * od > 0) {
                    for (label i = 0; i < mesh.faceSize(h.f) && !skip; ++i)
                        for (label j = 0; j < mesh.faceSize(o) && !skip; ++j)
                            skip = mesh.face(h.f)[i] == mesh.face(o)[j];
                }
                if (skip) break;
            }
            if (!skip) out.emplace_back(h.x, h.f);
        }
        return out;
    }
};

// ---------------------------------------------------------------- set particle

struct Samples {
    std::vector<Vec3> x;
    std::vector<double> dist;
    std::vector<label> seg, cell, face;
};

struct SetTrack {
    const SampleMesh& sm;
    const std::vector<Vec3>& set;
    bool storeSet, storeFaces, storeCells;
    Samples& out;
};

// sampledSetParticle state.
struct SetParticle {
    Particle p;
    std::size_t seti = 0;
    double setF = 1, distance = 0;
    bool havePosition0 = false;
    Vec3 position0{};
    bool keep = true;
    bool send = false;  // on a processor face: goes on to the neighbouring processor
};

void store(const SetTrack& td, const SetParticle& sp) {
    td.out.x.push_back(td.sm.position(sp.p));
    td.out.dist.push_back(sp.distance);
    td.out.cell.push_back(sp.p.s.cell);
    td.out.face.push_back(sp.p.s.face);
}

void storeCell(const SetTrack& td, SetParticle& sp) {
    const Vec3 x = td.sm.position(sp.p);
    if (sp.havePosition0) {
        td.out.x.push_back((x + sp.position0) / scalar(2));
        td.out.dist.push_back(sp.distance - mag(x - sp.position0) / 2);
        td.out.cell.push_back(sp.p.s.cell);
        td.out.face.push_back(-1);
    }
    sp.havePosition0 = true;
    sp.position0 = x;
}

// particle::hitFace for a set particle.
void hitFace(const SetTrack& td, SetParticle& sp) {
    const lg::TrackMeshView& m = td.sm.v;
    if (sp.p.s.face < 0) return;
    if (sp.p.s.face < m.nInternalFaces) {
        lg::changeCell(m, sp.p.s);
        if (td.sm.own && !(*td.sm.own)[static_cast<std::size_t>(sp.p.s.cell)]) sp.send = true;
        return;
    }
    const int kind = td.sm.patchKind[static_cast<std::size_t>(sp.p.s.face - m.nInternalFaces)];
    if (kind == 1) {
        sp.seti = static_cast<std::size_t>(-1);
    } else if (kind == 2) {
        sp.send = true;  // particle::hitProcessorPatch
    } else {
        sp.keep = false;
    }
}

void move(const SetTrack& td, SetParticle& sp) {
    const lg::TrackMeshView& m = td.sm.v;
    sp.send = false;
    while (sp.keep && !sp.send && sp.seti + 1 < td.set.size() && sp.seti != static_cast<std::size_t>(-1)) {
        const Vec3 s = td.set[sp.seti + 1] - td.set[sp.seti];
        const double magS = mag(s);
        double f = trackToFace(m, sp.p, static_cast<scalar>(sp.setF) * s, 0);
        sp.distance += (1 - f) * sp.setF * magS;
        sp.setF *= f;
        while (sp.p.s.face >= 0 && sp.p.s.face < m.nInternalFaces) {
            if (td.storeCells) storeCell(td, sp);
            if (td.storeFaces) store(td, sp);
            hitFace(td, sp);
            // A processor part: on into another processor's cell (its move
            // starts with this trackToFace).
            if (sp.send) return;
            f = trackToFace(m, sp.p, static_cast<scalar>(sp.setF) * s, 0);
            sp.distance += (1 - f) * sp.setF * magS;
            sp.setF *= f;
        }
        if (sp.p.s.face >= 0) {
            if (td.storeCells) storeCell(td, sp);
            if (td.storeFaces) store(td, sp);
            hitFace(td, sp);
        }
        if (sp.p.s.face >= m.nInternalFaces && sp.setF < kRootSmall) {
            if (td.storeSet) store(td, sp);
        }
        if (sp.p.s.face < 0) {
            if (td.storeSet) store(td, sp);
            ++sp.seti;
            sp.setF = 1;
        }
    }
}

// Cloud::move for the one particle of a set track: moved on the processor
// holding it, passed across processor patches (prepareForParallelTransfer:
// the face within its patch; correctAfterParallelTransfer: that face of the
// neighbour's patch, its owner cell, the tet point counted from the other
// end of the reversed face, reflected) until none is in transit. `have`:
// this processor holds the particle (before and after).
void cloudMove(const SetTrack& td, const std::vector<parallel::ProcessorPatch>& pp, SetParticle& sp, bool& have) {
    const PolyMesh& pm = td.sm.mesh;
    for (;;) {
        if (have) move(td, sp);
        std::vector<long long> nOut(pp.size(), 0), nIn(pp.size(), 0);
        if (have && sp.send) {
            std::size_t i = 0;
            while (i < pp.size() && !(sp.p.s.face >= pp[i].start && sp.p.s.face < pp[i].start + pp[i].size)) ++i;
            if (i == pp.size()) refuse("a set track reached a processor face of no processor patch");
            sp.p.s.face -= pp[i].start;
            nOut[i] = 1;
            have = false;
        }
        long long sent = 0;
        for (long long c : nOut) sent += c;
        if (!parallel::any(sent > 0)) return;
        constexpr int kTag = 7531;
        {
            parallel::Exchange ex;
            for (std::size_t i = 0; i < pp.size(); ++i)
                ex.receive(pp[i].neighbProcNo, kTag, &nIn[i], sizeof(long long));
            for (std::size_t i = 0; i < pp.size(); ++i) ex.send(pp[i].neighbProcNo, kTag, &nOut[i], sizeof(long long));
            ex.waitAll();
        }
        std::vector<SetParticle> in(pp.size());
        const SetParticle out = sp;
        {
            parallel::Exchange ex;
            for (std::size_t i = 0; i < pp.size(); ++i)
                if (nIn[i] > 0) ex.receive(pp[i].neighbProcNo, kTag + 1, &in[i], sizeof(SetParticle));
            for (std::size_t i = 0; i < pp.size(); ++i)
                if (nOut[i] > 0) ex.send(pp[i].neighbProcNo, kTag + 1, &out, sizeof(SetParticle));
            ex.waitAll();
        }
        for (std::size_t i = 0; i < pp.size(); ++i) {
            if (nIn[i] == 0) continue;
            sp = in[i];
            lg::TrackState& st = sp.p.s;
            const label face = pp[i].start + st.face;
            st.face = face;
            st.tetFace = face;
            st.cell = pm.owner[static_cast<std::size_t>(face)];
            st.tetPt = pm.faceSize(face) - 1 - st.tetPt;
            lg::reflect(st);
            have = true;
        }
    }
}

// points::calcSamples (ordered): track from point to point. Decomposed (pp:
// the processor patches): the lowest processor holding a point starts the
// track, which is carried across processors; each processor keeps the
// samples it made, and the next point follows the global sample count.
void pointSamples(const SampleMesh& sm, const std::vector<Vec3>& pts, Samples& out,
                  const std::vector<parallel::ProcessorPatch>& pp, bool par) {
    const int me = par ? parallel::myRank() : 0;
    label segi = 0;
    std::size_t pointi = 0, pointi0 = static_cast<std::size_t>(-1);
    long long samplei = 0;
    double distance = 0;
    while (pointi < pts.size()) {
        if (pointi0 != static_cast<std::size_t>(-1)) {
            for (std::size_t j = pointi0; j < pointi; ++j) distance += mag(pts[j + 1] - pts[j]);
        }
        pointi0 = pointi;
        const label myCell = sm.findCell(pts[pointi]);
        int owner = myCell == -1 ? std::numeric_limits<int>::max() : me;
        if (par)
            for (long long o : parallel::allGather(static_cast<long long>(owner)))
                owner = std::min(owner, static_cast<int>(o));
        if (owner == std::numeric_limits<int>::max()) {
            ++pointi;
            continue;
        }
        SetTrack td{sm, pts, true, false, false, out};
        SetParticle sp;
        bool have = owner == me;
        if (have) {
            sp.p = makeParticle(sm.v, *sm.tm, pts[pointi], myCell);
            sp.seti = pointi;
            sp.setF = 1;
            sp.distance = distance;
            store(td, sp);
        }
        if (par)
            cloudMove(td, pp, sp, have);
        else
            move(td, sp);
        out.seg.resize(out.x.size(), segi);
        ++segi;
        const long long samplei0 = samplei;
        samplei = par ? parallel::sum(static_cast<long long>(out.x.size())) : static_cast<long long>(out.x.size());
        pointi += static_cast<std::size_t>(samplei - samplei0);
    }
}

// lineFace::calcSamples. Decomposed (pp: the processor patches): the
// candidates of every processor in processor order, each track carried
// across processors, the samples kept by the processor that made them.
void lineSamples(const SampleMesh& sm, const Vec3& start, const Vec3& end, bool storeFaces, bool storeCells,
                 Samples& out, const std::vector<parallel::ProcessorPatch>& pp = {}) {
    const bool par = parallel::nRanks() > 1;
    const int me = par ? parallel::myRank() : 0, nProcs = par ? parallel::nRanks() : 1;
    std::vector<label> myCells;
    std::vector<double> myTs;
    const double len = mag(end - start);
    {
        const label c0 = sm.findCell(start);
        if (c0 != -1) {
            myCells.push_back(c0);
            myTs.push_back(0);
        }
        const label c1 = sm.findCell(end);
        if (c1 != -1) {
            myCells.push_back(c1);
            myTs.push_back(1);
        }
        const auto hits = sm.boundaryHits(start, end);
        for (std::size_t i = 0; i < hits.size(); ++i) {
            for (std::size_t j = i + 1; j < hits.size(); ++j) {
                const Vec3 mid = (hits[i].first + hits[j].first) / scalar(2);
                const label c = sm.findCell(mid);
                const double t = mag(mid - start) / len;
                if (c != -1) {
                    myCells.push_back(c);
                    myTs.push_back(t);
                }
            }
        }
    }
    // Pstream::gatherList + scatterList: every processor's candidates.
    std::vector<std::vector<label>> candCells(static_cast<std::size_t>(nProcs));
    std::vector<std::vector<double>> candTs(static_cast<std::size_t>(nProcs));
    if (par) {
        std::vector<int> counts;
        const std::vector<label> allCells = parallel::allGathervOf(myCells, &counts);
        const std::vector<double> allTs = parallel::allGathervOf(myTs);
        std::size_t k = 0;
        for (int q = 0; q < nProcs; ++q) {
            const std::size_t n = static_cast<std::size_t>(counts[static_cast<std::size_t>(q)]);
            for (std::size_t i = 0; i < n; ++i, ++k) {
                candCells[static_cast<std::size_t>(q)].push_back(allCells[k]);
                candTs[static_cast<std::size_t>(q)].push_back(allTs[k]);
            }
        }
    } else {
        candCells[0] = myCells;
        candTs[0] = myTs;
    }
    const std::vector<Vec3> startEnd{start, end}, endStart{end, start};
    label segi = 0;
    for (int proci = 0; proci < nProcs; ++proci) {
        for (std::size_t k = 0; k < candCells[static_cast<std::size_t>(proci)].size(); ++k) {
            const label cell = candCells[static_cast<std::size_t>(proci)][k];
            if (cell == -1) continue;
            const double t = candTs[static_cast<std::size_t>(proci)][k];
            const Vec3 p = static_cast<scalar>(1 - t) * start + static_cast<scalar>(t) * end;
            double segT[2];
            for (int i = 0; i < 2; ++i) {
                Samples half;
                SetTrack td{sm, i == 0 ? endStart : startEnd, false, storeFaces, storeCells, half};
                SetParticle sp;
                bool have = proci == me;
                if (have) {
                    sp.p = makeParticle(sm.v, *sm.tm, p, cell);
                    sp.seti = 0;
                    sp.setF = i == 0 ? t : 1 - t;
                    sp.distance = 0;
                }
                cloudMove(td, pp, sp, have);
                // (sampledSetParticle::move returns true: a particle that hit
                // a patch ends its track but stays in the cloud, so the segment
                // ends where it stopped.)
                if (par) {
                    const scalar mine =
                        have ? static_cast<scalar>(mag(sm.position(sp.p) - start) / len)
                             : (i == 0 ? std::numeric_limits<scalar>::max() : -std::numeric_limits<scalar>::max());
                    segT[i] = i == 0 ? parallel::min(mine) : parallel::max(mine);
                } else {
                    segT[i] = mag(sm.position(sp.p) - start) / len;
                }
                if (i == 0) {
                    std::reverse(half.x.begin(), half.x.end());
                    std::reverse(half.cell.begin(), half.cell.end());
                    std::reverse(half.face.begin(), half.face.end());
                }
                out.x.insert(out.x.end(), half.x.begin(), half.x.end());
                out.seg.resize(out.x.size(), segi);
                out.cell.insert(out.cell.end(), half.cell.begin(), half.cell.end());
                out.face.insert(out.face.end(), half.face.begin(), half.face.end());
                if (proci == me && i == 0 && storeCells) {
                    Particle bwd = makeParticle(sm.v, *sm.tm, p, cell);
                    Particle fwd = bwd;
                    trackToFace(sm.v, bwd, start - p, 0);
                    trackToFace(sm.v, fwd, end - p, 0);
                    if (bwd.s.face >= 0 && fwd.s.face >= 0) {
                        out.x.push_back((sm.position(bwd) + sm.position(fwd)) / scalar(2));
                        out.seg.push_back(segi);
                        out.cell.push_back(cell);
                        out.face.push_back(-1);
                    }
                }
            }
            for (int procj = 0; procj < nProcs; ++procj) {
                auto& cj = candCells[static_cast<std::size_t>(procj)];
                auto& tj = candTs[static_cast<std::size_t>(procj)];
                for (std::size_t j = 0; j < cj.size(); ++j) {
                    if (cj[j] == -1) continue;
                    if (tj[j] > segT[0] - kRootSmall && tj[j] < segT[1] + kRootSmall) {
                        cj[j] = -1;
                        tj[j] = std::nan("");
                    }
                }
            }
            ++segi;
        }
    }
    out.dist.resize(out.x.size());
    for (std::size_t i = 0; i < out.x.size(); ++i) out.dist[i] = mag(out.x[i] - start);
}

// ---------------------------------------------------------------- cellPoint

// triangle::nearestPointClassify: distance from p to triangle (a, b, c).
double triNearestDist(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& p) {
    auto dist = [&](const Vec3& x) { return static_cast<double>(mag(x - p)); };
    const Vec3 ab = b - a, ac = c - a, ap = p - a;
    const double d1 = lg::dotOF(ab, ap), d2 = lg::dotOF(ac, ap);
    if (d1 <= 0.0 && d2 <= 0.0) return dist(a);
    const Vec3 bp = p - b;
    const double d3 = lg::dotOF(ab, bp), d4 = lg::dotOF(ac, bp);
    if (d3 >= 0.0 && d4 <= d3) return dist(b);
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
        if ((d1 - d3) < kRootVSmall) return dist(a);
        const double v = d1 / (d1 - d3);
        return dist(a + static_cast<scalar>(v) * ab);
    }
    const Vec3 cp = p - c;
    const double d5 = lg::dotOF(ab, cp), d6 = lg::dotOF(ac, cp);
    if (d6 >= 0.0 && d5 <= d6) return dist(c);
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
        if ((d2 - d6) < kRootVSmall) return dist(a);
        const double w = d2 / (d2 - d6);
        return dist(a + static_cast<scalar>(w) * ac);
    }
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
        if (((d4 - d3) + (d5 - d6)) < kRootVSmall) return dist(b);
        const double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return dist(b + static_cast<scalar>(w) * (c - b));
    }
    if ((va + vb + vc) < kRootVSmall) return dist(scalar(1.0 / 3.0) * (a + b + c));
    const double denom = 1.0 / (va + vb + vc);
    const double v = vb * denom, w = vc * denom;
    return dist(a + ab * static_cast<scalar>(v) + ac * static_cast<scalar>(w));
}

// tetrahedron::nearestPoint distance (0 inside).
double tetNearestDist(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d, const Vec3& p) {
    auto area = [](const Vec3& x, const Vec3& y, const Vec3& z) { return scalar(0.5) * lg::crossOF(y - x, z - x); };
    double best = kVGreat;
    bool inside = true;
    auto face = [&](const Vec3& base, const Vec3& S, const Vec3& x, const Vec3& y, const Vec3& z) {
        if (lg::dotOF(p - base, S) >= 0) {
            inside = false;
            const double dd = triNearestDist(x, y, z, p);
            if (dd < best) best = dd;
        }
    };
    face(b, area(b, c, d), b, c, d);
    face(a, area(a, d, c), a, d, c);
    face(a, area(a, b, d), a, b, d);
    face(a, area(a, c, b), a, c, b);
    return inside ? 0.0 : best;
}

// tetrahedron::pointToBarycentric (weights on a, b, c, d); returns det.
double tetBary(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d, const Vec3& x, double bary[4]) {
    const Vec3 e0 = a - d, e1 = b - d, e2 = c - d;
    const double xx = e0.x, xy = e1.x, xz = e2.x, yx = e0.y, yy = e1.y, yz = e2.y, zx = e0.z, zy = e1.z, zz = e2.z;
    const double det = (xx * yy * zz + xy * yz * zx + xz * yx * zy - xx * yz * zy - xy * yx * zz - xz * yy * zx);
    if (std::abs(det) < kSmall) {
        bary[0] = bary[1] = bary[2] = bary[3] = 0.25;
        return det;
    }
    const double i00 = (yy * zz - zy * yz) / det, i01 = (xz * zy - xy * zz) / det, i02 = (xy * yz - xz * yy) / det,
                 i10 = (zx * yz - yx * zz) / det, i11 = (xx * zz - xz * zx) / det, i12 = (yx * xz - xx * yz) / det,
                 i20 = (yx * zy - yy * zx) / det, i21 = (xy * zx - xx * zy) / det, i22 = (xx * yy - yx * xy) / det;
    const Vec3 r = x - d;
    const double rx = i00 * r.x + i01 * r.y + i02 * r.z;
    const double ry = i10 * r.x + i11 * r.y + i12 * r.z;
    const double rz = i20 * r.x + i21 * r.y + i22 * r.z;
    bary[0] = rx;
    bary[1] = ry;
    bary[2] = rz;
    bary[3] = 1 - (rx + ry + rz);
    return det;
}

// triangle::pointToBarycentric; returns the denominator.
double triBary(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& x, double bary[3]) {
    const Vec3 v0 = b - a, v1 = c - a, v2 = x - a;
    const double d00 = lg::dotOF(v0, v0), d01 = lg::dotOF(v0, v1), d11 = lg::dotOF(v1, v1), d20 = lg::dotOF(v2, v0),
                 d21 = lg::dotOF(v2, v1);
    const double denom = d00 * d11 - d01 * d01;
    if (std::abs(denom) < kSmall) {
        bary[0] = bary[1] = bary[2] = 1.0 / 3.0;
        return denom;
    }
    bary[1] = (d11 * d20 - d01 * d21) / denom;
    bary[2] = (d00 * d21 - d01 * d20) / denom;
    bary[0] = 1.0 - bary[1] - bary[2];
    return denom;
}

// volPointInterpolation (OpenFOAM 13): a point on a non-coupled,
// non-empty boundary face takes the inverse-distance average of the face
// values of those faces around it; any other point that of the cells
// around it (cells in increasing order, faces in increasing order).
// Sources: cell >= 0, or -(boundary face - nInternalFaces) - 1.
struct PointInterp13 {
    std::vector<label> offsets, sources;
    std::vector<double> weights;

    const parallel::SharedPoints* shared = nullptr;

    // shared: a decomposed run's processor-shared points. Their boundary
    // factor, weight sums and values are combined over all copies (OpenFOAM's
    // syncPointList), so every copy gets the undecomposed value.
    explicit PointInterp13(const SampleMesh& sm, const parallel::SharedPoints* sharedPoints = nullptr)
        : shared(sharedPoints) {
        const PolyMesh& m = sm.mesh;
        const label np = m.nPoints(), ni = m.nInternalFaces(), nf = m.nFaces();
        std::vector<int> faceKind(static_cast<std::size_t>(nf - ni), 0);  // 1: non-coupled, non-empty
        for (const Patch& pp : m.patches) {
            const bool coupled = pp.type.rfind("cyclic", 0) == 0 || pp.type == "processor" ||
                                 pp.type == "processorCyclic" || pp.type.rfind("nonConformal", 0) == 0;
            for (label k = 0; k < pp.size; ++k)
                faceKind[static_cast<std::size_t>(pp.start + k - ni)] = (!coupled && pp.type != "empty") ? 1 : 0;
        }
        std::vector<std::vector<label>> pc(static_cast<std::size_t>(np)), pf(static_cast<std::size_t>(np));
        const auto& co = sm.tm->cellOffsets();
        const auto& cf = sm.tm->cellFaces();
        for (label c = 0; c < m.nCells; ++c) {
            for (label k = co[static_cast<std::size_t>(c)]; k < co[static_cast<std::size_t>(c) + 1]; ++k) {
                const label f = cf[static_cast<std::size_t>(k)];
                for (label i = 0; i < m.faceSize(f); ++i) {
                    auto& v = pc[static_cast<std::size_t>(m.face(f)[i])];
                    if (v.empty() || v.back() != c) v.push_back(c);
                }
            }
        }
        for (label f = ni; f < nf; ++f)
            for (label i = 0; i < m.faceSize(f); ++i) pf[static_cast<std::size_t>(m.face(f)[i])].push_back(f);
        // Translational cyclics: OpenFOAM 13 synchronises the boundary factor
        // (max) and sums the weights and weighted values of the matched points
        // of both sides (syncPointList, plusEqOp), so every point of a matched
        // group takes the same value. Groups by union-find over the pairs of
        // cyclicPolyPatch::coupledPoints (face i of one side against face i of
        // the other, vertex j against vertex (n - j) % n).
        std::vector<label> root(static_cast<std::size_t>(np));
        for (label p = 0; p < np; ++p) root[static_cast<std::size_t>(p)] = p;
        auto find = [&](label a) {
            while (root[static_cast<std::size_t>(a)] != a)
                a = root[static_cast<std::size_t>(a)] =
                    root[static_cast<std::size_t>(root[static_cast<std::size_t>(a)])];
            return a;
        };
        bool anyPair = false;
        for (std::size_t pi = 0; pi < m.patches.size(); ++pi) {
            const Patch& pp = m.patches[pi];
            if (pp.type != "cyclic" || pp.coupling.transform == "rotational") continue;
            std::size_t nbi = m.patches.size();
            for (std::size_t k = 0; k < m.patches.size(); ++k)
                if (m.patches[k].name == pp.coupling.neighbourPatch) nbi = k;
            if (nbi == m.patches.size() || nbi < pi || m.patches[nbi].size != pp.size) continue;
            const Patch& nb = m.patches[nbi];
            for (label i = 0; i < pp.size; ++i) {
                const label fa = pp.start + i, fb = nb.start + i;
                const label na = m.faceSize(fa);
                if (na != m.faceSize(fb)) continue;
                for (label j = 0; j < na; ++j) {
                    const label a = find(m.face(fa)[j]), b = find(m.face(fb)[(na - j) % na]);
                    if (a != b) root[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b), anyPair = true;
                }
            }
        }
        // Boundary factor: OR over processors (syncPointList), max over a
        // cyclic group.
        std::vector<char> onPatch(static_cast<std::size_t>(np), 0);
        for (label p = 0; p < np; ++p)
            for (label bf : pf[static_cast<std::size_t>(p)])
                if (faceKind[static_cast<std::size_t>(bf - ni)]) onPatch[static_cast<std::size_t>(p)] = 1;
        if (shared) shared->orFlags(onPatch);
        std::vector<double> groupF(static_cast<std::size_t>(np), 0);
        for (label p = 0; p < np; ++p) {
            auto& g = groupF[static_cast<std::size_t>(find(p))];
            g = std::max(g, onPatch[static_cast<std::size_t>(p)] ? 1.0 : 0.0);
        }
        offsets.assign(static_cast<std::size_t>(np) + 1, 0);
        std::vector<double> sums(static_cast<std::size_t>(np), 0.0);
        for (label p = 0; p < np; ++p) {
            const Vec3& x = m.points[static_cast<std::size_t>(p)];
            const double f = groupF[static_cast<std::size_t>(find(p))];
            const std::size_t first = weights.size();
            double sum = 0;
            if (!(f > 1 - kRootSmall)) {
                for (label c : pc[static_cast<std::size_t>(p)]) {
                    const Vec3 d = x - sm.geo.cellCentres[static_cast<std::size_t>(c)];
                    const double w = (1 - f) / std::sqrt(lg::dotOF(d, d));
                    sources.push_back(c);
                    weights.push_back(w);
                }
            }
            for (label bf : pf[static_cast<std::size_t>(p)]) {
                if (!faceKind[static_cast<std::size_t>(bf - ni)]) continue;
                const Vec3 d = x - sm.geo.faceCentres[static_cast<std::size_t>(bf)];
                const double w = f * 1.0 / std::sqrt(lg::dotOF(d, d));
                sources.push_back(-(bf - ni) - 1);
                weights.push_back(w);
            }
            if (anyPair) {
                offsets[static_cast<std::size_t>(p) + 1] = static_cast<label>(weights.size());
                continue;
            }
            for (std::size_t i = first; i < weights.size(); ++i) sum += weights[i];
            sums[static_cast<std::size_t>(p)] = sum;
            offsets[static_cast<std::size_t>(p) + 1] = static_cast<label>(weights.size());
        }
        if (!anyPair) {
            if (shared) shared->sum(sums, 1);
            for (label p = 0; p < np; ++p)
                for (label i = offsets[static_cast<std::size_t>(p)]; i < offsets[static_cast<std::size_t>(p) + 1]; ++i)
                    weights[static_cast<std::size_t>(i)] /= sums[static_cast<std::size_t>(p)];
            return;
        }
        if (shared)
            throw std::runtime_error("cellPoint sets next to cyclic patches in decomposed runs are not supported yet");
        // Merge each group: own sources first, then the other members' (in
        // point order), normalised by the group's sum of weights.
        std::vector<std::vector<label>> members(static_cast<std::size_t>(np));
        for (label p = 0; p < np; ++p) members[static_cast<std::size_t>(find(p))].push_back(p);
        std::vector<label> offs(static_cast<std::size_t>(np) + 1, 0), src;
        std::vector<double> wts;
        for (label p = 0; p < np; ++p) {
            const auto& g = members[static_cast<std::size_t>(find(p))];
            const std::size_t first = wts.size();
            auto add = [&](label q) {
                for (label i = offsets[static_cast<std::size_t>(q)]; i < offsets[static_cast<std::size_t>(q) + 1];
                     ++i) {
                    src.push_back(sources[static_cast<std::size_t>(i)]);
                    wts.push_back(weights[static_cast<std::size_t>(i)]);
                }
            };
            add(p);
            for (label q : g)
                if (q != p) add(q);
            double sum = 0;
            for (std::size_t i = first; i < wts.size(); ++i) sum += wts[i];
            for (std::size_t i = first; i < wts.size(); ++i) wts[i] /= sum;
            offs[static_cast<std::size_t>(p) + 1] = static_cast<label>(wts.size());
        }
        offsets.swap(offs);
        sources.swap(src);
        weights.swap(wts);
    }

    // bnd: values per polyMesh boundary face (nFaces - nInternalFaces).
    std::vector<scalar> values(const std::vector<scalar>& cells, const std::vector<scalar>& bnd) const {
        const std::size_t np = offsets.size() - 1;
        std::vector<scalar> out(np, scalar(0));
        for (std::size_t p = 0; p < np; ++p) {
            double v = 0;
            for (label i = offsets[p]; i < offsets[p + 1]; ++i) {
                const label k = sources[static_cast<std::size_t>(i)];
                const double s = k >= 0 ? cells[static_cast<std::size_t>(k)] : bnd[static_cast<std::size_t>(-k - 1)];
                v += weights[static_cast<std::size_t>(i)] * s;
            }
            out[p] = static_cast<scalar>(v);
        }
        if (shared) {
            std::vector<double> d(out.begin(), out.end());
            shared->sum(d, 1);
            for (std::size_t p = 0; p < np; ++p) out[p] = static_cast<scalar>(d[p]);
        }
        return out;
    }
};

// symmetryPlanePolyPatch::n(): the average of the unit face normals
// (face::area: half the sum of (p[i+1] - p[i]) ^ (average - p[i])).
Vec3 symmetryPlaneNormal(const SampleMesh& sm, const Patch& pp) {
    const PolyMesh& m = sm.mesh;
    if (!sm.symmetryNormal.empty()) return sm.symmetryNormal[static_cast<std::size_t>(&pp - m.patches.data())];
    Vec3 n{};
    for (label k = 0; k < pp.size; ++k) {
        const label f = pp.start + k;
        const label nv = m.faceSize(f);
        const label* fv = m.face(f);
        auto P = [&](label i) { return m.points[static_cast<std::size_t>(fv[i])]; };
        Vec3 a;
        if (nv == 3) {
            a = scalar(1.0 / 2.0) * lg::crossOF(P(1) - P(0), P(2) - P(0));
        } else {
            Vec3 avg{};
            for (label i = 0; i < nv; ++i) avg += P(i);
            avg /= static_cast<scalar>(nv);
            Vec3 sum{};
            for (label i = 0; i < nv; ++i) sum += lg::crossOF(P(i == nv - 1 ? 0 : i + 1) - P(i), avg - P(i));
            a = scalar(1.0 / 2.0) * sum;
        }
        const double mg = std::sqrt(lg::dotOF(a, a));
        if (mg > 0)
            a /= static_cast<scalar>(mg);
        else
            a = Vec3{};
        n += a;
    }
    n /= static_cast<scalar>(pp.size);
    return n;
}

// (v + (I - 2 n n) & v)/2: a symmetryPlane value (fvPatchField and
// pointPatchField evaluate).
void mirrorHalf13(const Vec3& n, double& x, double& y, double& z) {
    const double T[9] = {1 - 2.0 * n.x * n.x, 0 - 2.0 * n.x * n.y, 0 - 2.0 * n.x * n.z,
                         0 - 2.0 * n.y * n.x, 1 - 2.0 * n.y * n.y, 0 - 2.0 * n.y * n.z,
                         0 - 2.0 * n.z * n.x, 0 - 2.0 * n.z * n.y, 1 - 2.0 * n.z * n.z};
    const double tx = T[0] * x + T[1] * y + T[2] * z, ty = T[3] * x + T[4] * y + T[5] * z,
                 tz = T[6] * x + T[7] * y + T[8] * z;
    x = (x + tx) / 2.0;
    y = (y + ty) / 2.0;
    z = (z + tz) / 2.0;
}

// pointConstraints::constrain for a vector point field (OpenFOAM 13):
// symmetryPlane patches replace their points' values by the mean of the
// value and its mirror image (patch by patch), then the points on the
// edges of symmetryPlane patches take their combined constraint
// (pointConstraint): (I - n n) for one plane, (m m) along the line where
// two meet, zero at three. Empty and other patch types leave the values.
void constrainVectorPoints(const SampleMesh& sm, std::vector<std::vector<scalar>>& c) {
    const PolyMesh& m = sm.mesh;
    struct Constraint {
        int first = 0;
        Vec3 second{};
        void apply(const Vec3& cd) {
            if (first == 0) {
                first = 1;
                second = cd;
            } else if (first == 1) {
                const Vec3 pn = lg::crossOF(cd, second);
                const double mg = std::sqrt(lg::dotOF(pn, pn));
                if (mg > 1e-3) {
                    first = 2;
                    second = pn / static_cast<scalar>(mg);
                }
            } else if (first == 2) {
                if (std::abs(lg::dotOF(cd, second)) > 1e-3) {
                    first = 3;
                    second = Vec3{};
                }
            }
        }
    };
    std::map<label, Constraint> corner;
    std::vector<label> cornerOrder;
    auto transform = [&](const double T[9], label p) {
        const double x = c[0][static_cast<std::size_t>(p)], y = c[1][static_cast<std::size_t>(p)],
                     z = c[2][static_cast<std::size_t>(p)];
        c[0][static_cast<std::size_t>(p)] = static_cast<scalar>(T[0] * x + T[1] * y + T[2] * z);
        c[1][static_cast<std::size_t>(p)] = static_cast<scalar>(T[3] * x + T[4] * y + T[5] * z);
        c[2][static_cast<std::size_t>(p)] = static_cast<scalar>(T[6] * x + T[7] * y + T[8] * z);
    };
    // (A processor's part of a decomposed mesh: its symmetryPlane normal is
    // not the whole patch's.)
    bool decomposedMesh = false;
    for (const Patch& pp : m.patches) decomposedMesh = decomposedMesh || pp.type == "processor";
    for (const Patch& pp : m.patches) {
        if (pp.size == 0) continue;
        // A translational cyclic has no point constraint in OpenFOAM 13.
        const bool translational = pp.type == "cyclic" && pp.coupling.transform != "rotational";
        if (pp.type == "processor") continue;  // no point constraint (values summed with the neighbour's)
        if (pp.type == "symmetry" || pp.type == "wedge" || (pp.type.rfind("cyclic", 0) == 0 && !translational) ||
            pp.type == "processorCyclic" || (pp.type == "symmetryPlane" && decomposedMesh))
            refuse("cellPoint sets of vector fields next to " + pp.type + " patches" +
                   (pp.type == "symmetryPlane" ? " in decomposed runs" : ""));
        if (pp.type != "symmetryPlane") continue;
        const Vec3 n = symmetryPlaneNormal(sm, pp);
        // Patch points in first-use order, and the edges used once.
        std::vector<label> pts;
        std::set<label> seen;
        std::map<std::pair<label, label>, int> edges;
        for (label k = 0; k < pp.size; ++k) {
            const label f = pp.start + k;
            const label nv = m.faceSize(f);
            for (label i = 0; i < nv; ++i) {
                const label a = m.face(f)[i], b = m.face(f)[(i + 1) % nv];
                if (seen.insert(a).second) pts.push_back(a);
                ++edges[{std::min(a, b), std::max(a, b)}];
            }
        }
        for (label p : pts) {
            double x = c[0][static_cast<std::size_t>(p)], y = c[1][static_cast<std::size_t>(p)],
                   z = c[2][static_cast<std::size_t>(p)];
            mirrorHalf13(n, x, y, z);
            c[0][static_cast<std::size_t>(p)] = static_cast<scalar>(x);
            c[1][static_cast<std::size_t>(p)] = static_cast<scalar>(y);
            c[2][static_cast<std::size_t>(p)] = static_cast<scalar>(z);
        }
        std::set<label> bnd;
        for (const auto& [e, k] : edges)
            if (k == 1) bnd.insert(e.first), bnd.insert(e.second);
        for (label p : bnd) {
            if (!corner.count(p)) cornerOrder.push_back(p);
            corner[p].apply(n);
        }
    }
    for (label p : cornerOrder) {
        const Constraint& cs = corner[p];
        if (cs.first == 0) continue;
        double T[9];
        const Vec3 v = cs.second;
        const double vv[3] = {v.x, v.y, v.z};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                const double s2 = vv[i] * vv[j];
                T[3 * i + j] = cs.first == 1 ? (i == j ? 1.0 : 0.0) - s2 : cs.first == 2 ? s2 : 0.0;
            }
        transform(T, p);
    }
}

// cellPointWeight: the cell's tet (or the face's triangle, for points on a
// face) holding x; weights on (cell, tri[0], tri[1], tri[2]).
CellPointInterpolation::Weights cellPointWeight(const SampleMesh& sm, const Vec3& x, label cell, label face) {
    const lg::TrackMeshView& m = sm.v;
    const double tol = kSmall;
    CellPointInterpolation::Weights w;
    w.cell = cell;
    struct Tri {
        label t[3];
    };
    std::vector<Tri> tris;
    if (face < 0) {
        const double V = sm.geo.cellVolumes[static_cast<std::size_t>(cell)];
        const auto& co = sm.tm->cellOffsets();
        const auto& cf = sm.tm->cellFaces();
        for (label k = co[static_cast<std::size_t>(cell)]; k < co[static_cast<std::size_t>(cell) + 1]; ++k) {
            const label f = cf[static_cast<std::size_t>(k)];
            const label n = sm.mesh.faceSize(f);
            for (label t = 1; t < n - 1; ++t) {
                Tri tr;
                lg::faceTriIs(m, cell, f, t, tr.t);
                tris.push_back(tr);
            }
        }
        const Vec3 cc = m.cellCentres[cell];
        auto take = [&](const Tri& tr, const double bary[4]) {
            for (int i = 0; i < 3; ++i) w.p[i] = tr.t[i];
            for (int i = 0; i < 4; ++i) w.w[i] = static_cast<scalar>(bary[i]);
        };
        for (const Tri& tr : tris) {
            double bary[4];
            const double det = tetBary(cc, m.points[tr.t[0]], m.points[tr.t[1]], m.points[tr.t[2]], x, bary);
            if (std::abs(det / V) > tol && bary[0] + tol > 0 && bary[1] + tol > 0 && bary[2] + tol > 0 &&
                bary[0] + bary[1] + bary[2] < 1 + tol) {
                take(tr, bary);
                return w;
            }
        }
        double best = kVGreat;
        std::size_t bi = 0;
        for (std::size_t i = 0; i < tris.size(); ++i) {
            const Tri& tr = tris[i];
            const double dd = tetNearestDist(cc, m.points[tr.t[0]], m.points[tr.t[1]], m.points[tr.t[2]], x);
            if (dd < best) {
                best = dd;
                bi = i;
            }
        }
        double bary[4];
        tetBary(cc, m.points[tris[bi].t[0]], m.points[tris[bi].t[1]], m.points[tris[bi].t[2]], x, bary);
        take(tris[bi], bary);
        return w;
    }
    const label own = m.owner[face];
    const Vec3 Sf = sm.geo.faceAreas[static_cast<std::size_t>(face)];
    const double magSf = std::sqrt(lg::dotOF(Sf, Sf));
    const double areaSqr = magSf * magSf;
    const label n = sm.mesh.faceSize(face);
    for (label t = 1; t < n - 1; ++t) {
        Tri tr;
        lg::faceTriIs(m, own, face, t, tr.t);
        tris.push_back(tr);
    }
    auto take = [&](const Tri& tr, const double bary[3]) {
        w.w[0] = 0;
        for (int i = 0; i < 3; ++i) {
            w.p[i] = tr.t[i];
            w.w[i + 1] = static_cast<scalar>(bary[i]);
        }
    };
    for (const Tri& tr : tris) {
        double bary[3];
        const double denom = triBary(m.points[tr.t[0]], m.points[tr.t[1]], m.points[tr.t[2]], x, bary);
        if (0.25 * std::abs(denom) / areaSqr > tol && bary[0] + tol > 0 && bary[1] + tol > 0 &&
            bary[0] + bary[1] < 1 + tol) {
            take(tr, bary);
            return w;
        }
    }
    double best = kVGreat;
    std::size_t bi = 0;
    for (std::size_t i = 0; i < tris.size(); ++i) {
        const Tri& tr = tris[i];
        const double dd = triNearestDist(m.points[tr.t[0]], m.points[tr.t[1]], m.points[tr.t[2]], x);
        if (dd < best) {
            best = dd;
            bi = i;
        }
    }
    double bary[3];
    triBary(m.points[tris[bi].t[0]], m.points[tris[bi].t[1]], m.points[tris[bi].t[2]], x, bary);
    take(tris[bi], bary);
    return w;
}

// ------------------------------------------------------------ cellPointFace

// OpenFOAM 13's interpolationCellPointFace for one sample: the tet (cell
// centre, face centre, two face points) holding a point inside a cell,
// with "barycentric" weights from the distances to the tet faces, or, for a
// point on a face, the triangle (face centre, two face points).
struct CellPointFaceWeight {
    int mode = 0;  // 0: tet, 1: face triangle, 2: the face value only
    label p[2] = {-1, -1};
    label face = -1;  // the face whose value is used
    double phi[4] = {0, 0, 0, 0};
};

// SMALL and VSMALL of the release whose interpolationCellPointFace is
// matched: OpenFOAM 13/14 use the machine epsilon and the smallest normal
// double, v1912/v2412 1e-15 and 1e-300. (A sample 4e-16 m outside a tet
// face is inside it for v2412 and not for OpenFOAM 13.)
double cpfSmall() { return io::foundationDialect() ? kSmall : 1.0e-15; }
double cpfVSmall() { return io::foundationDialect() ? kVSmall : 1.0e-300; }

// findTet on face nFace (interpolationCellPointFace::findTet).
bool cpfFindTet(const SampleMesh& sm, const Vec3& x, label nFace, Vec3 tp[4], label cand[2], label lab[2],
                double phi[4], double phiCand[4], label& closestFace, double& minDistance) {
    bool found = false;
    const label n = sm.mesh.faceSize(nFace);
    const label* fp = sm.mesh.face(nFace);
    tp[2] = sm.geo.faceCentres[static_cast<std::size_t>(nFace)];
    for (label pi = 0; pi < n && !found; ++pi) {
        lab[0] = fp[pi];
        lab[1] = fp[(pi + 1) % n];
        tp[0] = sm.mesh.points[static_cast<std::size_t>(lab[0])];
        tp[1] = sm.mesh.points[static_cast<std::size_t>(lab[1])];
        bool inside = true;
        double dist = 0.0;
        for (int k = 0; k < 4; ++k) {
            const int p1 = (k + 1) % 4, p2 = (k + 2) % 4, p3 = (k + 3) % 4;
            const Vec3 ref = tp[p1];
            Vec3 nrm = lg::crossOF(tp[p3] - tp[p1], tp[p2] - tp[p1]);
            nrm /= std::sqrt(lg::dotOF(nrm, nrm));
            if (lg::dotOF(tp[k] - ref, nrm) < 0) nrm = -nrm;
            const Vec3 v1 = x - ref + cpfSmall() * nrm;
            inside = inside && lg::dotOF(v1, nrm) >= 0;
            const double len = lg::dotOF(x - ref, nrm);
            const double maxLen = std::max(cpfVSmall(), static_cast<double>(lg::dotOF(tp[k] - ref, nrm)));
            phi[k] = len / maxLen;
            dist += phi[k];
        }
        if (!inside && std::abs(dist - 1.0) < minDistance) {
            minDistance = std::abs(dist - 1.0);
            closestFace = nFace;
            for (int i = 0; i < 4; ++i) phiCand[i] = phi[i];
            cand[0] = lab[0];
            cand[1] = lab[1];
        }
        found = inside;
    }
    if (found) closestFace = nFace;
    return found;
}

CellPointFaceWeight cellPointFaceWeight(const SampleMesh& sm, const Vec3& x, label cell, label face) {
    CellPointFaceWeight w;
    if (face >= 0) {
        // findTriangle.
        const label n = sm.mesh.faceSize(face);
        const label* fp = sm.mesh.face(face);
        Vec3 tp[3];
        tp[2] = sm.geo.faceCentres[static_cast<std::size_t>(face)];
        w.face = face;
        for (label pi = 0; pi < n; ++pi) {
            const label a = fp[pi], b = fp[(pi + 1) % n];
            tp[0] = sm.mesh.points[static_cast<std::size_t>(a)];
            tp[1] = sm.mesh.points[static_cast<std::size_t>(b)];
            const Vec3 fc = (tp[0] + tp[1] + tp[2]) / scalar(3.0);
            const Vec3 newPos = x + cpfSmall() * (fc - x);
            Vec3 edge[3], nrm[3];
            for (int i = 0; i < 3; ++i) edge[i] = tp[(i + 2) % 3] - tp[(i + 1) % 3];
            const Vec3 triN = lg::crossOF(edge[1], edge[2]);
            for (int i = 0; i < 3; ++i) {
                nrm[i] = lg::crossOF(triN, edge[i]);
                nrm[i] /= std::sqrt(lg::dotOF(nrm[i], nrm[i])) + cpfVSmall();
            }
            bool inside = true;
            for (int i = 0; i < 3; ++i) inside = inside && lg::dotOF(newPos - tp[(i + 1) % 3], edge[i]) >= 0;
            if (inside) {
                for (int i = 0; i < 3; ++i) {
                    const int ip = (i + 1) % 3;
                    const double phiMax = std::max(cpfVSmall(), static_cast<double>(lg::dotOF(nrm[i], edge[ip])));
                    w.phi[i] = lg::dotOF(x - tp[ip], nrm[i]) / phiMax;
                }
                w.mode = 1;
                w.p[0] = a;
                w.p[1] = b;
                return w;
            }
        }
        w.mode = 2;
        return w;
    }
    const Vec3 cc = sm.v.cellCentres[cell];
    const Vec3 proj = x - cc;
    Vec3 tp[4];
    tp[3] = cc;
    label cand[2] = {-1, -1}, lab[2] = {-1, -1};
    double phi[4], phiCand[4] = {0, 0, 0, 0};
    label closestFace = -1;
    double minDistance = kGreat;
    const auto& co = sm.tm->cellOffsets();
    const auto& cf = sm.tm->cellFaces();
    const label k0 = co[static_cast<std::size_t>(cell)], k1 = co[static_cast<std::size_t>(cell) + 1];
    for (label k = k0; k < k1; ++k) {
        const label f = cf[static_cast<std::size_t>(k)];
        Vec3 nrm = sm.geo.faceAreas[static_cast<std::size_t>(f)];
        nrm /= std::sqrt(lg::dotOF(nrm, nrm));
        const double num = lg::dotOF(sm.geo.faceCentres[static_cast<std::size_t>(f)] - cc, nrm);
        const double den = lg::dotOF(proj, nrm);
        if (std::abs(den) > cpfSmall()) {
            const Vec3 ip = cc + static_cast<scalar>(num / den) * proj;
            const double d = std::sqrt(lg::dotOF(x - ip, x - ip));
            if (d < minDistance) {
                closestFace = f;
                minDistance = d;
            }
        }
    }
    bool found = false;
    minDistance = kGreat;
    if (closestFace != -1)
        found = cpfFindTet(sm, x, closestFace, tp, cand, lab, phi, phiCand, closestFace, minDistance);
    auto takeCandidate = [&] {
        found = true;
        for (int i = 0; i < 4; ++i) phi[i] = phiCand[i];
        lab[0] = cand[0];
        lab[1] = cand[1];
    };
    if (!found && minDistance < 1.0e-5) takeCandidate();
    if (!found) {
        minDistance = kGreat;
        for (label k = k0; k < k1 && !found; ++k)
            found = cpfFindTet(sm, x, cf[static_cast<std::size_t>(k)], tp, cand, lab, phi, phiCand, closestFace,
                               minDistance);
    }
    if (!found && minDistance < 1.0e-3) takeCandidate();
    if (!found)
        refuse(
            "cellPointFace: the search failed at a sample point (OpenFOAM 13 reports it and uses the "
            "nearest face value)");
    w.mode = 0;
    w.face = closestFace;
    w.p[0] = lab[0];
    w.p[1] = lab[1];
    for (int i = 0; i < 4; ++i) w.phi[i] = std::max(0.0, std::min(1.0, phi[i]));
    return w;
}

}  // namespace

struct CellPointFaceSampler::Impl {
    explicit Impl(const PolyMesh& pm) : sm(pm) {}
    SampleMesh sm;
};

CellPointFaceSampler::CellPointFaceSampler(const PolyMesh& mesh) : impl_(std::make_unique<Impl>(mesh)) {}
CellPointFaceSampler::~CellPointFaceSampler() = default;

CellPointFaceWeights CellPointFaceSampler::weights(const Vec3& x, label cell, label face) const {
    const CellPointFaceWeight w = cellPointFaceWeight(impl_->sm, x, cell, face);
    CellPointFaceWeights out;
    out.mode = w.mode;
    out.p[0] = w.p[0];
    out.p[1] = w.p[1];
    out.face = w.face;
    for (int k = 0; k < 4; ++k) out.phi[k] = w.phi[k];
    return out;
}

std::vector<label> tetBasePointsOF13(const PolyMesh& mesh, const MeshGeometry& geometry) {
    return tetBasePts13(mesh, geometry);
}

double tetFaceQualityOF13(const PolyMesh& mesh, const Vec3& cellCentre, label face, bool isOwner, label base) {
    return minQuality13(mesh, cellCentre, face, isOwner, base);
}

double tetBarycentricOF(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d, const Vec3& x, double bary[4],
                        bool esiSum) {
    const double det = tetBary(a, b, c, d, x, bary);
    if (esiSum && std::abs(det) >= kSmall) bary[3] = 1 - bary[0] - bary[1] - bary[2];
    return det;
}

double tetNearestDistanceOF(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d, const Vec3& p) {
    return tetNearestDist(a, b, c, d, p);
}

// ------------------------------------------------------ InterfaceHeightOF13

struct InterfaceHeightOF13::Cache {
    std::unique_ptr<SampleMesh> sm;
    std::unique_ptr<parallel::SharedPoints> shared;
    std::unique_ptr<PointInterp13> cp;
    struct Line {
        Samples smp;
        std::vector<CellPointInterpolation::Weights> w;
    };
    std::vector<Line> lines;
};

InterfaceHeightOF13::~InterfaceHeightOF13() = default;

InterfaceHeightOF13::InterfaceHeightOF13(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    alpha_ = dict.getOrDefault<std::string>("alpha", "alpha");
    liquid_ = dict.getOrDefault<bool>("liquid", true);
    locations_ = dict.get<std::vector<Vec3>>("locations");
    interp_ = dict.getOrDefault<std::string>("interpolationScheme", "cellPoint");
    if (interp_ != "cell" && interp_ != "cellPoint")
        refuse("interfaceHeight interpolationScheme " + interp_ + " (cell and cellPoint are implemented)");
    // g: constant/g (uniformDimensionedVectorField).
    const fs::path gp = fs::path(host.caseRef().constantDir()) / "g";
    if (!fs::exists(gp)) throw std::runtime_error("interfaceHeight " + name_ + ": constant/g not found");
    io::ParseOptions po;
    po.caseDir = host.caseRef().dir();
    const io::Dictionary gd = io::readDictionary(gp.string(), po);
    g_ = gd.get<Vec3>("value");
    if (!(lg::dotOF(g_, g_) > 0)) throw std::runtime_error("interfaceHeight " + name_ + ": g is zero");

    const bool toFile = dict.getOrDefault<bool>("writeToFile", true);
    height_ = std::make_unique<DatFile>(host, name_, "height", ".dat", "", -1, toFile);
    position_ = std::make_unique<DatFile>(host, name_, "position", ".dat", "", -1, toFile);
    if (dict.found("writePrecision")) {
        height_->setPrecision(dict.get<int>("writePrecision"));
        position_->setPrecision(dict.get<int>("writePrecision"));
    }
    // writeFileHeader: the locations, the column descriptions, then the
    // location and name rows (each column valueWidth(1) wide, left aligned).
    auto vec = [](const DatFile& f, const Vec3& x) { return f.fmt(x); };
    for (DatFile* f : {height_.get(), position_.get()}) {
        std::ostream& os = f->os();
        if (!os) continue;
        for (std::size_t li = 0; li < locations_.size(); ++li)
            f->headerValue("Location " + std::to_string(li), vec(*f, locations_[li]));
        if (f == height_.get()) {
            f->headerValue("hB", "Interface height above the boundary");
            f->headerValue("hL", "Interface height above the location");
        } else {
            f->headerValue("p", "Interface position");
        }
        const int w = f->width() + 1;
        os << std::left;
        os << "# " << std::setw(f->width() - 2) << "Location";
        for (std::size_t li = 0; li < locations_.size(); ++li) {
            os << std::setw(w) << li << std::setw(w) << ' ';
            if (f == position_.get()) os << std::setw(w) << ' ' << "  ";
        }
        os << "\n# " << std::setw(f->width() - 2) << "Time";
        for (std::size_t li = 0; li < locations_.size(); ++li) {
            if (f == height_.get())
                os << std::setw(w) << "hB" << std::setw(w) << "hL";
            else
                os << std::setw(w) << "p" << std::setw(w) << ' ' << std::setw(w) << ' ' << "  ";
        }
        os << std::endl;
    }
}

void InterfaceHeightOF13::write() {
    const fv::volScalarField* alpha = scalarField(alpha_);
    if (!alpha) throw std::runtime_error("interfaceHeight " + name_ + ": cannot find the field " + alpha_);
    const Vec3 gHat = g_ / static_cast<scalar>(std::sqrt(lg::dotOF(g_, g_)));
    const PolyMesh& pm = host_.polyMesh();
    const bool cellPoint = interp_ == "cellPoint";
    // The sampling lines and their interpolation weights depend on the mesh
    // only: kept until the mesh moves.
    if (!cache_ || host_.meshMoving()) {
        cache_ = std::make_unique<Cache>();
        const bool decomposed = parallel::active() && parallel::nRanks() > 1;
        // Decomposed: each processor samples its own part of the line (a
        // track ends at a processor face, which is sampled on both sides as
        // OpenFOAM's lineCellFace with storeBothProcFaces does); the sums
        // are then added over the processors.
        cache_->sm = std::make_unique<SampleMesh>(pm, decomposed ? 1 : 0);
        const SampleMesh& sm = *cache_->sm;
        if (decomposed && cellPoint)
            cache_->shared = std::make_unique<parallel::SharedPoints>(
                pm, parallel::processorPatches(pm, host_.caseRef().meshExtras()));
        if (cellPoint) cache_->cp = std::make_unique<PointInterp13>(sm, cache_->shared.get());
        // polyMesh::bounds().mag(): the points' bounding box.
        Vec3 lo = pm.points.front(), hi = lo;
        for (const Vec3& x : pm.points) {
            lo = Vec3(std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z));
            hi = Vec3(std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z));
        }
        if (decomposed) {
            scalar b[6] = {-lo.x, -lo.y, -lo.z, hi.x, hi.y, hi.z};
            parallel::max(b, 6);
            lo = Vec3(-b[0], -b[1], -b[2]);
            hi = Vec3(b[3], b[4], b[5]);
        }
        const scalar L = static_cast<scalar>(std::sqrt(lg::dotOF(hi - lo, hi - lo)));
        for (const Vec3& loc : locations_) {
            Cache::Line line;
            lineSamples(sm, loc + gHat * L, loc - gHat * L, true, true, line.smp);
            if (cellPoint)
                for (std::size_t i = 0; i < line.smp.x.size(); ++i)
                    line.w.push_back(cellPointWeight(sm, line.smp.x[i], line.smp.cell[i], line.smp.face[i]));
            cache_->lines.push_back(std::move(line));
        }
    }
    const std::vector<scalar> cells = alpha->internalToHost();
    std::vector<scalar> points;
    if (cellPoint) {
        const std::vector<scalar> bf = alpha->boundaryToHost();
        std::vector<scalar> bnd(static_cast<std::size_t>(pm.nFaces() - pm.nInternalFaces()), scalar(0));
        for (std::size_t pi = 0; pi < pm.patches.size(); ++pi) {
            const Patch& pp = pm.patches[pi];
            if (pp.type == "empty" || pp.size == 0) continue;
            const label b0 = alpha->patchField(static_cast<label>(pi)).boundaryStart();
            for (label k = 0; k < pp.size; ++k)
                bnd[static_cast<std::size_t>(pp.start + k - pm.nInternalFaces())] =
                    bf[static_cast<std::size_t>(b0 + k)];
        }
        points = cache_->cp->values(cells, bnd);
    }
    const std::string t = host_.timeName();
    height_->time(t);
    position_->time(t);
    std::ostream& ho = height_->os();
    std::ostream& po = position_->os();
    const int P = height_->precision();
    const int w = height_->width() + 1;
    ho << std::left << std::scientific << std::setprecision(P);
    po << std::left << std::scientific << std::setprecision(position_->precision());
    for (std::size_t li = 0; li < locations_.size(); ++li) {
        const Cache::Line& line = cache_->lines[li];
        const Samples& smp = line.smp;
        const Vec3& loc = locations_[li];
        auto value = [&](std::size_t i) -> double {
            const label c = smp.cell[i];
            if (!cellPoint) return cells[static_cast<std::size_t>(c)];
            const auto& wi = line.w[i];
            scalar v = cells[static_cast<std::size_t>(c)] * wi.w[0];
            v += points[static_cast<std::size_t>(wi.p[0])] * wi.w[1];
            v += points[static_cast<std::size_t>(wi.p[1])] * wi.w[2];
            v += points[static_cast<std::size_t>(wi.p[2])] * wi.w[3];
            return v;
        };
        // The location's height above the boundary (the set's first point).
        double hLB = smp.x.empty() ? -kVGreat : -lg::dotOF(gHat, loc - smp.x.front());
        double sumLength = 0, sumLengthAlpha = 0;
        for (std::size_t si = 0; si + 1 < smp.x.size(); ++si) {
            if (smp.seg[si] != smp.seg[si + 1]) continue;
            if (smp.face[si] != -1 && smp.face[si + 1] != -1) continue;
            const double a0 = value(si), a1 = value(si + 1);
            const double l = -lg::dotOF(gHat, smp.x[si + 1] - smp.x[si]);
            sumLength += l;
            sumLengthAlpha += l * (a0 + a1) / 2;
        }
        if (parallel::active() && parallel::nRanks() > 1) {
            hLB = parallel::max(static_cast<scalar>(hLB));
            scalar s2[2] = {static_cast<scalar>(sumLength), static_cast<scalar>(sumLengthAlpha)};
            parallel::sum(s2, 2);
            sumLength = s2[0];
            sumLengthAlpha = s2[1];
        }
        const double hIB = liquid_ ? sumLengthAlpha : sumLength - sumLengthAlpha;
        const double hIL = hIB - hLB;
        const Vec3 p = loc - gHat * static_cast<scalar>(hIL);
        ho << std::setw(w) << hIB << std::setw(w) << hIL;
        po << '(' << std::setw(w) << static_cast<double>(p.x) << std::setw(w) << static_cast<double>(p.y)
           << std::setw(w - 1) << static_cast<double>(p.z) << ") ";
    }
    height_->endRow();
    position_->endRow();
}

// ---------------------------------------------------------------- SetsOF13

SetsOF13::SetsOF13(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    fields_ = dict.get<std::vector<std::string>>("fields");
    interp_ = dict.get<std::string>("interpolationScheme");
    if (interp_ != "cell" && interp_ != "cellPoint" && interp_ != "cellPointFace")
        refuse("interpolationScheme " + interp_ + " (cell, cellPoint and cellPointFace are implemented)");
    const std::string format = dict.get<std::string>("setFormat");
    if (format != "raw" && format != "csv") refuse("setFormat " + format + " (raw and csv are implemented)");
    csv_ = format == "csv";
    if (csv_) {
        // OpenFOAM 13 formatOptions { csv { separator ...; } }: only the
        // default comma.
        const io::Dictionary* fo = dict.findDict("formatOptions");
        const io::Dictionary* cd = fo ? fo->findDict("csv") : nullptr;
        if (cd && cd->found("separator") && cd->get<std::string>("separator").substr(0, 1) != ",")
            refuse("csv separator other than a comma");
    }
    for (const char* k : {"writeFormat", "writeCompression"})
        if (dict.found(k)) refuse(std::string(k) + " for sets");
    const io::Entry* se = dict.findEntry("sets");
    if (!se) throw std::runtime_error(dict.path() + ": sets expected");
    se->markUsed();
    if (se->isDict()) {
        for (const io::Entry* x : se->dict().entries()) x->markUsed();
        setsDict_ = std::make_shared<io::Dictionary>(se->dict());
    } else {
        const std::string text = io::toString(se->stream());
        const auto a = text.find('('), b = text.rfind(')');
        if (a == std::string::npos || b == std::string::npos || b < a)
            throw std::runtime_error(dict.path() + ": sets ( <name> { ... } ... ) expected");
        setsDict_ =
            std::make_shared<io::Dictionary>(io::parseDictionary(text.substr(a + 1, b - a - 1), dict.path() + "/sets"));
    }
    for (const io::Entry* e : setsDict_->entries()) {
        if (!e->isDict()) continue;
        const io::Dictionary& d = e->dict();
        Set s;
        s.name = e->keyword();
        s.type = d.get<std::string>("type");
        s.axis = d.getOrDefault<std::string>("axis", "default");
        static const char* axes[] = {"xyz", "x", "y", "z", "distance", "default"};
        if (std::find(std::begin(axes), std::end(axes), s.axis) == std::end(axes))
            throw std::runtime_error(d.path() + ": axis " + s.axis);
        if (s.type == "uniform" || s.type == "face" || s.type == "midPoint" || s.type == "midPointAndFace")
            refuse("set type " + s.type + " (OpenFOAM 13 renamed it and stops)");
        if (s.type != "lineUniform" && s.type != "lineFace" && s.type != "lineCell" && s.type != "lineCellFace" &&
            s.type != "points")
            refuse("set type " + s.type +
                   " (lineUniform, lineFace, lineCell, lineCellFace and points are implemented)");
        if (d.found(s.type + "Coeffs")) refuse("set " + s.name + ": " + s.type + "Coeffs");
        if (s.type == "points") {
            s.points = d.get<std::vector<Vec3>>("points");
            s.ordered = d.get<bool>("ordered");
            sets_.push_back(std::move(s));
            continue;
        }
        s.start = d.get<Vec3>("start");
        s.end = d.get<Vec3>("end");
        if (s.type == "lineUniform") s.nPoints = d.get<label>("nPoints");
        if (s.type == "lineUniform" && parallel::nRanks() > 1) refuse("lineUniform sets in decomposed runs");
        if (s.type == "lineCellFace" && d.getOrDefault<bool>("storeBothProcFaces", false))
            refuse("storeBothProcFaces (decomposed runs only)");
        sets_.push_back(std::move(s));
    }
    if (!sets_.empty()) {
        host.log() << "Reading set description:\n";
        for (const auto& s : sets_) host.log() << "    " << s.name << "\n";
        host.log() << "\n";
    }
}

void SetsOF13::write() {
    if (sets_.empty()) return;
    const bool par = parallel::nRanks() > 1;
    const SampleMesh sm(host_.polyMesh(), par ? 2 : 0);
    std::vector<parallel::ProcessorPatch> procPatches;
    if (par)
        for (const auto& q : parallel::processorPatches(host_.polyMesh(), host_.caseRef().meshExtras())) {
            if (q.referPatch >= 0) refuse("sets next to processorCyclic patches in decomposed runs");
            procPatches.push_back(q);
        }
    // Another region: postProcessing/<region>/<name> (OpenFOAM 13 writeFile).
    const fs::path dir = fs::path(host_.postProcessingDir()) / host_.regionName() / name_ / host_.timeName();
    if (parallel::master()) fs::create_directories(dir);
    const int P = host_.caseRef().control().writePrecision;
    const std::size_t cw = static_cast<std::size_t>(P) + 7;

    // Fields found (in the order given), each as component columns.
    struct Field {
        std::string name;
        std::vector<std::string> cmpts;
        std::vector<std::vector<scalar>> cells, points;  // per component
        std::vector<std::vector<scalar>> faces;          // cellPointFace: per poly face
    };
    std::vector<Field> fields;
    const auto& reg = host_.context().registry();
    std::unique_ptr<PointInterp13> cp;
    const bool cpf = interp_ == "cellPointFace";
    std::unique_ptr<parallel::SharedPoints> shared;
    if (par && (interp_ == "cellPoint" || cpf))
        shared = std::make_unique<parallel::SharedPoints>(
            host_.polyMesh(), parallel::processorPatches(host_.polyMesh(), host_.caseRef().meshExtras()));
    if (interp_ == "cellPoint" || cpf) cp = std::make_unique<PointInterp13>(sm, shared.get());
    label nProcFaces = 0;
    for (const auto& q : procPatches) nProcFaces += q.size;
    // cellPointFace: face values by linear interpolation with OpenFOAM 13's
    // weights (surfaceInterpolation::makeWeights), boundary values on the
    // boundary faces.
    std::vector<double> lambda;
    std::vector<char> emptyFace;
    if (cpf) {
        const PolyMesh& pm = host_.polyMesh();
        lambda.resize(static_cast<std::size_t>(pm.nInternalFaces()));
        for (label f = 0; f < pm.nInternalFaces(); ++f) {
            const std::size_t fs = static_cast<std::size_t>(f);
            const Vec3& Sf = sm.geo.faceAreas[fs];
            const Vec3& Cf = sm.geo.faceCentres[fs];
            const Vec3& Co = sm.geo.cellCentres[static_cast<std::size_t>(pm.owner[fs])];
            const Vec3& Cn = sm.geo.cellCentres[static_cast<std::size_t>(pm.neighbour[fs])];
            const double so = std::abs(static_cast<double>(lg::dotOF(Sf, Cf - Co)));
            const double sn = std::abs(static_cast<double>(lg::dotOF(Sf, Cn - Cf)));
            const double son = so + sn;
            if (sn / kVGreat < son) {
                lambda[fs] = sn / son;
            } else {
                const double dOwn = std::sqrt(lg::dotOF(Cf - Co, Cf - Co));
                const double dNei = std::sqrt(lg::dotOF(Cn - Cf, Cn - Cf));
                const double dOwnNei = dOwn + dNei;
                lambda[fs] = dNei / dOwnNei;
            }
        }
        emptyFace.assign(static_cast<std::size_t>(pm.nFaces() - pm.nInternalFaces()), 0);
        for (const Patch& pp : pm.patches)
            if (pp.type == "empty")
                for (label k = 0; k < pp.size; ++k)
                    emptyFace[static_cast<std::size_t>(pp.start + k - pm.nInternalFaces())] = 1;
    }
    // Boundary values by polyMesh boundary face (empty faces have none).
    const PolyMesh& pmesh = host_.polyMesh();
    auto polyBoundary = [&](const auto& field, const std::vector<scalar>& fvValues) {
        std::vector<scalar> out(static_cast<std::size_t>(pmesh.nFaces() - pmesh.nInternalFaces()), scalar(0));
        for (std::size_t pi = 0; pi < pmesh.patches.size(); ++pi) {
            const Patch& pp = pmesh.patches[pi];
            // (Processor faces are internal faces of the fv mesh.)
            if (pp.type == "empty" || pp.type == "processor" || pp.size == 0) continue;
            const label b0 = field.patchField(static_cast<label>(pi)).boundaryStart();
            for (label k = 0; k < pp.size; ++k)
                out[static_cast<std::size_t>(pp.start + k - pmesh.nInternalFaces())] =
                    fvValues[static_cast<std::size_t>(b0 + k)];
        }
        return out;
    };
    auto addComponents = [&](Field& f, const auto& field, const std::vector<std::vector<scalar>>& cells,
                             const std::vector<std::vector<scalar>>& bnd) {
        f.cells = cells;
        if (cp)
            for (std::size_t c = 0; c < cells.size(); ++c)
                f.points.push_back(cp->values(cells[c], polyBoundary(field, bnd[c])));
        if (cpf) {
            const PolyMesh& pm = host_.polyMesh();
            for (std::size_t c = 0; c < cells.size(); ++c) {
                std::vector<scalar> fv(static_cast<std::size_t>(pm.nFaces()), scalar(0));
                for (label fi = 0; fi < pm.nInternalFaces(); ++fi) {
                    const std::size_t fs = static_cast<std::size_t>(fi);
                    const scalar a = cells[c][static_cast<std::size_t>(pm.owner[fs])];
                    const scalar b = cells[c][static_cast<std::size_t>(pm.neighbour[fs])];
                    fv[fs] = static_cast<scalar>(lambda[fs]) * (a - b) + b;
                }
                const std::vector<scalar> pb = polyBoundary(field, bnd[c]);
                for (std::size_t k = 0; k < pb.size(); ++k)
                    fv[static_cast<std::size_t>(pm.nInternalFaces()) + k] = pb[k];
                // Processor faces: OpenFOAM 13's processor patch value is
                // the neighbouring processor's cell value across the face
                // (processorFvPatchField::evaluate).
                if (!procPatches.empty()) {
                    std::vector<Vec3> own(static_cast<std::size_t>(nProcFaces), Vec3{});
                    for (const auto& q : procPatches)
                        for (label k = 0; k < q.size; ++k)
                            own[static_cast<std::size_t>(q.ghostStart + k)].x =
                                cells[c][static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(q.start + k)])];
                    const std::vector<Vec3> nbr = parallel::exchangeFaceVectors(procPatches, own);
                    for (const auto& q : procPatches)
                        for (label k = 0; k < q.size; ++k)
                            fv[static_cast<std::size_t>(q.start + k)] = nbr[static_cast<std::size_t>(q.ghostStart + k)].x;
                }
                f.faces.push_back(std::move(fv));
            }
        }
    };
    for (const std::string& n : fields_) {
        Field f;
        f.name = n;
        if (const fv::volScalarField* s = scalarField(n)) {
            f.cmpts = {""};
            addComponents(f, *s, {s->internalToHost()}, {s->boundaryToHost()});
        } else if (const fv::volVectorField* v = vectorField(n)) {
            f.cmpts = {"x", "y", "z"};
            const auto ci = v->internalToHost();
            const auto bi = v->boundaryToHost();
            std::vector<std::vector<scalar>> c(3), b(3);
            for (const Vec3& x : ci) c[0].push_back(x.x), c[1].push_back(x.y), c[2].push_back(x.z);
            for (const Vec3& x : bi) b[0].push_back(x.x), b[1].push_back(x.y), b[2].push_back(x.z);
            // symmetryPlane values as OpenFOAM 13 sets them when the field
            // is read (basicSymmetry's evaluate, with the face normals).
            for (std::size_t pi = 0; pi < pmesh.patches.size(); ++pi) {
                const Patch& pp = pmesh.patches[pi];
                if (pp.type != "symmetryPlane" || pp.size == 0) continue;
                const label b0 = v->patchField(static_cast<label>(pi)).boundaryStart();
                for (label k = 0; k < pp.size; ++k) {
                    const Vec3 Sf = sm.geo.faceAreas[static_cast<std::size_t>(pp.start + k)];
                    const Vec3 nrm = Sf / static_cast<scalar>(std::sqrt(lg::dotOF(Sf, Sf)));
                    const std::size_t own =
                        static_cast<std::size_t>(pmesh.owner[static_cast<std::size_t>(pp.start + k)]);
                    double x = c[0][own], y = c[1][own], z = c[2][own];
                    mirrorHalf13(nrm, x, y, z);
                    const std::size_t j = static_cast<std::size_t>(b0 + k);
                    b[0][j] = static_cast<scalar>(x), b[1][j] = static_cast<scalar>(y),
                    b[2][j] = static_cast<scalar>(z);
                }
            }
            addComponents(f, *v, c, b);
            if (cp) constrainVectorPoints(sm, f.points);
        } else if (const auto* t = reg.symmTensorField(n)) {
            if (cp)
                for (const Patch& pp : host_.polyMesh().patches)
                    if (pp.size > 0 && pp.type != "empty" && pp.type != "patch" && pp.type != "wall")
                        refuse("cellPoint sets of symmTensor fields next to " + pp.type + " patches");
            f.cmpts = {"xx", "xy", "xz", "yy", "yz", "zz"};
            const auto ci = t->internalToHost();
            const auto bi = t->boundaryToHost();
            std::vector<std::vector<scalar>> c(6), b(6);
            auto put = [](std::vector<std::vector<scalar>>& o, const SymmTensor& x) {
                o[0].push_back(x.xx), o[1].push_back(x.xy), o[2].push_back(x.xz);
                o[3].push_back(x.yy), o[4].push_back(x.yz), o[5].push_back(x.zz);
            };
            for (const auto& x : ci) put(c, x);
            for (const auto& x : bi) put(b, x);
            addComponents(f, *t, c, b);
        } else if (reg.tensorField(n)) {
            refuse("tensor field " + n + " in sets");
        } else {
            host_.log() << io::foamWarningHead() << "    functionObjects::sets " << name_ << " cannot find required object "
                        << n << "\n";
            continue;
        }
        fields.push_back(std::move(f));
    }

    for (const Set& s : sets_) {
        Samples smp;
        if (s.type == "lineUniform") {
            std::vector<Vec3> pts;
            for (label i = 0; i < s.nPoints; ++i) {
                const double t = static_cast<double>(i) / static_cast<double>(s.nPoints - 1);
                pts.push_back(static_cast<scalar>(1 - t) * s.start + static_cast<scalar>(t) * s.end);
            }
            pointSamples(sm, pts, smp, procPatches, par);
            for (std::size_t i = 0; i < smp.x.size(); ++i) smp.dist[i] = mag(smp.x[i] - s.start);
        } else if (s.type == "points" && s.ordered) {
            // Tracked from point to point: distances along the points.
            pointSamples(sm, s.points, smp, procPatches, par);
        } else if (s.type == "points") {
            // Unordered: every point found in a cell, its index the segment;
            // no distances.
            for (std::size_t i = 0; i < s.points.size(); ++i) {
                const label c = sm.findCell(s.points[i]);
                if (c == -1) continue;
                smp.x.push_back(s.points[i]);
                smp.seg.push_back(static_cast<label>(i));
                smp.cell.push_back(c);
                smp.face.push_back(-1);
                smp.dist.push_back(0);  // (gathered by segment, then distance)
            }
        } else {
            lineSamples(sm, s.start, s.end, s.type != "lineCell", s.type != "lineFace", smp, procPatches);
        }
        std::size_t n = smp.x.size();
        const long long nAll = par ? parallel::sum(static_cast<long long>(n)) : static_cast<long long>(n);
        if (nAll == 0) refuse("set " + s.name + " has no points (OpenFOAM 13 warns)");
        // Values.
        std::vector<std::vector<double>> cols;  // per field component
        std::vector<CellPointInterpolation::Weights> w;
        std::vector<CellPointFaceWeight> wf;
        if (cpf)
            for (std::size_t i = 0; i < n; ++i)
                wf.push_back(cellPointFaceWeight(sm, smp.x[i], smp.cell[i], smp.face[i]));
        else if (cp)
            for (std::size_t i = 0; i < n; ++i) w.push_back(cellPointWeight(sm, smp.x[i], smp.cell[i], smp.face[i]));
        const label nIntFaces = host_.polyMesh().nInternalFaces();
        for (const Field& f : fields) {
            for (std::size_t c = 0; c < f.cmpts.size(); ++c) {
                std::vector<double> col(n);
                for (std::size_t i = 0; i < n; ++i) {
                    const label cell = smp.cell[i];
                    if (cpf) {
                        const CellPointFaceWeight& q = wf[i];
                        const scalar cv = f.cells[c][static_cast<std::size_t>(cell)];
                        // The face's value: interpolated, the boundary value,
                        // or (empty patches) the cell's.
                        const scalar fv = q.face >= nIntFaces && emptyFace[static_cast<std::size_t>(q.face - nIntFaces)]
                                              ? cv
                                              : f.faces[c][static_cast<std::size_t>(q.face)];
                        const auto& pv = f.points[c];
                        scalar v = 0;
                        if (q.mode == 0) {
                            const scalar ts[4] = {pv[static_cast<std::size_t>(q.p[0])],
                                                  pv[static_cast<std::size_t>(q.p[1])], fv, cv};
                            for (int k = 0; k < 4; ++k) v += static_cast<scalar>(q.phi[k]) * ts[k];
                        } else if (q.mode == 1) {
                            v += static_cast<scalar>(q.phi[0]) * pv[static_cast<std::size_t>(q.p[0])];
                            v += static_cast<scalar>(q.phi[1]) * pv[static_cast<std::size_t>(q.p[1])];
                            v += static_cast<scalar>(q.phi[2]) * fv;
                        } else {
                            v = fv;
                        }
                        col[i] = v;
                    } else if (!cp) {
                        col[i] = f.cells[c][static_cast<std::size_t>(cell)];
                    } else {
                        const auto& wi = w[i];
                        scalar v = f.cells[c][static_cast<std::size_t>(cell)] * wi.w[0];
                        v += f.points[c][static_cast<std::size_t>(wi.p[0])] * wi.w[1];
                        v += f.points[c][static_cast<std::size_t>(wi.p[1])] * wi.w[2];
                        v += f.points[c][static_cast<std::size_t>(wi.p[2])] * wi.w[3];
                        col[i] = v;
                    }
                }
                cols.push_back(std::move(col));
            }
        }
        // coordSet::gather: every processor's samples, stably sorted by
        // segment, then distance; the master writes them.
        if (par) {
            std::vector<int> counts;
            const std::vector<Vec3> ax = parallel::allGathervOf(smp.x, &counts);
            const std::vector<double> ad = parallel::allGathervOf(smp.dist);
            const std::vector<label> as = parallel::allGathervOf(smp.seg);
            std::vector<std::vector<double>> ac;
            for (const auto& c : cols) ac.push_back(parallel::allGathervOf(c));
            std::vector<std::size_t> order(ax.size());
            for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
            std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
                return as[a] < as[b] ? true : as[a] > as[b] ? false : ad[a] < ad[b];
            });
            n = ax.size();
            smp.x.resize(n);
            smp.dist.resize(n);
            smp.seg.resize(n);
            for (std::size_t i = 0; i < n; ++i) {
                smp.x[i] = ax[order[i]];
                smp.dist[i] = ad[order[i]];
                smp.seg[i] = as[order[i]];
            }
            for (std::size_t c = 0; c < cols.size(); ++c) {
                cols[c].resize(n);
                for (std::size_t i = 0; i < n; ++i) cols[c][i] = ac[c][order[i]];
            }
            if (!parallel::master()) continue;
        }
        bool identity = true;
        for (std::size_t i = 0; i < n; ++i) identity = identity && smp.seg[i] == static_cast<label>(i);
        const bool separate = !identity;
        // Header.
        std::vector<std::string> names;
        // (axis default: the distance and the position.)
        const bool hasDist = !(s.type == "points" && !s.ordered);
        const bool scalarAxis = s.axis == "x" || s.axis == "y" || s.axis == "z" ||
                                ((s.axis == "distance" || s.axis == "default") && hasDist);
        const bool pointAxis = s.axis == "xyz" || s.axis == "default";
        if (scalarAxis) names.push_back(s.axis == "default" ? "distance" : s.axis);
        if (pointAxis) names.insert(names.end(), {"x", "y", "z"});
        for (const Field& f : fields)
            for (const auto& c : f.cmpts) names.push_back(c.empty() ? f.name : f.name + "_" + c);
        std::ofstream os(dir / (s.name + (csv_ ? ".csv" : ".xy")));
        if (csv_) {
            // csv: unaligned names and values joined by commas, segments not
            // separated.
            for (std::size_t i = 0; i < names.size(); ++i) os << (i > 0 ? "," : "") << names[i];
            os << "\n" << std::setprecision(P);
            for (std::size_t i = 0; i < n; ++i) {
                if (i > 0) os << "\n";
                bool first = true;
                auto put = [&](double v) {
                    if (!first) os << ',';
                    os << v;
                    first = false;
                };
                if (s.axis == "x") {
                    put(smp.x[i].x);
                } else if (s.axis == "y") {
                    put(smp.x[i].y);
                } else if (s.axis == "z") {
                    put(smp.x[i].z);
                } else if (scalarAxis) {
                    put(smp.dist[i]);
                }
                if (pointAxis) {
                    put(smp.x[i].x);
                    put(smp.x[i].y);
                    put(smp.x[i].z);
                }
                for (const auto& c : cols) put(c[i]);
            }
            os << "\n";
            continue;
        }
        os << "# ";
        for (std::size_t i = 0; i < names.size(); ++i) {
            if (i > 0) os << ' ';
            const std::size_t width = cw - (i == 0 ? 2 : 0);
            const std::string& nm = names[i];
            if (nm.size() < width) {
                os << std::string(width - nm.size(), ' ') << nm;
            } else {
                os << nm.substr(0, width - 3) << "...";
            }
        }
        os << "\n";
        os << std::setprecision(P);
        for (std::size_t i = 0; i < n; ++i) {
            if (i > 0) {
                os << "\n";
                if (separate && smp.seg[i] != smp.seg[i - 1]) os << "\n\n";
            }
            bool first = true;
            auto put = [&](double v) {
                if (!first) os << ' ';
                os << std::setw(static_cast<int>(cw)) << v;
                first = false;
            };
            if (s.axis == "x") {
                put(smp.x[i].x);
            } else if (s.axis == "y") {
                put(smp.x[i].y);
            } else if (s.axis == "z") {
                put(smp.x[i].z);
            } else if (scalarAxis) {
                put(smp.dist[i]);
            }
            if (pointAxis) {
                put(smp.x[i].x);
                put(smp.x[i].y);
                put(smp.x[i].z);
            }
            for (const auto& c : cols) put(c[i]);
        }
        os << "\n";
    }
}

// ------------------------------------------------------------ streamlines

namespace {

// A field sampled along streamlines: cellPoint values by component.
struct StreamField {
    std::string name;
    int nCmpt = 1;
    std::vector<std::vector<scalar>> cells, points;
};

// Values per polyMesh boundary face (empty faces have none), as the sets.
template <class F>
std::vector<scalar> streamPolyBoundary(const PolyMesh& pm, const F& field, const std::vector<scalar>& fvValues) {
    std::vector<scalar> out(static_cast<std::size_t>(pm.nFaces() - pm.nInternalFaces()), scalar(0));
    for (std::size_t pi = 0; pi < pm.patches.size(); ++pi) {
        const Patch& pp = pm.patches[pi];
        if (pp.type == "empty" || pp.size == 0) continue;
        const label b0 = field.patchField(static_cast<label>(pi)).boundaryStart();
        for (label k = 0; k < pp.size; ++k)
            out[static_cast<std::size_t>(pp.start + k - pm.nInternalFaces())] =
                fvValues[static_cast<std::size_t>(b0 + k)];
    }
    return out;
}

// The field's cell values and its values per polyMesh boundary face, by
// component (symmetryPlane faces of a vector field: its mirrored half, as
// the sets build them); 0 if it is neither a scalar nor a vector field.
// sf/vf: the field named n (solver or function-object field), or null.
int streamArrays(const fv::volScalarField* sf, const fv::volVectorField* vf, const PolyMesh& pm,
                 const MeshGeometry& geo, std::vector<std::vector<scalar>>& c, std::vector<std::vector<scalar>>& pb) {
    std::vector<std::vector<scalar>> b;
    c.clear();
    pb.clear();
    if (const fv::volScalarField* s = sf) {
        c = {s->internalToHost()};
        pb = {streamPolyBoundary(pm, *s, s->boundaryToHost())};
        return 1;
    }
    if (const fv::volVectorField* v = vf) {
        c.resize(3);
        b.resize(3);
        for (const Vec3& x : v->internalToHost()) c[0].push_back(x.x), c[1].push_back(x.y), c[2].push_back(x.z);
        for (const Vec3& x : v->boundaryToHost()) b[0].push_back(x.x), b[1].push_back(x.y), b[2].push_back(x.z);
        for (std::size_t pi = 0; pi < pm.patches.size(); ++pi) {
            const Patch& pp = pm.patches[pi];
            if (pp.type != "symmetryPlane" || pp.size == 0) continue;
            const label b0 = v->patchField(static_cast<label>(pi)).boundaryStart();
            for (label k = 0; k < pp.size; ++k) {
                const Vec3 Sf = geo.faceAreas[static_cast<std::size_t>(pp.start + k)];
                const Vec3 nrm = Sf / static_cast<scalar>(std::sqrt(lg::dotOF(Sf, Sf)));
                const std::size_t own = static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(pp.start + k)]);
                double x = c[0][own], y = c[1][own], z = c[2][own];
                mirrorHalf13(nrm, x, y, z);
                const std::size_t j = static_cast<std::size_t>(b0 + k);
                b[0][j] = static_cast<scalar>(x), b[1][j] = static_cast<scalar>(y), b[2][j] = static_cast<scalar>(z);
            }
        }
        for (int k = 0; k < 3; ++k) pb.push_back(streamPolyBoundary(pm, *v, b[static_cast<std::size_t>(k)]));
        return 3;
    }
    return 0;
}

// The field from its cell and boundary-face values: the cellPoint point
// values (cp, if given) on the mesh of sm.
void streamFinish(const SampleMesh& sm, const PointInterp13* cp, const std::string& n, int nCmpt,
                  std::vector<std::vector<scalar>> c, const std::vector<std::vector<scalar>>& pb, StreamField& f) {
    f.name = n;
    f.nCmpt = nCmpt;
    f.points.clear();
    if (cp)
        for (std::size_t k = 0; k < c.size(); ++k) f.points.push_back(cp->values(c[k], pb[k]));
    f.cells = std::move(c);
    if (cp && nCmpt == 3) constrainVectorPoints(sm, f.points);
}

// The field's cell and (cellPoint) point values, as the sets build them;
// false if it is neither a scalar nor a vector field.
bool streamField(const fv::volScalarField* sf, const fv::volVectorField* vf, const SampleMesh& sm,
                 const PointInterp13* cp, const std::string& n, StreamField& f) {
    std::vector<std::vector<scalar>> c, pb;
    const int nCmpt = streamArrays(sf, vf, sm.mesh, sm.geo, c, pb);
    if (nCmpt == 0) return false;
    streamFinish(sm, cp, n, nCmpt, std::move(c), pb, f);
    return true;
}

// One streamline particle (streamlinesParticle).
struct StreamParticle {
    Particle p;
    label lifeTime = 0, track = 0, part = 0;
    double age = 0;
    bool keep = true;
    std::vector<Vec3> pos;
    std::vector<double> ages;
    std::vector<std::vector<double>> values;  // per sample: every field component
};

// One sample of a track.
struct StreamSample {
    Vec3 x;
    label track, part;
    double age;
    std::vector<double> values;
};

struct StreamTrack {
    const SampleMesh& sm;
    const std::vector<StreamField>& fields;
    const StreamField& U;
    int Ucol;  // first column of U among the field columns, -1: not sampled
    bool cellPoint, forward;
    label nSubCycle;
    double trackLength, maxDt;
    std::vector<StreamSample>& out;
    std::ostream* log;
    // A decomposed run: the processor of each cell of the undecomposed mesh.
    const std::vector<int>* cellProc = nullptr;
};

double streamValue(const StreamTrack& td, const StreamField& f, int c, label cell,
                   const CellPointInterpolation::Weights* w) {
    if (!w) return f.cells[static_cast<std::size_t>(c)][static_cast<std::size_t>(cell)];
    scalar v = f.cells[static_cast<std::size_t>(c)][static_cast<std::size_t>(cell)] * w->w[0];
    v += f.points[static_cast<std::size_t>(c)][static_cast<std::size_t>(w->p[0])] * w->w[1];
    v += f.points[static_cast<std::size_t>(c)][static_cast<std::size_t>(w->p[1])] * w->w[2];
    v += f.points[static_cast<std::size_t>(c)][static_cast<std::size_t>(w->p[2])] * w->w[3];
    (void)td;
    return v;
}

// streamlinesParticle::interpolateFields: stores the field values, returns U.
Vec3 streamInterpolate(const StreamTrack& td, StreamParticle& sp) {
    const Vec3 x = td.sm.position(sp.p);
    CellPointInterpolation::Weights w;
    if (td.cellPoint) w = cellPointWeight(td.sm, x, sp.p.s.cell, sp.p.s.face);
    const CellPointInterpolation::Weights* wp = td.cellPoint ? &w : nullptr;
    std::vector<double> row;
    for (const StreamField& f : td.fields)
        for (int c = 0; c < f.nCmpt; ++c) row.push_back(streamValue(td, f, c, sp.p.s.cell, wp));
    Vec3 U;
    if (td.Ucol >= 0) {
        U = Vec3(static_cast<scalar>(row[static_cast<std::size_t>(td.Ucol)]),
                 static_cast<scalar>(row[static_cast<std::size_t>(td.Ucol) + 1]),
                 static_cast<scalar>(row[static_cast<std::size_t>(td.Ucol) + 2]));
    } else {
        U = Vec3(static_cast<scalar>(streamValue(td, td.U, 0, sp.p.s.cell, wp)),
                 static_cast<scalar>(streamValue(td, td.U, 1, sp.p.s.cell, wp)),
                 static_cast<scalar>(streamValue(td, td.U, 2, sp.p.s.cell, wp)));
    }
    sp.values.push_back(std::move(row));
    return U;
}

void streamEndTrack(const StreamTrack& td, StreamParticle& sp) {
    const label part = td.forward ? sp.part : -1 - sp.part;
    if (!td.forward) {
        std::reverse(sp.pos.begin(), sp.pos.end());
        std::reverse(sp.ages.begin(), sp.ages.end());
        std::reverse(sp.values.begin(), sp.values.end());
    }
    for (std::size_t i = 0; i < sp.pos.size(); ++i)
        td.out.push_back({sp.pos[i], sp.track, part, sp.ages[i], std::move(sp.values[i])});
    sp.pos.clear();
    sp.ages.clear();
    sp.values.clear();
    ++sp.part;
}

// particle::hitFace for a streamline particle: internal faces are crossed;
// wall, wedge, symmetry and basic patches remove it. True when the face is
// a processor face of a decomposed run (the particle is sent across).
bool streamHitFace(const StreamTrack& td, StreamParticle& sp) {
    const lg::TrackMeshView& m = td.sm.v;
    if (sp.p.s.face < 0) return false;
    if (sp.p.s.face < m.nInternalFaces) {
        const label f = sp.p.s.face;
        lg::changeCell(m, sp.p.s);
        const PolyMesh& pm = td.sm.mesh;
        if (td.sm.own) return !(*td.sm.own)[static_cast<std::size_t>(sp.p.s.cell)];
        return td.cellProc && (*td.cellProc)[static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(f)])] !=
                                  (*td.cellProc)[static_cast<std::size_t>(pm.neighbour[static_cast<std::size_t>(f)])];
    }
    const label f = sp.p.s.face;
    const PolyMesh& pm = td.sm.mesh;
    for (const Patch& pp : pm.patches) {
        if (f < pp.start || f >= pp.start + pp.size) continue;
        const std::string& t = pp.type;
        if (t == "cyclic" || t == "cyclicSlip" || t == "processor" || t == "processorCyclic" ||
            t.rfind("nonConformal", 0) == 0 || t.rfind("cyclicAMI", 0) == 0)
            refuse("streamlines crossing " + t + " patches are not implemented");
        sp.keep = false;
        return false;
    }
    return false;
}

// The loop of streamlinesParticle::move. In a decomposed run a particle
// sent to another processor moves on there from the start of the loop
// (subIter 0 again). True: on a processor part (td.sm.own), the particle
// went into another processor's cell, which moves it on.
bool streamMoveLoop(const StreamTrack& td, StreamParticle& sp) {
    const label nSub = std::max<label>(1, td.nSubCycle);
    while (sp.keep && sp.lifeTime > 0) {
        double dt = td.maxDt;
        for (label subIter = 0; subIter < nSub; ++subIter) {
            --sp.lifeTime;
            sp.pos.push_back(td.sm.position(sp.p));
            sp.ages.push_back(sp.age);
            Vec3 U = streamInterpolate(td, sp);
            if (!td.forward) U = Vec3(-U.x, -U.y, -U.z);
            const double magU = std::sqrt(lg::dotOF(U, U));
            if (magU < kSmall) {
                sp.lifeTime = 0;
                break;
            }
            U = Vec3(static_cast<scalar>(U.x / magU), static_cast<scalar>(U.y / magU), static_cast<scalar>(U.z / magU));
            if (td.trackLength < kGreat) {
                dt = td.trackLength;
            } else if (subIter == 0) {
                Particle copy = sp.p;
                const double f =
                    trackToFace(td.sm.v, copy,
                                Vec3(static_cast<scalar>(td.maxDt * U.x), static_cast<scalar>(td.maxDt * U.y),
                                     static_cast<scalar>(td.maxDt * U.z)),
                                0, td.log);
                dt *= (1 - f) / static_cast<double>(td.nSubCycle);
            } else if (subIter == td.nSubCycle - 1) {
                dt = td.maxDt;
            }
            const Vec3 disp(static_cast<scalar>(dt * U.x), static_cast<scalar>(dt * U.y),
                            static_cast<scalar>(dt * U.z));
            const double f = trackToFace(td.sm.v, sp.p, disp, 0, td.log);
            const bool sent = streamHitFace(td, sp);
            sp.age += (td.forward ? +1 : -1) * dt / magU * (1 - f);
            if (sent && td.sm.own) return true;
            if (!sp.keep || sent || sp.lifeTime == 0) break;
        }
    }
    return false;
}

// The end of streamlinesParticle::move: the last sample and the track part.
void streamMoveEnd(const StreamTrack& td, StreamParticle& sp) {
    if (sp.lifeTime == 0) {
        sp.keep = false;
    } else {
        sp.pos.push_back(td.sm.position(sp.p));
        sp.ages.push_back(sp.age);
        streamInterpolate(td, sp);
    }
    streamEndTrack(td, sp);
}

// streamlinesParticle::move.
void streamMove(const StreamTrack& td, StreamParticle& sp) {
    sp.keep = true;
    streamMoveLoop(td, sp);
    streamMoveEnd(td, sp);
}

// ------------------------------------------- decomposed: per processor part

// Sends send[r] to rank r and returns what each rank sent here. Collective.
template <class T>
std::vector<std::vector<T>> exchangeAll(const std::vector<std::vector<T>>& send, int tag) {
    const int nr = parallel::nRanks(), me = parallel::myRank();
    std::vector<long long> counts(static_cast<std::size_t>(nr));
    for (int r = 0; r < nr; ++r)
        counts[static_cast<std::size_t>(r)] = static_cast<long long>(send[static_cast<std::size_t>(r)].size());
    const std::vector<long long> all = parallel::allGathervOf(counts);
    std::vector<std::vector<T>> recv(static_cast<std::size_t>(nr));
    parallel::Exchange ex;
    for (int r = 0; r < nr; ++r) {
        const auto ur = static_cast<std::size_t>(r);
        if (r == me) {
            recv[ur] = send[ur];
            continue;
        }
        const auto n = static_cast<std::size_t>(all[ur * static_cast<std::size_t>(nr) + static_cast<std::size_t>(me)]);
        recv[ur].resize(n);
        if (n > 0) ex.receive(r, tag, recv[ur].data(), n * sizeof(T));
    }
    for (int r = 0; r < nr; ++r)
        if (r != me && !send[static_cast<std::size_t>(r)].empty())
            ex.send(r, tag, send[static_cast<std::size_t>(r)].data(), send[static_cast<std::size_t>(r)].size() * sizeof(T));
    ex.waitAll();
    return recv;
}

constexpr int kPartTag = 7641;

long long bitsOf(double x) {
    long long b;
    std::memcpy(&b, &x, sizeof b);
    return b;
}
double fromBits(long long b) {
    double x;
    std::memcpy(&x, &b, sizeof x);
    return x;
}

// A decomposed run's part of the mesh for one processor's streamlines: its
// own cells and every cell sharing a point with them, with all their faces
// and points, numbered as the undecomposed mesh numbers them (cells, faces
// and points in undecomposed order; each face in its undecomposed
// orientation, between its undecomposed owner and neighbour). A face
// between a part cell and a cell outside the part has one extra cell, the
// last, on the other side. The own cells, their faces and the points
// around them then have the undecomposed mesh's geometry, tet
// decomposition and cellPoint interpolation, bit for bit.
struct StreamPart {
    PolyMesh mesh;
    label nCells = 0;                     // without the extra cell
    std::vector<char> own;                // per mesh cell (the extra one: 0)
    std::vector<label> cellGlobal;        // per part cell
    std::vector<int> cellRank;            // per part cell: its processor
    std::vector<label> faceGlobal;        // per part face
    std::unordered_map<label, label> cellOf, faceOf;  // undecomposed -> part
    std::vector<label> localCell;         // per part cell: the own cell here, or -1
    std::vector<label> localBoundary;     // per part boundary face: the own boundary face here, or -1
    // Field values of the other processors' cells and boundary faces: per
    // processor, what is sent there (cells / boundary faces here) and what
    // is filled from there (part cells / part boundary faces), in order.
    std::vector<std::vector<label>> sendCells, recvCells, sendBoundary, recvBoundary;
};

// The undecomposed patch of each processor patch: -1.
struct PartAddressing {
    std::vector<label> cell, face, point;
    std::vector<char> flip;
};

StreamPart buildStreamPart(const PolyMesh& L, const PartAddressing& a) {
    const int nr = parallel::nRanks(), me = parallel::myRank();
    const label ni = L.nInternalFaces(), nf = L.nFaces();
    std::vector<label> patchOf(static_cast<std::size_t>(nf - ni), -1);  // per boundary face: part patch, -1 processor
    std::vector<label> partPatch(L.patches.size(), -1);
    {
        label k = 0;
        for (std::size_t pi = 0; pi < L.patches.size(); ++pi) {
            const Patch& pp = L.patches[pi];
            if (pp.type == "processor") continue;
            partPatch[pi] = k++;
            for (label j = 0; j < pp.size; ++j) patchOf[static_cast<std::size_t>(pp.start + j - ni)] = partPatch[pi];
        }
    }
    // Local cells' faces: owned, then as neighbour (face order).
    std::vector<label> cStart(static_cast<std::size_t>(L.nCells) + 1, 0);
    for (label f = 0; f < nf; ++f) ++cStart[static_cast<std::size_t>(L.owner[static_cast<std::size_t>(f)]) + 1];
    for (label f = 0; f < ni; ++f) ++cStart[static_cast<std::size_t>(L.neighbour[static_cast<std::size_t>(f)]) + 1];
    for (label c = 0; c < L.nCells; ++c) cStart[static_cast<std::size_t>(c) + 1] += cStart[static_cast<std::size_t>(c)];
    std::vector<label> cFaces(static_cast<std::size_t>(cStart.back()));
    {
        std::vector<label> fill(cStart.begin(), cStart.end() - 1);
        for (label f = 0; f < nf; ++f)
            cFaces[static_cast<std::size_t>(fill[static_cast<std::size_t>(L.owner[static_cast<std::size_t>(f)])]++)] = f;
        for (label f = 0; f < ni; ++f)
            cFaces[static_cast<std::size_t>(fill[static_cast<std::size_t>(L.neighbour[static_cast<std::size_t>(f)])]++)] =
                f;
    }
    // The points on processor faces, and the processors holding each.
    std::vector<label> bpIndex(L.points.size(), -1);
    std::vector<label> bpts;
    for (label f = ni; f < nf; ++f) {
        if (patchOf[static_cast<std::size_t>(f - ni)] >= 0) continue;
        for (label i = 0; i < L.faceSize(f); ++i) {
            const label p = L.face(f)[i];
            if (bpIndex[static_cast<std::size_t>(p)] < 0) {
                bpIndex[static_cast<std::size_t>(p)] = static_cast<label>(bpts.size());
                bpts.push_back(p);
            }
        }
    }
    std::vector<std::vector<int>> ranksOf(bpts.size());
    {
        std::vector<std::vector<label>> ask(static_cast<std::size_t>(nr));
        for (label p : bpts) {
            const label g = a.point[static_cast<std::size_t>(p)];
            ask[static_cast<std::size_t>(g % nr)].push_back(g);
        }
        const std::vector<std::vector<label>> asked = exchangeAll(ask, kPartTag);
        std::unordered_map<label, std::vector<int>> holders;
        for (int r = 0; r < nr; ++r)
            for (label g : asked[static_cast<std::size_t>(r)]) holders[g].push_back(r);
        std::vector<std::vector<label>> reply(static_cast<std::size_t>(nr));
        for (int r = 0; r < nr; ++r)
            for (label g : asked[static_cast<std::size_t>(r)]) {
                const std::vector<int>& h = holders[g];
                reply[static_cast<std::size_t>(r)].push_back(static_cast<label>(h.size()));
                for (int q : h) reply[static_cast<std::size_t>(r)].push_back(q);
            }
        const std::vector<std::vector<label>> got = exchangeAll(reply, kPartTag + 1);
        std::vector<std::size_t> at(static_cast<std::size_t>(nr), 0);
        for (std::size_t k = 0; k < bpts.size(); ++k) {
            const label g = a.point[static_cast<std::size_t>(bpts[k])];
            const auto d = static_cast<std::size_t>(g % nr);
            std::size_t& i = at[d];
            const label n = got[d][i++];
            for (label j = 0; j < n; ++j) ranksOf[k].push_back(static_cast<int>(got[d][i++]));
        }
    }
    // The own cells each other processor needs: those with a point it holds.
    std::vector<std::vector<label>> sendTo(static_cast<std::size_t>(nr));
    {
        for (label c = 0; c < L.nCells; ++c) {
            std::vector<int> qs;
            for (label k = cStart[static_cast<std::size_t>(c)]; k < cStart[static_cast<std::size_t>(c) + 1]; ++k) {
                const label f = cFaces[static_cast<std::size_t>(k)];
                for (label i = 0; i < L.faceSize(f); ++i) {
                    const label b = bpIndex[static_cast<std::size_t>(L.face(f)[i])];
                    if (b < 0) continue;
                    for (int q : ranksOf[static_cast<std::size_t>(b)])
                        if (q != me) qs.push_back(q);
                }
            }
            std::sort(qs.begin(), qs.end());
            qs.erase(std::unique(qs.begin(), qs.end()), qs.end());
            for (int q : qs) sendTo[static_cast<std::size_t>(q)].push_back(c);
        }
    }
    // Cell records: cell, processor, its cell there, faces (face, 0 owner /
    // 1 neighbour, part patch or -1, boundary face there or -1, points in
    // undecomposed orientation), points (point, x, y, z bits).
    auto pack = [&](const std::vector<label>& cells, std::vector<long long>& out, std::vector<label>* bfaces) {
        for (label c : cells) {
            out.push_back(a.cell[static_cast<std::size_t>(c)]);
            out.push_back(me);
            out.push_back(c);
            out.push_back(cStart[static_cast<std::size_t>(c) + 1] - cStart[static_cast<std::size_t>(c)]);
            std::vector<label> pts;
            for (label k = cStart[static_cast<std::size_t>(c)]; k < cStart[static_cast<std::size_t>(c) + 1]; ++k) {
                const label f = cFaces[static_cast<std::size_t>(k)];
                const bool isOwner = L.owner[static_cast<std::size_t>(f)] == c;
                const bool flip = a.flip[static_cast<std::size_t>(f)] != 0;
                const label patch = f < ni ? -1 : patchOf[static_cast<std::size_t>(f - ni)];
                out.push_back(a.face[static_cast<std::size_t>(f)]);
                out.push_back((isOwner != flip) ? 0 : 1);
                out.push_back(patch);
                out.push_back(patch >= 0 ? f - ni : -1);
                if (patch >= 0 && bfaces) bfaces->push_back(f - ni);
                const label n = L.faceSize(f);
                const label* fv = L.face(f);
                out.push_back(n);
                out.push_back(a.point[static_cast<std::size_t>(fv[0])]);
                for (label i = 1; i < n; ++i) out.push_back(a.point[static_cast<std::size_t>(flip ? fv[n - i] : fv[i])]);
                for (label i = 0; i < n; ++i) pts.push_back(fv[i]);
            }
            std::sort(pts.begin(), pts.end());
            pts.erase(std::unique(pts.begin(), pts.end()), pts.end());
            out.push_back(static_cast<long long>(pts.size()));
            for (label p : pts) {
                const Vec3& x = L.points[static_cast<std::size_t>(p)];
                out.push_back(a.point[static_cast<std::size_t>(p)]);
                out.push_back(bitsOf(x.x));
                out.push_back(bitsOf(x.y));
                out.push_back(bitsOf(x.z));
            }
        }
    };
    StreamPart s;
    s.sendBoundary.resize(static_cast<std::size_t>(nr));
    std::vector<std::vector<long long>> records(static_cast<std::size_t>(nr));
    for (int q = 0; q < nr; ++q)
        if (q != me)
            pack(sendTo[static_cast<std::size_t>(q)], records[static_cast<std::size_t>(q)],
                 &s.sendBoundary[static_cast<std::size_t>(q)]);
    s.sendCells = sendTo;
    std::vector<std::vector<long long>> got = exchangeAll(records, kPartTag + 2);
    records.clear();
    // Parse (the own cells one at a time, not to hold a second copy of them).
    struct CellRec {
        label global, local;
        int rank;
    };
    struct FaceRec {
        label owner = -1, neighbour = -1, patch = -1;
        std::size_t ptsAt = 0;  // into facePts
        label nPts = 0;
        int bRank = -1;
        label bLocal = -1;
    };
    std::vector<CellRec> cells;
    std::unordered_map<label, FaceRec> faces;
    std::vector<label> facePts;
    std::unordered_map<label, Vec3> points;
    // Per processor (records order): the cells and boundary faces received.
    std::vector<std::vector<label>> recvCellsG(static_cast<std::size_t>(nr)), recvBoundaryG(static_cast<std::size_t>(nr));
    auto parse = [&](const std::vector<long long>& r, int q) {
        std::size_t i = 0;
        while (i < r.size()) {
            CellRec cr{static_cast<label>(r[i]), static_cast<label>(r[i + 2]), static_cast<int>(r[i + 1])};
            const label nFaces = static_cast<label>(r[i + 3]);
            i += 4;
            cells.push_back(cr);
            if (q != me) recvCellsG[static_cast<std::size_t>(q)].push_back(cr.global);
            for (label k = 0; k < nFaces; ++k) {
                const label fg = static_cast<label>(r[i]);
                const int side = static_cast<int>(r[i + 1]);
                const label patch = static_cast<label>(r[i + 2]);
                const label bl = static_cast<label>(r[i + 3]);
                const label n = static_cast<label>(r[i + 4]);
                i += 5;
                FaceRec& fr = faces[fg];
                if (fr.nPts == 0) {
                    fr.ptsAt = facePts.size();
                    fr.nPts = n;
                    fr.patch = patch;
                    for (label j = 0; j < n; ++j) facePts.push_back(static_cast<label>(r[i + static_cast<std::size_t>(j)]));
                }
                i += static_cast<std::size_t>(n);
                (side == 0 ? fr.owner : fr.neighbour) = cr.global;
                if (patch >= 0) {
                    fr.bRank = q;
                    fr.bLocal = bl;
                    if (q != me) recvBoundaryG[static_cast<std::size_t>(q)].push_back(fg);
                }
            }
            const label np = static_cast<label>(r[i++]);
            for (label k = 0; k < np; ++k, i += 4)
                points.emplace(static_cast<label>(r[i]),
                               Vec3(static_cast<scalar>(fromBits(r[i + 1])), static_cast<scalar>(fromBits(r[i + 2])),
                                    static_cast<scalar>(fromBits(r[i + 3]))));
        }
    };
    for (int q = 0; q < nr; ++q) {
        if (q == me) {
            std::vector<long long> one;
            for (label c = 0; c < L.nCells; ++c) {
                one.clear();
                pack(std::vector<label>{c}, one, nullptr);
                parse(one, me);
            }
        } else {
            parse(got[static_cast<std::size_t>(q)], q);
        }
        std::vector<long long>().swap(got[static_cast<std::size_t>(q)]);
    }
    std::sort(cells.begin(), cells.end(), [](const CellRec& x, const CellRec& y) { return x.global < y.global; });
    cells.erase(std::unique(cells.begin(), cells.end(),
                            [](const CellRec& x, const CellRec& y) { return x.global == y.global; }),
                cells.end());
    s.nCells = static_cast<label>(cells.size());
    for (const CellRec& c : cells) {
        s.cellOf.emplace(c.global, static_cast<label>(s.cellGlobal.size()));
        s.cellGlobal.push_back(c.global);
        s.cellRank.push_back(c.rank);
        s.own.push_back(c.rank == me ? 1 : 0);
        s.localCell.push_back(c.rank == me ? c.local : -1);
    }
    std::vector<label> inner, outer;
    for (const auto& [g, fr] : faces) (fr.patch < 0 ? inner : outer).push_back(g);
    std::sort(inner.begin(), inner.end());
    std::sort(outer.begin(), outer.end());
    std::vector<label> ptsG;
    ptsG.reserve(points.size());
    for (const auto& [g, x] : points) ptsG.push_back(g);
    std::sort(ptsG.begin(), ptsG.end());
    std::unordered_map<label, label> pointOf;
    PolyMesh& m = s.mesh;
    for (label g : ptsG) {
        pointOf.emplace(g, static_cast<label>(m.points.size()));
        m.points.push_back(points[g]);
    }
    points.clear();
    const label extra = s.nCells;
    bool usesExtra = false;
    m.faceOffsets.push_back(0);
    auto addFace = [&](label g, const FaceRec& fr) {
        for (label j = 0; j < fr.nPts; ++j) m.faceVertices.push_back(pointOf.at(facePts[fr.ptsAt + static_cast<std::size_t>(j)]));
        m.faceOffsets.push_back(static_cast<label>(m.faceVertices.size()));
        s.faceOf.emplace(g, static_cast<label>(s.faceGlobal.size()));
        s.faceGlobal.push_back(g);
    };
    auto cellOrExtra = [&](label g) {
        if (g < 0) {
            usesExtra = true;
            return extra;
        }
        return s.cellOf.at(g);
    };
    for (label g : inner) {
        const FaceRec& fr = faces[g];
        addFace(g, fr);
        m.owner.push_back(cellOrExtra(fr.owner));
        m.neighbour.push_back(cellOrExtra(fr.neighbour));
    }
    // Boundary faces, patch by patch (undecomposed face order keeps them so).
    std::vector<label> perPatch;
    for (std::size_t pi = 0; pi < L.patches.size(); ++pi) {
        if (partPatch[pi] < 0) continue;
        m.patches.push_back(L.patches[pi]);
        perPatch.push_back(0);
    }
    label lastPatch = 0;
    for (label g : outer) {
        const label pi = faces[g].patch;
        if (pi < lastPatch) throw std::logic_error("streamlines: undecomposed boundary faces out of patch order");
        lastPatch = pi;
        ++perPatch[static_cast<std::size_t>(pi)];
    }
    {
        label start = static_cast<label>(m.owner.size());
        for (std::size_t k = 0; k < m.patches.size(); ++k) {
            m.patches[k].start = start;
            m.patches[k].size = perPatch[k];
            start += perPatch[k];
        }
    }
    for (label g : outer) {
        const FaceRec& fr = faces[g];
        addFace(g, fr);
        m.owner.push_back(s.cellOf.at(fr.owner));
        s.localBoundary.push_back(fr.bRank == me ? fr.bLocal : -1);
    }
    m.nCells = s.nCells + (usesExtra ? 1 : 0);
    if (usesExtra) s.own.push_back(0);
    // Receive order -> part labels.
    s.recvCells.resize(static_cast<std::size_t>(nr));
    s.recvBoundary.resize(static_cast<std::size_t>(nr));
    for (int q = 0; q < nr; ++q) {
        for (label g : recvCellsG[static_cast<std::size_t>(q)]) s.recvCells[static_cast<std::size_t>(q)].push_back(s.cellOf.at(g));
        for (label g : recvBoundaryG[static_cast<std::size_t>(q)])
            s.recvBoundary[static_cast<std::size_t>(q)].push_back(s.faceOf.at(g) - m.nInternalFaces());
    }
    return s;
}

// The values of the other processors' part cells and boundary faces.
// cells/bnd: this processor's values (local cells / local boundary faces);
// returns them on the part.
void partValues(const StreamPart& s, const std::vector<scalar>& cells, const std::vector<scalar>& bnd,
                std::vector<scalar>& pc, std::vector<scalar>& pb) {
    const int nr = parallel::nRanks();
    const PolyMesh& m = s.mesh;
    pc.assign(static_cast<std::size_t>(m.nCells), scalar(0));
    pb.assign(static_cast<std::size_t>(m.nFaces() - m.nInternalFaces()), scalar(0));
    for (label c = 0; c < s.nCells; ++c)
        if (s.localCell[static_cast<std::size_t>(c)] >= 0)
            pc[static_cast<std::size_t>(c)] = cells[static_cast<std::size_t>(s.localCell[static_cast<std::size_t>(c)])];
    for (std::size_t b = 0; b < s.localBoundary.size(); ++b)
        if (s.localBoundary[b] >= 0) pb[b] = bnd[static_cast<std::size_t>(s.localBoundary[b])];
    std::vector<std::vector<scalar>> send(static_cast<std::size_t>(nr));
    for (int q = 0; q < nr; ++q) {
        for (label c : s.sendCells[static_cast<std::size_t>(q)]) send[static_cast<std::size_t>(q)].push_back(cells[static_cast<std::size_t>(c)]);
        for (label b : s.sendBoundary[static_cast<std::size_t>(q)]) send[static_cast<std::size_t>(q)].push_back(bnd[static_cast<std::size_t>(b)]);
    }
    const std::vector<std::vector<scalar>> got = exchangeAll(send, kPartTag + 3);
    for (int q = 0; q < nr; ++q) {
        const auto& g = got[static_cast<std::size_t>(q)];
        if (q == parallel::myRank()) continue;
        std::size_t i = 0;
        for (label c : s.recvCells[static_cast<std::size_t>(q)]) pc[static_cast<std::size_t>(c)] = g[i++];
        for (label b : s.recvBoundary[static_cast<std::size_t>(q)]) pb[static_cast<std::size_t>(b)] = g[i++];
    }
}

// symmetryPlanePolyPatch::n() of each undecomposed patch, as
// symmetryPlaneNormal sums it over the undecomposed faces (local: this
// processor's mesh, whose boundary faces are undecomposed faces).
std::vector<Vec3> undecomposedSymmetryNormals(const PolyMesh& L, const PartAddressing& a, const StreamPart& s) {
    std::vector<Vec3> out(s.mesh.patches.size());
    std::size_t k = 0;
    for (const Patch& pp : L.patches) {
        if (pp.type == "processor") continue;
        const std::size_t pk = k++;
        if (pp.type != "symmetryPlane") continue;
        std::vector<double> mine;  // face, unit area vector
        for (label j = 0; j < pp.size; ++j) {
            const label f = pp.start + j;
            const label nv = L.faceSize(f);
            const label* fv = L.face(f);
            auto P = [&](label i) { return L.points[static_cast<std::size_t>(fv[i])]; };
            Vec3 ar;
            if (nv == 3) {
                ar = scalar(1.0 / 2.0) * lg::crossOF(P(1) - P(0), P(2) - P(0));
            } else {
                Vec3 avg{};
                for (label i = 0; i < nv; ++i) avg += P(i);
                avg /= static_cast<scalar>(nv);
                Vec3 sum{};
                for (label i = 0; i < nv; ++i) sum += lg::crossOF(P(i == nv - 1 ? 0 : i + 1) - P(i), avg - P(i));
                ar = scalar(1.0 / 2.0) * sum;
            }
            const double mg = std::sqrt(lg::dotOF(ar, ar));
            if (mg > 0)
                ar /= static_cast<scalar>(mg);
            else
                ar = Vec3{};
            mine.push_back(static_cast<double>(a.face[static_cast<std::size_t>(f)]));
            mine.push_back(ar.x), mine.push_back(ar.y), mine.push_back(ar.z);
        }
        const std::vector<double> all = parallel::allGathervOf(mine);
        std::vector<std::size_t> order(all.size() / 4);
        for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
        std::sort(order.begin(), order.end(), [&](std::size_t x, std::size_t y) { return all[4 * x] < all[4 * y]; });
        Vec3 n{};
        for (std::size_t i : order)
            n += Vec3(static_cast<scalar>(all[4 * i + 1]), static_cast<scalar>(all[4 * i + 2]),
                      static_cast<scalar>(all[4 * i + 3]));
        if (!order.empty()) n /= static_cast<scalar>(order.size());
        out[pk] = n;
    }
    return out;
}

// vtkWriteOps::write (ascii): a line break after the 11th value and every
// 10 after.
template <class T>
void vtkValues(std::ostream& os, const std::vector<T>& v) {
    for (std::size_t i = 0; i < v.size(); ++i) {
        os << v[i];
        if (i > 0 && i % 10 == 0)
            os << '\n';
        else
            os << ' ';
    }
    os << '\n';
}

}  // namespace

// A decomposed run: the undecomposed mesh (constant/polyMesh next to the
// processor directories) and decomposePar's addressing, read and gathered
// once on the master, which tracks; the fields and points are gathered
// onto it at each write. The other processors keep only their own boundary
// list.
struct StreamlinesOF13::Decomposed {
    PolyMesh global;                         // master only
    std::vector<label> allCells, allPoints;  // master only: every processor's cell/point addressing, in rank order
    std::vector<int> cellProc;               // master only: per undecomposed cell
    std::vector<label> localBoundary;        // this processor's boundary faces off processor patches
    std::vector<label> allBoundary;          // master only: every processor's undecomposed boundary faces
    // Tracked per processor (no undecomposed mesh): decomposePar's addressing.
    bool perRank = false;
    PartAddressing addr;
};

StreamlinesOF13::StreamlinesOF13(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    auto srefuse = [](const std::string& m) { io::refuse("streamlines", m); };
    fields_ = dict.get<std::vector<std::string>>("fields");
    U_ = dict.getOrDefault<std::string>("U", "U");
    writeAge_ = dict.getOrDefault<bool>("writeAge", true);
    const std::string dir = dict.get<std::string>("direction");
    if (dir != "forward" && dir != "backward" && dir != "both")
        throw std::runtime_error(dict.path() + ": direction " + dir + " (forward, backward or both)");
    forward_ = dir == "forward";
    both_ = dir == "both";
    if (dict.getOrDefault<bool>("outside", false)) srefuse("outside yes (tracking outside cyclic transforms)");
    lifeTime_ = dict.get<label>("lifeTime");
    if (lifeTime_ < 1) throw std::runtime_error(dict.path() + ": illegal value for lifeTime");
    const bool sub = dict.found("nSubCycle"), fixed = dict.found("trackLength");
    if (sub && fixed) throw std::runtime_error(dict.path() + ": both nSubCycle and trackLength given");
    if (sub) {
        nSubCycle_ = static_cast<label>(std::max(dict.get<double>("nSubCycle"), 1.0));
        trackLength_ = kVGreat;
    } else {
        nSubCycle_ = 1;
        trackLength_ = dict.get<double>("trackLength");
    }
    interp_ = dict.getOrDefault<std::string>("interpolationScheme", "cellPoint");
    if (interp_ != "cellPoint" && interp_ != "cell")
        srefuse("interpolationScheme " + interp_ + " (cell and cellPoint are implemented)");
    dict.getOrDefault<std::string>("cloudName", "streamlines");
    const io::Dictionary& seed = dict.subDict("seedSampleSet");
    const std::string st = seed.get<std::string>("type");
    if (st != "lineUniform" && st != "boundaryRandom")
        srefuse("seedSampleSet type " + st + " (lineUniform and boundaryRandom are implemented)");
    nPoints_ = seed.get<label>("nPoints");
    seed.getOrDefault<std::string>("axis", "default");
    if (st == "boundaryRandom") {
        if (parallel::nRanks() > 1) srefuse("boundaryRandom seeds in decomposed runs");
        boundaryRandom_ = true;
        seedPatches_ = selectPatches(seed.get<std::vector<std::string>>("patches"), false, &missingSeedPatches_);
        std::sort(seedPatches_.begin(), seedPatches_.end());
        seedPatches_.erase(std::unique(seedPatches_.begin(), seedPatches_.end()), seedPatches_.end());
    } else {
        start_ = seed.get<Vec3>("start");
        end_ = seed.get<Vec3>("end");
    }
    const std::string format = dict.get<std::string>("setFormat");
    if (format != "vtk") srefuse("setFormat " + format + " (vtk is implemented)");
    if (dict.found("writeFormat") && dict.get<std::string>("writeFormat") != "ascii") srefuse("binary vtk tracks");
    if (dict.found("writeCompression")) srefuse("writeCompression for streamlines");
    if (parallel::nRanks() > 1) {
        // OpenFOAM 13 tracks across processor patches (a track ends only at
        // a processorCyclic one); Vela tracks on the undecomposed mesh.
        const PolyMesh& lm = host.polyMesh();
        bool cyclicProc = false;
        for (const Patch& pp : lm.patches) cyclicProc = cyclicProc || pp.type == "processorCyclic";
        if (parallel::any(cyclicProc)) srefuse("streamlines across processorCyclic patches");
        const std::string ldir = host.caseRef().dataDir() + "/constant/polyMesh";
        bool have = true;
        for (const char* f : {"cellProcAddressing", "faceProcAddressing", "pointProcAddressing"})
            have = have && io::fileExists(ldir + "/" + f);
        if (parallel::any(!have))
            srefuse("streamlines in a decomposed run need decomposePar's cell, face and point addressing");
        auto d = std::make_shared<Decomposed>();
        // Each processor tracks on its own part, unless a coupled patch other
        // than a processor one (cyclic, AMI, non-conformal) needs the
        // undecomposed mesh, or VELA_STREAMLINES_WHOLE_MESH=1 asks for it.
        {
            bool coupled = false;
            for (const Patch& pp : lm.patches)
                coupled = coupled || (pp.type != "processor" && (pp.type.rfind("cyclic", 0) == 0 ||
                                                                  pp.type.rfind("nonConformal", 0) == 0));
            const char* env = std::getenv("VELA_STREAMLINES_WHOLE_MESH");
            d->perRank = !parallel::any(coupled) && !(env && std::string(env) == "1");
        }
        if (d->perRank) {
            d->addr.cell = io::readSetLabels(ldir + "/cellProcAddressing");
            d->addr.point = io::readSetLabels(ldir + "/pointProcAddressing");
            for (label v : io::readSetLabels(ldir + "/faceProcAddressing")) {
                d->addr.face.push_back((v < 0 ? -v : v) - 1);
                d->addr.flip.push_back(v < 0 ? 1 : 0);
            }
            const bool ok = static_cast<label>(d->addr.cell.size()) == lm.nCells &&
                            d->addr.point.size() == lm.points.size() &&
                            static_cast<label>(d->addr.face.size()) == lm.nFaces();
            if (parallel::any(!ok))
                srefuse(
                    "streamlines in a decomposed run: the processor addressing does not match the processor "
                    "mesh");
            decomposed_ = std::move(d);
        }
    }
    if (parallel::nRanks() > 1 && !decomposed_) {
        const PolyMesh& lm = host.polyMesh();
        const std::string ldir = host.caseRef().dataDir() + "/constant/polyMesh";
        const std::string gdir = host.caseRef().dir() + "/constant/polyMesh";
        if (parallel::any(!io::fileExists(gdir + "/faces")))
            srefuse("streamlines tracked on the undecomposed mesh (a decomposed run with cyclic or non-conformal "
                    "patches) need the undecomposed constant/polyMesh");
        auto d = std::make_shared<Decomposed>();
        const bool master = parallel::master();
        if (master) d->global = io::readPolyMesh(gdir);
        // The undecomposed sizes, from the master: cells, points, faces, internal faces.
        long long gsize[4] = {0, 0, 0, 0};
        if (master)
            gsize[0] = d->global.nCells, gsize[1] = static_cast<long long>(d->global.points.size()),
            gsize[2] = d->global.nFaces(), gsize[3] = d->global.nInternalFaces();
        parallel::broadcastBytes(gsize, sizeof(gsize));
        const std::vector<label> cellAddr = io::readSetLabels(ldir + "/cellProcAddressing");
        const std::vector<label> pointAddr = io::readSetLabels(ldir + "/pointProcAddressing");
        std::vector<label> faceAddr;
        for (label v : io::readSetLabels(ldir + "/faceProcAddressing")) faceAddr.push_back((v < 0 ? -v : v) - 1);
        bool ok = static_cast<label>(cellAddr.size()) == lm.nCells && pointAddr.size() == lm.points.size() &&
                  static_cast<label>(faceAddr.size()) == lm.nFaces();
        for (label x : cellAddr) ok = ok && x >= 0 && x < gsize[0];
        for (label x : pointAddr) ok = ok && x >= 0 && x < gsize[1];
        for (label x : faceAddr) ok = ok && x >= 0 && x < gsize[2];
        const label gInternal = static_cast<label>(gsize[3]);
        std::vector<label> globalBoundary;
        for (const Patch& pp : lm.patches) {
            if (pp.type == "processor") continue;
            for (label k = 0; k < pp.size; ++k) {
                const label gf = ok ? faceAddr[static_cast<std::size_t>(pp.start + k)] : 0;
                ok = ok && gf >= gInternal;
                d->localBoundary.push_back(pp.start + k - lm.nInternalFaces());
                globalBoundary.push_back(gf - gInternal);
            }
        }
        if (parallel::any(!ok))
            srefuse(
                "streamlines in a decomposed run: the processor addressing does not match the processor and "
                "undecomposed meshes");
        std::vector<int> counts;
        d->allCells = parallel::gathervOf(cellAddr, &counts);
        d->allPoints = parallel::gathervOf(pointAddr);
        d->allBoundary = parallel::gathervOf(globalBoundary);
        bool covered = true;
        if (master) {
            d->cellProc.assign(static_cast<std::size_t>(gsize[0]), -1);
            std::size_t k = 0;
            for (std::size_t rank = 0; rank < counts.size(); ++rank)
                for (int i = 0; i < counts[rank]; ++i, ++k)
                    d->cellProc[static_cast<std::size_t>(d->allCells[k])] = int(rank);
            covered = std::find(d->cellProc.begin(), d->cellProc.end(), -1) == d->cellProc.end();
        }
        if (parallel::any(!covered))
            srefuse("streamlines in a decomposed run: the processors do not cover the undecomposed mesh");
        decomposed_ = std::move(d);
    }
    host.log() << "streamlines " << name_ << ":\n";
    if (sub)
        host.log() << "    automatic track length specified through number of sub cycles : " << nSubCycle_ << "\n\n";
    else
        host.log() << "    fixed track length specified : " << trackLength_ << "\n\n";
}

// OpenFOAM 13's boundaryRandom set: the patch faces split into triangles
// (face base point, point i, point i+1 from the face's tet base point);
// for each point three draws of one global generator (seed 261782): the
// processor (by area share), the triangle (by area), and a point of the
// triangle (two uniform numbers folded into it); the sample is that point
// pulled rootSmall toward the owner cell's centre.
namespace {
void boundaryRandomSeeds(const SampleMesh& sm, const std::vector<label>& seedPatches_, label nPoints_, Samples& seeds) {
    const PolyMesh& m = sm.mesh;
    struct Tri {
        label face, a, b, c;
    };
    std::vector<Tri> tris;
    for (label pi : seedPatches_) {
        const Patch& pp = m.patches[static_cast<std::size_t>(pi)];
        for (label f = pp.start; f < pp.start + pp.size; ++f) {
            const label n = m.faceSize(f);
            const label* fp = m.face(f);
            const label base = std::max<label>(sm.tetBase[static_cast<std::size_t>(f)], 0);
            for (label t = 1; t < n - 1; ++t) {
                const label i = (t + base) % n, j = (i + 1) % n;
                tris.push_back({f, fp[base], fp[i], fp[j]});
            }
        }
    }
    const auto P = [&](label i) -> const Vec3& { return m.points[static_cast<std::size_t>(i)]; };
    std::vector<double> frac(tris.size() + 1, 0.0);
    for (std::size_t k = 0; k < tris.size(); ++k) {
        const Vec3 n = scalar(0.5) * lg::crossOF(P(tris[k].b) - P(tris[k].a), P(tris[k].c) - P(tris[k].a));
        frac[k + 1] = frac[k] + std::sqrt(lg::dotOF(n, n));
    }
    // Processor shares (serial here: the whole range).
    const std::vector<double> procFrac{0.0, frac.back() != 0 ? 1.0 : 0.0};
    if (!tris.empty()) {
        const double total = frac.back();
        for (double& v : frac) v /= total;
    }
    lagrangian::Random13 rnd;
    rnd.setState((static_cast<std::uint64_t>(261782) << 16) + 0x330EULL);
    constexpr double rootSmall = 1.4901161193847656e-08;
    for (label i = 0; i < nPoints_; ++i) {
        const double rProc = rnd.scalar01();
        const double rTri = rnd.scalar01();
        double s = rnd.scalar01(), t = rnd.scalar01();
        if (s + t > 1) {
            s = 1 - s;
            t = 1 - t;
        }
        if (!(procFrac[0] < rProc && rProc <= procFrac[1])) continue;
        std::size_t k = 0;
        while (rTri > frac[k + 1]) ++k;
        const Tri& tr = tris[k];
        const label cell = m.owner[static_cast<std::size_t>(tr.face)];
        const Vec3& cc = sm.geo.cellCentres[static_cast<std::size_t>(cell)];
        const double w = 1 - rootSmall;
        const Vec3 x = scalar(rootSmall) * cc + scalar(w * (1 - s - t)) * P(tr.a) + scalar(w * s) * P(tr.b) +
                       scalar(w * t) * P(tr.c);
        seeds.x.push_back(x);
        seeds.cell.push_back(cell);
    }
}
}  // namespace

void StreamlinesOF13::write() {
    host_.log() << "streamlines " << name_ << " write:\n";
    // The tracks file, from every track part's samples (the master's).
    auto writeTracks = [&](const std::vector<std::string>& names, const std::vector<StreamField>& fields,
                           std::vector<StreamSample>& samples) {
    host_.log() << "    Sampled " << samples.size() << " locations\n";

    // Order by track, then track part (stable), then join each track's
    // backward part ending at the seed to its forward part starting there.
    std::stable_sort(samples.begin(), samples.end(), [](const StreamSample& a, const StreamSample& b) {
        return a.track < b.track || (a.track == b.track && a.part < b.part);
    });
    std::vector<StreamSample> joined;
    std::vector<label> lineOf;
    label tracki = 0;
    for (std::size_t j = 0; j < samples.size(); ++j) {
        const bool last = j + 1 == samples.size();
        const bool join = !last && samples[j].part == -1 && samples[j + 1].part == 0;
        const bool newPart = last || samples[j].track != samples[j + 1].track || samples[j].part != samples[j + 1].part;
        if (!join) {
            joined.push_back(samples[j]);
            lineOf.push_back(tracki);
        }
        if (!join && newPart) ++tracki;
    }
    host_.log() << "\n";
    if (joined.empty()) return;

    const fs::path dir = fs::path(host_.postProcessingDir()) / host_.regionName() / name_ / host_.timeName();
    fs::create_directories(dir);
    std::ofstream os(dir / "tracks.vtk", std::ios::binary);
    os << "# vtk DataFile Version 2.0\ntracks\nASCII\nDATASET POLYDATA\n";
    const std::size_t n = joined.size();
    os << "POINTS " << n << " float\n";
    {
        std::vector<float> c;
        for (const StreamSample& s : joined)
            c.push_back(static_cast<float>(s.x.x)), c.push_back(static_cast<float>(s.x.y)),
                c.push_back(static_cast<float>(s.x.z));
        vtkValues(os, c);
    }
    // coordSet::vertices (single-point segments) and lines.
    std::vector<label> verts;
    std::vector<std::vector<label>> lines;
    std::vector<label> line;
    for (std::size_t i = 0; i < n; ++i) {
        const label s = lineOf[i];
        if ((i == 0 || s != lineOf[i - 1]) && (i + 1 == n || s != lineOf[i + 1]))
            verts.push_back(static_cast<label>(i));
        line.push_back(static_cast<label>(i));
        if (i + 1 == n || s != lineOf[i + 1]) {
            if (line.size() > 1) lines.push_back(line);
            line.clear();
        }
    }
    if (!verts.empty()) {
        os << "VERTICES " << verts.size() << ' ' << 2 * verts.size() << '\n';
        std::vector<label> d;
        for (label v : verts) d.push_back(1), d.push_back(v);
        vtkValues(os, d);
    }
    if (!lines.empty()) {
        std::size_t nodes = 0;
        for (const auto& l : lines) nodes += l.size();
        os << "LINES " << lines.size() << ' ' << lines.size() + nodes << '\n';
        std::vector<label> d;
        for (const auto& l : lines) {
            d.push_back(static_cast<label>(l.size()));
            d.insert(d.end(), l.begin(), l.end());
        }
        vtkValues(os, d);
    }
    // Point data: age and the fields, scalars first, then vectors.
    const std::size_t nSets = names.size() + (writeAge_ ? 1 : 0);
    os << "POINT_DATA " << n << "\nFIELD attributes " << nSets << '\n';
    if (writeAge_) {
        os << "age 1 " << n << " float\n";
        std::vector<float> d;
        for (const StreamSample& s : joined) d.push_back(static_cast<float>(s.age));
        vtkValues(os, d);
    }
    for (int pass : {1, 3}) {
        int c0 = 0;
        for (const StreamField& f : fields) {
            if (f.nCmpt == pass) {
                os << f.name << ' ' << f.nCmpt << ' ' << n << " float\n";
                std::vector<float> d;
                for (const StreamSample& s : joined)
                    for (int c = 0; c < f.nCmpt; ++c)
                        d.push_back(static_cast<float>(s.values[static_cast<std::size_t>(c0 + c)]));
                vtkValues(os, d);
            }
            c0 += f.nCmpt;
        }
    }
    };
    // A decomposed run tracked per processor: each tracks on its part
    // (its cells and the cells around their points, in undecomposed order)
    // and hands a particle on to the processor of the cell it enters; the
    // master writes.
    if (decomposed_ && decomposed_->perRank) {
        const Decomposed& d = *decomposed_;
        const int nr = parallel::nRanks(), me = parallel::myRank();
        const PolyMesh& lm = host_.polyMesh();
        const StreamPart part = buildStreamPart(lm, d.addr);
        SampleMesh sm(part.mesh);
        sm.own = &part.own;
        sm.symmetryNormal = undecomposedSymmetryNormals(lm, d.addr, part);
        const MeshGeometry geo = computeGeometry(lm);
        const auto& reg = host_.context().registry();
        std::unique_ptr<PointInterp13> cp;
        if (interp_ == "cellPoint") cp = std::make_unique<PointInterp13>(sm);
        auto getField = [&](const std::string& n, StreamField& f) {
            std::vector<std::vector<scalar>> c, pb;
            const int nCmpt = streamArrays(scalarField(n), vectorField(n), lm, geo, c, pb);
            if (nCmpt == 0) return false;
            std::vector<std::vector<scalar>> gc(static_cast<std::size_t>(nCmpt)), gb(static_cast<std::size_t>(nCmpt));
            for (std::size_t k = 0; k < static_cast<std::size_t>(nCmpt); ++k) partValues(part, c[k], pb[k], gc[k], gb[k]);
            streamFinish(sm, cp.get(), n, nCmpt, std::move(gc), gb, f);
            return true;
        };
        std::vector<StreamField> fields;
        std::vector<std::string> names;
        int Ucol = -1, col = 0;
        for (const std::string& n : fields_) {
            StreamField f;
            if (!getField(n, f)) {
                if (reg.symmTensorField(n) || reg.tensorField(n))
                    io::refuse("streamlines", "tensor field " + n + " along streamlines");
                host_.log() << "--> FOAM Warning :     functionObjects::streamlines " << name_
                            << " cannot find required object " << n << "\n";
                continue;
            }
            if (n == U_ && f.nCmpt == 3 && Ucol < 0) Ucol = col;
            col += f.nCmpt;
            names.push_back(n);
            fields.push_back(std::move(f));
        }
        StreamField Uf;
        if (Ucol < 0) {
            if (!getField(U_, Uf) || Uf.nCmpt != 3)
                throw std::runtime_error("streamlines " + name_ + ": cannot find the velocity field " + U_);
        }
        // polyMesh::bounds().mag() over every processor's points.
        Vec3 lo = lm.points.front(), hi = lo;
        for (const Vec3& x : lm.points) {
            lo = Vec3(std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z));
            hi = Vec3(std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z));
        }
        lo = Vec3(parallel::min(lo.x), parallel::min(lo.y), parallel::min(lo.z));
        hi = Vec3(parallel::max(hi.x), parallel::max(hi.y), parallel::max(hi.z));
        const double maxDt = std::sqrt(lg::dotOF(hi - lo, hi - lo));
        constexpr int kTag = kPartTag + 10;

        // The lineUniform seeds: points::calcSamples tracked from point to
        // point across the processors. Each stored sample: run (first point),
        // sequence, x, undecomposed cell, processor.
        std::vector<Vec3> pts;
        for (label i = 0; i < nPoints_; ++i) {
            const double t = static_cast<double>(i) / static_cast<double>(nPoints_ - 1);
            pts.push_back(static_cast<scalar>(1 - t) * start_ + static_cast<scalar>(t) * end_);
        }
        std::vector<double> mySeeds;
        {
            std::size_t pointi = 0;
            while (pointi < pts.size()) {
                const label c = sm.findCell(pts[pointi]);
                const label g = c >= 0 ? part.cellGlobal[static_cast<std::size_t>(c)] : std::numeric_limits<label>::max();
                label gmin = g;
                for (label x : parallel::allGathervOf(std::vector<label>{g})) gmin = std::min(gmin, x);
                if (gmin == std::numeric_limits<label>::max()) {
                    ++pointi;
                    continue;
                }
                struct Moving {
                    SetParticle sp;
                    long long seq;
                };
                Samples out;
                SetTrack td{sm, pts, true, false, false, out};
                Moving mv{};
                bool have = g == gmin;
                long long stored = 0;
                auto record = [&](std::size_t from) {
                    for (std::size_t i = from; i < out.x.size(); ++i) {
                        mySeeds.push_back(static_cast<double>(pointi));
                        mySeeds.push_back(static_cast<double>(mv.seq++));
                        mySeeds.push_back(out.x[i].x), mySeeds.push_back(out.x[i].y), mySeeds.push_back(out.x[i].z);
                        mySeeds.push_back(static_cast<double>(part.cellGlobal[static_cast<std::size_t>(out.cell[i])]));
                        mySeeds.push_back(static_cast<double>(me));
                        ++stored;
                    }
                    out = Samples{};
                };
                if (have) {
                    mv.sp.p = makeParticle(sm.v, *sm.tm, pts[pointi], c);
                    mv.sp.seti = pointi;
                    mv.sp.setF = 1;
                    store(td, mv.sp);
                    record(0);
                }
                for (;;) {
                    std::vector<std::vector<unsigned char>> send(static_cast<std::size_t>(nr));
                    if (have) {
                        move(td, mv.sp);
                        record(0);
                        if (mv.sp.send) {
                            lg::TrackState& st = mv.sp.p.s;
                            const int dest = part.cellRank[static_cast<std::size_t>(st.cell)];
                            st.cell = part.cellGlobal[static_cast<std::size_t>(st.cell)];
                            st.tetFace = part.faceGlobal[static_cast<std::size_t>(st.tetFace)];
                            st.face = part.faceGlobal[static_cast<std::size_t>(st.face)];
                            auto& b = send[static_cast<std::size_t>(dest)];
                            b.resize(sizeof(Moving));
                            std::memcpy(b.data(), &mv, sizeof(Moving));
                            have = false;
                        }
                    }
                    bool sending = false;
                    for (const auto& b : send) sending = sending || !b.empty();
                    if (!parallel::any(sending)) break;
                    const auto got = exchangeAll(send, kTag);
                    for (int q = 0; q < nr; ++q) {
                        if (got[static_cast<std::size_t>(q)].empty()) continue;
                        std::memcpy(&mv, got[static_cast<std::size_t>(q)].data(), sizeof(Moving));
                        lg::TrackState& st = mv.sp.p.s;
                        st.cell = part.cellOf.at(st.cell);
                        st.tetFace = part.faceOf.at(st.tetFace);
                        st.face = part.faceOf.at(st.face);
                        have = true;
                    }
                }
                std::vector<double> sum{static_cast<double>(stored)};
                double total = 0;
                for (double x : parallel::allGathervOf(sum)) total += x;
                pointi += static_cast<std::size_t>(total);
            }
        }
        struct Seed {
            double run, seq;
            Vec3 x;
            label cell;
            int rank;
        };
        std::vector<Seed> seeds;
        {
            const std::vector<double> all = parallel::allGathervOf(mySeeds);
            for (std::size_t i = 0; i + 7 <= all.size(); i += 7)
                seeds.push_back({all[i], all[i + 1],
                                 Vec3(static_cast<scalar>(all[i + 2]), static_cast<scalar>(all[i + 3]),
                                      static_cast<scalar>(all[i + 4])),
                                 static_cast<label>(all[i + 5]), static_cast<int>(all[i + 6])});
            std::sort(seeds.begin(), seeds.end(), [](const Seed& x, const Seed& y) {
                return x.run < y.run || (x.run == y.run && x.seq < y.seq);
            });
            // The tracks are numbered over the processors' seeds in rank order.
            std::stable_sort(seeds.begin(), seeds.end(), [](const Seed& x, const Seed& y) { return x.rank < y.rank; });
        }
        host_.log() << "    Seeded " << seeds.size() << " particles\n";
        std::vector<StreamParticle> initial;
        for (std::size_t i = 0; i < seeds.size(); ++i) {
            if (seeds[i].rank != me) continue;
            StreamParticle sp;
            sp.p = makeParticle(sm.v, *sm.tm, seeds[i].x, part.cellOf.at(seeds[i].cell));
            sp.lifeTime = lifeTime_;
            sp.track = static_cast<label>(i);
            initial.push_back(std::move(sp));
        }
        std::vector<StreamSample> samples;
        const int ncol = col;
        std::vector<double> myLogs;  // pass, track, length, then the characters
        std::string logText;
        const int precision = host_.caseRef().control().writePrecision;
        for (int pass = 0; pass < (both_ ? 2 : 1); ++pass) {
            StreamTrack td{sm,
                           fields,
                           Ucol >= 0 ? fields[0] : Uf,
                           Ucol,
                           interp_ == "cellPoint",
                           pass == 0 ? forward_ : !forward_,
                           nSubCycle_,
                           trackLength_,
                           maxDt,
                           samples,
                           nullptr,
                           nullptr};
            struct Moving {
                StreamParticle sp;
                std::string log;
            };
            std::vector<Moving> active;
            for (const StreamParticle& sp : initial) {
                active.push_back({sp, {}});
                active.back().sp.keep = true;
            }
            for (;;) {
                std::vector<std::vector<unsigned char>> send(static_cast<std::size_t>(nr));
                for (Moving& mv : active) {
                    std::ostringstream os;
                    os.precision(precision);
                    StreamTrack tdp = td;
                    tdp.log = &os;
                    const bool sent = streamMoveLoop(tdp, mv.sp);
                    if (!sent) streamMoveEnd(tdp, mv.sp);
                    mv.log += os.str();
                    if (!sent) {
                        if (!mv.log.empty()) {
                            myLogs.push_back(pass);
                            myLogs.push_back(static_cast<double>(mv.sp.track));
                            myLogs.push_back(static_cast<double>(logText.size()));
                            myLogs.push_back(static_cast<double>(mv.log.size()));
                            logText += mv.log;
                        }
                        continue;
                    }
                    StreamParticle& sp = mv.sp;
                    lg::TrackState& st = sp.p.s;
                    const int dest = part.cellRank[static_cast<std::size_t>(st.cell)];
                    st.cell = part.cellGlobal[static_cast<std::size_t>(st.cell)];
                    st.tetFace = part.faceGlobal[static_cast<std::size_t>(st.tetFace)];
                    st.face = part.faceGlobal[static_cast<std::size_t>(st.face)];
                    std::vector<unsigned char>& b = send[static_cast<std::size_t>(dest)];
                    auto put = [&](const void* x, std::size_t n) {
                        const auto* c = static_cast<const unsigned char*>(x);
                        b.insert(b.end(), c, c + n);
                    };
                    const long long ns = static_cast<long long>(sp.pos.size()), nl = static_cast<long long>(mv.log.size());
                    put(&sp.p, sizeof sp.p);
                    put(&sp.lifeTime, sizeof sp.lifeTime);
                    put(&sp.track, sizeof sp.track);
                    put(&sp.part, sizeof sp.part);
                    put(&sp.age, sizeof sp.age);
                    put(&ns, sizeof ns);
                    put(&nl, sizeof nl);
                    for (long long i = 0; i < ns; ++i) {
                        put(&sp.pos[static_cast<std::size_t>(i)], sizeof(Vec3));
                        put(&sp.ages[static_cast<std::size_t>(i)], sizeof(double));
                        const long long nv = static_cast<long long>(sp.values[static_cast<std::size_t>(i)].size());
                        put(&nv, sizeof nv);
                        put(sp.values[static_cast<std::size_t>(i)].data(), static_cast<std::size_t>(nv) * sizeof(double));
                    }
                    put(mv.log.data(), mv.log.size());
                }
                bool sending = false;
                for (const auto& b : send) sending = sending || !b.empty();
                if (!parallel::any(sending)) break;
                const auto got = exchangeAll(send, kTag + 1);
                active.clear();
                for (int q = 0; q < nr; ++q) {
                    const std::vector<unsigned char>& b = got[static_cast<std::size_t>(q)];
                    std::size_t at = 0;
                    auto take = [&](void* x, std::size_t n) {
                        std::memcpy(x, b.data() + at, n);
                        at += n;
                    };
                    while (at < b.size()) {
                        Moving mv;
                        StreamParticle& sp = mv.sp;
                        long long ns = 0, nl = 0;
                        take(&sp.p, sizeof sp.p);
                        take(&sp.lifeTime, sizeof sp.lifeTime);
                        take(&sp.track, sizeof sp.track);
                        take(&sp.part, sizeof sp.part);
                        take(&sp.age, sizeof sp.age);
                        take(&ns, sizeof ns);
                        take(&nl, sizeof nl);
                        sp.pos.resize(static_cast<std::size_t>(ns));
                        sp.ages.resize(static_cast<std::size_t>(ns));
                        sp.values.resize(static_cast<std::size_t>(ns));
                        for (long long i = 0; i < ns; ++i) {
                            take(&sp.pos[static_cast<std::size_t>(i)], sizeof(Vec3));
                            take(&sp.ages[static_cast<std::size_t>(i)], sizeof(double));
                            long long nv = 0;
                            take(&nv, sizeof nv);
                            sp.values[static_cast<std::size_t>(i)].resize(static_cast<std::size_t>(nv));
                            take(sp.values[static_cast<std::size_t>(i)].data(), static_cast<std::size_t>(nv) * sizeof(double));
                        }
                        mv.log.assign(reinterpret_cast<const char*>(b.data() + at), static_cast<std::size_t>(nl));
                        at += static_cast<std::size_t>(nl);
                        lg::TrackState& st = sp.p.s;
                        st.cell = part.cellOf.at(st.cell);
                        st.tetFace = part.faceOf.at(st.tetFace);
                        st.face = part.faceOf.at(st.face);
                        sp.keep = true;
                        active.push_back(std::move(mv));
                    }
                }
            }
        }
        // The master gathers the track parts and the tracking warnings (in
        // the order a serial tracking writes them: pass, then track).
        {
            std::vector<double> flat;
            for (const StreamSample& s : samples) {
                flat.push_back(s.x.x), flat.push_back(s.x.y), flat.push_back(s.x.z);
                flat.push_back(static_cast<double>(s.track)), flat.push_back(static_cast<double>(s.part));
                flat.push_back(s.age);
                for (int k = 0; k < ncol; ++k) flat.push_back(s.values[static_cast<std::size_t>(k)]);
            }
            const std::vector<double> all = parallel::gathervOf(flat);
            std::vector<int> logCounts, textCounts;
            const std::vector<double> logs = parallel::gathervOf(myLogs, &logCounts);
            const std::vector<char> text =
                parallel::gathervOf(std::vector<char>(logText.begin(), logText.end()), &textCounts);
            if (!parallel::master()) return;
            samples.clear();
            const std::size_t w = 6 + static_cast<std::size_t>(ncol);
            for (std::size_t i = 0; i + w <= all.size(); i += w) {
                StreamSample s{Vec3(static_cast<scalar>(all[i]), static_cast<scalar>(all[i + 1]),
                                    static_cast<scalar>(all[i + 2])),
                               static_cast<label>(all[i + 3]), static_cast<label>(all[i + 4]), all[i + 5],
                               std::vector<double>(all.begin() + static_cast<std::ptrdiff_t>(i + 6),
                                                   all.begin() + static_cast<std::ptrdiff_t>(i + w))};
                samples.push_back(std::move(s));
            }
            struct Entry {
                int pass;
                label track;
                std::size_t at, n;
            };
            std::vector<Entry> entries;
            {
                std::size_t i = 0, base = 0;
                for (std::size_t r = 0; r < logCounts.size(); ++r) {
                    for (int k = 0; k < logCounts[r]; k += 4, i += 4)
                        entries.push_back({static_cast<int>(logs[i]), static_cast<label>(logs[i + 1]),
                                           base + static_cast<std::size_t>(logs[i + 2]),
                                           static_cast<std::size_t>(logs[i + 3])});
                    base += static_cast<std::size_t>(textCounts[r]);
                }
            }
            std::stable_sort(entries.begin(), entries.end(), [](const Entry& x, const Entry& y) {
                return x.pass < y.pass || (x.pass == y.pass && x.track < y.track);
            });
            for (const Entry& e : entries) host_.log().write(text.data() + e.at, static_cast<std::streamsize>(e.n));
        }
        writeTracks(names, fields, samples);
        return;
    }
    // A decomposed run: the fields gathered onto the undecomposed mesh (its
    // points too, for moving meshes); the master tracks and writes.
    std::unique_ptr<SampleMesh> global;
    MeshGeometry localGeo;
    if (decomposed_) {
        Decomposed& d = *decomposed_;
        localGeo = computeGeometry(host_.polyMesh());
        const std::vector<Vec3> pts = parallel::gathervOf(host_.polyMesh().points);
        for (std::size_t k = 0; k < pts.size(); ++k) d.global.points[static_cast<std::size_t>(d.allPoints[k])] = pts[k];
        if (parallel::master()) global = std::make_unique<SampleMesh>(d.global);
    } else {
        global = std::make_unique<SampleMesh>(host_.polyMesh());
    }
    const bool tracks = static_cast<bool>(global);
    const auto& reg = host_.context().registry();
    std::unique_ptr<PointInterp13> cp;
    if (interp_ == "cellPoint" && tracks) cp = std::make_unique<PointInterp13>(*global);
    // The field n on the tracking mesh (false: neither a scalar nor a vector
    // field, on every processor).
    auto getField = [&](const std::string& n, StreamField& f) {
        if (!decomposed_) return streamField(scalarField(n), vectorField(n), *global, cp.get(), n, f);
        const Decomposed& d = *decomposed_;
        std::vector<std::vector<scalar>> c, pb;
        const int nCmpt = streamArrays(scalarField(n), vectorField(n), host_.polyMesh(), localGeo, c, pb);
        if (nCmpt == 0) return false;
        const PolyMesh& g = d.global;
        std::vector<std::vector<scalar>> gc(static_cast<std::size_t>(nCmpt)), gb(static_cast<std::size_t>(nCmpt));
        for (std::size_t k = 0; k < static_cast<std::size_t>(nCmpt); ++k) {
            const std::vector<scalar> ac = parallel::gathervOf(c[k]);
            std::vector<scalar> lb;
            for (label i : d.localBoundary) lb.push_back(pb[k][static_cast<std::size_t>(i)]);
            const std::vector<scalar> ab = parallel::gathervOf(lb);
            if (!tracks) continue;
            gc[k].assign(static_cast<std::size_t>(g.nCells), scalar(0));
            for (std::size_t i = 0; i < ac.size(); ++i) gc[k][static_cast<std::size_t>(d.allCells[i])] = ac[i];
            gb[k].assign(static_cast<std::size_t>(g.nFaces() - g.nInternalFaces()), scalar(0));
            for (std::size_t i = 0; i < ab.size(); ++i) gb[k][static_cast<std::size_t>(d.allBoundary[i])] = ab[i];
        }
        if (tracks)
            streamFinish(*global, cp.get(), n, nCmpt, std::move(gc), gb, f);
        else
            f.name = n, f.nCmpt = nCmpt;  // the same columns on every processor
        return true;
    };
    std::vector<StreamField> fields;
    std::vector<std::string> names;
    int Ucol = -1, col = 0;
    for (const std::string& n : fields_) {
        StreamField f;
        if (!getField(n, f)) {
            if (reg.symmTensorField(n) || reg.tensorField(n))
                io::refuse("streamlines", "tensor field " + n + " along streamlines");
            host_.log() << io::foamWarningHead() << "    functionObjects::streamlines " << name_
                        << " cannot find required object " << n << "\n";
            continue;
        }
        if (n == U_ && f.nCmpt == 3 && Ucol < 0) Ucol = col;
        col += f.nCmpt;
        names.push_back(n);
        fields.push_back(std::move(f));
    }
    StreamField Uf;
    if (Ucol < 0) {
        if (!getField(U_, Uf) || (tracks && Uf.nCmpt != 3))
            throw std::runtime_error("streamlines " + name_ + ": cannot find the velocity field " + U_);
    }
    if (!tracks) return;
    const SampleMesh& sm = *global;
    // The bounding box of the points: polyMesh::bounds().mag().
    Vec3 lo = sm.mesh.points.front(), hi = lo;
    for (const Vec3& x : sm.mesh.points) {
        lo = Vec3(std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z));
        hi = Vec3(std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z));
    }
    const double maxDt = std::sqrt(lg::dotOF(hi - lo, hi - lo));

    // Seeds: the lineUniform set's points, or boundaryRandom's.
    Samples seeds;
    if (boundaryRandom_) {
        // OpenFOAM 13 warns when it first seeds.
        for (const std::string& n : missingSeedPatches_)
            host_.log() << io::foamWarningHead() << "\n    From function Foam::labelHashSet "
                           "Foam::polyBoundaryMesh::patchSet(const Foam::UList<Foam::wordRe>&, bool, bool) const\n"
                           "    in file meshes/polyMesh/polyBoundaryMesh/polyBoundaryMesh.C at line 814\n"
                           "    Cannot find any patch "
                        << (anyPatchGroups() ? "or group " : "") << "names matching " << n << "\n";
        missingSeedPatches_.clear();
        boundaryRandomSeeds(sm, seedPatches_, nPoints_, seeds);
    } else {
        std::vector<Vec3> pts;
        for (label i = 0; i < nPoints_; ++i) {
            const double t = static_cast<double>(i) / static_cast<double>(nPoints_ - 1);
            pts.push_back(static_cast<scalar>(1 - t) * start_ + static_cast<scalar>(t) * end_);
        }
        pointSamples(sm, pts, seeds, {}, false);
    }
    // The tracks are numbered over the processors' seeds in rank order.
    std::vector<std::size_t> order(seeds.x.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    if (decomposed_) {
        const std::vector<int>& proc = decomposed_->cellProc;
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            return proc[static_cast<std::size_t>(seeds.cell[a])] < proc[static_cast<std::size_t>(seeds.cell[b])];
        });
    }
    std::vector<StreamParticle> initial;
    for (std::size_t i = 0; i < order.size(); ++i) {
        StreamParticle sp;
        sp.p = makeParticle(sm.v, *sm.tm, seeds.x[order[i]], seeds.cell[order[i]]);
        sp.lifeTime = lifeTime_;
        sp.track = static_cast<label>(i);
        initial.push_back(std::move(sp));
    }
    host_.log() << "    Seeded " << initial.size() << " particles\n";
    std::vector<StreamSample> samples;
    StreamTrack td{sm,
                   fields,
                   Ucol >= 0 ? fields[0] : Uf,
                   Ucol,
                   interp_ == "cellPoint",
                   forward_,
                   nSubCycle_,
                   trackLength_,
                   maxDt,
                   samples,
                   &host_.log(),
                   decomposed_ ? &decomposed_->cellProc : nullptr};
    const auto oldPrecision = host_.log().precision(host_.caseRef().control().writePrecision);
    {
        std::vector<StreamParticle> ps = initial;
        for (StreamParticle& sp : ps) streamMove(td, sp);
    }
    if (both_) {
        td.forward = !td.forward;
        std::vector<StreamParticle> ps = initial;
        for (StreamParticle& sp : ps) streamMove(td, sp);
    }
    host_.log().precision(oldPrecision);
    writeTracks(names, fields, samples);
}

}  // namespace vela::functionObjects
