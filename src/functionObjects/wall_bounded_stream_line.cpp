// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// wallBoundedStreamLine: particles that move over wall faces along the
// velocity projected onto the wall (usually a near-wall field made by
// nearWallFields), sampled with cellPoint, written like streamLine to
// postProcessing/sets/<name>/<time>/track0_<fields>.{xy,vtk}.
//
// Tracking rule (matched against OpenFOAM v1912 by comparing tracks):
//  - every wall face is split into the triangles of a fan from its first
//    vertex (the triangles of cellPoint interpolation); values are
//    interpolated in the tetrahedron of the cell centre and that triangle;
//  - a step goes in a straight line along the interpolated velocity, minus
//    its component normal to the triangle, to the first edge of the
//    triangle it meets; every step uses one unit of lifeTime and its start
//    is sampled;
//  - at a fan diagonal the particle carries on in the next triangle; at a
//    face edge it moves to the wall face across the edge. Going round the
//    edge through internal faces (to a wall face of another cell) uses two
//    units of lifeTime per internal face, with no step and no sample;
//  - a particle stops (and its last point is sampled) when the velocity is
//    zero, when the face across an edge is not a wall, or when the velocity
//    on the new face points back over the edge it came in by;
//  - patchSeed seeds start a tenth of the way from the patch face centre
//    to the cell centre, are moved back onto the face's plane and then 1e-8
//    of the face-centre-to-second-vertex distance into the first triangle.
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>
#include <vector>

#include "point_interpolation.hpp"
#include "stream_tracks.hpp"
#include "types.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/lagrangian/random.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::functionObjects {

namespace {

void markUsed(const io::Dictionary& d) {
    for (const io::Entry* e : d.entries()) {
        e->markUsed();
        if (e->isDict()) markUsed(e->dict());
    }
}

}  // namespace

namespace fs = std::filesystem;

WallBoundedStreamLine::WallBoundedStreamLine(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string file = dict.sourceName();
    const std::string scope = "functions/" + name_;
    fields_ = dict.get<std::vector<std::string>>("fields");
    U_ = dict.getOrDefault<std::string>("U", "U");
    direction_ = streamLineDirection(dict);
    lifeTime_ = dict.get<label>("lifeTime");
    format_ = dict.get<std::string>("setFormat");
    if (format_ != "raw" && format_ != "vtk") {
        io::notices().ignored(file, scope + "/setFormat",
                              "wallBoundedStreamLine: setFormat " + format_ +
                                  " is not implemented (raw and vtk are) and nothing is written");
        disabled_ = true;
    }
    const std::string scheme = dict.getOrDefault<std::string>("interpolationScheme", "cellPoint");
    if (scheme != "cellPoint") {
        io::notices().approximated(
            file, scope + "/interpolationScheme",
            "wallBoundedStreamLine: velocity and fields are interpolated with cellPoint, not " + scheme);
    }
    dict.findEntry("cloud");  // name of OpenFOAM's particle cloud: nothing to store
    io::notices().ignored(dict, "bounds", "wallBoundedStreamLine: tracks are not clipped to bounds");
    if (parallel::nRanks() > 1) {
        // Tracks crossing processor boundaries are not ported: the run goes
        // on and the function object writes nothing.
        io::notices().ignored(file, scope,
                              "wallBoundedStreamLine: tracking in decomposed runs is not implemented, so "
                              "nothing is written");
        markUsed(dict);
        disabled_ = true;
        return;
    }

    const io::Dictionary& set = dict.subDict("seedSampleSet");
    const std::string type = set.get<std::string>("type");
    // As OpenFOAM's sampledSet::New, the set's entries may be in a
    // <type>Coeffs sub-dictionary; the other types' Coeffs are not read.
    const io::Dictionary& seed = set.isDict(type + "Coeffs") ? set.subDict(type + "Coeffs") : set;
    for (const io::Entry* x : set.entries()) {
        const std::string& k = x->keyword();
        if (x->isDict() && k.size() > 6 && k.compare(k.size() - 6, 6, "Coeffs") == 0) {
            x->markUsed();
            markUsed(x->dict());
        }
    }
    axis_ = seed.get<std::string>("axis");
    static const char* axes[] = {"x", "y", "z", "xyz", "distance"};
    if (std::find(std::begin(axes), std::end(axes), axis_) == std::end(axes)) {
        throw std::runtime_error(seed.path() + ": axis " + axis_ + " (x, y, z, xyz or distance)");
    }
    if (type != "patchSeed") {
        io::notices().ignored(file, scope + "/seedSampleSet/type",
                              "wallBoundedStreamLine: seed set type " + type +
                                  " is not implemented (patchSeed is), so nothing is written");
        for (const io::Entry* x : seed.entries()) x->markUsed();
        disabled_ = true;
        return;
    }
    const label maxPoints = seed.get<label>("maxPoints");
    const PolyMesh& mesh = host.polyMesh();
    for (label id : selectPatches(seed.get<std::vector<std::string>>("patches"))) {
        const Patch& p = mesh.patches[static_cast<std::size_t>(id)];
        for (label f = p.start; f < p.start + p.size; ++f) seedFaces_.push_back(f);
    }
    if (seed.found("points")) {
        io::refuse("functionObjects", seed.path() + ": patchSeed with selected points");
    }
    // More faces than maxPoints: OpenFOAM v1912 shuffles the face list with
    // its Random(0) (four passes of swaps with a random position) and keeps
    // the first maxPoints, in the shuffled order.
    const label n = static_cast<label>(seedFaces_.size());
    if (maxPoints < n) {
        lagrangian::CloudRandom rnd(0);
        std::vector<label> subset(seedFaces_.size());
        for (label i = 0; i < n; ++i) subset[static_cast<std::size_t>(i)] = i;
        for (int iter = 0; iter < 4; ++iter) {
            for (label i = 0; i < n; ++i) {
                const label j = std::min(static_cast<label>(rnd.sample01() * static_cast<double>(n)), n - 1);
                std::swap(subset[static_cast<std::size_t>(i)], subset[static_cast<std::size_t>(j)]);
            }
        }
        std::vector<label> kept;
        kept.reserve(static_cast<std::size_t>(std::max<label>(maxPoints, 0)));
        for (label i = 0; i < maxPoints; ++i)
            kept.push_back(seedFaces_[static_cast<std::size_t>(subset[static_cast<std::size_t>(i)])]);
        seedFaces_ = std::move(kept);
    }
    cellPoint_ = std::make_unique<CellPointInterpolation>(mesh);
}

namespace {

struct Seat {
    label face = -1;  // boundary face the particle is on
    label tri = 1;    // fan triangle (v0, v[tri], v[tri+1])
};

}  // namespace

void WallBoundedStreamLine::write() {
    if (disabled_) return;
    const PolyMesh& mesh = host_.polyMesh();
    const MeshGeometry& geo = cellPoint_->geometry();
    const auto& cfo = cellPoint_->cellFaceOffsets();
    const auto& cfs = cellPoint_->cellFaces();
    const label nInt = mesh.nInternalFaces();
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };

    const fv::volVectorField* Uf = vectorField(U_);
    if (!Uf) {
        io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/U",
                              "wallBoundedStreamLine: velocity field " + U_ + " not found");
        return;
    }
    std::vector<TrackField> sampled;
    for (const auto& f : fields_) {
        TrackField s;
        s.name = f;
        if (const fv::volScalarField* sf = scalarField(f)) {
            s.sc = sf->internalToHost();
            s.sp = cellPoint_->pointValues(s.sc, sf->boundaryToHost());
        } else if (const fv::volVectorField* vf = vectorField(f)) {
            s.vector = true;
            s.vc = vf->internalToHost();
            s.vp = cellPoint_->pointValues(s.vc, vf->boundaryToHost());
        } else {
            io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/fields/" + f,
                                  "wallBoundedStreamLine: field " + f + " not found");
            continue;
        }
        sampled.push_back(std::move(s));
    }
    const std::vector<Vec3> Uc = Uf->internalToHost();
    const std::vector<Vec3> Up = cellPoint_->pointValues(Uc, Uf->boundaryToHost());
    std::size_t width = 3;
    std::vector<std::size_t> column;
    for (const TrackField& s : sampled) {
        column.push_back(width);
        width += s.vector ? 3 : 1;
    }

    auto isWallFace = [&](label f) {
        if (f < nInt) return false;
        const label pi = mesh.whichPatch(f);
        return pi >= 0 && isWallPatchType(mesh.patches[sz(pi)].type);
    };
    auto point = [&](label f, label k) {
        const label n = mesh.faceSize(f);
        return mesh.face(f)[((k % n) + n) % n];
    };
    // Interpolation weights of x in the tetrahedron (cell centre, triangle).
    auto weights = [&](const Vec3& x, const Seat& s) {
        CellPointInterpolation::Weights w;
        w.cell = mesh.owner[sz(s.face)];
        w.p[0] = point(s.face, 0);
        w.p[1] = point(s.face, s.tri);
        w.p[2] = point(s.face, s.tri + 1);
        const Vec3 c = geo.cellCentres[sz(w.cell)];
        const Vec3 a = mesh.points[sz(w.p[0])] - c, b = mesh.points[sz(w.p[1])] - c, d = mesh.points[sz(w.p[2])] - c,
                   r = x - c;
        const double det = static_cast<double>(dot(a, cross(b, d)));
        const double l1 = static_cast<double>(dot(r, cross(b, d))) / det;
        const double l2 = static_cast<double>(dot(a, cross(r, d))) / det;
        const double l3 = static_cast<double>(dot(a, cross(b, r))) / det;
        w.w[0] = static_cast<scalar>(1 - l1 - l2 - l3);
        w.w[1] = static_cast<scalar>(l1);
        w.w[2] = static_cast<scalar>(l2);
        w.w[3] = static_cast<scalar>(l3);
        return w;
    };
    auto sample = [&](const Vec3& x, const Seat& s, std::vector<double>& out) {
        const CellPointInterpolation::Weights w = weights(x, s);
        out.insert(out.end(), {static_cast<double>(x.x), static_cast<double>(x.y), static_cast<double>(x.z)});
        for (const TrackField& f : sampled) {
            if (f.vector) {
                const Vec3 v = CellPointInterpolation::interpolate(w, f.vc, f.vp);
                out.insert(out.end(), {static_cast<double>(v.x), static_cast<double>(v.y), static_cast<double>(v.z)});
            } else {
                out.push_back(static_cast<double>(CellPointInterpolation::interpolate(w, f.sc, f.sp)));
            }
        }
    };
    // Whether face f holds the edge (a, b).
    auto hasEdge = [&](label f, label a, label b) {
        const label n = mesh.faceSize(f);
        const label* v = mesh.face(f);
        for (label i = 0; i < n; ++i) {
            const label p = v[i], q = v[(i + 1) % n];
            if ((p == a && q == b) || (p == b && q == a)) return true;
        }
        return false;
    };
    // Fan triangle of face f that has the face edge (a, b).
    auto edgeTriangle = [&](label f, label a, label b) {
        const label n = mesh.faceSize(f);
        const label* v = mesh.face(f);
        for (label i = 0; i < n; ++i) {
            const label p = v[i], q = v[(i + 1) % n];
            if ((p == a && q == b) || (p == b && q == a)) {
                if (i == 0) return label(1);
                if (i == n - 1) return n - 2;
                return i;
            }
        }
        return label(1);
    };
    // The other face of cell c that holds edge (a, b).
    auto otherFace = [&](label c, label f, label a, label b) {
        for (label i = cfo[sz(c)]; i < cfo[sz(c) + 1]; ++i) {
            const label g = cfs[sz(i)];
            if (g != f && hasEdge(g, a, b)) return g;
        }
        return label(-1);
    };

    // Unit normal of the seat's triangle.
    auto triNormal = [&](const Seat& s) {
        const Vec3 A = mesh.points[sz(point(s.face, 0))], B = mesh.points[sz(point(s.face, s.tri))],
                   C = mesh.points[sz(point(s.face, s.tri + 1))];
        const Vec3 n = cross(B - A, C - A);
        return n / mag(n);
    };
    // Unit direction of the velocity at x along the seat's triangle; false
    // if it is zero.
    bool forward = direction_ != 1;  // the current particle's
    auto direction = [&](const Vec3& x, const Seat& s, Vec3& d) {
        Vec3 U = CellPointInterpolation::interpolate(weights(x, s), Uc, Up);
        if (!forward) U = -U;
        const Vec3 n = triNormal(s);
        const Vec3 Ut = U - dot(U, n) * n;
        const double m = static_cast<double>(mag(Ut));
        if (m < 1e-15) return false;
        d = Ut / static_cast<scalar>(m);
        return true;
    };
    // Component of d into the seat's triangle across its edge (a, b).
    auto inward = [&](const Seat& s, label a, label b, const Vec3& d) {
        const Vec3 P = mesh.points[sz(a)], Q = mesh.points[sz(b)];
        Vec3 in = cross(triNormal(s), Q - P);
        const Vec3 R =
            mesh.points[sz(point(s.face, 0) == a || point(s.face, 0) == b
                               ? (point(s.face, s.tri) == a || point(s.face, s.tri) == b ? point(s.face, s.tri + 1)
                                                                                         : point(s.face, s.tri))
                               : point(s.face, 0))];
        if (dot(in, R - P) < 0) in = -in;
        return static_cast<double>(dot(d, in / mag(in)));
    };
    constexpr double kParallel = 1e-12;

    std::vector<Track> tracks;
    // Per seed: a backward particle first when bidirectional (OpenFOAM
    // v2412), each half its own track.
    const std::size_t nHalves = direction_ == 2 ? 2 : 1;
    for (std::size_t q = 0; q < seedFaces_.size() * nHalves; ++q) {
        const std::size_t k = q / nHalves;
        forward = nHalves == 2 ? q % 2 == 1 : direction_ != 1;
        Track t;
        t.id = static_cast<label>(k);
        Seat s;
        s.face = seedFaces_[k];
        const Vec3 fc = geo.faceCentres[sz(s.face)];
        // A tenth of the way to the cell centre, moved back onto the face's
        // plane; the fan triangle holding that point (the first one if it
        // is on a diagonal) is the seed's, and the seed is nudged 1e-8 of
        // the distance from the face centre towards the triangle's vertex
        // off the diagonal.
        const Vec3 nf = geo.faceAreas[sz(s.face)] / mag(geo.faceAreas[sz(s.face)]);
        Vec3 x = fc + scalar(0.1) * (geo.cellCentres[sz(mesh.owner[sz(s.face)])] - fc);
        x = x - dot(x - fc, nf) * nf;
        {
            scalar bestMin = -std::numeric_limits<scalar>::max();
            label nudge = point(s.face, 1);
            for (label tri = 1; tri + 1 < mesh.faceSize(s.face); ++tri) {
                const CellPointInterpolation::Weights w = weights(x, Seat{s.face, tri});
                const scalar mn = std::min(std::min(w.w[1], w.w[2]), w.w[3]);
                if (mn > bestMin + scalar(1e-12)) {  // on a diagonal: the first triangle
                    bestMin = mn;
                    s.tri = tri;
                    int j = 1;
                    for (int q = 2; q < 4; ++q) {
                        if (w.w[q] < w.w[j]) j = q;
                    }
                    nudge = w.p[j - 1];
                }
            }
            x = x + scalar(1e-8) * (mesh.points[sz(nudge)] - fc);
        }
        label life = lifeTime_;
        label pending = 0;         // lifeTime units still to spend going round an edge
        label hopsIn = 0;          // internal faces gone round at the last face edge
        bool moved = true;         // moved since the last sample
        label inA = -1, inB = -1;  // the face edge the particle just came over
        Seat from;                 // and the face it came from
        while (life > 0) {
            --life;
            if (moved) sample(x, s, t.samples);
            moved = false;
            Vec3 d;
            if (inA >= 0) {
                // Just came over edge (inA, inB). If the velocity leads into
                // the new face the particle goes on there after two units of
                // lifeTime per internal face it went round; else it goes on
                // over the face it came from, after one unit, if the
                // velocity leads into that one.
                if (direction(x, s, d) && inward(s, inA, inB, d) > kParallel) {
                    pending = 2 * hopsIn;
                } else {
                    if (!direction(x, from, d) || inward(from, inA, inB, d) <= kParallel) break;
                    s = from;
                    pending = 1;
                }
                inA = inB = -1;
            }
            if (pending > 0) {
                --pending;
                continue;
            }
            if (!direction(x, s, d)) break;
            const label v0 = point(s.face, 0), v1 = point(s.face, s.tri), v2 = point(s.face, s.tri + 1);
            const Vec3 n = triNormal(s);
            // Exit edge: 0 = (v0, v1), 1 = (v1, v2), 2 = (v2, v0).
            const label ids[3][3] = {{v0, v1, v2}, {v1, v2, v0}, {v2, v0, v1}};
            double best = std::numeric_limits<double>::max();
            int edge = -1;
            for (int e = 0; e < 3; ++e) {
                const Vec3 P = mesh.points[sz(ids[e][0])], Q = mesh.points[sz(ids[e][1])],
                           R = mesh.points[sz(ids[e][2])];
                Vec3 out = cross(Q - P, n);
                if (dot(out, R - P) > 0) out = -out;
                const double dn = static_cast<double>(dot(d, out));
                if (dn <= 0) continue;
                const double te = std::max(0.0, static_cast<double>(dot(P - x, out)) / dn);
                if (te < best) {
                    best = te;
                    edge = e;
                }
            }
            if (edge < 0) break;
            const label a = ids[edge][0], b = ids[edge][1];
            const bool faceEdge = !((a == v0 && s.tri > 1) || (b == v0 && s.tri + 2 < mesh.faceSize(s.face)));
            {
                // Land exactly on the edge (as barycentric tracking does), so
                // that edges along mesh planes keep their coordinates.
                const Vec3 P = mesh.points[sz(a)], Q = mesh.points[sz(b)];
                const Vec3 y = x + static_cast<scalar>(best) * d;
                const scalar e = std::min(scalar(1), std::max(scalar(0), dot(y - P, Q - P) / magSqr(Q - P)));
                x = P + e * (Q - P);
            }
            // A step of round-off length (the velocity turned back at a
            // diagonal) does not count as a move: no new sample.
            moved = best > 1e-9 * static_cast<double>(mag(mesh.points[sz(b)] - mesh.points[sz(a)]));
            if (!faceEdge) {
                s.tri += (a == v0) ? -1 : 1;  // edge (v0, v1): previous triangle; (v2, v0): next
                continue;
            }
            // Round the edge to the next wall face.
            label c = mesh.owner[sz(s.face)];
            label g = otherFace(c, s.face, a, b);
            label hops = 0;
            while (g >= 0 && g < nInt) {
                c = mesh.owner[sz(g)] == c ? mesh.neighbour[sz(g)] : mesh.owner[sz(g)];
                ++hops;
                g = otherFace(c, g, a, b);
            }
            if (g < 0 || !isWallFace(g)) {
                if (moved) sample(x, s, t.samples);
                moved = false;
                break;
            }
            from = s;
            s.face = g;
            s.tri = edgeTriangle(g, a, b);
            inA = a;
            inB = b;
            hopsIn = hops;
        }
        tracks.push_back(std::move(t));
    }

    std::size_t total = 0;
    for (const Track& t : tracks) total += t.samples.size() / width;
    if (log_) {
        host_.log() << "wallBoundedStreamLine " << name_ << " write:\nwallBoundedStreamLine : seeded "
                    << seedFaces_.size() * (direction_ == 2 ? 2 : 1) << " particles.\n    Tracks:" << tracks.size()
                    << "\n    Total samples:" << total << "\n";
    }
    const fs::path dir = fs::path(host_.caseRef().dir()) / "postProcessing" / "sets" / name_ / host_.timeName();
    if (log_) host_.log() << "    Writing data to \"" << dir.string() << "\"\n\n";
    writeTracks(dir, format_, axis_, host_.caseRef().control().writePrecision, sampled, width, column, tracks);
}

}  // namespace vela::functionObjects
