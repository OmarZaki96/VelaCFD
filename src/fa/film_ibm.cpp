// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fa/film_ibm.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>

#include "vela/fv/mesh_motion.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fa {

namespace {

constexpr const char* kApp = "kinematicThinFilmIBM";
constexpr double kPi = 3.14159265358979323846;

Vec3 toVec(const P3& p) { return Vec3{scalar(p[0]), scalar(p[1]), scalar(p[2])}; }
P3 toP3(const Vec3& v) { return P3{double(v.x), double(v.y), double(v.z)}; }

// "<constant>/x.obj" (and <case>, <system>, $FOAM_CASE) or an absolute path.
std::string surfacePath(const std::string& raw, const std::string& dataDir, const std::string& where) {
    const std::pair<const char*, std::string> tags[] = {{"<constant>", dataDir + "/constant"},
                                                        {"<system>", dataDir + "/system"},
                                                        {"<case>", dataDir},
                                                        {"$FOAM_CASE", dataDir},
                                                        {"${FOAM_CASE}", dataDir}};
    for (const auto& [tag, dir] : tags)
        if (raw.rfind(tag, 0) == 0) return dir + raw.substr(std::string(tag).size());
    if (!raw.empty() && raw[0] == '/') return raw;
    io::refuse(kApp, where + ": surface \"" + raw + "\" (a path starting with <constant>, <system>, <case> or /)");
    return {};
}

// Wavefront OBJ: the vertices and the faces, polygons split into a fan from
// their first vertex (triSurface's OBJ reader).
void readObj(const std::string& path, std::vector<P3>& points, std::vector<std::array<int, 3>>& tris,
             const std::string& where) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error(where + ": cannot open " + path);
    std::string line;
    std::vector<int> verts;
    while (std::getline(in, line)) {
        std::istringstream ls(line);
        std::string key;
        if (!(ls >> key)) continue;
        if (key == "v") {
            P3 p{0, 0, 0};
            ls >> p[0] >> p[1] >> p[2];
            points.push_back(p);
        } else if (key == "f") {
            verts.clear();
            std::string tok;
            while (ls >> tok) {
                const int i = std::stoi(tok.substr(0, tok.find('/')));
                verts.push_back(i < 0 ? static_cast<int>(points.size()) + i : i - 1);
            }
            for (std::size_t k = 1; k + 1 < verts.size(); ++k) tris.push_back({verts[0], verts[k], verts[k + 1]});
        } else if (key == "l") {
            io::refuse(kApp, where + ": " + path + " has line elements (a closed surface of faces only)");
        }
    }
    for (const auto& t : tris)
        for (int i : t)
            if (i < 0 || i >= static_cast<int>(points.size()))
                throw std::runtime_error(where + ": " + path + ": face vertex out of range");
    if (tris.empty()) throw std::runtime_error(where + ": " + path + " has no faces");
}

// triangle::nearestPoint (Ericson's closest point on a triangle).
P3 triNearest(const P3& a, const P3& b, const P3& c, const P3& p) {
    const P3 ab = b - a, ac = c - a, ap = p - a;
    const double d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) return a;
    const P3 bp = p - b;
    const double d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return b;
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) {
        if ((d1 - d3) < 1e-150) return a;
        const double v = d1 / (d1 - d3);
        return a + v * ab;
    }
    const P3 cp = p - c;
    const double d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return c;
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) {
        if ((d2 - d6) < 1e-150) return a;
        const double w = d2 / (d2 - d6);
        return a + w * ac;
    }
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) {
        if (((d4 - d3) + (d5 - d6)) < 1e-150) return b;
        const double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return b + w * (c - b);
    }
    const double denom = va + vb + vc;
    if (denom < 1e-150) return a;
    const double v = vb / denom, w = vc / denom;
    return a + v * ab + w * ac;
}

// boundBox::overlaps(centre, radiusSqr).
bool boxOverlapsSphere(const P3& lo, const P3& hi, const P3& c, double r2) {
    double d2 = 0;
    for (int k = 0; k < 3; ++k) {
        const double d0 = lo[k] - c[k], d1 = hi[k] - c[k];
        if ((d0 > 0) != (d1 > 0)) continue;
        d2 += std::fabs(d0) < std::fabs(d1) ? d0 * d0 : d1 * d1;
        if (d2 > r2) return false;
    }
    return true;
}

// LUDecompose + LUBacksubstitute (scalarMatrices: partial pivoting with
// implicit row scaling), op for op.
void luSolve(std::vector<double>& a, int m, std::vector<double>& b, const std::string& where) {
    auto A = [&](int i, int j) -> double& { return a[static_cast<std::size_t>(i) * m + j]; };
    std::vector<double> vv(static_cast<std::size_t>(m));
    std::vector<int> piv(static_cast<std::size_t>(m));
    for (int i = 0; i < m; ++i) {
        double largest = 0;
        for (int j = 0; j < m; ++j) largest = std::max(largest, std::fabs(A(i, j)));
        if (largest == 0) throw std::runtime_error(where + ": singular stencil weight matrix");
        vv[i] = 1.0 / largest;
    }
    for (int j = 0; j < m; ++j) {
        for (int i = 0; i < j; ++i) {
            double sum = A(i, j);
            for (int k = 0; k < i; ++k) sum -= A(i, k) * A(k, j);
            A(i, j) = sum;
        }
        int iMax = 0;
        double largest = 0;
        for (int i = j; i < m; ++i) {
            double sum = A(i, j);
            for (int k = 0; k < j; ++k) sum -= A(i, k) * A(k, j);
            A(i, j) = sum;
            const double t = vv[i] * std::fabs(sum);
            if (t >= largest) {
                largest = t;
                iMax = i;
            }
        }
        piv[j] = iMax;
        if (j != iMax) {
            for (int k = 0; k < m; ++k) std::swap(A(j, k), A(iMax, k));
            vv[iMax] = vv[j];
        }
        if (A(j, j) == 0) A(j, j) = 1e-15;
        if (j != m - 1) {
            const double rDiag = 1.0 / A(j, j);
            for (int i = j + 1; i < m; ++i) A(i, j) *= rDiag;
        }
    }
    int ii = 0;
    for (int i = 0; i < m; ++i) {
        const int ip = piv[i];
        double sum = b[ip];
        b[ip] = b[i];
        if (ii != 0) {
            for (int j = ii - 1; j < i; ++j) sum -= A(i, j) * b[j];
        } else if (sum != 0) {
            ii = i + 1;
        }
        b[i] = sum;
    }
    for (int i = m - 1; i >= 0; --i) {
        double sum = b[i];
        for (int j = i + 1; j < m; ++j) sum -= A(i, j) * b[j];
        b[i] = sum / A(i, i);
    }
}

}  // namespace

struct FilmIbm::Body {
    std::string name, where;
    std::vector<P3> points0, points;
    std::vector<std::array<int, 3>> tris;
    double orientation = 1;  // +1: normals out of the enclosed volume
    std::unique_ptr<fv::SolidBodyMotionFunction> motion;
    double deltaT = 0, updateTimeOld = 0;
    fv::RigidTransform transform, transformOld;
    bool direct = true;
    double rFactor = 1.5;
    std::vector<int> faceTypes;
    std::vector<label> forcing, inside;  // with repeats, as OpenFOAM lists them

    // triSurfaceMesh::getVolumeType for a closed surface: the winding number.
    bool isInside(const P3& p) const {
        double w = 0;
        for (const auto& t : tris) {
            const P3 a = points[t[0]] - p, b = points[t[1]] - p, c = points[t[2]] - p;
            const double la = mag(a), lb = mag(b), lc = mag(c);
            const double num = dot(a, cross(b, c));
            const double den = la * lb * lc + dot(a, b) * lc + dot(a, c) * lb + dot(b, c) * la;
            w += 2 * std::atan2(num, den);
        }
        w = orientation * w / (4 * kPi);
        return w > 0.5;
    }
    P3 nearest(const P3& p, double maxDistSqr, bool& hit) const {
        double best = std::numeric_limits<double>::max();
        P3 r{0, 0, 0};
        for (const auto& t : tris) {
            const P3 q = triNearest(points[t[0]], points[t[1]], points[t[2]], p);
            const double d = magSqr(q - p);
            if (d < best) {
                best = d;
                r = q;
            }
        }
        hit = best < maxDistSqr;
        return r;
    }
};

FilmIbm::FilmIbm(const std::string& dataDir, const FaMesh& mesh, double startTime, const std::string& where)
    : mesh_(mesh), ustar_(mesh, "Ustar", io::DimensionSet{0, 1, -1, 0, 0, 0, 0}, P3{0, 0, 0}, BcKind::ZeroGradient) {
    io::ParseOptions po;
    po.caseDir = dataDir;
    const std::string path = dataDir + "/constant/regionFaIBMProperties";
    static std::vector<std::unique_ptr<io::Dictionary>> keep;
    keep.push_back(std::make_unique<io::Dictionary>(io::readDictionary(path, po)));
    const io::Dictionary& dict = *keep.back();
    io::notices().watch(dict, path);
    for (const io::Entry* e : dict.entries()) {
        if (!e->isDict()) {
            io::notices().ignored(path, e->keyword(), "not a dictionary (OpenFOAM skips it with a warning)");
            continue;
        }
        e->markUsed();
        const io::Dictionary& d = e->dict();
        auto b = std::make_unique<Body>();
        b->name = e->keyword();
        b->where = where + " IBM " + b->name;
        readObj(surfacePath(d.get<std::string>("surface"), dataDir, b->where), b->points0, b->tris, b->where);
        b->points = b->points0;
        {
            // The enclosed volume's sign gives the surface's orientation.
            double v = 0;
            for (const auto& t : b->tris) v += dot(b->points0[t[0]], cross(b->points0[t[1]], b->points0[t[2]]));
            b->orientation = v >= 0 ? 1.0 : -1.0;
        }
        b->motion = fv::SolidBodyMotionFunction::New(d.get<std::string>("solidBodyMotionFunction"), d, dataDir);
        b->transformOld = b->motion->transformation(startTime);
        const std::string st = d.getOrDefault<std::string>("solveType", "direct");
        if (st != "direct" && st != "invDistance")
            io::refuse(kApp, b->where + ": solveType " + st + " (direct or invDistance)");
        b->direct = st == "direct";
        b->rFactor = d.getOrDefault<double>("stencilRadiusFactor", 1.5);
        bodies_.push_back(std::move(b));
    }
}

FilmIbm::~FilmIbm() = default;

const std::vector<int>& FilmIbm::faceTypes() const {
    static const std::vector<int> none;
    return bodies_.empty() ? none : bodies_.back()->faceTypes;
}

void FilmIbm::zeroFilter(std::vector<P3>& f) const {
    if (bodies_.size() == 1) {
        const std::vector<int>& t = bodies_[0]->faceTypes;
        for (std::size_t i = 0; i < f.size(); ++i)
            if (t[i] == 0) f[i] = P3{0, 0, 0};
    } else if (bodies_.size() > 1) {
        std::vector<double> mask(f.size(), 0.0);
        for (const auto& b : bodies_) {
            for (label i : b->forcing) mask[static_cast<std::size_t>(i)] = 1;
            for (label i : b->inside) mask[static_cast<std::size_t>(i)] = 1;
        }
        for (std::size_t i = 0; i < f.size(); ++i) f[i] = f[i] * mask[i];
    }
}

void FilmIbm::correct(const AreaField<P3>& Us, double t) {
    const FaMesh& m = mesh_;
    const std::size_t nf = static_cast<std::size_t>(m.nFaces());
    // Ustar = Us: its old time is the last step's Ustar (from the first
    // step on, when the momentum equation first asks for it).
    if (hasOld_) ustar_.oldInternal = ustar_.internal;
    ustar_.internal = Us.internal;
    for (std::size_t p = 0; p < ustar_.bf.size() && p < Us.bf.size(); ++p) ustar_.bf[p].value = Us.bf[p].value;

    // Face bounding boxes and a bucket grid for the sphere searches.
    std::vector<P3> flo(nf), fhi(nf);
    P3 mlo{1e300, 1e300, 1e300}, mhi{-1e300, -1e300, -1e300};
    for (const P3& p : m.points)
        for (int k = 0; k < 3; ++k) {
            mlo[k] = std::min(mlo[k], p[k]);
            mhi[k] = std::max(mhi[k], p[k]);
        }
    double sumS = 0;
    for (std::size_t i = 0; i < nf; ++i) {
        P3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
        for (label pt : m.faces[i])
            for (int k = 0; k < 3; ++k) {
                lo[k] = std::min(lo[k], m.points[static_cast<std::size_t>(pt)][k]);
                hi[k] = std::max(hi[k], m.points[static_cast<std::size_t>(pt)][k]);
            }
        flo[i] = lo;
        fhi[i] = hi;
        sumS += m.S[i];
    }
    const double cell = std::max(2 * std::sqrt(sumS / std::max<std::size_t>(nf, 1)), 1e-300);
    int dims[3];
    for (int k = 0; k < 3; ++k) dims[k] = std::max(1, std::min(256, int((mhi[k] - mlo[k]) / cell) + 1));
    auto cellOf = [&](const P3& p, int k) { return std::clamp(int((p[k] - mlo[k]) / cell), 0, dims[k] - 1); };
    std::vector<std::vector<label>> grid(static_cast<std::size_t>(dims[0]) * dims[1] * dims[2]);
    for (std::size_t i = 0; i < nf; ++i)
        for (int x = cellOf(flo[i], 0); x <= cellOf(fhi[i], 0); ++x)
            for (int y = cellOf(flo[i], 1); y <= cellOf(fhi[i], 1); ++y)
                for (int z = cellOf(flo[i], 2); z <= cellOf(fhi[i], 2); ++z)
                    grid[(static_cast<std::size_t>(x) * dims[1] + y) * dims[2] + z].push_back(static_cast<label>(i));
    // treeDataPrimitivePatch::overlaps(sphere): the face's bounding box,
    // then the distance to the face (triangles around its centre).
    auto faceDistSqr = [&](std::size_t i, const P3& c) {
        const auto& f = m.faces[i];
        if (f.size() == 3)
            return magSqr(triNearest(m.points[static_cast<std::size_t>(f[0])], m.points[static_cast<std::size_t>(f[1])],
                                     m.points[static_cast<std::size_t>(f[2])], c) -
                          c);
        double best = std::numeric_limits<double>::max();
        for (std::size_t k = 0; k < f.size(); ++k) {
            const P3& a = m.points[static_cast<std::size_t>(f[k])];
            const P3& b = m.points[static_cast<std::size_t>(f[(k + 1) % f.size()])];
            best = std::min(best, magSqr(triNearest(a, b, m.Cf[i], c) - c));
        }
        return best;
    };
    std::vector<int> stamp(nf, -1);
    int stampId = 0;

    for (auto& bp : bodies_) {
        Body& b = *bp;
        // moveBody
        b.transform = b.motion->transformation(t);
        for (std::size_t k = 0; k < b.points0.size(); ++k) b.points[k] = toP3(b.transform.apply(toVec(b.points0[k])));
        b.deltaT = t - b.updateTimeOld;
        b.updateTimeOld = t;
        const fv::RigidTransform told = b.transformOld;
        b.transformOld = b.transform;
        // The point that the body's motion over the step moved to x.
        auto previous = [&](const P3& x) { return toP3(told.apply(b.transform.invApply(toVec(x)))); };

        // setFaceTypes
        std::vector<char> in(nf);
        for (std::size_t i = 0; i < nf; ++i) in[i] = b.isInside(m.Cf[i]);
        b.faceTypes.assign(nf, 0);
        b.forcing.clear();
        b.inside.clear();
        for (label e = 0; e < m.nInternalEdges(); ++e) {
            const label own = m.owner[static_cast<std::size_t>(e)], nbr = m.neighbour[static_cast<std::size_t>(e)];
            if (in[own]) {
                b.faceTypes[own] = 2;
                b.inside.push_back(own);
            }
            if (in[nbr]) {
                b.faceTypes[nbr] = 2;
                b.inside.push_back(nbr);
            }
            if (in[own] && !in[nbr]) {
                b.faceTypes[nbr] = 1;
                b.forcing.push_back(nbr);
            }
            if (!in[own] && in[nbr]) {
                b.faceTypes[own] = 1;
                b.forcing.push_back(own);
            }
        }

        // setStencilAddressing. r comes from the forcing faces of every
        // processor (gAverage); each processor finds the donors among its
        // own faces for every processor's forcing points, and a forcing
        // face takes its donors' centres and velocities in OpenFOAM's
        // mapDistribute order: its own processor's (by face) first, then
        // the others' in processor order.
        const std::size_t n = b.forcing.size();
        const bool par = parallel::active();
        double sumA = 0;
        for (label f : b.forcing) sumA += m.S[f];
        long long nTot = static_cast<long long>(n);
        if (par) {
            sumA = parallel::sum(scalar(sumA));
            nTot = parallel::sum(nTot);
        }
        std::vector<P3> mirror(n, P3{0, 0, 0});
        std::vector<double> hw(n, 0.0);
        std::vector<std::vector<P3>> donorCf(n), donorU(n);
        if (nTot > 0) {
            const double r = b.rFactor * std::sqrt(sumA / static_cast<double>(nTot));
            const double r2 = r * r;
            std::vector<P3> ext(n);
            for (std::size_t i = 0; i < n; ++i) {
                const label f = b.forcing[i];
                bool hit = false;
                mirror[i] = b.nearest(m.Cf[f], 10 * m.S[f], hit);
                if (!hit)
                    throw std::runtime_error(b.where + ": no surface point near the face centre of area face " +
                                             std::to_string(f));
                const P3 nrm = normalised(m.Cf[f] - mirror[i]);
                ext[i] = mirror[i] + nrm * r;
                const double h1 = mag(ext[i] - m.Cf[f]), h2 = mag(m.Cf[f] - mirror[i]);
                hw[i] = h1 / (h1 + h2);
            }
            // This processor's film faces within r of c.
            auto search = [&](const P3& c, std::vector<label>& donors) {
                if (!boxOverlapsSphere(mlo, mhi, c, r2)) return;
                ++stampId;
                const P3 lo{c[0] - r, c[1] - r, c[2] - r}, hi{c[0] + r, c[1] + r, c[2] + r};
                for (int x = cellOf(lo, 0); x <= cellOf(hi, 0); ++x)
                    for (int y = cellOf(lo, 1); y <= cellOf(hi, 1); ++y)
                        for (int z = cellOf(lo, 2); z <= cellOf(hi, 2); ++z)
                            for (label d : grid[(static_cast<std::size_t>(x) * dims[1] + y) * dims[2] + z]) {
                                if (stamp[d] == stampId) continue;
                                stamp[d] = stampId;
                                if (b.faceTypes[d] != 0) continue;
                                if (!boxOverlapsSphere(flo[d], fhi[d], c, r2)) continue;
                                if (faceDistSqr(static_cast<std::size_t>(d), c) < r2) donors.push_back(d);
                            }
            };
            auto sortUnique = [](std::vector<label>& v) {
                std::sort(v.begin(), v.end());
                v.erase(std::unique(v.begin(), v.end()), v.end());
            };
            if (!par) {
                std::map<label, std::vector<label>> stencil;
                for (std::size_t i = 0; i < n; ++i) search(ext[i], stencil[b.forcing[i]]);
                for (auto& [f, donors] : stencil) sortUnique(donors);
                for (std::size_t i = 0; i < n; ++i)
                    for (label d : stencil[b.forcing[i]]) {
                        donorCf[i].push_back(m.Cf[d]);
                        donorU[i].push_back(Us.internal[static_cast<std::size_t>(d)]);
                    }
            } else {
                struct ForcingPoint {
                    double c[3];
                    long long face;
                };
                std::vector<ForcingPoint> mine(n);
                for (std::size_t i = 0; i < n; ++i)
                    mine[i] = ForcingPoint{{ext[i][0], ext[i][1], ext[i][2]}, static_cast<long long>(b.forcing[i])};
                std::vector<int> counts;
                const std::vector<ForcingPoint> all = parallel::allGathervOf(mine, &counts);
                std::map<std::pair<int, long long>, std::vector<label>> found;
                std::size_t k = 0;
                for (int q = 0; q < static_cast<int>(counts.size()); ++q)
                    for (int j = 0; j < counts[static_cast<std::size_t>(q)]; ++j, ++k) {
                        const ForcingPoint& fp = all[k];
                        std::vector<label>& v = found[{q, fp.face}];
                        search(P3{fp.c[0], fp.c[1], fp.c[2]}, v);
                    }
                struct Donor {
                    int rank;
                    long long face;
                    double cf[3], u[3];
                };
                std::vector<Donor> out;
                for (auto& [key, v] : found) {
                    sortUnique(v);
                    for (label d : v) {
                        const P3& c = m.Cf[d];
                        const P3& u = Us.internal[static_cast<std::size_t>(d)];
                        out.push_back(Donor{key.first, key.second, {c[0], c[1], c[2]}, {u[0], u[1], u[2]}});
                    }
                }
                std::vector<int> dcounts;
                const std::vector<Donor> donors = parallel::allGathervOf(out, &dcounts);
                std::vector<std::size_t> start(dcounts.size() + 1, 0);
                for (std::size_t q = 0; q < dcounts.size(); ++q) start[q + 1] = start[q] + dcounts[q];
                const int me = parallel::myRank();
                std::map<long long, std::pair<std::vector<P3>, std::vector<P3>>> byFace;
                auto take = [&](int q) {
                    for (std::size_t j = start[q]; j < start[q + 1]; ++j) {
                        const Donor& d = donors[j];
                        if (d.rank != me) continue;
                        auto& e = byFace[d.face];
                        e.first.push_back(P3{d.cf[0], d.cf[1], d.cf[2]});
                        e.second.push_back(P3{d.u[0], d.u[1], d.u[2]});
                    }
                };
                take(me);
                for (int q = 0; q < static_cast<int>(dcounts.size()); ++q)
                    if (q != me) take(q);
                for (std::size_t i = 0; i < n; ++i) {
                    const auto it = byFace.find(static_cast<long long>(b.forcing[i]));
                    if (it == byFace.end()) continue;
                    donorCf[i] = it->second.first;
                    donorU[i] = it->second.second;
                }
            }
        }

        // setStencilWeights
        std::vector<std::vector<double>> weights(n);
        for (std::size_t i = 0; i < n; ++i) {
            const std::vector<P3>& cfs = donorCf[i];
            if (cfs.empty()) continue;
            const int k = static_cast<int>(cfs.size());
            const P3& mp = mirror[i];
            if (!b.direct) {
                double sumInv = 0;
                for (const P3& c : cfs) sumInv += 1.0 / mag(c - mp);
                weights[i].resize(cfs.size());
                for (int j = 0; j < k; ++j) weights[i][j] = 1.0 / mag(cfs[j] - mp) / sumInv;
                continue;
            }
            const int sz = k + 2;
            std::vector<double> A(static_cast<std::size_t>(sz) * sz, 0.0), rhs(static_cast<std::size_t>(sz), 0.0);
            for (int j = 0; j < k; ++j) A[static_cast<std::size_t>(j) * sz + j] = 2.0;
            for (int j = 0; j < k; ++j) {
                const P3 dx = cfs[j] - mp;
                const double d2 = dot(dx, dx);
                A[static_cast<std::size_t>(j) * sz + k] = d2;
                A[static_cast<std::size_t>(j) * sz + k + 1] = 1.0;
                A[static_cast<std::size_t>(k) * sz + j] = d2;
                A[static_cast<std::size_t>(k + 1) * sz + j] = 1.0;
            }
            rhs[k + 1] = 1.0;
            luSolve(A, sz, rhs, b.where);
            weights[i].assign(rhs.begin(), rhs.begin() + k);
        }

        // The body's velocity on its inside faces, the blend on the forcing
        // faces.
        for (label f : b.inside) ustar_.internal[f] = (m.Cf[f] - previous(m.Cf[f])) / b.deltaT;
        for (std::size_t i = 0; i < n; ++i) {
            if (weights[i].empty()) continue;
            const label f = b.forcing[i];
            const P3 uForcing = (mirror[i] - previous(mirror[i])) / b.deltaT;
            P3 uExtend{0, 0, 0};
            for (std::size_t j = 0; j < weights[i].size(); ++j) uExtend += weights[i][j] * donorU[i][j];
            ustar_.internal[f] = hw[i] * uForcing + (1 - hw[i]) * uExtend;
        }
    }
    if (!hasOld_) {
        ustar_.oldInternal = ustar_.internal;
        hasOld_ = true;
    }
}

}  // namespace vela::fa
