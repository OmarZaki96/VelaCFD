// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Field function objects: fieldMinMax, probes, surfaceFieldValue,
// fieldAverage, vorticity and Q. Behaviour and file layouts follow OpenFOAM
// v1912 as observed from its output (tests/functionObjects).
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <limits>
#include <ostream>
#include <regex>
#include <sstream>
#include <type_traits>

#include "../utilities/vol_expr.hpp"
#include "iso_surface_topo.hpp"
#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/functionObjects/local_consistency.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/mapped_mixed_field_patch_field.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/thermo/fluid_thermo.hpp"
#include "vela/utilities/create_zones.hpp"
#include "vela/utilities/foam_hash.hpp"
#include "../utilities/mesh_quality.hpp"
#include "zone_sub_mesh.hpp"

namespace vela::functionObjects {
// OpenFOAM 13/14's protected division of the coefficient of variation: a/b
// unless that overflows, else +-max/10 (the sign of zero counts as +).
inline double foundationProtectedDivide(double a, double b) {
    const double vGreat = std::numeric_limits<double>::max() / 10;
    if (std::abs(a) / vGreat < std::abs(b)) return a / b;
    return (a >= 0 ? 1.0 : -1.0) * (b >= 0 ? 1.0 : -1.0) * vGreat;
}


namespace {

constexpr scalar kBig = std::numeric_limits<scalar>::max();

// Smallest and largest value with the lowest index of each, combined with
// operator+ so that parallel_sum performs the scan (associative and
// commutative, so the result does not depend on the reduction order).
// Indices are stored plus one, so the zero value T{} that parallel_sum
// starts from is "no value" (and the type stays trivial, as CUDA shared
// memory requires).
struct MinMaxIndex {
    scalar mn, mx;
    label imn, imx;  // index + 1; 0 = none
};

VELA_HD inline MinMaxIndex operator+(const MinMaxIndex& a, const MinMaxIndex& b) {
    if (a.imn == 0) return b;
    if (b.imn == 0) return a;
    MinMaxIndex r;
    const bool aMin = a.mn < b.mn || (a.mn == b.mn && a.imn < b.imn);
    r.mn = aMin ? a.mn : b.mn;
    r.imn = aMin ? a.imn : b.imn;
    const bool aMax = a.mx > b.mx || (a.mx == b.mx && a.imx < b.imx);
    r.mx = aMax ? a.mx : b.mx;
    r.imx = aMax ? a.imx : b.imx;
    return r;
}

// Over cells [0, nCells) then boundary faces (index nCells + b), skipping
// boundary faces with skip[b] != 0. `mag` takes the magnitude of vectors.
MinMaxIndex scanScalar(label nCells, label nBoundary, const scalar* in, const scalar* bnd, const int* skip) {
    return parallel_sum<MinMaxIndex>(
        nCells + nBoundary, VELA_LAMBDA(label i) {
            MinMaxIndex r{0, 0, 0, 0};
            if (i >= nCells && skip[i - nCells]) return r;
            const scalar v = i < nCells ? in[i] : bnd[i - nCells];
            r.mn = r.mx = v;
            r.imn = r.imx = i + 1;
            return r;
        });
}

MinMaxIndex scanMagnitude(label nCells, label nBoundary, const Vec3* in, const Vec3* bnd, const int* skip) {
    return parallel_sum<MinMaxIndex>(
        nCells + nBoundary, VELA_LAMBDA(label i) {
            MinMaxIndex r{0, 0, 0, 0};
            if (i >= nCells && skip[i - nCells]) return r;
            const scalar v = mag(i < nCells ? in[i] : bnd[i - nCells]);
            r.mn = r.mx = v;
            r.imn = r.imx = i + 1;
            return r;
        });
}

// Boundary values with the faces of processor patches replaced by the
// neighbour cell (ghost) values: OpenFOAM's processor patch fields hold the
// neighbour processor's cell values, and fieldMinMax scans them.
template <class T>
const T* withProcessorValues(const Array<label>& bf, const Array<label>& ghost, const T* internal,
                             const T* boundary, label nBoundary, Array<T>& tmp) {
    if (bf.size() == 0) return boundary;
    tmp = Array<T>(nBoundary);
    T* t = tmp.data();
    parallel_for(nBoundary, VELA_LAMBDA(label i) { t[i] = boundary[i]; });
    const label* b = bf.data();
    const label* g = ghost.data();
    parallel_for(bf.size(), VELA_LAMBDA(label k) { t[b[k]] = internal[g[k]]; });
    return tmp.data();
}

template <class T>
void gather(label n, const label* idx, const T* src, T* out) {
    parallel_for(n, VELA_LAMBDA(label k) { out[k] = idx[k] >= 0 ? src[idx[k]] : T{}; });
}

template <class T>
std::vector<T> gatherToHost(const Array<label>& idx, const T* src) {
    Array<T> out(idx.size());
    gather(idx.size(), idx.data(), src, out.data());
    return out.toHost();
}

// Running mean and variance (prime2Mean = mean of sqr(x) - sqr(mean)):
//   mean' = a mean + b x
//   p2'   = a (p2 + sqr(mean)) + b sqr(x) - sqr(mean')
// (sqr(x) rounded before the product with b, as OpenFOAM's field
// operations).
void averageScalar(label n, scalar a, scalar b, const scalar* x, scalar* mean, scalar* p2) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar m0 = mean[i];
            const scalar m1 = a * m0 + b * x[i];
            mean[i] = m1;
            if (p2) p2[i] = a * (p2[i] + m0 * m0) + b * (x[i] * x[i]) - m1 * m1;
        });
}

void averageVector(label n, scalar a, scalar b, const Vec3* x, Vec3* mean, Vec3* diag, Vec3* off) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const Vec3 m0 = mean[i];
            const Vec3 m1 = a * m0 + b * x[i];
            mean[i] = m1;
            if (diag) {
                const Vec3 u = x[i];
                Vec3 d = diag[i], o = off[i];
                d.x = a * (d.x + m0.x * m0.x) + b * (u.x * u.x) - m1.x * m1.x;
                d.y = a * (d.y + m0.y * m0.y) + b * (u.y * u.y) - m1.y * m1.y;
                d.z = a * (d.z + m0.z * m0.z) + b * (u.z * u.z) - m1.z * m1.z;
                o.x = a * (o.x + m0.x * m0.y) + b * (u.x * u.y) - m1.x * m1.y;
                o.y = a * (o.y + m0.x * m0.z) + b * (u.x * u.z) - m1.x * m1.z;
                o.z = a * (o.z + m0.y * m0.z) + b * (u.y * u.z) - m1.y * m1.z;
                diag[i] = d;
                off[i] = o;
            }
        });
}

// curl U = (G.yz - G.zy, G.zx - G.xz, G.xy - G.yx) with G = grad U
// (G.ij = d u_j / d x_i), and Q = 0.5 (tr(G)^2 - tr(G & G)).
void curlOrQ(label n, const Tensor* G, Vec3* curl, scalar* Q) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const Tensor g = G[i];
            if (curl) {
                curl[i] = Vec3(g.yz - g.zy, g.zx - g.xz, g.xy - g.yx);
            } else {
                const scalar trG = g.xx + g.yy + g.zz;
                const scalar trGG =
                    g.xx * g.xx + g.yy * g.yy + g.zz * g.zz + 2 * (g.xy * g.yx + g.xz * g.zx + g.yz * g.zy);
                Q[i] = scalar(0.5) * (trG * trG - trGG);
            }
        });
}

std::string fmtG(double v, int precision) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", precision, v);
    return buf;
}

std::string padLeft(const std::string& s, int w) {
    return static_cast<int>(s.size()) >= w ? s : std::string(static_cast<std::size_t>(w) - s.size(), ' ') + s;
}

std::string padRight(const std::string& s, int w) {
    return static_cast<int>(s.size()) >= w ? s : s + std::string(static_cast<std::size_t>(w) - s.size(), ' ');
}

// Per processor rows of k numbers, gathered in processor order on every
// processor.
std::vector<double> gatherRows(const std::vector<double>& local) {
    const int n = parallel::nRanks(), k = static_cast<int>(local.size());
    std::vector<scalar> all(static_cast<std::size_t>(n * k), scalar(0));
    for (int j = 0; j < k; ++j)
        all[static_cast<std::size_t>(parallel::myRank() * k + j)] = static_cast<scalar>(local[j]);
    if (n > 1) parallel::sum(all.data(), n * k);
    return {all.begin(), all.end()};
}

bool skippedPatch(const std::string& type) {
    return type == "empty" || type == "processor" || type == "processorCyclic";
}

bool processorPatch(const std::string& type) { return type == "processor" || type == "processorCyclic"; }

}  // namespace

// ============================================================== fieldMinMax

FieldMinMax::FieldMinMax(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    fields_ = dict.get<std::vector<std::string>>("fields");
    std::sort(fields_.begin(), fields_.end());
    fields_.erase(std::unique(fields_.begin(), fields_.end()), fields_.end());
    const std::string mode = dict.getOrDefault<std::string>("mode", "magnitude");
    if (mode != "magnitude" && mode != "component") {
        throw std::runtime_error(dict.path() + ": mode " + mode + " (magnitude or component)");
    }
    component_ = mode == "component";
    location_ = dict.getOrDefault<bool>("location", true);
    setSkipFaces();
}

void FieldMinMax::setSkipFaces() {
    const fv::FvContext& ctx = host_.context();
    const FvMesh& fm = ctx.mesh();
    std::vector<int> skip(static_cast<std::size_t>(ctx.nBoundaryFaces()), 0);
    std::vector<label> bf, ghost;
    const auto& patches = ctx.patches();
    for (std::size_t pi = 0; pi < patches.size(); ++pi) {
        const auto& p = patches[pi];
        const label b0 = p.start - ctx.nInternalFaces();
        // OpenFOAM (v1912, v2412) scans processor patches too, whose values
        // are the neighbour cells' (processorFvPatchField::evaluate): a
        // smaller value there wins over this processor's own, at the face
        // centre and the face's cell.
        if (processorPatch(p.type) && fm.coupledPatch(static_cast<label>(pi))) {
            const label g0 = fm.couplings().patchGhostStart[pi];
            for (label f = 0; f < p.size; ++f) {
                bf.push_back(b0 + f);
                ghost.push_back(ctx.nCells() + g0 + f);
            }
            continue;
        }
        if (!skippedPatch(p.type)) continue;
        for (label f = 0; f < p.size; ++f) skip[static_cast<std::size_t>(b0 + f)] = 1;
    }
    skipFace_.assign(skip);
    procFace_.assign(bf);
    procGhost_.assign(ghost);
    // Ghost cell of each boundary face of a processor patch (-1 elsewhere).
    ghostOfBoundary_.assign(static_cast<std::size_t>(ctx.nBoundaryFaces()), -1);
    for (std::size_t k = 0; k < bf.size(); ++k)
        ghostOfBoundary_[static_cast<std::size_t>(bf[k])] = ghost[k] - ctx.nCells();
}

void FieldMinMax::write() {
    const fv::FvContext& ctx = host_.context();
    const label nC = ctx.nCells(), nB = ctx.nBoundaryFaces(), nInt = ctx.nInternalFaces();
    const MeshGeometry& geo = ctx.mesh().hostGeometry();
    // Locations of boundary results: the face centres, but on processor
    // patches the neighbour cell centres (OpenFOAM takes them from
    // mesh.C()'s processor patch values).
    std::vector<Vec3> ghostCentres;
    if (procFace_.size() > 0) {
        ghostCentres.resize(static_cast<std::size_t>(ctx.mesh().nGhosts()));
        mem::copyBackendToHost(ghostCentres.data(), ctx.mesh().view().C + nC, sizeof(Vec3) * ghostCentres.size());
    }
    auto boundaryLocation = [&](label b) -> Vec3 {
        const label g = ghostOfBoundary_[static_cast<std::size_t>(b)];
        return g >= 0 ? ghostCentres[static_cast<std::size_t>(g)] : geo.faceCentres[static_cast<std::size_t>(nInt + b)];
    };
    // Location of a scan result (index + 1; 0 when this processor has no
    // values).
    auto where = [&](label i1) -> Vec3 {
        if (i1 == 0) return Vec3{};
        const label i = i1 - 1;
        return i < nC ? geo.cellCentres[static_cast<std::size_t>(i)]
                      : boundaryLocation(i - nC);
    };
    // Cell of a scan result (the owner cell for a boundary face; boundary
    // face b is PolyMesh face nPolyInternal + b).
    const PolyMesh& pm = host_.polyMesh();
    const label nPolyInt = ctx.mesh().nPolyInternalFaces();
    auto ownerOf = [&](label b) { return static_cast<double>(pm.owner[static_cast<std::size_t>(nPolyInt + b)]); };
    auto cellOf = [&](label i1) -> double {
        if (i1 == 0) return 0;
        const label i = i1 - 1;
        return i < nC ? static_cast<double>(i) : ownerOf(i - nC);
    };
    struct Result {
        std::string name;
        std::string field;  // without mag(): the location-free columns (OpenFOAM v1912)
        bool vector;
        Vec3 mn, mx, lmn, lmx;
        long long cmn = 0, cmx = 0;
        int pmn = 0, pmx = 0;  // processors of the minimum and maximum
    };
    std::vector<Result> results;
    // v2412 writes the fields in sorted order. v1912 takes them from a
    // wordHashSet (fieldSelection::selectionNames, scalars inserted before
    // vectors), so its rows come in hash-table order: angledDuct's
    // (p U T k) is written mag(U), k, p, T.
    std::vector<std::string> order = fields_;
    if (!io::v2412Dialect() && !io::foundationDialect()) {
        utilities::FoamHashOrder set(128);
        for (const auto& f : fields_)
            if (scalarField(f)) set.insert(f);
        for (const auto& f : fields_)
            if (!scalarField(f) && vectorField(f)) set.insert(f);
        order = set.keys();
        for (const auto& f : fields_)
            if (!scalarField(f) && !vectorField(f)) order.push_back(f);
    }
    for (const auto& f : order) {
        const fv::volScalarField* s = scalarField(f);
        const fv::volVectorField* v = s ? nullptr : vectorField(f);
        if (!s && !v) {
            io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/fields/" + f,
                                  "fieldMinMax: field " + f + " not found");
            continue;
        }
        Result r;
        r.name = f;
        r.field = f;
        r.vector = v && component_;
        if (!r.vector) {
            Array<scalar> ts;
            Array<Vec3> tv;
            const MinMaxIndex m =
                s ? scanScalar(nC, nB, s->internal().data(),
                               withProcessorValues(procFace_, procGhost_, s->internal().data(), s->boundary().data(),
                                                   nB, ts),
                               skipFace_.data())
                  : scanMagnitude(nC, nB, v->internal().data(),
                                  withProcessorValues(procFace_, procGhost_, v->internal().data(),
                                                      v->boundary().data(), nB, tv),
                                  skipFace_.data());
            if (v) r.name = "mag(" + f + ")";
            // Global value; the location from the lowest processor holding it.
            const scalar mn = m.imn ? m.mn : kBig, mx = m.imx ? m.mx : -kBig;
            const scalar gmn = parallel::min(mn), gmx = parallel::max(mx);
            const Vec3 lmn = where(m.imn), lmx = where(m.imx);
            const auto rows =
                gatherRows({mn, lmn.x, lmn.y, lmn.z, mx, lmx.x, lmx.y, lmx.z, cellOf(m.imn), cellOf(m.imx)});
            bool haveMin = false, haveMax = false;
            for (int p = 0; p < parallel::nRanks(); ++p) {
                const double* row = rows.data() + 10 * p;
                if (!haveMin && static_cast<scalar>(row[0]) == gmn) {
                    r.lmn = Vec3(row[1], row[2], row[3]);
                    r.cmn = static_cast<long long>(row[8]);
                    r.pmn = p;
                    haveMin = true;
                }
                if (!haveMax && static_cast<scalar>(row[4]) == gmx) {
                    r.lmx = Vec3(row[5], row[6], row[7]);
                    r.cmx = static_cast<long long>(row[9]);
                    r.pmx = p;
                    haveMax = true;
                }
            }
            r.mn = Vec3(gmn, 0, 0);
            r.mx = Vec3(gmx, 0, 0);
        } else {
            // A vector is smaller than another only if every component is
            // (OpenFOAM's VectorSpace comparison), so the result depends on
            // the scan order: cells, then each patch, then the candidates of
            // the patches in order, then processors in order.
            const std::vector<Vec3> in = v->internalToHost();
            Array<Vec3> tb;
            const Vec3* bd = withProcessorValues(procFace_, procGhost_, v->internal().data(), v->boundary().data(), nB, tb);
            std::vector<Vec3> bnd(static_cast<std::size_t>(nB));
            if (nB > 0) mem::copyBackendToHost(bnd.data(), bd, sizeof(Vec3) * static_cast<std::size_t>(nB));
            auto less = [](const Vec3& a, const Vec3& b) { return a.x < b.x && a.y < b.y && a.z < b.z; };
            auto greater = [](const Vec3& a, const Vec3& b) { return a.x > b.x && a.y > b.y && a.z > b.z; };
            struct Pick {
                Vec3 value, location;
                double cell;
            };
            std::vector<Pick> mins, maxs;  // per segment
            auto segment = [&](const Vec3* vals, label n, auto loc, auto cell) {
                if (n == 0) return;
                label a = 0, b = 0;
                for (label i = 1; i < n; ++i) {
                    if (less(vals[i], vals[a])) a = i;
                    if (greater(vals[i], vals[b])) b = i;
                }
                mins.push_back({vals[a], loc(a), cell(a)});
                maxs.push_back({vals[b], loc(b), cell(b)});
            };
            segment(
                in.data(), nC, [&](label i) { return geo.cellCentres[static_cast<std::size_t>(i)]; },
                [](label i) { return static_cast<double>(i); });
            for (const auto& p : ctx.patches()) {
                if (skippedPatch(p.type) && !processorPatch(p.type)) continue;
                const label b0 = p.start - nInt;
                segment(
                    bnd.data() + b0, p.size,
                    [&](label i) { return boundaryLocation(b0 + i); },
                    [&](label i) { return ownerOf(b0 + i); });
            }
            // Row: has-values flag, then min, min location, max, max
            // location, min cell, max cell.
            std::vector<double> row(15, 0.0);
            if (!mins.empty()) {
                std::size_t a = 0, b = 0;
                for (std::size_t i = 1; i < mins.size(); ++i) {
                    if (less(mins[i].value, mins[a].value)) a = i;
                    if (greater(maxs[i].value, maxs[b].value)) b = i;
                }
                const Vec3 q[4] = {mins[a].value, mins[a].location, maxs[b].value, maxs[b].location};
                row[0] = 1;
                for (int k = 0; k < 4; ++k) {
                    row[static_cast<std::size_t>(1 + 3 * k)] = q[k].x;
                    row[static_cast<std::size_t>(2 + 3 * k)] = q[k].y;
                    row[static_cast<std::size_t>(3 + 3 * k)] = q[k].z;
                }
                row[13] = mins[a].cell;
                row[14] = maxs[b].cell;
            }
            const auto rows = gatherRows(row);
            bool first = true;
            for (int p = 0; p < parallel::nRanks(); ++p) {
                const double* q = rows.data() + 15 * p;
                if (q[0] == 0) continue;
                const Vec3 mn(q[1], q[2], q[3]), lmn(q[4], q[5], q[6]), mx(q[7], q[8], q[9]), lmx(q[10], q[11], q[12]);
                if (first || less(mn, r.mn)) {
                    r.mn = mn;
                    r.lmn = lmn;
                    r.cmn = static_cast<long long>(q[13]);
                    r.pmn = p;
                }
                if (first || greater(mx, r.mx)) {
                    r.mx = mx;
                    r.lmx = lmx;
                    r.cmx = static_cast<long long>(q[14]);
                    r.pmx = p;
                }
                first = false;
            }
        }
        results.push_back(r);
    }

    for (const Result& r : results) {
        auto vals = [&](const Vec3& v) {
            return r.vector ? std::vector<double>{v.x, v.y, v.z} : std::vector<double>{v.x};
        };
        namedResults_["min(" + r.name + ")"] = vals(r.mn);
        namedResults_["max(" + r.name + ")"] = vals(r.mx);
    }
    std::ostream& log = host_.log();
    DatFile& file = this->file("fieldMinMax");
    const bool par = parallel::nRanks() > 1;
    if (!headerWritten_) {
        file.header("Field minima and maxima");
        if (location_ && par) {
            // OpenFOAM adds the processor of each in decomposed runs.
            file.columns({"field", "min", "location(min)", "processor", "max", "location(max)", "processor"});
        } else if (location_) {
            file.columns({"field", "min", "location(min)", "max", "location(max)"});
        } else {
            std::vector<std::string> cols;
            for (const auto& r : results) {
                cols.push_back("min(" + r.field + ")");
                cols.push_back("max(" + r.field + ")");
            }
            file.columns(cols);
        }
        headerWritten_ = true;
    }
    if (log_) log << "fieldMinMax " << name_ << " write:\n";
    auto value = [&](const Result& r, const Vec3& v) { return r.vector ? file.fmt(v) : file.fmt(v.x); };
    auto logValue = [&](const Result& r, const Vec3& v) {
        return r.vector ? "(" + host_.num(v.x) + " " + host_.num(v.y) + " " + host_.num(v.z) + ")" : host_.num(v.x);
    };
    if (!location_) file.time(host_.timeName());
    for (const auto& r : results) {
        if (location_) {
            file.time(host_.timeName());
            file.word(padRight(r.name, file.width()));
            file.word(value(r, r.mn)) << r.lmn;
            if (par) file.word(std::to_string(r.pmn));
            file.word(value(r, r.mx)) << r.lmx;
            if (par) file.word(std::to_string(r.pmx));
            file.endRow();
            if (log_) {
                const std::string onMin = par ? " on processor " + std::to_string(r.pmn) : "";
                const std::string onMax = par ? " on processor " + std::to_string(r.pmx) : "";
                log << "    min(" << r.name << ") = " << logValue(r, r.mn) << " in cell " << r.cmn << " at location ("
                    << host_.num(r.lmn.x) << " " << host_.num(r.lmn.y) << " " << host_.num(r.lmn.z) << ")" << onMin
                    << "\n";
                log << "    max(" << r.name << ") = " << logValue(r, r.mx) << " in cell " << r.cmx << " at location ("
                    << host_.num(r.lmx.x) << " " << host_.num(r.lmx.y) << " " << host_.num(r.lmx.z) << ")" << onMax
                    << "\n";
            }
        } else {
            file.word(value(r, r.mn));
            file.word(value(r, r.mx));
            if (log_)
                log << "    min/max(" << r.name << ") = " << logValue(r, r.mn) << " " << logValue(r, r.mx) << "\n";
        }
    }
    if (!location_) file.endRow();
    if (log_) log << "\n";
}

// ============================================================== faceZone faces

ZoneFaces zoneFvFaces(const Host& host, const io::Zone& zone, const std::string& file, const std::string& scope,
                      const std::string& what) {
    // PolyMesh face labels as FvMesh faces (boundary faces of a processor
    // shift by its coupled faces); empty faces left out; flipMap as -1.
    const fv::FvContext& ctx = host.context();
    ZoneFaces out;
    const PolyMesh& pm = host.polyMesh();
    for (std::size_t k = 0; k < zone.labels.size(); ++k) {
        const label f = zone.labels[k];
        label fv = f;
        if (f >= pm.nInternalFaces()) {
            for (std::size_t pi = 0; pi < pm.patches.size(); ++pi) {
                const Patch& pp = pm.patches[pi];
                if (f < pp.start || f >= pp.start + pp.size) continue;
                if (pp.type == "empty") fv = -1;
                const label patchi = static_cast<label>(pi);
                if (pp.type == "processor" && ctx.mesh().coupledPatch(patchi)) {
                    // Counted once, as OpenFOAM v1912's decomposed run
                    // does: by the lower-ranked processor, whose flipMap
                    // keeps the zone's orientation (matched black-box).
                    const auto& np = ctx.mesh().couplings().patchNeighbProc;
                    if (pi < np.size() && np[pi] > parallel::myRank()) {
                        fv = ctx.mesh().coupledFace(patchi, f - pp.start);
                    } else {
                        fv = -1;
                    }
                } else if (pp.type.rfind("cyclic", 0) == 0 || pp.type == "processorCyclic") {
                    io::notices().approximated(file, scope + "/name",
                                               what + ": faceZone faces on cyclic patches are left out");
                    fv = -1;
                } else if (fv >= 0) {
                    fv = ctx.patches()[pi].start + (f - pp.start);
                }
            }
        }
        if (fv < 0) continue;
        out.faces.push_back(fv);
        out.signs.push_back(k < zone.flipMap.size() && zone.flipMap[k] ? -1.0 : 1.0);
    }
    return out;
}

// ============================================================== point location

std::vector<label> findCells(const Host& host, const std::vector<Vec3>& points) {
    // The cell holding each point, as OpenFOAM's findCell with the cell-tet
    // test (v1912/v2412 polyMesh::findCell CELL_TETS, OpenFOAM 13/14
    // meshSearch with pointInCellShapes::tets): the cell is split into tets
    // (cell centre, the face's base point, a face edge) and a tet holds the
    // point unless it is more than SMALL outside one of its planes.
    // So a warped cell holds what its tets hold, and a point 3e-13 m past a
    // face is already in the next cell. A point on a face shared by two
    // cells goes to the lower cell index.
    const PolyMesh& mesh = host.polyMesh();
    // PolyMesh numbering (the FvMesh puts coupled faces among its internal
    // faces).
    const MeshGeometry geo = computeGeometry(mesh);
    const label nCells = mesh.nCells;
    // SMALL: 1e-15 in v1912/v2412, the machine epsilon in OpenFOAM 13/14.
    const double small = io::foundationDialect() ? 2.220446049250313e-16 : 1e-15;
    const std::vector<std::vector<label>> cellFaces = utilities::quality::cellFaces(mesh);
    const std::vector<label> basePts = utilities::quality::faceBasePoints(mesh, geo);
    std::vector<Vec3> lo(static_cast<std::size_t>(nCells), Vec3{kBig, kBig, kBig});
    std::vector<Vec3> hi(static_cast<std::size_t>(nCells), Vec3{-kBig, -kBig, -kBig});
    for (label c = 0; c < nCells; ++c) {
        Vec3& l = lo[static_cast<std::size_t>(c)];
        Vec3& h = hi[static_cast<std::size_t>(c)];
        for (label f : cellFaces[static_cast<std::size_t>(c)])
            for (label k = 0; k < mesh.faceSize(f); ++k) {
                const Vec3& q = mesh.points[static_cast<std::size_t>(mesh.face(f)[k])];
                l = Vec3{std::min(l.x, q.x), std::min(l.y, q.y), std::min(l.z, q.z)};
                h = Vec3{std::max(h.x, q.x), std::max(h.y, q.y), std::max(h.z, q.z)};
            }
    }
    std::vector<label> cells(points.size(), -1);
    for (std::size_t k = 0; k < points.size(); ++k) {
        const Vec3 x = points[k];
        for (label c = 0; c < nCells; ++c) {
            const Vec3& l = lo[static_cast<std::size_t>(c)];
            const Vec3& h = hi[static_cast<std::size_t>(c)];
            const scalar e = scalar(1e-9) * std::max({h.x - l.x, h.y - l.y, h.z - l.z});
            if (x.x < l.x - e || x.y < l.y - e || x.z < l.z - e || x.x > h.x + e || x.y > h.y + e || x.z > h.z + e)
                continue;
            if (utilities::quality::pointInCellTets(mesh, geo, cellFaces, basePts, c, x, small)) {
                cells[k] = c;
                break;
            }
        }
    }
    // A point on a processor boundary is kept by the lowest processor.
    for (std::size_t k = 0; k < points.size(); ++k) {
        const scalar mine = cells[k] >= 0 ? static_cast<scalar>(parallel::myRank()) : kBig;
        const scalar o = parallel::min(mine);
        if (o == kBig) {
            cells[k] = -2;
        } else if (o != mine) {
            cells[k] = -1;
        }
    }
    return cells;
}

// ============================================================== probes

namespace {

// Closest point to p on triangle (a, b, c).
Vec3 closestOnTriangle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c) {
    const Vec3 ab = b - a, ac = c - a, ap = p - a;
    const scalar d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) return a;
    const Vec3 bp = p - b;
    const scalar d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return b;
    const scalar vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) return a + (d1 / (d1 - d3)) * ab;
    const Vec3 cp = p - c;
    const scalar d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return c;
    const scalar vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) return a + (d2 / (d2 - d6)) * ac;
    const scalar va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) return b + ((d4 - d3) / ((d4 - d3) + (d5 - d6))) * (c - b);
    const scalar den = scalar(1) / (va + vb + vc);
    return a + (vb * den) * ab + (vc * den) * ac;
}

}  // namespace

Probes::Probes(Host& host, std::string name, const io::Dictionary& dict, bool patch)
    : FunctionObject(host, std::move(name), dict), patch_(patch) {
    if (patch && io::foundationDialect())
        io::refuse("functionObjects", dict.path() + ": patchProbes in the OpenFOAM 13 form is not supported");
    fields_ = dict.get<std::vector<std::string>>("fields");
    points_ = dict.get<std::vector<Vec3>>("probeLocations");
    const std::string file = dict.sourceName();
    const std::string scope = "functions/" + name_;
    // fixedLocations false: the probes keep their cells when the mesh moves
    // and OpenFOAM v1912 samples the cell value whatever the
    // interpolationScheme (it warns and ignores the scheme). Without mesh
    // motion the setting changes nothing.
    fixedLocations_ = dict.getOrDefault<bool>("fixedLocations", true);
    // includeOutOfBounds (v1912 and ESI, default true): false leaves out the
    // columns of probes no processor holds. OpenFOAM 13/14 have no such
    // keyword.
    includeOutOfBounds_ = dict.getOrDefault<bool>("includeOutOfBounds", true);
    if (!includeOutOfBounds_ && io::foundationDialect()) {
        io::notices().ignored(dict, "includeOutOfBounds", "OpenFOAM 13/14 probes have no such keyword; points outside the mesh are written as -1e+300");
        includeOutOfBounds_ = true;
    }
    // Tutorials (v2412 TJunction) give probes a `name`, which OpenFOAM's
    // probes do not read either: the output directory is the function name.
    if (const io::Entry* e = dict.findEntry("name"); e && !patch) e->markUsed();
    if (const io::Entry* e = dict.findEntry("interpolationScheme"); e && !fixedLocations_) {
        e->markUsed();
    } else if (e) {
        const std::string s = dict.get<std::string>("interpolationScheme");
        if (s == "cellPoint") {
            cellPoint_ = std::make_unique<CellPointInterpolation>(host.polyMesh());
            if (cellPoint_->coupledPoints()) {
                io::notices().approximated(file, scope + "/interpolationScheme",
                                           "probes: cellPoint point values next to coupled patches (other than "
                                           "translational cyclics) use the cells of "
                                           "this side only");
            }
        } else if (s != "cell") {
            io::notices().approximated(file, scope + "/interpolationScheme",
                                       "probes use the value of the cell holding the point (interpolationScheme cell), "
                                       "not " +
                                           s);
        }
    }
    if (fixedLocations_ && patch_ && host.meshMoving()) {
        io::notices().approximated(file, scope + "/fixedLocations",
                                   "patchProbes keep the faces found at the start on a moving mesh");
    }

    // Files of fields made by other function objects start at the time they
    // are first written (as OpenFOAM v1912, which opens a probe file when
    // it first finds the field).
    for (const auto& f : fields_) {
        if (!scalarField(f) && !vectorField(f)) laterFields_.insert(f);
    }
    if (patch_) {
        // Each point moves to the nearest point of the patches' faces (faces
        // split into triangles about their centres); the face's boundary
        // value is sampled. The nearest over processors wins (lowest rank on
        // a tie).
        if (cellPoint_) {
            io::notices().ignored(file, scope + "/interpolationScheme", "patchProbes sample face values");
            cellPoint_.reset();
        }
        // v2412 also takes a single `patch`.
        const std::vector<label> sel = selectPatches(dict.found("patches") || !dict.found("patch")
                                                         ? dict.get<std::vector<std::string>>("patches")
                                                         : std::vector<std::string>{dict.get<std::string>("patch")});
        const PolyMesh& mesh = host.polyMesh();
        const auto& pl = host.context().patches();
        const label nIntFv = host.context().nInternalFaces();
        cells_.assign(points_.size(), -1);
        faces_.assign(points_.size(), -1);
        for (std::size_t k = 0; k < points_.size(); ++k) {
            scalar best = kBig;
            Vec3 at = points_[k];
            for (label i : sel) {
                const Patch& pp = mesh.patches[static_cast<std::size_t>(i)];
                for (label j = 0; j < pp.size; ++j) {
                    const label f = pp.start + j;
                    const label* v = mesh.face(f);
                    const label nv = mesh.faceSize(f);
                    Vec3 c{};
                    for (label q = 0; q < nv; ++q) c = c + mesh.points[static_cast<std::size_t>(v[q])];
                    c = (scalar(1) / static_cast<scalar>(nv)) * c;
                    for (label q = 0; q < nv; ++q) {
                        const Vec3 x = closestOnTriangle(points_[k], c, mesh.points[static_cast<std::size_t>(v[q])],
                                                         mesh.points[static_cast<std::size_t>(v[(q + 1) % nv])]);
                        const scalar d = mag(x - points_[k]);
                        if (d < best) {
                            best = d;
                            at = x;
                            faces_[k] = pl[static_cast<std::size_t>(i)].start - nIntFv + j;
                        }
                    }
                }
            }
            const scalar bestAll = parallel::min(best);
            const scalar mine = best == bestAll ? static_cast<scalar>(parallel::myRank()) : kBig;
            if (parallel::min(mine) != mine || bestAll == kBig) faces_[k] = -1;
            // The location written in the file header: the holder's.
            scalar xyz[3] = {faces_[k] >= 0 ? at.x : 0, faces_[k] >= 0 ? at.y : 0, faces_[k] >= 0 ? at.z : 0};
            if (parallel::nRanks() > 1) parallel::sum(xyz, 3);
            if (bestAll != kBig) points_[k] = Vec3{xyz[0], xyz[1], xyz[2]};
            cells_[k] = faces_[k] >= 0 ? 0 : -1;
        }
        found_.assign(points_.size(), false);
        for (std::size_t k = 0; k < points_.size(); ++k) found_[k] = parallel::sum(faces_[k] >= 0 ? 1LL : 0LL) > 0;
        if (log_) host.log() << "patchProbes " << name_ << ":\n\n";
        openStartFiles();
        return;
    }
    locate(false);
    if (io::foundationDialect()) {
        // OpenFOAM 13 prints no construction lines; a probe outside the mesh
        // is a warning and keeps its column (the value -1e+300).
        for (std::size_t k = 0; k < points_.size(); ++k) {
            if (found_[k]) continue;
            std::ostringstream at;
            at << std::setprecision(6) << "(" << points_[k].x << " " << points_[k].y << " " << points_[k].z << ")";
            host.log() << io::foamWarningHead() << "\n    From function virtual void "
                          "Foam::probes::findElements(const Foam::fvMesh&)\n"
                          "    in file probes/probes.C at line 121\n    Did not find location "
                       << at.str() << " in any cell. Skipping location.\n";
        }
        return;
    }
    if (log_) {
        host.log() << "probes " << name_ << ":\n";
        for (std::size_t k = 0; k < points_.size(); ++k) {
            if (!found_[k]) {
                host.log() << "    probe " << k << " (" << host.num(points_[k].x) << " " << host.num(points_[k].y)
                           << " " << host.num(points_[k].z) << ") is not inside the mesh\n";
            }
        }
        host.log() << "\n";
    }
    openStartFiles();
}

// OpenFOAM v1912/v2412 probes::read ends with prepare(): the file of every
// field that exists then is opened (header written) under the start time,
// whether or not a row is ever written (timeStart after the run, no
// probes). Fields made later by other function objects open at a write.
void Probes::openStartFiles() {
    if (io::foundationDialect()) return;
    for (const auto& f : fields_) {
        if (laterFields_.count(f) || (!scalarField(f) && !vectorField(f))) continue;
        DatFile& file = this->file(f, "", std::string());
        if (!parallel::master()) continue;
        writeEsiHeader(f, file.os());
    }
}

void Probes::writeEsiHeader(const std::string& f, std::ostream& os) {
    if (headerWritten_[f]) return;
    const int P = host_.caseRef().control().writePrecision;
    const int w = P + 7;
    // (probes::writeHeader: left-aligned columns and "# Time" since v2312)
    const bool esiLeft = io::esiSince(2312);
    const std::size_t n = points_.size();
    // Locations at writePrecision as OpenFOAM, but with no more digits
    // than single precision holds (0.52 would print as 0.51999998).
    const int Pl = std::is_same_v<scalar, double> ? P : std::min(P, std::numeric_limits<scalar>::digits10);
    for (std::size_t k = 0; k < n; ++k) {
        os << "# Probe " << k << " (" << fmtG(points_[k].x, Pl) << " " << fmtG(points_[k].y, Pl) << " "
           << fmtG(points_[k].z, Pl) << ")";
        if (!found_[k]) os << "  # Not Found";
        os << "\n";
    }
    if (esiLeft) {
        // v2412: one left-aligned "# Time" line, columns width P+7.
        os << padRight("# Time", w);
        for (std::size_t k = 0; k < n; ++k)
            if (includeOutOfBounds_ || found_[k]) os << " " << padRight(std::to_string(k), w);
        os << "\n";
    } else {
        os << "#" << padLeft("Probe", w - 1);
        for (std::size_t k = 0; k < n; ++k)
            if (includeOutOfBounds_ || found_[k]) os << " " << padLeft(std::to_string(k), w);
        os << "\n#" << padLeft("Time", w - 1) << "\n";
    }
    os.flush();
    headerWritten_[f] = true;
}

void Probes::locate(bool newMesh) {
    if (newMesh && cellPoint_) cellPoint_ = std::make_unique<CellPointInterpolation>(host_.polyMesh());
    cells_ = findCells(host_, points_);
    found_.assign(points_.size(), false);
    for (std::size_t k = 0; k < points_.size(); ++k) found_[k] = cells_[k] != -2;
    for (label& c : cells_) c = std::max<label>(c, -1);
    deviceCells_.assign(cells_);
    weights_.clear();
    if (cellPoint_) {
        for (std::size_t k = 0; k < points_.size(); ++k) {
            weights_.push_back(cells_[k] >= 0 ? cellPoint_->weights(points_[k], cells_[k])
                                              : CellPointInterpolation::Weights{});
        }
    }
}

void Probes::releaseMesh() { deviceCells_ = Array<label>(); }

void Probes::attachMesh() {
    if (!fixedLocations_ && !patch_) {
        io::notices().approximated(dict_.sourceName(), "functions/" + name_ + "/fixedLocations",
                                   "probes: on a refined mesh the points are located again (OpenFOAM v1912 follows "
                                   "the old cells through the mesh map)");
    }
    locate(true);
}

template <class T>
std::vector<T> Probes::sample(const fv::VolField<T>& f) const {
    if (patch_) {
        const std::vector<T> b = f.boundaryToHost();
        std::vector<T> out(points_.size(), T{});
        for (std::size_t k = 0; k < points_.size(); ++k)
            if (faces_[k] >= 0) out[k] = b[static_cast<std::size_t>(faces_[k])];
        return out;
    }
    if (cellPoint_) {
        const std::vector<T> cells = f.internalToHost();
        const std::vector<T> points = cellPoint_->pointValues(cells, f.boundaryToHost());
        std::vector<T> out(points_.size(), T{});
        for (std::size_t k = 0; k < points_.size(); ++k) {
            if (cells_[k] >= 0) out[k] = CellPointInterpolation::interpolate(weights_[k], cells, points);
        }
        return out;
    }
    return gatherToHost<T>(deviceCells_, f.internal().data());
}

std::vector<scalar> Probes::sample(const std::vector<scalar>& cells, const std::vector<scalar>& boundary) const {
    std::vector<scalar> out(points_.size(), scalar(0));
    const std::vector<scalar> points = cellPoint_ ? cellPoint_->pointValues(cells, boundary) : std::vector<scalar>{};
    for (std::size_t k = 0; k < points_.size(); ++k) {
        if (cells_[k] < 0) continue;
        out[k] = cellPoint_ ? CellPointInterpolation::interpolate(weights_[k], cells, points)
                            : cells[static_cast<std::size_t>(cells_[k])];
    }
    return out;
}

void Probes::write() {
    // OpenFOAM probes::movePoints: with fixedLocations the cells holding the
    // points are found again on the moved mesh.
    if (!patch_ && fixedLocations_ && host_.meshMoving() && locatedAt_ != host_.timeIndex()) {
        locate(true);
        locatedAt_ = host_.timeIndex();
    }
    const int P = host_.caseRef().control().writePrecision;
    const int w = P + 7;
    const double vGreat = 1e300;
    // OpenFOAM's probes::write is `if (size() && prepare())`: no probes, no
    // output (beyond the files opened at the start).
    if (points_.empty() && !io::foundationDialect()) return;
    for (const auto& f : fields_) {
        const fv::volScalarField* s = scalarField(f);
        const fv::volVectorField* v = s ? nullptr : vectorField(f);
        if (!s && !v) {
            io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/fields/" + f,
                                  "probes: field " + f + " not found");
            continue;
        }
        const std::size_t n = points_.size();
        // Values of the probes held here, then summed over processors.
        std::vector<scalar> vals(3 * n, scalar(0));
        if (s) {
            const auto x = sample(*s);
            for (std::size_t k = 0; k < n; ++k) vals[3 * k] = cells_[k] >= 0 ? x[k] : scalar(0);
        } else {
            const auto x = sample(*v);
            for (std::size_t k = 0; k < n; ++k) {
                if (cells_[k] < 0) continue;
                vals[3 * k] = x[k].x;
                vals[3 * k + 1] = x[k].y;
                vals[3 * k + 2] = x[k].z;
            }
        }
        if (parallel::nRanks() > 1) parallel::sum(vals.data(), static_cast<int>(vals.size()));
        const int mode = rowMode(f, vals);
        // v2412 opens every probe file under the start time; v1912 opens a
        // field created after the first write under the time it appears.
        // (probes::createProbeFiles, since v2206; left-aligned values since v2312)
        const bool startFiles = io::esiSince(2206);
        const bool esiLeft = io::esiSince(2312);
        DatFile& file = this->file(f, "", laterFields_.count(f) && !startFiles ? host_.timeName() : std::string());
        std::ostream& os = file.os();
        if (!parallel::master()) continue;
        if (io::foundationDialect()) {
            // OpenFOAM 13: every column left-aligned to writePrecision + 7.
            if (!headerWritten_[f]) {
                for (std::size_t k = 0; k < n; ++k) {
                    os << "# Probe " << k << " (" << fmtG(points_[k].x, P) << " " << fmtG(points_[k].y, P) << " "
                       << fmtG(points_[k].z, P) << ")\n";
                }
                os << padRight("# Time", w);
                for (std::size_t k = 0; k < n; ++k) os << " " << padRight(std::to_string(k), w);
                os << "\n";
                headerWritten_[f] = true;
            }
            if (mode == 2) continue;
            os << padRight(fmtG(host_.time(), P), w);
            // A probe outside the mesh: -vGreat (OpenFOAM 13: DBL_MAX/10).
            const double unset13 = -1.7976931348623157e+307;
            for (std::size_t k = 0; k < n; ++k) {
                const auto at = [&](int c) { return fmtG(found_[k] ? double(vals[3 * k + c]) : unset13, P); };
                const std::string txt = s ? at(0) : "(" + at(0) + " " + at(1) + " " + at(2) + ")";
                os << " " << padRight(txt, w);
            }
            os << std::endl;
            continue;
        }
        writeEsiHeader(f, os);
        if (mode == 2) continue;
        if (esiLeft) {
            // probes::writeValues (v2412): setw(P+7) left-aligned, each value
            // written to a string first.
            os << padRight(fmtG(host_.time(), P), w);
            for (std::size_t k = 0; k < n; ++k) {
                if (!includeOutOfBounds_ && !found_[k]) continue;
                if (s) {
                    os << " " << padRight(fmtG(found_[k] ? vals[3 * k] : -vGreat, P), w);
                } else {
                    const double q[3] = {found_[k] ? vals[3 * k] : -vGreat, found_[k] ? vals[3 * k + 1] : -vGreat,
                                         found_[k] ? vals[3 * k + 2] : -vGreat};
                    os << " " << padRight("(" + fmtG(q[0], P) + " " + fmtG(q[1], P) + " " + fmtG(q[2], P) + ")", w);
                }
            }
            os << std::endl;
            continue;
        }
        os << padLeft(fmtG(host_.time(), P), w);  // the time value, as OpenFOAM
        for (std::size_t k = 0; k < n; ++k) {
            if (!includeOutOfBounds_ && !found_[k]) continue;
            if (s) {
                os << " " << padLeft(fmtG(found_[k] ? vals[3 * k] : -vGreat, P), w);
            } else {
                const double q[3] = {found_[k] ? vals[3 * k] : -vGreat, found_[k] ? vals[3 * k + 1] : -vGreat,
                                     found_[k] ? vals[3 * k + 2] : -vGreat};
                os << " " << padLeft("(", w) << fmtG(q[0], P) << " " << fmtG(q[1], P) << " " << fmtG(q[2], P) << ")";
            }
        }
        os << std::endl;
    }
}

// ============================================================== thermoCoupleProbes

namespace {
// OpenFOAM v1912's Stefan-Boltzmann constant, from the rounded constants of
// its etc/controlDict (k 1.38065e-23, h 6.62607e-34, c 2.99792e8).
constexpr double kSigmaV1912 = 5.670408558060824e-08;
}  // namespace

ThermoCoupleProbes::ThermoCoupleProbes(Host& host, std::string name, const io::Dictionary& dict)
    : Probes(host, std::move(name), dict) {
    if (!host.thermo())
        io::refuse("functionObjects", dict.path() + ": thermoCoupleProbes needs a compressible (thermo) solver");
    rho_ = dict.get<double>("rho");
    Cp_ = dict.get<double>("Cp");
    d_ = dict.get<double>("d");
    epsilon_ = dict.get<double>("epsilon");
    radiationField_ = dict.get<std::string>("radiationField");
    // The ODE solver: OpenFOAM's adaptive RKCK45 and rodas23 (the
    // tutorial's) step for step, so the bead follows OpenFOAM's truncation
    // error; any other solver integrates to round-off.
    dict.readIfPresent("solver", ode_.solver);
    ode_.absTol = dict.getOrDefault<double>("absTol", 1e-15);
    ode_.relTol = dict.getOrDefault<double>("relTol", 1e-4);
    ode_.maxSteps = dict.getOrDefault<int>("maxSteps", 10000);
    ode_.safeScale = dict.getOrDefault<double>("safeScale", 0.9);
    ode_.alphaInc = dict.getOrDefault<double>("alphaIncrease", 0.2);
    ode_.alphaDec = dict.getOrDefault<double>("alphaDecrease", 0.25);
    ode_.minScale = dict.getOrDefault<double>("minScale", 0.2);
    ode_.maxScale = dict.getOrDefault<double>("maxScale", 10);
    if (ode_.solver != "RKCK45" && ode_.solver != "rodas23")
        io::notices().approximated(dict, "solver",
                                   "ODE solver " + ode_.solver +
                                       ": the bead equation is integrated to round-off (RKCK45 and rodas23 follow "
                                       "OpenFOAM step for step)");
    io::notices().ignored(dict, "Tinit", "the bead starts at the fluid temperature (OpenFOAM v1912 ignores Tinit)");
    lastTime_ = host.startTime();
    // Restart: the bead temperatures stored at the start time, else the
    // fluid temperature at the probes.
    const std::string props =
        host.caseRef().dataDir() + "/" + host.startTimeName() + "/uniform/functionObjects/functionObjectProperties";
    if (std::filesystem::exists(props)) {
        const io::Dictionary all = io::readDictionary(props);
        if (const io::Dictionary* d = all.findDict(name_)) {
            if (const io::Dictionary* t = d->findDict("thermoCoupleProbes")) {
                std::vector<double> v = t->get<std::vector<double>>("Tc");
                if (v.size() == points_.size()) Tc_ = std::move(v);
            }
        }
    }
    if (Tc_.empty()) {
        const auto T = sample(host.thermo()->T());
        Tc_.assign(T.begin(), T.end());
        syncTc();
    }
}

// Decomposed runs: each bead is integrated by the processor holding its
// probe; every processor then keeps all bead temperatures (OpenFOAM v1912
// stores the whole list in each processor's functionObjectProperties).
void ThermoCoupleProbes::syncTc() {
    if (parallel::nRanks() <= 1) return;
    std::vector<double> mine(Tc_.size(), 0.0);
    for (std::size_t k = 0; k < Tc_.size(); ++k)
        if (cells_[k] >= 0) mine[k] = Tc_[k];
    const std::vector<double> all = parallel::allGathervOf(mine);
    for (std::size_t k = 0; k < Tc_.size(); ++k) {
        double v = 0;
        for (std::size_t r = 0; r * Tc_.size() + k < all.size(); ++r) v += all[r * Tc_.size() + k];
        Tc_[k] = v;
    }
}

// OpenFOAM's ODESolver::solve(xStart, xEnd, y, dxTry) driving
// adaptiveSolver with RKCK45 or rodas23 (whose Jacobian, as
// thermoCoupleProbes::jacobian gives it, is dfdy = 0 and "dfdx" = f).
void ThermoCoupleProbes::solveOde(const std::function<void(const std::vector<double>&, std::vector<double>&)>& f,
                                  double xStart, double xEnd, double dxTry, std::vector<double>& y) const {
    const std::size_t n = y.size();
    const bool rodas = ode_.solver == "rodas23";
    std::vector<double> dydx0(n), yTemp(n), k1(n), k2(n), k3(n), k4(n), k5(n), k6(n), err(n), tmp(n);
    const auto normalizeError = [&](const std::vector<double>& y0, const std::vector<double>& y1) {
        double maxErr = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const double tol = ode_.absTol + ode_.relTol * std::max(std::abs(y0[i]), std::abs(y1[i]));
            maxErr = std::max(maxErr, std::abs(err[i]) / tol);
        }
        return maxErr;
    };
    // One trial step from (x0, y0) of size dx into y1; returns the error.
    const auto step = [&](const std::vector<double>& y0, double dx, std::vector<double>& y1) {
        if (rodas) {
            const double gamma = 0.5, aii = 1.0 / (gamma * dx);
            std::vector<double>& dfdx = k4;
            f(y0, dfdx);
            for (std::size_t i = 0; i < n; ++i) k1[i] = (dydx0[i] + dx * 0.5 * dfdx[i]) / aii;
            for (std::size_t i = 0; i < n; ++i) k2[i] = (dydx0[i] + dx * 1.5 * dfdx[i] + 4.0 * k1[i] / dx) / aii;
            std::vector<double>& dy = k5;
            for (std::size_t i = 0; i < n; ++i) {
                dy[i] = 2.0 * k1[i];
                y1[i] = y0[i] + dy[i];
            }
            f(y1, tmp);
            for (std::size_t i = 0; i < n; ++i) k3[i] = (tmp[i] + (1.0 * k1[i] + -1.0 * k2[i]) / dx) / aii;
            for (std::size_t i = 0; i < n; ++i) {
                dy[i] += k3[i];
                y1[i] = y0[i] + dy[i];
            }
            f(y1, tmp);
            for (std::size_t i = 0; i < n; ++i)
                err[i] = (tmp[i] + (1.0 * k1[i] + -1.0 * k2[i] + (-8.0 / 3.0) * k3[i]) / dx) / aii;
            for (std::size_t i = 0; i < n; ++i) y1[i] = y0[i] + dy[i] + err[i];
            return normalizeError(y0, y1);
        }
        const double a21 = 1.0 / 5.0, a31 = 3.0 / 40.0, a32 = 9.0 / 40.0, a41 = 3.0 / 10.0, a42 = -9.0 / 10.0,
                     a43 = 6.0 / 5.0, a51 = -11.0 / 54.0, a52 = 5.0 / 2.0, a53 = -70.0 / 27.0, a54 = 35.0 / 27.0,
                     a61 = 1631.0 / 55296.0, a62 = 175.0 / 512.0, a63 = 575.0 / 13824.0, a64 = 44275.0 / 110592.0,
                     a65 = 253.0 / 4096.0, b1 = 37.0 / 378.0, b3 = 250.0 / 621.0, b4 = 125.0 / 594.0,
                     b6 = 512.0 / 1771.0, e1 = b1 - 2825.0 / 27648.0, e3 = b3 - 18575.0 / 48384.0,
                     e4 = b4 - 13525.0 / 55296.0, e5 = -277.00 / 14336.0, e6 = b6 - 0.25;
        for (std::size_t i = 0; i < n; ++i) yTemp[i] = y0[i] + a21 * dx * dydx0[i];
        f(yTemp, k2);
        for (std::size_t i = 0; i < n; ++i) yTemp[i] = y0[i] + dx * (a31 * dydx0[i] + a32 * k2[i]);
        f(yTemp, k3);
        for (std::size_t i = 0; i < n; ++i) yTemp[i] = y0[i] + dx * (a41 * dydx0[i] + a42 * k2[i] + a43 * k3[i]);
        f(yTemp, k4);
        for (std::size_t i = 0; i < n; ++i)
            yTemp[i] = y0[i] + dx * (a51 * dydx0[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i]);
        f(yTemp, k5);
        for (std::size_t i = 0; i < n; ++i)
            yTemp[i] = y0[i] + dx * (a61 * dydx0[i] + a62 * k2[i] + a63 * k3[i] + a64 * k4[i] + a65 * k5[i]);
        f(yTemp, k6);
        for (std::size_t i = 0; i < n; ++i) y1[i] = y0[i] + dx * (b1 * dydx0[i] + b3 * k3[i] + b4 * k4[i] + b6 * k6[i]);
        for (std::size_t i = 0; i < n; ++i)
            err[i] = dx * (e1 * dydx0[i] + e3 * k3[i] + e4 * k4[i] + e5 * k5[i] + e6 * k6[i]);
        return normalizeError(y0, y1);
    };
    // adaptiveSolver::solve(x, y, dxTry)
    std::vector<double> y1(n);
    const auto adaptive = [&](double& x, double& dxT) {
        double dx = dxT, e = 0;
        f(y, dydx0);
        do {
            e = step(y, dx, y1);
            if (e > 1) {
                const double scale = std::max(ode_.safeScale * std::pow(e, -ode_.alphaDec), ode_.minScale);
                dx *= scale;
                if (dx < 1e-300) throw std::runtime_error("function object " + name_ + ": ODE stepsize underflow");
            }
        } while (e > 1);
        x += dx;
        y = y1;
        if (e > std::pow(ode_.maxScale / ode_.safeScale, -1.0 / ode_.alphaInc)) {
            const double scale = ode_.safeScale * std::pow(e, -ode_.alphaInc);
            dxT = std::min(std::max(scale, ode_.minScale), ode_.maxScale) * dx;
        } else {
            dxT = ode_.safeScale * ode_.maxScale * dx;
        }
    };
    double x = xStart, stepTry = dxTry;
    for (int nStep = 0; nStep < ode_.maxSteps; ++nStep) {
        if ((x + stepTry - xEnd) * (x + stepTry - xStart) > 0) stepTry = xEnd - x;
        adaptive(x, stepTry);
        if ((x - xEnd) * (xEnd - xStart) >= 0) return;
    }
    throw std::runtime_error("function object " + name_ + ": ODE integration steps greater than maximum " +
                             std::to_string(ode_.maxSteps));
}

void ThermoCoupleProbes::advance() {
    // One time step of bead heating per step in which the object runs, as
    // OpenFOAM v1912: steps where it neither executes nor writes are skipped.
    const double t = host_.time(), dt = host_.deltaT();
    if (!(t > lastTime_) || !(dt > 0)) return;
    lastTime_ = t;
    const thermo::FluidThermo& th = *host_.thermo();
    const fv::volScalarField* G = scalarField(radiationField_);
    if (!G)
        throw std::runtime_error("function object " + name_ + ": radiation field " + radiationField_ + " not found");
    const fv::volScalarField* rhoF = host_.rho();
    if (!rhoF) throw std::runtime_error("function object " + name_ + ": no density field");
    const auto Tf = sample(th.T()), mu = sample(th.mu()), g = sample(*G), rho = sample(*rhoF);
    const auto U = sample(host_.U());
    // kappa = Cp alpha and Cp sampled like the other fields (cell value, or
    // cellPoint from cell and boundary values), as OpenFOAM v1912 samples
    // thermo.kappa() and thermo.Cp().
    Array<scalar> CpC, CpB;
    th.Cp(CpC, CpB);
    const std::vector<scalar> cpCells = CpC.toHost(), cpBnd = CpB.toHost();
    const std::vector<scalar> aCells = th.alpha().internalToHost(), aBnd = th.alpha().boundaryToHost();
    std::vector<scalar> kCells(cpCells.size()), kBnd(cpBnd.size());
    for (std::size_t i = 0; i < kCells.size(); ++i) kCells[i] = cpCells[i] * aCells[i];
    for (std::size_t i = 0; i < kBnd.size(); ++i) kBnd[i] = cpBnd[i] * aBnd[i];
    const std::vector<scalar> Cp = sample(cpCells, cpBnd), kap = sample(kCells, kBnd);
    // OpenFOAM's thermoCoupleProbes::derivatives, operation for operation.
    const std::size_t n = Tc_.size();
    std::vector<double> htc(n, 0.0);
    for (std::size_t k = 0; k < n; ++k) {
        if (cells_[k] < 0) continue;
        const double magU = std::sqrt(double(U[k].x) * U[k].x + double(U[k].y) * U[k].y + double(U[k].z) * U[k].z);
        const double Re = double(rho[k]) * magU * d_ / double(mu[k]);
        const double Pr = std::max(1e-150, double(Cp[k]) * double(mu[k]) / double(kap[k]));
        const double Nu = 2.0 + (0.4 * std::sqrt(Re) + 0.06 * std::pow(Re, 2.0 / 3.0)) * std::pow(Pr, 0.4);
        htc[k] = Nu * double(kap[k]) / d_;
    }
    const double pi = 3.14159265358979323846;
    const double area = 4 * pi * ((0.5 * d_) * (0.5 * d_));
    const double volume = (4.0 / 3.0) * pi * ((0.5 * d_) * (0.5 * d_) * (0.5 * d_));
    const auto rates = [&](const std::vector<double>& y, std::vector<double>& dydx) {
        for (std::size_t k = 0; k < n; ++k) {
            if (cells_[k] < 0) {
                dydx[k] = 0;
                continue;
            }
            const double y2 = y[k] * y[k];
            dydx[k] = (epsilon_ * (double(g[k]) / 4 - kSigmaV1912 * (y2 * y2)) * area +
                       htc[k] * (double(Tf[k]) - y[k]) * area) /
                      (rho_ * Cp_ * volume);
        }
    };
    if (ode_.solver == "RKCK45" || ode_.solver == "rodas23") {
        // ODESolver::solve(xStart, xEnd, y, dxTry) with dxTry = deltaT.
        solveOde(rates, t, t + dt, dt, Tc_);
    } else {
        for (std::size_t k = 0; k < n; ++k) {
            if (cells_[k] < 0) continue;
            std::vector<double> yk(n, 0.0), dk(n, 0.0);
            const auto rate = [&](double Tc) {
                yk[k] = Tc;
                rates(yk, dk);
                return dk[k];
            };
            // Adaptive Cash-Karp Runge-Kutta to a tight tolerance.
            double y = Tc_[k], x = 0, step = dt;
            while (x < dt) {
                step = std::min(step, dt - x);
                const double k1 = rate(y);
                const double k2 = rate(y + step * (0.2 * k1));
                const double k3 = rate(y + step * (3.0 / 40 * k1 + 9.0 / 40 * k2));
                const double k4 = rate(y + step * (0.3 * k1 - 0.9 * k2 + 1.2 * k3));
                const double k5 = rate(y + step * (-11.0 / 54 * k1 + 2.5 * k2 - 70.0 / 27 * k3 + 35.0 / 27 * k4));
                const double k6 = rate(y + step * (1631.0 / 55296 * k1 + 175.0 / 512 * k2 + 575.0 / 13824 * k3 +
                                                   44275.0 / 110592 * k4 + 253.0 / 4096 * k5));
                const double y5 =
                    y + step * (37.0 / 378 * k1 + 250.0 / 621 * k3 + 125.0 / 594 * k4 + 512.0 / 1771 * k6);
                const double y4 = y + step * (2825.0 / 27648 * k1 + 18575.0 / 48384 * k3 + 13525.0 / 55296 * k4 +
                                              277.0 / 14336 * k5 + 0.25 * k6);
                const double err = std::abs(y5 - y4) / (1e-14 + 1e-13 * std::abs(y));
                if (err <= 1 || step < 1e-14 * dt) {
                    y = y5;
                    x += step;
                    step *= err > 0 ? std::min(4.0, 0.9 * std::pow(err, -0.2)) : 4.0;
                } else {
                    step *= std::max(0.1, 0.9 * std::pow(err, -0.25));
                }
            }
            Tc_[k] = y;
        }
    }
    syncTc();
}

int ThermoCoupleProbes::rowMode(const std::string& field, std::vector<scalar>& vals) const {
    if (field != "T") return 2;
    for (std::size_t k = 0; k < Tc_.size(); ++k) vals[3 * k] = static_cast<scalar>(Tc_[k]);
    return 1;
}

// The bead temperatures for a restart, where OpenFOAM keeps them (its
// state dictionary, set at each write; values at writePrecision).
std::string ThermoCoupleProbes::stateEntry() const {
    std::string s =
        name_ + "\n{\n    thermoCoupleProbes\n    {\n        Tc              " + std::to_string(Tc_.size()) + " (";
    for (double v : Tc_) s += " " + host_.num(v);
    return s + " );\n    }\n}\n";
}

// ============================================================== surfaceFieldValue

namespace {

// The flux (where the host has one) or another registered surface field.
const fv::surfaceScalarField* namedSurfaceField(const Host& host, const std::string& field) {
    if (host.hasPhi() && field == host.phi().name()) return &host.phi();
    return host.context().registry().surfaceScalar(field);
}

}  // namespace

namespace {
const std::vector<std::string>& surfaceOperations() {
    static const std::vector<std::string> ops = {"none",
                                                 "sum",
                                                 "sumMag",
                                                 "average",
                                                 "areaAverage",
                                                 "areaIntegrate",
                                                 "min",
                                                 "max",
                                                 "CoV",
                                                 "weightedSum",
                                                 "weightedAverage",
                                                 "weightedAreaAverage",
                                                 "weightedAreaIntegrate",
                                                 "areaNormalAverage",
                                                 "areaNormalIntegrate",
                                                 "uniformity",
                                                 "weightedUniformity",
                                                 "sumDirection",
                                                 "sumDirectionBalance"};
    return ops;
}
}  // namespace

SurfaceFieldValue::SurfaceFieldValue(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string file = dict.sourceName();
    const std::string scope = "functions/" + name_;
    // OpenFOAM Foundation names the region directly: `patch <name>`
    // (or faceZone <name>) without regionType.
    std::string regionType, foundationRegion;
    if (!dict.readIfPresent("regionType", regionType)) {
        for (const char* k : {"patch", "faceZone"})
            if (dict.found(k) && io::foundationDialect()) {
                regionType = k;
                if (regionType == "faceZone" && dict.isDict(k)) {
                    // OpenFOAM 13 generatedFaceZone: a zone generator
                    // (box, patch, ...) in place of a zone name.
                    // Its faces keep the generator's flips (OpenFOAM 13
                    // generatedZoneSet).
                    const io::Dictionary& zd = dict.subDict(k);
                    io::MeshExtras extras = host.caseRef().meshExtras();
                    std::string type;
                    std::vector<label> faces =
                        utilities::generateFaceZone(host.polyMesh(), extras, zd, host.caseRef().dir(), type);
                    const std::size_t n = faces.size();
                    generatedZone_ =
                        std::make_unique<io::Zone>(io::Zone{zd.getOrDefault<std::string>("name", k), "faceZone",
                                                            std::move(faces), std::vector<bool>(n, false), true});
                    foundationRegion = generatedZone_->name;
                } else {
                    foundationRegion = dict.get<std::string>(k);
                }
            }
        if (regionType.empty()) regionType = dict.get<std::string>("regionType");
    }
    operation_ = dict.get<std::string>("operation");
    fields_ = dict.get<std::vector<std::string>>("fields");
    if (regionType != "patch" && regionType != "faceZone" && regionType != "sampledSurface" &&
        regionType != "functionObjectSurface") {
        io::notices().ignored(file, scope,
                              "surfaceFieldValue regionType " + regionType +
                                  " is not implemented (patch, faceZone, sampledSurface and functionObjectSurface "
                                  "are) and is not run");
        disabled_ = true;
        for (const io::Entry* e : dict.entries()) e->markUsed();
        return;
    }
    std::vector<std::string> ops = surfaceOperations();
    // OpenFOAM 13: the sum with the faceZone orientation (flipMap) signs.
    if (io::foundationDialect()) ops.insert(ops.end(), {"orientedSum", "UI"});
    if (std::find(ops.begin(), ops.end(), operation_) == ops.end()) {
        std::string list;
        for (const auto& o : ops) list += (list.empty() ? "" : ", ") + o;
        io::notices().ignored(
            file, scope + "/operation",
            "surfaceFieldValue operation " + operation_ + " is not implemented (" + list + ") and is not run");
        disabled_ = true;
        for (const io::Entry* e : dict.entries()) e->markUsed();
        return;
    }
    // v2412 may give `names` (words or regexes) instead of, or with, `name`:
    // the region is named by `name`, else by the first literal of `names`.
    const auto isRegex = [](const std::string& n) { return n.find_first_of(".*+?[](){}|^$\\") != std::string::npos; };
    std::vector<std::string> names;
    std::string regionName = foundationRegion;
    if (regionName.empty()) {
        if (dict.found("names")) {
            names = dict.get<std::vector<std::string>>("names");
            for (const std::string& n : names)
                if (!isRegex(n)) {
                    regionName = n;
                    break;
                }
        }
        if (dict.found("name") || regionName.empty()) regionName = dict.get<std::string>("name");
    }
    if (names.empty()) names = {regionName};
    if (regionType == "patch") {
        // The patches matching any of the names, in patch order.
        std::vector<label> sel;
        const auto& allPatches = host.context().patches();
        for (label pi = 0; pi < static_cast<label>(allPatches.size()); ++pi)
            for (const std::string& n : names)
                if (allPatches[static_cast<std::size_t>(pi)].name == n ||
                    (isRegex(n) && std::regex_match(allPatches[static_cast<std::size_t>(pi)].name, std::regex(n)))) {
                    sel.push_back(pi);
                    break;
                }
        if (sel.empty()) sel = selectPatches({regionName});  // its error message
        patches_ = sel;
        patch_ = sel.front();
        region_ = "patch " +
                  (patches_.size() > 1 ? regionName : host.context().patches()[static_cast<std::size_t>(patch_)].name);
        of13_ = !foundationRegion.empty();
        if (of13_) {
            static const std::vector<std::string> ops13 = {
                "sum", "sumMag", "orientedSum", "average",           "areaAverage",
                "areaIntegrate", "min", "max",  "CoV",     "UI", "areaNormalAverage", "areaNormalIntegrate"};
            if (std::find(ops13.begin(), ops13.end(), operation_) == ops13.end())
                io::refuse("surfaceFieldValue", "OpenFOAM 13 operation " + operation_ +
                                                    " (sum, sumMag, orientedSum, average, areaAverage, areaIntegrate, "
                                                    "min, max, CoV, UI, areaNormalAverage and "
                                                    "areaNormalIntegrate are supported)");
            // (weightField/weightFields: the product, applied below)
            if (dict.found("scaleFactor")) io::refuse("surfaceFieldValue", "OpenFOAM 13 scaleFactor");
        }
    } else {
        region_ = regionType + " " + regionName;
    }
    // v1912 reads weightField for every operation; the weighted ones and
    // uniformity use it. OpenFOAM 13 has no weighted operations: the
    // product of weightFields (or the one weightField) weights sum, sumMag,
    // orientedSum, average, areaAverage, areaIntegrate and the areaNormal
    // operations.
    if (io::foundationDialect() && (dict.found("weightFields") || dict.found("weightField"))) {
        if (dict.found("weightFields"))
            foundationWeights_ = dict.get<std::vector<std::string>>("weightFields");
        else
            foundationWeights_ = {dict.get<std::string>("weightField")};
    } else if (operation_.rfind("weighted", 0) == 0 && io::esiSince(2012) && dict.found("weightFields")) {
        // v2412 (since v2012): weightFields, the product of the scalar
        // fields and at most one vector field ("none" entries dropped),
        // in place of weightField.
        if (const io::Entry* e = dict.findEntry("weightField")) e->markUsed();
        for (const std::string& n : dict.get<std::vector<std::string>>("weightFields")) {
            weightHeader2412_ += (weightHeader2412_.empty() ? "" : ",") + n;  // file header: the list as given
            if (n != "none") weightFields2412_.push_back(n);
        }
        if (weightFields2412_.size() == 1) {
            weightField_ = weightFields2412_[0];
            weightFields2412_.clear();
        }
    } else if (operation_.rfind("weighted", 0) == 0) {
        weightField_ = dict.get<std::string>("weightField");
    } else if (const io::Entry* e = dict.findEntry("weightField")) {
        e->markUsed();
        if (operation_ == "uniformity") weightField_ = dict.get<std::string>("weightField");
        if (weightField_ == "none") weightField_.clear();
    }
    scaleFactor_ = dict.getOrDefault<double>("scaleFactor", 1.0);
    // writeTotalArea: an OpenFOAM 2.x keyword that v1912, v2412 and
    // OpenFOAM 13 all ignore (the oscillatingBox tutorials still set it).
    if (const io::Entry* e = dict.findEntry("writeTotalArea")) e->markUsed();
    if (dict.getOrDefault<bool>("writeFields", false)) {
        io::notices().ignored(file, scope + "/writeFields", "surfaceFieldValue does not write surface files");
        io::notices().ignored(dict, "surfaceFormat", "surfaceFieldValue does not write surface files");
    } else {
        dict.findEntry("surfaceFormat");  // only used with writeFields true
        if (const io::Entry* fo = dict.findEntry("formatOptions")) {
            // (the surface writer's options, read with writeFields true only)
            std::function<void(const io::Entry&)> mark = [&](const io::Entry& x) {
                x.markUsed();
                if (x.isDict())
                    for (const io::Entry* y : x.dict().entries()) mark(*y);
            };
            mark(*fo);
        }
    }

    const fv::FvContext& ctx = host.context();
    const MeshGeometry& geo = ctx.mesh().hostGeometry();
    std::vector<label> faces;
    if (regionType == "functionObjectSurface") {
        // A surface kept by a surfaces function object (store true), named
        // <function object>.<surface>; the cell value on each face.
        const auto it = host.functionObjectSurfaces.find(regionName);
        if (it == host.functionObjectSurfaces.end()) {
            io::notices().ignored(
                file, scope + "/name",
                "surfaceFieldValue: no stored surface " + regionName +
                    " (a surfaces function object before this one, with store true, keeps it; "
                    "plane, cuttingPlane, triSurfaceMesh and distanceSurface surfaces can be kept) and it is not run");
            disabled_ = true;
            for (const io::Entry* e : dict.entries()) e->markUsed();
            return;
        }
        sampled_ = true;
        const Host::StoredSurface& st = it->second;
        cutCells_ = st.cells;
        for (const Vec3& Sf : st.Sf) {
            magSf_.push_back(static_cast<double>(mag(Sf)));
            Sf_.insert(Sf_.end(), {Sf.x, Sf.y, Sf.z});
            area_ += magSf_.back();
        }
        nFaces_ = st.nFaces;
        area_ = parallel::sum(static_cast<scalar>(area_));
        if (log_) {
            host.log() << "surfaceFieldValue " << name_ << ":\n    operation     = " << operation_ << "\n";
            if (!weightField_.empty()) host.log() << "    weight field  = " << weightField_ << "\n";
            host.log() << "\n\n";
        }
        return;
    }
    if (regionType == "sampledSurface") {
        // A cuttingPlane cut as the surfaces function object cuts it, with
        // the cell value on each triangle (interpolate false).
        sampled_ = true;
        const io::Dictionary& sd = dict.subDict("sampledSurfaceDict");
        const std::string st = sd.get<std::string>("type");
        const std::string planeType =
            st == "cuttingPlane" ? sd.getOrDefault<std::string>("planeType", "pointAndNormal") : "";
        if (st != "cuttingPlane" || planeType != "pointAndNormal") {
            io::notices().ignored(file, scope + "/sampledSurfaceDict",
                                  "surfaceFieldValue: sampled surface " + st +
                                      (planeType.empty() ? "" : " " + planeType) +
                                      " is not implemented (cuttingPlane pointAndNormal is) and is not run");
            disabled_ = true;
            for (const io::Entry* e : dict.entries()) e->markUsed();
            for (const io::Entry* e : sd.entries()) e->markUsed();
            return;
        }
        if (sd.getOrDefault<bool>("interpolate", false)) {
            io::notices().approximated(file, scope + "/sampledSurfaceDict/interpolate",
                                       "surfaceFieldValue: sampled surfaces use the cell value of each face "
                                       "(interpolate true is not implemented)");
        }
        std::string method = "point";
        if (io::esiSince(2012)) {
            // Since v2012 (isoSurfaceParams): isoMethod (isoAlgorithm) topo by default.
            method = "topo";
            for (const char* k : {"isoMethod", "isoAlgorithm"})
                if (sd.found(k)) method = sd.get<std::string>(k);
            if (method != "topo" && method != "default" && method != "point") {
                io::notices().approximated(
                    file, scope + "/sampledSurfaceDict/isoMethod",
                    "surfaceFieldValue: cuttingPlane isoMethod " + method + " is cut with the point algorithm");
            }
        }
        if (method == "topo" || method == "default") {
            const io::Dictionary& pn =
                sd.found("planeType") || sd.findDict("pointAndNormalDict") ? sd.subDict("pointAndNormalDict") : sd;
            Vec3 n = planeNormal(pn);
            n = n / mag(n);
            const TopoIsoSurface t = topoCuttingPlane(host.polyMesh(), cutGeometry(host), sd, planePoint(pn), n);
            for (std::size_t k = 0; k + 1 < t.offsets.size(); ++k) {
                std::vector<Vec3> fp;
                for (label q = t.offsets[k]; q < t.offsets[k + 1]; ++q)
                    fp.push_back(t.points[static_cast<std::size_t>(t.conn[static_cast<std::size_t>(q)])]);
                const Vec3 Sf = foamFaceAreaNormal(fp);
                magSf_.push_back(static_cast<double>(mag(Sf)));
                Sf_.insert(Sf_.end(), {Sf.x, Sf.y, Sf.z});
                area_ += magSf_.back();
                cutCells_.push_back(t.cells[k]);
            }
            sd.findEntry("triangulate");
            nFaces_ = static_cast<long long>(cutCells_.size());
            if (log_)
                host.log() << "surfaceFieldValue " << name_ << ":\n    operation     = " << operation_ << "\n\n\n";
            return;
        }
        const bool regularise = sd.getOrDefault<bool>("regularise", true);
        if (regularise && parallel::nRanks() > 1) {
            io::notices().approximated(file, scope + "/sampledSurfaceDict/regularise",
                                       "surfaceFieldValue: cuttingPlane regularisation does not snap points on "
                                       "processor boundaries, nor across them");
        }
        for (const char* k : {"bounds", "zone", "zones", "triangulate"}) {
            io::notices().ignored(sd, k, "surfaceFieldValue: cuttingPlane uses the whole mesh, untrimmed");
        }
        const io::Dictionary& pn =
            sd.found("planeType") || sd.findDict("pointAndNormalDict") ? sd.subDict("pointAndNormalDict") : sd;
        Vec3 n = planeNormal(pn);
        n = n / mag(n);
        const PolyMesh& pm = host.polyMesh();
        const TetCut cut = tetCut(pm, cutGeometry(host), planePoint(pn), n, regularise,
                                  sd.getOrDefault<double>("mergeTol", 1e-6));
        for (std::size_t t = 0; t < cut.triangles.size(); ++t) {
            const auto& tri = cut.triangles[t];
            const Vec3 a = cut.points[static_cast<std::size_t>(tri[0])],
                       b = cut.points[static_cast<std::size_t>(tri[1])],
                       c = cut.points[static_cast<std::size_t>(tri[2])];
            Vec3 Sf = cross(b - a, c - a) * scalar(0.5);
            if (dot(Sf, n) < 0) Sf = -Sf;
            magSf_.push_back(static_cast<double>(mag(Sf)));
            Sf_.insert(Sf_.end(), {Sf.x, Sf.y, Sf.z});
            area_ += magSf_.back();
            cutCells_.push_back(cut.cells[t]);
        }
        nFaces_ = parallel::sum(static_cast<long long>(cutCells_.size()));
        area_ = parallel::sum(static_cast<scalar>(area_));
        if (log_) host.log() << "surfaceFieldValue " << name_ << ":\n    operation     = " << operation_ << "\n\n\n";
        return;
    }
    if (patch_ < 0) {
        // faceZone: PolyMesh face labels, as FvMesh faces (boundary faces of
        // a processor shift by its coupled faces), flipped where flipMap.
        const io::Zone* zone = generatedZone_.get();
        for (const auto& z : host.caseRef().meshExtras().faceZones) {
            if (!zone && z.name == regionName) zone = &z;
        }
        if (!zone) throw std::runtime_error(dict.path() + ": cannot find faceZone " + regionName);
        const ZoneFaces zf = zoneFvFaces(host, *zone, file, scope, "surfaceFieldValue");
        for (std::size_t k = 0; k < zf.faces.size(); ++k) {
            const label fv = zf.faces[k];
            zoneFaces_.push_back(fv);
            zoneSign_.push_back(zf.signs[k]);
            const auto Sf = geo.faceAreas[static_cast<std::size_t>(fv)];
            magSf_.push_back(mag(Sf));
            Sf_.insert(Sf_.end(), {Sf.x, Sf.y, Sf.z});
            area_ += magSf_.back();
        }
        nFaces_ = parallel::sum(static_cast<long long>(zoneFaces_.size()));
        area_ = parallel::sum(static_cast<scalar>(area_));
        // Volume fields: their boundary values on boundary faces of the
        // zone (not flipped: boundary faces point outwards); OpenFOAM v1912
        // stops on internal faces.
        // v2412 takes the mean of the two cells' values there instead.
        bool internalFace = false;
        for (label f : zoneFaces_) internalFace = internalFace || f < ctx.nInternalFaces();
        if (io::v2412Dialect()) internalFace = false;
        for (const auto& f : fields_) {
            if (!namedSurfaceField(host, f) && !host.findSurfaceField(f) && internalFace) {
                throw std::runtime_error(dict.path() + ": faceZone values of " + f +
                                         " on internal faces (volume fields have no values there; OpenFOAM v1912 "
                                         "stops too): use the flux " +
                                         host.phi().name());
            }
        }
        if (log_) host.log() << "surfaceFieldValue " << name_ << ":\n    operation     = " << operation_ << "\n\n\n";
        return;
    }
    setPatchFaces();
    if (of13_) {
        // OpenFOAM 13 reports the selection when it reads the dictionary.
        host.log() << "surfaceFieldValue " << name_ << " read:\n    number of faces = " << nFaces_ << "\n";
        if (nFaces_) host.log() << "    area = " << host.num(area_) << "\n";
        host.log() << "    operation = " << operation_ << "\n\n";
        return;
    }
    if (log_) {
        host.log() << "surfaceFieldValue " << name_ << ":\n    operation     = " << operation_ << "\n";
        if (!weightField_.empty()) host.log() << "    weight field  = " << weightField_ << "\n";
        host.log() << "\n\n";
    }
}

void SurfaceFieldValue::setPatchFaces() {
    const fv::FvContext& ctx = host_.context();
    const MeshGeometry& geo = ctx.mesh().hostGeometry();
    std::vector<label> faces, surfaceFaces;
    magSf_.clear();
    Sf_.clear();
    area_ = 0;
    for (label pi : patches_) {
        const auto& p = ctx.patches()[static_cast<std::size_t>(pi)];
        if (p.type == "empty") continue;
        // Surface fields (phi, alphaPhi0.water, ...) of a coupled patch hold
        // their values on the coupled internal faces; the patch's boundary
        // faces are inactive copies.
        const bool coupled = ctx.coupledPatch(pi);
        for (label f = 0; f < p.size; ++f) {
            const auto Sf = geo.faceAreas[static_cast<std::size_t>(p.start + f)];
            magSf_.push_back(mag(Sf));
            Sf_.insert(Sf_.end(), {Sf.x, Sf.y, Sf.z});
            faces.push_back(p.start - ctx.nInternalFaces() + f);
            surfaceFaces.push_back(coupled ? ctx.mesh().coupledFace(pi, f) : p.start + f);
            area_ += magSf_.back();
        }
    }
    deviceFaces_.assign(faces);
    deviceSurfaceFaces_.assign(surfaceFaces);
    nFaces_ = parallel::sum(static_cast<long long>(faces.size()));
    area_ = parallel::sum(static_cast<scalar>(area_));
}

void SurfaceFieldValue::releaseMesh() {
    deviceFaces_ = Array<label>();
    deviceSurfaceFaces_ = Array<label>();
}

void SurfaceFieldValue::attachMesh() {
    if (disabled_) return;
    setPatchFaces();
    headerWritten_ = false;
}

std::vector<double> SurfaceFieldValue::patchValues(const std::string& field, int& nComponents) const {
    std::vector<double> out;
    const label nInt = host_.context().nInternalFaces();
    if (sampled_) {
        nComponents = 0;
        if (const fv::volScalarField* sf = scalarField(field)) {
            nComponents = 1;
            const std::vector<scalar> x = sf->internalToHost();
            for (label c : cutCells_) out.push_back(static_cast<double>(x[static_cast<std::size_t>(c)]));
        } else if (const fv::volVectorField* vf = vectorField(field)) {
            nComponents = 3;
            const std::vector<Vec3> x = vf->internalToHost();
            for (label c : cutCells_) {
                const Vec3& v = x[static_cast<std::size_t>(c)];
                out.insert(out.end(), {v.x, v.y, v.z});
            }
        }
        return out;
    }
    if (patch_ < 0) {
        // faceZone: the flux (or another registered surface field, such as
        // rhoPhi), signed by flipMap; volume fields on boundary faces
        // (checked at construction), unsigned.
        const fv::surfaceScalarField* sfield = namedSurfaceField(host_, field);
        nComponents = sfield ? 1 : 0;
        if (nComponents == 0) {
            // Internal faces (v2412 only, see the constructor): the mean
            // of the owner and neighbour cell values, 0.5*(own + nei).
            const PolyMesh& pm = host_.polyMesh();
            auto cells = [&](label f) {
                return std::make_pair(static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(f)]),
                                      static_cast<std::size_t>(pm.neighbour[static_cast<std::size_t>(f)]));
            };
            if (const fv::volScalarField* s = scalarField(field)) {
                nComponents = 1;
                const std::vector<scalar> b = s->boundary().toHost();
                std::vector<scalar> c;
                for (label f : zoneFaces_) {
                    if (f >= nInt) {
                        out.push_back(static_cast<double>(b[static_cast<std::size_t>(f - nInt)]));
                        continue;
                    }
                    if (c.empty()) c = s->internalToHost();
                    const auto [o, n] = cells(f);
                    out.push_back(static_cast<double>(scalar(0.5) * (c[o] + c[n])));
                }
            } else if (const fv::volVectorField* v = vectorField(field)) {
                nComponents = 3;
                const std::vector<Vec3> b = v->boundary().toHost();
                std::vector<Vec3> c;
                for (label f : zoneFaces_) {
                    Vec3 x;
                    if (f >= nInt) {
                        x = b[static_cast<std::size_t>(f - nInt)];
                    } else {
                        if (c.empty()) c = v->internalToHost();
                        const auto [o, n] = cells(f);
                        x = (c[o] + c[n]) * scalar(0.5);
                    }
                    out.insert(out.end(), {x.x, x.y, x.z});
                }
            }
            return out;
        }
        // OpenFOAM 13 signs them only in orientedSum (and the face areas).
        const bool sign = !io::foundationDialect();
        const std::vector<scalar> phi = sfield->values().toHost();
        for (std::size_t k = 0; k < zoneFaces_.size(); ++k) {
            const double x = phi[static_cast<std::size_t>(zoneFaces_[k])];
            out.push_back(sign ? zoneSign_[k] * x : x);
        }
        return out;
    }
    if (const fv::surfaceScalarField* sf = namedSurfaceField(host_, field)) {
        nComponents = 1;
        // A surface field holds every face; boundary faces follow the
        // internal ones.
        for (scalar x : gatherToHost<scalar>(deviceSurfaceFaces_, sf->values().data())) out.push_back(x);
        return out;
    }
    if (const fv::volScalarField* s = scalarField(field)) {
        nComponents = 1;
        for (scalar x : gatherToHost<scalar>(deviceFaces_, s->boundary().data())) out.push_back(x);
        return out;
    }
    if (const fv::volVectorField* v = vectorField(field)) {
        nComponents = 3;
        for (const Vec3& x : gatherToHost<Vec3>(deviceFaces_, v->boundary().data()))
            out.insert(out.end(), {x.x, x.y, x.z});
        return out;
    }
    nComponents = 0;
    return out;
}

void SurfaceFieldValue::write() {
    if (disabled_ || operation_ == "none") return;
    if (of13_ && nFaces_ == 0) return;  // (OpenFOAM 13 writes nothing then)
    const std::size_t nf = magSf_.size();
    std::ostream& log = host_.log();
    DatFile& file = this->file("surfaceFieldValue");
    // Weights (OpenFOAM v1912): w for the plain weighted operations and
    // w |Sf| for the area ones; a vector weight field gives |w| and w . Sf.
    std::vector<double> w, wA;
    if (!weightField_.empty() || !weightFields2412_.empty()) {
        int nc = 0;
        std::vector<double> wv;
        if (!weightFields2412_.empty()) {
            // v2412: the scalar weights multiplied together, then into the
            // vector weight if there is one.
            std::vector<double> ws(nf, 1.0), wvec;
            for (const std::string& wn : weightFields2412_) {
                int c = 0;
                const std::vector<double> v = patchValues(wn, c);
                if (c == 1) {
                    for (std::size_t f = 0; f < nf; ++f) ws[f] *= v[f];
                } else if (c == 3 && wvec.empty()) {
                    wvec = v;
                } else {
                    throw std::runtime_error("function object " + name_ + ": weightFields " + wn +
                                             (c == 0 ? " not found" : ": more than one vector weight"));
                }
            }
            if (wvec.empty()) {
                wv = ws;
                nc = 1;
            } else {
                for (std::size_t f = 0; f < nf; ++f)
                    for (std::size_t c = 0; c < 3; ++c) wvec[3 * f + c] *= ws[f];
                wv = wvec;
                nc = 3;
            }
        } else {
            wv = patchValues(weightField_, nc);
        }
        if (nc != 1 && nc != 3) {
            throw std::runtime_error("function object " + name_ + ": weightField " + weightField_ + " not found");
        }
        for (std::size_t f = 0; f < nf; ++f) {
            if (nc == 1) {
                w.push_back(wv[f]);
                wA.push_back(wv[f] * magSf_[f]);
            } else {
                const double* x = &wv[3 * f];
                w.push_back(std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]));
                wA.push_back(x[0] * Sf_[3 * f] + x[1] * Sf_[3 * f + 1] + x[2] * Sf_[3 * f + 2]);
            }
        }
    }
    // OpenFOAM 13: the product of the weight fields' face values (scalar).
    std::vector<double> w13;
    if (!foundationWeights_.empty()) {
        w13.assign(nf, 1.0);
        for (const std::string& wn : foundationWeights_) {
            int nc = 0;
            const std::vector<double> wv = patchValues(wn, nc);
            if (nc != 1)
                throw std::runtime_error("function object " + name_ + ": weight field " + wn +
                                         (nc == 0 ? " not found" : " is not a scalar field"));
            for (std::size_t f = 0; f < nf; ++f) w13[f] *= wv[f];
        }
    }
    // OpenFOAM's stabilise(x, vSmall).
    const auto stabilise = [](double x) { return x >= 0 ? x + 1e-300 : x - 1e-300; };
    struct Out {
        std::string column, field;
        int nc;
        double v[3];
    };
    std::vector<Out> outs;
    for (const auto& field : fields_) {
        int nc = 0;
        const std::vector<double> x = patchValues(field, nc);
        if (nc == 0) {
            io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/fields/" + field,
                                  "surfaceFieldValue: field " + field + " not found");
            continue;
        }
        const bool normal = operation_ == "areaNormalAverage" || operation_ == "areaNormalIntegrate";
        const bool uniformity = operation_ == "uniformity" || operation_ == "weightedUniformity";
        const bool direction = operation_ == "sumDirection" || operation_ == "sumDirectionBalance";
        if (normal && nc != 3) {
            io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/fields/" + field,
                                  operation_ + " needs a vector field");
            continue;
        }
        Out o{operation_ + "(" + field + ")", field, normal || uniformity ? 1 : nc, {0, 0, 0}};
        // Sums over this processor's faces (in face order), then over all.
        auto at = [&](std::size_t f, int c) {
            return x[f * static_cast<std::size_t>(nc) + static_cast<std::size_t>(c)];
        };
        if (operation_ == "min" || operation_ == "max") {
            for (int c = 0; c < nc; ++c) {
                scalar m = operation_ == "min" ? kBig : -kBig;
                for (std::size_t f = 0; f < nf; ++f) {
                    m = operation_ == "min" ? std::min(m, static_cast<scalar>(at(f, c)))
                                            : std::max(m, static_cast<scalar>(at(f, c)));
                }
                o.v[c] = operation_ == "min" ? parallel::min(m) : parallel::max(m);
            }
        } else if (uniformity) {
            // 1 - sum |w a - mean |Sf|| / (2 |mean A|), a = x |Sf| (x . Sf for
            // vectors), mean = sum w a / A, clipped to [0, 1].
            std::vector<double> a(nf);
            for (std::size_t f = 0; f < nf; ++f) {
                a[f] = nc == 1 ? at(f, 0) * magSf_[f]
                               : at(f, 0) * Sf_[3 * f] + at(f, 1) * Sf_[3 * f + 1] + at(f, 2) * Sf_[3 * f + 2];
                if (!w.empty()) a[f] *= w[f];
            }
            double sumA = 0;
            for (double x : a) sumA += x;
            const double mean = parallel::sum(static_cast<scalar>(sumA)) / area_;
            double numer = 0;
            for (std::size_t f = 0; f < nf; ++f) numer += std::abs(a[f] - mean * magSf_[f]);
            numer = parallel::sum(static_cast<scalar>(numer));
            const double ui = 1 - numer / (2 * std::abs(mean * area_) + 1e-150);
            o.v[0] = std::min(std::max(ui, 0.0), 1.0);
            outs.push_back(o);  // independent of scaleFactor
            continue;
        } else if (direction) {
            // v1912/v2412: vectors sum(pos0(n . x) n (n . x)) with n the unit
            // direction (sumDirectionBalance the same); scalars
            // sum(pos0(x (Sf . n)) |x|), the balance minus the negative ones.
            const std::vector<double> dv = dict_.get<std::vector<double>>("direction");
            if (dv.size() != 3) throw std::runtime_error(dict_.path() + "/direction: a vector expected");
            double n[3] = {dv[0], dv[1], dv[2]};
            if (nc == 3) {
                const double mn = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
                if (mn > 0)
                    for (double& c : n) c /= mn;
            }
            double acc[3] = {0, 0, 0};
            for (std::size_t f = 0; f < nf; ++f) {
                if (nc == 3) {
                    const double nv = n[0] * at(f, 0) + n[1] * at(f, 1) + n[2] * at(f, 2);
                    if (nv >= 0)
                        for (int c = 0; c < 3; ++c) acc[c] += n[c] * nv;
                } else {
                    const double sn = Sf_[3 * f] * n[0] + Sf_[3 * f + 1] * n[1] + Sf_[3 * f + 2] * n[2];
                    const double xv = at(f, 0) * sn;
                    if (xv >= 0)
                        acc[0] += std::abs(at(f, 0));
                    else if (operation_ == "sumDirectionBalance")
                        acc[0] -= std::abs(at(f, 0));
                }
            }
            for (int c = 0; c < nc; ++c) o.v[c] = parallel::sum(static_cast<scalar>(acc[c]));
        } else if (normal) {
            double num = 0, den = 0;
            for (std::size_t f = 0; f < nf; ++f) {
                const double wf = w13.empty() ? 1.0 : w13[f];
                num += wf * (at(f, 0) * Sf_[3 * f] + at(f, 1) * Sf_[3 * f + 1] + at(f, 2) * Sf_[3 * f + 2]);
                den += std::abs(wf) * magSf_[f];
            }
            num = parallel::sum(static_cast<scalar>(num));
            if (w13.empty()) {
                o.v[0] = operation_ == "areaNormalAverage" ? num / area_ : num;
            } else {
                // OpenFOAM 13: sum(w U . Sf) / sum(|w Sf|).
                den = parallel::sum(static_cast<scalar>(den));
                o.v[0] = operation_ == "areaNormalAverage" ? num / den : num;
            }
        } else {
            // orientedSum (OpenFOAM 13): the faceZone values times the
            // flipMap signs.
            const bool signVolume = operation_ == "orientedSum" && patch_ < 0;
            for (int c = 0; c < nc; ++c) {
                double num = 0, den = 0;
                // OpenFOAM 13 weights: sum(w x), sum(w |x|), sum(sign w x),
                // sum(w x)/sum(w), sum(w A x)/sum(w A), sum(w A x).
                const bool weighted13 = !w13.empty() && operation_ != "CoV";
                for (std::size_t f = 0; f < nf; ++f) {
                    const double w13f = weighted13 ? w13[f] : 1.0;
                    const double xf = w13f * at(f, c), A = magSf_[f], wf = w.empty() ? 1.0 : w[f];
                    const double wAf = wA.empty() ? A : wA[f];
                    if (operation_ == "sum") {
                        num += xf;
                    } else if (operation_ == "orientedSum") {
                        num += signVolume && f < zoneSign_.size() ? zoneSign_[f] * xf : xf;
                    } else if (operation_ == "sumMag") {
                        num += w13f * std::abs(at(f, c));
                    } else if (operation_ == "average") {
                        num += xf;
                        den += w13f;
                    } else if (operation_ == "areaAverage" || operation_ == "CoV" || operation_ == "UI") {
                        num += A * xf;
                        den += w13f * A;
                    } else if (operation_ == "areaIntegrate") {
                        num += A * xf;
                    } else if (operation_ == "weightedSum") {
                        num += wf * xf;
                    } else if (operation_ == "weightedAverage") {
                        num += wf * xf;
                        den += wf;
                    } else if (operation_ == "weightedAreaAverage") {
                        num += wAf * xf;
                        den += wAf;
                    } else if (operation_ == "weightedAreaIntegrate") {
                        num += wAf * xf;
                    }
                }
                num = parallel::sum(static_cast<scalar>(num));
                den = parallel::sum(static_cast<scalar>(den));
                double r = den != 0 ? num / den : num;
                if (weighted13 && (operation_ == "average" || operation_ == "areaAverage")) r = num / stabilise(den);
                if (operation_ == "UI") {
                    // OpenFOAM 13: 1 - 0.5 sum(A |x - mean|)/sum(A) / mean.
                    const double mean = r;
                    double s1 = 0;
                    for (std::size_t f = 0; f < nf; ++f) s1 += magSf_[f] * std::abs(at(f, c) - mean);
                    s1 = parallel::sum(static_cast<scalar>(s1));
                    r = 1 - 0.5 * foundationProtectedDivide(s1 / den, mean);
                }
                if (operation_ == "CoV") {
                    const double mean = r;
                    double s2 = 0;
                    for (std::size_t f = 0; f < nf; ++f) s2 += magSf_[f] * (at(f, c) - mean) * (at(f, c) - mean);
                    s2 = parallel::sum(static_cast<scalar>(s2));
                    r = io::foundationDialect() ? foundationProtectedDivide(std::sqrt(s2 / den), mean)
                                                : std::sqrt(s2 / den) / (mean + 1e-150);  // OpenFOAM: / (mean + ROOTVSMALL)
                }
                o.v[c] = r;
            }
        }
        for (double& v : o.v) v *= scaleFactor_;
        outs.push_back(o);
    }
    if (!headerWritten_ && of13_) {
        file.headerValue("Selection", "patch(" + region_.substr(region_.find(' ') + 1) + ")");
        file.headerValue("Faces", std::to_string(nFaces_));
        file.headerValue("Area", file.fmt(area_));
        std::vector<std::string> cols;
        for (const auto& o : outs) cols.push_back(o.column);
        file.columnsUnpadded(cols);
        headerWritten_ = true;
    }
    if (!headerWritten_) {
        // OpenFOAM v1912 indents the value by precision - 8 spaces (4 at the
        // default 12), whatever the region type.
        if (io::foundationDialect() && region_.find(' ') != std::string::npos) {
            // OpenFOAM 13: "Selection : faceZone(mid)", no scale factor or
            // weight field lines.
            const std::size_t sp = region_.find(' ');
            file.headerValue("Selection", region_.substr(0, sp) + "(" + region_.substr(sp + 1) + ")");
            file.headerValue("Faces", std::to_string(nFaces_));
            file.headerValue("Area", file.fmt(area_));
        } else {
            file.os() << "# Region type : "
                      << std::string(static_cast<std::size_t>(std::max(0, file.precision() - 8)), ' ') << region_
                      << "\n";
            file.headerValue("Faces", std::to_string(nFaces_));
            file.headerValue("Area", file.fmt(area_));
            file.headerValue("Scale factor", file.fmt(scaleFactor_));
            if (!weightHeader2412_.empty())
                file.headerValue("Weight field", weightHeader2412_);
            else if (!weightField_.empty())
                file.headerValue("Weight field", weightField_);
        }
        std::vector<std::string> cols;
        for (const auto& o : outs) cols.push_back(o.column);
        file.columnsUnpadded(cols);
        headerWritten_ = true;
    }
    if (of13_) {
        log << "surfaceFieldValue " << name_ << " write:\n";
    } else if (log_) {
        log << "surfaceFieldValue " << name_ << " write:\n    total faces   = " << nFaces_
            << "\n    total area    = " << host_.num(area_) << "\n\n";
    }
    results_.clear();
    for (const auto& o : outs) results_.push_back({o.field, std::vector<double>(o.v, o.v + o.nc)});
    for (const auto& o : outs) {
        namedResults_[operation_ + "(" + region_.substr(region_.find(' ') + 1) + "," + o.field + ")"] =
            std::vector<double>(o.v, o.v + o.nc);
    }
    file.time(host_.timeName());
    for (const auto& o : outs) {
        if (o.nc == 1) {
            file << o.v[0];
        } else {
            file << Vec3(o.v[0], o.v[1], o.v[2]);
        }
        if (log_) {
            log << "    " << operation_ << "(" << region_.substr(region_.find(' ') + 1) << ") of " << o.field << " = ";
            if (o.nc == 1) {
                log << host_.num(o.v[0]) << "\n";
            } else {
                log << "(" << host_.num(o.v[0]) << " " << host_.num(o.v[1]) << " " << host_.num(o.v[2]) << ")\n";
            }
        }
    }
    file.endRow();
    if (log_) log << "\n";
}

// ============================================================== fieldAverage

// The exact-window mean of one part (cells or boundary faces) of a field;
// window holds (cells, boundary) of each stored field, oldest first.
template <class T>
void windowExactMean(bool timeBase, double windowLength, const std::deque<double>& windowTimes, const T* x, T* m,
                     std::size_t size, const std::deque<std::pair<Array<T>, Array<T>>>& window, int part) {
    const label n = static_cast<label>(size);
    if (timeBase) {
        parallel_for(n, VELA_LAMBDA(label i) { m[i] = scalar(0) * m[i]; });
        const T* old = nullptr;
        std::size_t k = 0;
        for (const double t : windowTimes) {
            const T* w = part == 0 ? window[k].first.data() : window[k].second.data();
            const scalar ts = static_cast<scalar>(t);
            parallel_for(n, VELA_LAMBDA(label i) { m[i] += ts * w[i]; });
            if (old) parallel_for(n, VELA_LAMBDA(label i) { m[i] -= ts * old[i]; });
            old = w;
            ++k;
        }
        const scalar t0 = static_cast<scalar>(windowTimes.front());
        parallel_for(n, VELA_LAMBDA(label i) { m[i] /= t0; });
        return;
    }
    const label nw = static_cast<label>(windowTimes.size());
    const T* last = part == 0 ? window.front().first.data() : window.front().second.data();
    if (nw <= static_cast<label>(std::round(windowLength))) {
        const scalar beta = scalar(1) / static_cast<scalar>(nw);
        parallel_for(n, VELA_LAMBDA(label i) { m[i] = (scalar(1) - beta) * m[i] + beta * x[i]; });
    } else {
        const scalar d = static_cast<scalar>(nw - 1);
        parallel_for(n, VELA_LAMBDA(label i) { m[i] += (x[i] - last[i]) / d; });
    }
}

FieldAverage::FieldAverage(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string file = dict.sourceName();
    const std::string scope = "functions/" + name_;
    const io::Entry* fe = dict.findEntry("fields");
    if (!fe || !fe->isStream()) throw std::runtime_error(dict.path() + ": fields ( <field> { ... } ... ) expected");
    // fields ( U { mean on; prime2Mean on; base time; } p { ... } )
    std::string text = io::toString(fe->stream());
    const auto a = text.find('('), b = text.rfind(')');
    if (a == std::string::npos || b == std::string::npos || b < a) {
        throw std::runtime_error(dict.path() + ": fields ( <field> { ... } ... ) expected");
    }
    // OpenFOAM 13 also takes bare field names, which use the function
    // object's own mean, prime2Mean and base: give each an empty dictionary.
    std::string body = text.substr(a + 1, b - a - 1), items;
    for (std::size_t i = 0; i < body.size();) {
        if (std::isspace(static_cast<unsigned char>(body[i]))) {
            ++i;
            continue;
        }
        if (body[i] == '{') {
            int depth = 0;
            const std::size_t s0 = i;
            for (; i < body.size(); ++i) {
                if (body[i] == '{') ++depth;
                if (body[i] == '}' && --depth == 0) break;
            }
            items.erase(items.size() - 4);  // the " {}" given to the name
            items += " " + body.substr(s0, i + 1 - s0) + "\n";
            ++i;
            continue;
        }
        const std::size_t s0 = i;
        while (i < body.size() && !std::isspace(static_cast<unsigned char>(body[i])) && body[i] != '{') ++i;
        items += body.substr(s0, i - s0) + " {}\n";
    }
    const io::Dictionary fields = io::parseDictionary(items, dict.path() + "/fields");
    const bool meanDefault = dict.getOrDefault<bool>("mean", true);
    const bool prime2MeanDefault = dict.getOrDefault<bool>("prime2Mean", false);
    const std::string baseDefault = dict.getOrDefault<std::string>("base", "time");
    const bool restartFlag =
        dict.getOrDefault<bool>("restartOnRestart", false) || dict.getOrDefault<bool>("restartOnOutput", false);
    // Off is what VelaCFD does.
    // restartOnOutput: the averages start again after each write;
    // periodicRestart: every restartPeriod; restartTime (v1912/v2412): once.
    restartOnOutput_ = dict.getOrDefault<bool>("restartOnOutput", false);
    periodicRestart_ = dict.getOrDefault<bool>("periodicRestart", false);
    if (periodicRestart_) {
        restartPeriod_ = host.userTimeToTime(dict.get<double>("restartPeriod"));
        if (restartPeriod_ > 0) {
            // v1912/v2412: the next period end after the start time.
            while (host.startTime() > restartPeriod_ * static_cast<double>(periodIndex_)) ++periodIndex_;
        } else {
            periodicRestart_ = false;
        }
    }
    if (!io::foundationDialect()) {
        if (double t = 0; dict.readIfPresent("restartTime", t)) {
            restartTime_ = host.userTimeToTime(t);
            if (host.startTime() > restartTime_) restartTime_ = 1e300;  // already past
        }
    }
    // subRegion: the fields sampled on a stored surface (a surfaces function
    // object with store true), averaged per face and written to
    // <time>/functionObjectObjects/<surface>/<field>Mean (OpenFOAM v1912).
    dict.readIfPresent("subRegion", subRegion_);
    // Not fieldAverage keywords in v1912 (later versions' names), unread
    // there too.
    dict.findEntry("resetOnStartUp");
    dict.findEntry("resetOnOutput");
    // v2412: useNamePrefix (since v2112) puts "<name>:" before the mean field names.
    const bool usePrefix = io::esiSince(2112) && dict.getOrDefault<bool>("useNamePrefix", false);
    for (const io::Entry* e : fields.entries()) {
        if (!e->isDict()) continue;
        const io::Dictionary& d = e->dict();
        Item it;
        it.field = e->keyword();
        it.mean = d.getOrDefault<bool>("mean", meanDefault);
        it.prime2Mean = d.getOrDefault<bool>("prime2Mean", prime2MeanDefault);
        // (OpenFOAM 13/14 read base, window and windowName for the whole
        // object only; a field's own entries are not read.)
        const bool foundation = io::foundationDialect();
        const std::string base = foundation ? baseDefault : d.getOrDefault<std::string>("base", baseDefault);
        if (base != "time" && base != "iteration")
            throw std::runtime_error(d.path() + ": base " + base + " (time or iteration)");
        it.timeBase = base == "time";
        // prime2Mean needs the mean.
        if (it.prime2Mean) it.mean = true;
        it.meanName = it.field + "Mean";
        it.prime2MeanName = it.field + "Prime2Mean";
        if (foundation) {
            // OpenFOAM 13/14 keep the phase group last: alpha.waterMean is
            // alphaMean.water.
            const std::size_t dot = it.field.find('.');
            if (dot != std::string::npos) {
                const std::string member = it.field.substr(0, dot), group = it.field.substr(dot);
                it.meanName = member + "Mean" + group;
                it.prime2MeanName = member + "Prime2Mean" + group;
            }
        }
        if (foundation) {
            // OpenFOAM 13/14: the approximate window (beta dt/window once
            // the averaging time exceeds it), names <field>Mean_<windowName>.
            const double w = dict.getOrDefault<double>("window", -1.0);
            if (w > 0) {
                it.window = w;
                it.windowType = Item::Window::approximate;
                const std::string wn = dict.getOrDefault<std::string>("windowName", "");
                if (!wn.empty()) {
                    it.meanName += "_" + wn;
                    it.prime2MeanName += "_" + wn;
                }
            }
        } else if (d.found("window")) {
            const std::string where = "functions/" + name_ + "/fields/" + it.field;
            // (fieldAverageItem reads window/windowType so since v2006)
            if (!io::esiSince(2006))
                io::refuse("fieldAverageWindow",
                           where + ": windowed averages are implemented in the OpenFOAM v2006-v2412 form");
            it.window = d.get<double>("window");
            if (it.window > 0) {
                const std::string wt = d.get<std::string>("windowType");
                if (wt == "approximate")
                    it.windowType = Item::Window::approximate;
                else if (wt == "exact")
                    it.windowType = Item::Window::exact;
                else if (wt != "none")
                    throw std::runtime_error(d.path() + "/windowType: " + wt + " (none, approximate or exact)");
                if (!it.timeBase && it.windowType != Item::Window::none && static_cast<long long>(it.window) < 1)
                    throw std::runtime_error(d.path() + "/window: an iteration window must be at least 1");
            }
            if (it.window > 0 && it.windowType != Item::Window::none) {
                const std::string wn = d.getOrDefault<std::string>("windowName", "");
                if (it.windowType == Item::Window::exact) {
                    if (d.get<bool>("allowRestart"))
                        io::refuse("fieldAverageWindow",
                                   where + ": allowRestart yes (the intermediate window fields are not written)");
                    if (it.prime2Mean)
                        io::refuse("fieldAverageWindow", where + ": prime2Mean with an exact window");
                    if (!subRegion_.empty())
                        io::refuse("fieldAverageWindow", where + ": an exact window on a subRegion surface");
                }
                if (!wn.empty()) {
                    it.meanName += "_" + wn;
                    it.prime2MeanName += "_" + wn;
                }
            } else {
                it.window = -1;
                it.windowType = Item::Window::none;
            }
        }
        if (usePrefix) {
            it.meanName = name_ + ":" + it.meanName;
            it.prime2MeanName = name_ + ":" + it.prime2MeanName;
        }
        if (it.prime2Mean && !subRegion_.empty())
            io::refuse("functionObjects", d.path() + ": fieldAverage prime2Mean on a subRegion surface");
        // Fields of function objects after this one appear at their first
        // execute: those are looked up again then.
        if (subRegion_.empty()) resolve(it);
        items_.push_back(std::move(it));
    }
    // A restart continues the averages stored at the start time (OpenFOAM:
    // unless restartOnRestart or restartOnOutput): each field's totalIter
    // and totalTime, from <time>/uniform/<name>Properties (OpenFOAM 13) or
    // the function object's dictionary in
    // uniform/functionObjects/functionObjectProperties (v1912, v2412), and
    // its mean (and prime2Mean) fields when the start time holds them.
    const bool restartable = !dict.getOrDefault<bool>("restartOnRestart", false) &&
                             !dict.getOrDefault<bool>("restartOnOutput", false) && subRegion_.empty();
    if (restartable) {
        const std::string uniform = host.caseRef().dataDir() + "/" + host.startTimeName() + "/uniform/";
        const std::string path = io::foundationDialect() ? uniform + name_ + "Properties"
                                                         : uniform + "functionObjects/functionObjectProperties";
        if (std::filesystem::exists(path)) {
            const io::Dictionary all = io::readDictionary(path);
            const io::Dictionary* props = io::foundationDialect() ? &all : all.findDict(name_);
            for (auto& it : items_) {
                const io::Dictionary* fd = props ? props->findDict(it.field) : nullptr;
                if (!fd) continue;
                // v2412: an exact window that does not allow a restart
                // starts again (allowRestart yes is refused above).
                if (it.windowType == Item::Window::exact) continue;
                it.count = fd->get<int64_t>("totalIter");
                it.totalTime = fd->get<double>("totalTime");
                if (const io::Entry* e = fd->findEntry("windowTimes")) e->markUsed();
                if (const io::Entry* e = fd->findEntry("windowFieldNames")) e->markUsed();
                it.restarted = true;
                if (it.resolved) readRestartFields(it);
            }
        }
    }
    if (log_) {
        host.log() << "fieldAverage " << name_ << ":\n";
        if (io::foundationDialect()) {
            // OpenFOAM 13: the fields started, then those restarted.
            bool first = true;
            for (const auto& it : items_) {
                if (it.restarted) continue;
                if (first) host.log() << "    Starting averaging for fields:\n";
                first = false;
                host.log() << "        " << it.field << "\n";
            }
            first = true;
            for (const auto& it : items_) {
                if (!it.restarted) continue;
                if (first) host.log() << "    Restarting averaging for fields:\n";
                first = false;
                host.log() << "        " << it.field << " iters = " << it.count << " time = " << it.totalTime << "\n";
            }
        } else if (restartFlag) {
            // v1912/v2412 readAveragingProperties: one line with
            // restartOnRestart or restartOnOutput, else each field.
            host.log() << "    Starting averaging at time " << host.startTimeName() << "\n";
        } else {
            host.log() << "    Restarting averaging for fields:\n";
            for (const auto& it : items_) {
                if (it.restarted)
                    host.log() << "        " << it.field << ": iters = " << it.count
                               << " time = " << host.num(it.totalTime) << "\n";
                else
                    host.log() << "        " << it.field << ": starting averaging at time " << host.startTimeName()
                               << "\n";
            }
        }
        // (v1912/v2412: a blank line after the fieldAverage lines)
        if (!io::foundationDialect()) host.log() << "\n";
    }
}

// The mean (and prime2Mean) of a restarted average, read from the start
// time when it holds them (OpenFOAM reads them if present).
void FieldAverage::readRestartFields(Item& it) {
    const io::Case& c = host_.caseRef();
    const std::string& t = host_.startTimeName();
    const fv::FvContext& ctx = host_.context();
    if (!c.hasField(it.meanName, t)) return;
    it.meanRead = true;
    if (it.vector) {
        it.vMean = std::make_unique<fv::volVectorField>(solvers::makeVolField<Vec3>(ctx, c.readField(it.meanName, t)));
    } else {
        it.sMean =
            std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(ctx, c.readField(it.meanName, t)));
    }
    if (!it.prime2Mean) return;
    if (!c.hasField(it.prime2MeanName, t)) {
        // OpenFOAM makes it as sqr(field) - sqr(mean) then.
        io::refuse("fieldAverage", "functions/" + name_ + "/fields/" + it.field + ": a restart with " + it.meanName +
                                       " but without " + it.prime2MeanName + " at the start time");
    }
    io::FieldData p2 = c.readField(it.prime2MeanName, t);
    if (!it.vector) {
        it.sPrime2 = std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(ctx, p2));
        return;
    }
    // symmTensor XX XY XZ YY YZ ZZ into the diagonal (XX YY ZZ) and
    // off-diagonal (XY XZ YZ) vectors.
    auto split = [](const std::vector<double>& v, bool diag) {
        std::vector<double> r;
        r.reserve(v.size() / 2);
        for (std::size_t i = 0; i + 5 < v.size(); i += 6) {
            if (diag)
                r.insert(r.end(), {v[i], v[i + 3], v[i + 5]});
            else
                r.insert(r.end(), {v[i + 1], v[i + 2], v[i + 4]});
        }
        return r;
    };
    for (const bool diag : {true, false}) {
        io::FieldData d = p2;
        d.name = it.prime2MeanName + (diag ? "Diag" : "Off");
        d.className = "volVectorField";
        d.nComponents = 3;
        d.internal = split(p2.internal, diag);
        for (auto& pt : d.patches)
            if (pt.hasValue) pt.value = split(pt.value, diag);
        (diag ? it.vPrime2Diag : it.vPrime2Off) =
            std::make_unique<fv::volVectorField>(solvers::makeVolField<Vec3>(ctx, d));
    }
}

std::string FieldAverage::stateEntry() const {
    if (io::foundationDialect() || items_.empty()) return {};
    const int prec = std::max(1, host_.caseRef().control().writePrecision);
    std::string s = name_ + "\n{\n";
    for (const auto& it : items_) {
        s += "    " + it.field + "\n    {\n        totalIter       " + std::to_string(it.count) +
             ";\n        totalTime       ";
        io::appendScalar(s, it.totalTime, prec);
        s += ";\n";
        if (it.window > 0) {
            // The stored fields of an exact window (<name>:<field>:<iteration>,
            // oldest first) and the time since each, for any window (every
            // ESI release; OpenFOAM's restart reads them), as a dictionary
            // entry's list: "N ( a b )".
            const std::size_t n = it.windowTimes.size();
            s += "        windowTimes     " + std::to_string(n) + " (";
            for (std::size_t k = 0; k < n; ++k) {
                s += ' ';
                io::appendScalar(s, it.windowTimes[k], prec);
            }
            s += " );\n        windowFieldNames " + std::to_string(n) + " (";
            for (std::size_t k = 0; k < n; ++k)
                s += " " + name_ + ":" + it.field + ":" +
                     std::to_string(it.count - static_cast<long long>(n) + 1 + k);
            s += " );\n";
        }
        s += "    }\n";
    }
    return s + "}\n";
}

bool FieldAverage::resolve(Item& it) {
    const fv::volScalarField* s = scalarField(it.field);
    const fv::volVectorField* v = s ? nullptr : vectorField(it.field);
    if (!s && !v) return false;
    it.vector = v != nullptr;
    it.resolved = true;
    const fv::FvContext& ctx = host_.context();
    if (it.vector) {
        it.vMean = std::make_unique<fv::volVectorField>(ctx, it.meanName, Vec3{}, "calculated");
        if (it.prime2Mean) {
            it.vPrime2Diag =
                std::make_unique<fv::volVectorField>(ctx, it.prime2MeanName + "Diag", Vec3{}, "calculated");
            it.vPrime2Off = std::make_unique<fv::volVectorField>(ctx, it.prime2MeanName + "Off", Vec3{}, "calculated");
        }
    } else {
        it.sMean = std::make_unique<fv::volScalarField>(ctx, it.meanName, scalar(0), "calculated");
        if (it.prime2Mean) {
            it.sPrime2 = std::make_unique<fv::volScalarField>(ctx, it.prime2MeanName, scalar(0), "calculated");
        }
    }
    if (it.restarted) readRestartFields(it);
    return true;
}

void FieldAverage::executeSurface() {
    if (!surfReady_) {
        const auto st = host_.functionObjectSurfaces.find(subRegion_);
        if (st == host_.functionObjectSurfaces.end())
            throw std::runtime_error("function object " + name_ + ": no stored surface " + subRegion_ +
                                     " (a surfaces function object before this one with store true keeps it)");
        surfCells_ = st->second.cells;
        surfReady_ = true;
        if (log_) {
            for (const auto& it : items_) host_.log() << "    Reading/initialising field " << it.field << "Mean\n";
            host_.log() << "\n";
        }
    }
    const double dt = host_.deltaT();
    const std::size_t n = surfCells_.size();
    for (auto& it : items_) {
        const fv::volScalarField* sf = scalarField(it.field);
        const fv::volVectorField* vf = sf ? nullptr : vectorField(it.field);
        if (!sf && !vf) {
            if (!it.missing)
                io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/fields/" + it.field,
                                      "fieldAverage: field " + it.field + " not found");
            it.missing = true;
            continue;
        }
        it.resolved = true;
        it.vector = vf != nullptr;
        const std::size_t nc = it.vector ? 3 : 1;
        std::vector<double> x(n * nc);
        if (vf) {
            const std::vector<Vec3> c = vf->internalToHost();
            for (std::size_t k = 0; k < n; ++k) {
                const Vec3& v = c[static_cast<std::size_t>(surfCells_[k])];
                x[3 * k] = v.x;
                x[3 * k + 1] = v.y;
                x[3 * k + 2] = v.z;
            }
        } else {
            const std::vector<scalar> c = sf->internalToHost();
            for (std::size_t k = 0; k < n; ++k) x[k] = c[static_cast<std::size_t>(surfCells_[k])];
        }
        ++it.count;
        it.totalTime += dt;
        const double beta = it.timeBase ? dt / it.totalTime : 1.0 / static_cast<double>(it.count);
        if (it.surfMean.size() != x.size()) it.surfMean.assign(x.size(), 0.0);
        for (std::size_t i = 0; i < x.size(); ++i) it.surfMean[i] = (1 - beta) * it.surfMean[i] + beta * x[i];
    }
}

void FieldAverage::writeSurface() const {
    if (!surfReady_) return;
    io::WriteOptions opts = host_.caseRef().control().writeOptions();
    const std::string tn = host_.timeName();
    const std::string loc = tn + "/functionObjectObjects/" + subRegion_;
    const std::string dir = host_.caseRef().dataDir() + "/" + loc;
    std::filesystem::create_directories(dir);
    for (const auto& it : items_) {
        if (!it.resolved) continue;
        const std::size_t nc = it.vector ? 3 : 1, n = it.surfMean.size() / nc;
        std::string out = io::fileHeader(it.vector ? "polySurfaceVectorField" : "polySurfaceScalarField", loc,
                                         it.meanName, opts);
        out += "dimensions      " + dimensionsOf(it.field).toString() + ";\n\n\nvalue           ";
        bool uniform = n > 0;
        for (std::size_t i = nc; uniform && i < it.surfMean.size(); ++i)
            uniform = it.surfMean[i] == it.surfMean[i % nc];
        if (uniform) {
            out += "uniform ";
            if (nc == 3) out += '(';
            for (std::size_t c = 0; c < nc; ++c) {
                if (c) out += ' ';
                io::appendScalar(out, it.surfMean[c], opts.precision);
            }
            if (nc == 3) out += ')';
            out += ";\n";
        } else if (n == 0) {
            out += "nonuniform 0();\n";  // (a processor without faces of the surface)
        } else {
            out += std::string("nonuniform List<") + (nc == 3 ? "vector" : "scalar") + "> ";
            if (!opts.binary) out += "\n";
            io::appendScalarList(out, it.surfMean.data(), n, static_cast<int>(nc), opts);
            out += ";\n";
        }
        out += "\n\n" + io::fileFooter();
        io::writeFileContents(dir + "/" + it.meanName, out, opts.compress);
    }
}

void FieldAverage::execute() {
    {
        const double t = host_.time(), dt = host_.deltaT();
        bool doRestart = false;
        if (periodicRestart_) {
            if (io::foundationDialect()) {
                // OpenFOAM 13/14: the period changes between the mid times
                // of the previous and the current step.
                const double prevMid = t - dt - 0.5 * host_.deltaT0(), mid = t - 0.5 * dt;
                doRestart = std::floor(prevMid / restartPeriod_) != std::floor(mid / restartPeriod_);
            } else {
                // v1912: past the period end; v2412: by half a step.
                const double end = restartPeriod_ * static_cast<double>(periodIndex_) +
                                   (io::esiSince(2006) ? 0.5 * dt : 0.0);
                if (t > end) {
                    doRestart = true;
                    ++periodIndex_;
                }
            }
        }
        if (t >= restartTime_) {
            doRestart = true;
            restartTime_ = 1e300;
        }
        if (doRestart) restartAverages();
    }
    if (!subRegion_.empty()) {
        executeSurface();
        return;
    }
    for (auto& it : items_) {
        if (it.resolved || it.missing) continue;
        if (!resolve(it)) {
            io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/fields/" + it.field,
                                  "fieldAverage: field " + it.field + " not found");
            it.missing = true;
        }
    }
    if (log_) {
        // calcAverages: initialize() at the first one (the mean fields, then
        // the prime2Mean ones), then the line of every averaging step.
        if (!initLogged_) {
            host_.log() << "fieldAverage " << name_ << ":\n";
            for (const auto& it : items_)
                if (it.resolved) host_.log() << "    Reading/initialising field " << it.meanName << "\n";
            for (const auto& it : items_)
                if (it.resolved && it.prime2Mean)
                    host_.log() << "    Reading/initialising field " << it.prime2MeanName << "\n";
            host_.log() << "\n";
            initLogged_ = true;
        }
        host_.log() << "fieldAverage " << name_ << " write:\n    Calculating averages\n\n";
    }
    const double dt = host_.deltaT();
    for (auto& it : items_) {
        if (!it.resolved) continue;
        // From the first execute the means are fields of the run for the
        // function objects after this one (OpenFOAM makes them then).
        if (!it.published) {
            it.published = true;
            // A restart whose start time holds no mean: OpenFOAM makes it
            // from the field, then averages with the stored weights.
            if (it.restarted && !it.meanRead) {
                if (it.vMean) {
                    const fv::volVectorField& x = *vectorField(it.field);
                    it.vMean->setInternal(x.internalToHost());
                    it.vMean->boundary().assign(x.boundaryToHost());
                }
                if (it.sMean) {
                    const fv::volScalarField& x = *scalarField(it.field);
                    it.sMean->setInternal(x.internalToHost());
                    it.sMean->boundary().assign(x.boundaryToHost());
                }
            }
            const io::DimensionSet d = dimensionsOf(it.field);
            io::DimensionSet d2 = d;
            for (double& e : d2.exponents) e *= 2;
            if (it.vMean) publish(*it.vMean, &d);
            if (it.sMean) publish(*it.sMean, &d);
            if (it.sPrime2) publish(*it.sPrime2, &d2);
            if (it.vPrime2Diag) {
                host_.functionObjectDeviceSymmTensors[it.prime2MeanName] = {it.vPrime2Diag.get(),
                                                                                  it.vPrime2Off.get()};
                host_.functionObjectDimensions[it.prime2MeanName] = d2;
            }
            // ... and of the solver (fvOptions: URef UMean of
            // acousticDampingSource).
            fv::FieldRegistry& reg = host_.context().registry();
            if (it.vMean) reg.add(*it.vMean);
            if (it.sMean) reg.add(*it.sMean);
            if (it.sPrime2) reg.add(*it.sPrime2);
        }
        ++it.count;
        it.totalTime += dt;
        if (it.windowType == Item::Window::exact) {
            executeWindowExact(it, dt);
            continue;
        }
        // Weights of the old average and the new value (approximate
        // window: dt/window once the averaging time exceeds the window).
        const double dtb = it.timeBase ? dt : 1.0;
        const double Dt = it.timeBase ? it.totalTime : static_cast<double>(it.count);
        double beta = it.timeBase ? dt / it.totalTime : 1.0 / static_cast<double>(it.count);
        if (it.windowType == Item::Window::approximate && Dt - dtb >= it.window) beta = dtb / it.window;
        const scalar a = static_cast<scalar>(1 - beta), b = static_cast<scalar>(beta);
        if (it.vector) {
            const fv::volVectorField& x = *vectorField(it.field);
            averageVector(x.internal().size(), a, b, x.internal().data(), it.vMean->internal().data(),
                          it.vPrime2Diag ? it.vPrime2Diag->internal().data() : nullptr,
                          it.vPrime2Off ? it.vPrime2Off->internal().data() : nullptr);
            averageVector(x.boundary().size(), a, b, x.boundary().data(), it.vMean->boundary().data(),
                          it.vPrime2Diag ? it.vPrime2Diag->boundary().data() : nullptr,
                          it.vPrime2Off ? it.vPrime2Off->boundary().data() : nullptr);
        } else {
            const fv::volScalarField& x = *scalarField(it.field);
            averageScalar(x.internal().size(), a, b, x.internal().data(), it.sMean->internal().data(),
                          it.sPrime2 ? it.sPrime2->internal().data() : nullptr);
            averageScalar(x.boundary().size(), a, b, x.boundary().data(), it.sMean->boundary().data(),
                          it.sPrime2 ? it.sPrime2->boundary().data() : nullptr);
        }
    }
}

// windowType exact (OpenFOAM v2412 fieldAverageItem): evolve (the times
// since each stored field grow by dt; fields outside the window are
// dropped), store the current field, then the mean: base time
// sum_i t_i (w_i - w_(i-1)) / t_oldest; base iteration the running form
// (n <= window: beta 1/n, else mean += (x - oldest)/(n - 1)).
void FieldAverage::executeWindowExact(Item& it, double dt) {
    for (double& t : it.windowTimes) t += dt;
    const auto inWindow = [&](double t) {
        return it.timeBase ? t <= it.window : std::round(t) <= std::round(it.window) + 1;
    };
    while (!it.windowTimes.empty() && !inWindow(it.windowTimes.front())) {
        it.windowTimes.pop_front();
        if (it.vector)
            it.windowV.pop_front();
        else
            it.windowS.pop_front();
    }
    // addToWindow(deltaT), whatever the base (as OpenFOAM).
    it.windowTimes.push_back(dt);
    if (it.vector) {
        const fv::volVectorField& x = *vectorField(it.field);
        it.windowV.emplace_back(x.internal().clone(), x.boundary().clone());
        windowExactMean(it.timeBase, it.window, it.windowTimes, x.internal().data(), it.vMean->internal().data(),
                        x.internal().size(), it.windowV, 0);
        windowExactMean(it.timeBase, it.window, it.windowTimes, x.boundary().data(), it.vMean->boundary().data(),
                        x.boundary().size(), it.windowV, 1);
    } else {
        const fv::volScalarField& x = *scalarField(it.field);
        it.windowS.emplace_back(x.internal().clone(), x.boundary().clone());
        windowExactMean(it.timeBase, it.window, it.windowTimes, x.internal().data(), it.sMean->internal().data(),
                        x.internal().size(), it.windowS, 0);
        windowExactMean(it.timeBase, it.window, it.windowTimes, x.boundary().data(), it.sMean->boundary().data(),
                        x.boundary().size(), it.windowS, 1);
    }
}

void FieldAverage::unregister(const Item& it) const {
    if (!it.published) return;
    fv::FieldRegistry& reg = host_.context().registry();
    if (it.vMean) reg.remove(it.vMean->name());
    if (it.sMean) reg.remove(it.sMean->name());
    if (it.sPrime2) reg.remove(it.sPrime2->name());
    if (it.vPrime2Diag) host_.functionObjectDeviceSymmTensors.erase(it.prime2MeanName);
}

FieldAverage::~FieldAverage() {
    for (const auto& it : items_) unregister(it);
}

std::vector<io::FieldData> FieldAverage::mappedFields() const {
    std::vector<io::FieldData> out;
    const io::DimensionSet none;
    auto add = [&](const auto& f) {
        if (f) out.push_back(solvers::toFieldData(*f, none));
    };
    for (const auto& it : items_) {
        add(it.sMean);
        add(it.sPrime2);
        add(it.vMean);
        add(it.vPrime2Diag);
        add(it.vPrime2Off);
    }
    return out;
}

void FieldAverage::releaseMesh() {
    for (auto& it : items_) {
        unregister(it);
        it.sMean.reset();
        it.sPrime2.reset();
        it.vMean.reset();
        it.vPrime2Diag.reset();
        it.vPrime2Off.reset();
    }
}

void FieldAverage::setMappedFields(const std::vector<io::FieldData>& fields) {
    const fv::FvContext& ctx = host_.context();
    auto find = [&](const std::string& name) -> const io::FieldData& {
        for (const auto& d : fields)
            if (d.name == name) return d;
        throw std::runtime_error("fieldAverage " + name_ + ": no mapped field " + name);
    };
    auto scalarOf = [&](std::unique_ptr<fv::volScalarField>& f, const std::string& name) {
        f = std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(ctx, find(name)));
    };
    auto vectorOf = [&](std::unique_ptr<fv::volVectorField>& f, const std::string& name) {
        f = std::make_unique<fv::volVectorField>(solvers::makeVolField<Vec3>(ctx, find(name)));
    };
    for (auto& it : items_) {
        if (!it.resolved) continue;
        if (it.vector) {
            vectorOf(it.vMean, it.meanName);
            if (it.prime2Mean) {
                vectorOf(it.vPrime2Diag, it.prime2MeanName + "Diag");
                vectorOf(it.vPrime2Off, it.prime2MeanName + "Off");
            }
        } else {
            scalarOf(it.sMean, it.meanName);
            if (it.prime2Mean) scalarOf(it.sPrime2, it.prime2MeanName);
        }
        if (!it.published) continue;
        const io::DimensionSet d = dimensionsOf(it.field);
        io::DimensionSet d2 = d;
        for (double& e : d2.exponents) e *= 2;
        fv::FieldRegistry& reg = host_.context().registry();
        if (it.vMean) {
            publish(*it.vMean, &d);
            reg.add(*it.vMean);
        }
        if (it.sMean) {
            publish(*it.sMean, &d);
            reg.add(*it.sMean);
        }
        if (it.sPrime2) {
            publish(*it.sPrime2, &d2);
            reg.add(*it.sPrime2);
        }
        if (it.vPrime2Diag) {
            host_.functionObjectDeviceSymmTensors[it.prime2MeanName] = {it.vPrime2Diag.get(),
                                                                              it.vPrime2Off.get()};
            host_.functionObjectDimensions[it.prime2MeanName] = d2;
        }
    }
}

void FieldAverage::write() {
    if (!subRegion_.empty()) {
        if (log_) host_.log() << "fieldAverage " << name_ << " write:\n    Calculating averages\n\n";
        if (log_) host_.log() << "    Writing average fields\n\n";
        writeSurface();
        return;
    }
    if (log_) host_.log() << "    Writing average fields\n\n";
    for (auto& it : items_) {
        if (!it.resolved) continue;
        // Dimensions of the field, and squared for the variances.
        const io::DimensionSet dims = dimensionsOf(it.field);
        io::DimensionSet dims2 = dims;
        for (double& e : dims2.exponents) e *= 2;
        if (it.vector) {
            writeField(solvers::toFieldData(*it.vMean, dims));
            if (it.vPrime2Diag) {
                // symmTensor XX XY XZ YY YZ ZZ from the diagonal and
                // off-diagonal vectors.
                io::FieldData d = solvers::toFieldData(*it.vPrime2Diag, dims2);
                const io::FieldData o = solvers::toFieldData(*it.vPrime2Off, dims2);
                auto merge = [](const std::vector<double>& dg, const std::vector<double>& od) {
                    std::vector<double> r;
                    r.reserve(2 * dg.size());
                    for (std::size_t i = 0; i + 2 < dg.size(); i += 3) {
                        r.insert(r.end(), {dg[i], od[i], od[i + 1], dg[i + 1], od[i + 2], dg[i + 2]});
                    }
                    return r;
                };
                d.name = it.prime2MeanName;
                d.className = "volSymmTensorField";
                d.nComponents = 6;
                d.internal = merge(d.internal, o.internal);
                for (std::size_t p = 0; p < d.patches.size(); ++p) {
                    if (d.patches[p].hasValue) d.patches[p].value = merge(d.patches[p].value, o.patches[p].value);
                }
                writeField(d);
            }
        } else {
            writeField(solvers::toFieldData(*it.sMean, dims));
            if (it.sPrime2) writeField(solvers::toFieldData(*it.sPrime2, dims2));
        }
    }
    // OpenFOAM 13: each field's totalIter and totalTime in
    // <time>/uniform/<name>Properties (every processor writes its own).
    if (io::foundationDialect() && !items_.empty()) {
        io::WriteOptions opts = host_.caseRef().control().writeOptions();
        const std::string& tn = host_.timeName();
        std::string body;
        for (const auto& it : items_) {
            body += it.field + "\n{\n    totalIter       " + std::to_string(it.count) + ";\n    totalTime       ";
            io::appendScalar(body, it.totalTime, opts.precision);
            body += ";\n}\n\n";
        }
        const std::string dir = host_.caseRef().dataDir() + "/" + tn + "/uniform";
        std::filesystem::create_directories(dir);
        io::writeFileContents(
            dir + "/" + name_ + "Properties",
            io::fileHeader("dictionary", tn + "/uniform", name_ + "Properties", opts) + body + io::fileFooter(), false);
    }
    if (restartOnOutput_) restartAverages();
}

void FieldAverage::restartAverages() {
    if (log_) {
        host_.log() << "    Restarting averaging at time " << (io::foundationDialect() ? host_.timeName() : host_.num(host_.timeToUserTime(host_.time())))
                    << (io::foundationDialect() ? "\n" : "\n\n");
    }
    for (auto& it : items_) {
        // The next step's weight is then 1: the means become the field and
        // the variances zero.
        it.count = 0;
        it.totalTime = 0;
        it.windowTimes.clear();
        it.windowS.clear();
        it.windowV.clear();
    }
}

// ============================================================== vorticity, Q

VelocityGradientField::VelocityGradientField(Host& host, std::string name, const io::Dictionary& dict, bool Q)
    : FunctionObject(host, std::move(name), dict), Q_(Q) {
    // Q is a fieldExpression in every OpenFOAM (v1912 included): the
    // velocity is `field`, default U.
    UName_ = dict.getOrDefault<std::string>("field", host.U().name());
    if (!Q && dict.found("U")) UName_ = dict.get<std::string>("U");
    resultName_ = dict.getOrDefault<std::string>("result", Q ? "Q" : "vorticity");
    if (UName_ != host.U().name()) {
        throw std::runtime_error("function object " + name_ + ": field " + UName_ + " is not a velocity field here");
    }
}

void VelocityGradientField::execute() {
    const fv::volVectorField& U = host_.U();
    // Q is fvc::grad(U); vorticity is fvc::curl(U), whose gradient takes the
    // "curl(U)" scheme (in every OpenFOAM version).
    const auto G = fv::fvc::grad(U, host_.schemes().grad((Q_ ? "grad(" : "curl(") + U.name() + ")"));
    if (Q_) {
        if (!q_) {
            q_ = std::make_unique<fv::volScalarField>(host_.context(), resultName_, scalar(0), "calculated");
            publish(*q_);
        }
        curlOrQ(G.internal().size(), G.internal().data(), nullptr, q_->internal().data());
        curlOrQ(G.boundary().size(), G.boundary().data(), nullptr, q_->boundary().data());
        correctLocalCoupled(*q_);
    } else {
        if (!curl_) {
            curl_ = std::make_unique<fv::volVectorField>(host_.context(), resultName_, Vec3{}, "calculated");
            publish(*curl_);
        }
        curlOrQ(G.internal().size(), G.internal().data(), curl_->internal().data(), nullptr);
        curlOrQ(G.boundary().size(), G.boundary().data(), curl_->boundary().data(), nullptr);
        correctLocalCoupled(*curl_);
    }
}

void VelocityGradientField::write() {
    if (!q_ && !curl_) execute();
    if (log_)
        host_.log() << "    functionObjects::" << (Q_ ? "Q " : "vorticity ") << name_
                    << " writing field: " << resultName_ << "\n";
    if (Q_) {
        writeField(solvers::toFieldData(*q_, solvers::dimensions(0, 0, -2)));
    } else {
        writeField(solvers::toFieldData(*curl_, solvers::dimensions(0, 0, -1)));
    }
}

// ============================================================== momentumError

MomentumError::MomentumError(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    auto check = [&](const char* key, const std::string& have) {
        const std::string n = dict.getOrDefault<std::string>(key, key);
        if (n != have)
            throw std::runtime_error("function object " + name_ + ": " + key + " " + n + " is not the solver's " +
                                     have);
    };
    check("p", host.p().name());
    check("U", host.U().name());
    check("phi", host.phi().name());
    if (dict.found("cellZones")) {
        zones_ = dict.get<std::vector<std::string>>("cellZones");
        nLayers_ = dict.getOrDefault<label>("nLayers", 0);
        if (nLayers_ < 0) throw std::runtime_error("function object " + name_ + ": nLayers must not be negative");
    } else {
        (void)dict.findEntry("nLayers");
    }
}

void MomentumError::execute() {
    const fv::FvContext& ctx = host_.context();
    const bool rhoW = host_.compressible() && host_.rho();
    // rho nuEff (cells and boundary faces).
    fv::volScalarField g(ctx, rhoW ? "(rho*nuEff)" : "nuEff", scalar(0), "calculated");
    {
        const fv::volScalarField& nuEff = host_.turbulence().nuEff();
        g.internal() = nuEff.internal().clone();
        g.boundary() = nuEff.boundary().clone();
        if (rhoW) {
            const fv::volScalarField& rho = *host_.rho();
            const scalar* rc = rho.internal().data();
            const scalar* rb = rho.boundary().data();
            scalar* gc = g.internal().data();
            scalar* gb = g.boundary().data();
            parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { gc[c] *= rc[c]; });
            parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { gb[b] *= rb[b]; });
        }
        g.updateGhosts();
    }
    if (zones_.empty()) {
        auto e = compute(ctx, host_.U(), host_.p(), host_.phi(), g, "momentError");
        if (!err_) {
            err_ = std::move(e);
            publish(*err_);
        } else {
            err_->internal() = e->internal().clone();
            err_->boundary() = e->boundary().clone();
        }
        return;
    }
    // cellZones: on the zones' sub-mesh, from the fields interpolated there
    // (v2412 calcMomentError with zoneSubSet).
    if (!sub_)
        sub_ = std::make_unique<ZoneSubMesh>(host_.polyMesh(), host_.caseRef().meshExtras(), zones_, nLayers_,
                                             "functions/" + name_);
    const ZoneSubMesh& z = *sub_;
    const fv::volVectorField U = z.interpolate(host_.U(), host_.U().name());
    const fv::volScalarField p = z.interpolate(host_.p(), host_.p().name());
    const fv::surfaceScalarField phi = z.interpolate(host_.phi());
    const fv::volScalarField gs = z.interpolate(g, g.name());
    const auto e = compute(z.context(), U, p, phi, gs, "momentErrorMap");
    if (!err_) {
        err_ = std::make_unique<fv::volVectorField>(ctx, "momentErrorMap", Vec3{}, "calculated");
        publish(*err_);
    }
    err_->setInternal(z.mapToZone(*e, ctx.nCells()));
}

namespace {
// s dev2(T(a)): dev2(A) = A - (2/3) tr(A) I.
VELA_HD inline Tensor scaledDev2T(scalar s, const Tensor& a) {
    Tensor t = transpose(a);
    const scalar d = scalar(2) / scalar(3) * tr(t);
    t.xx -= d;
    t.yy -= d;
    t.zz -= d;
    return s * t;
}
}  // namespace

std::unique_ptr<fv::volVectorField> MomentumError::compute(const fv::FvContext& ctx, const fv::volVectorField& U,
                                                           const fv::volScalarField& p,
                                                           const fv::surfaceScalarField& phi,
                                                           const fv::volScalarField& g, const std::string& name) const {
    const fv::FvSchemes& sc = host_.schemes();
    const fv::GradScheme gradU = sc.grad("grad(" + U.name() + ")");
    const auto G = fv::fvc::grad(U, gradU);
    // (rho nuEff) dev2(T(grad(U))): dev2(A) = A - (2/3) tr(A) I.
    fv::volTensorField tau(ctx, "tau", fv::volTensorField::Unset{}, "calculated");
    {
        const scalar* gc = g.internal().data();
        const scalar* gb = g.boundary().data();
        const Tensor* Gc = G.internal().data();
        const Tensor* Gb = G.boundary().data();
        Tensor* tc = tau.internal().data();
        Tensor* tb = tau.boundary().data();
        parallel_for(ctx.nCells(), VELA_LAMBDA(label c) { tc[c] = scaledDev2T(gc[c], Gc[c]); });
        parallel_for(ctx.nBoundaryFaces(), VELA_LAMBDA(label b) { tb[b] = scaledDev2T(gb[b], Gb[b]); });
        tau.updateGhosts();
    }
    const auto divTau = fv::fvc::div(tau);
    const auto lap = fv::fvc::laplacian(g, U, sc.laplacian("laplacian(nuEff,U)"), gradU);
    const auto conv = fv::fvc::div(phi, U, sc.div("div(" + phi.name() + "," + U.name() + ")"), gradU);
    const auto gp = fv::fvc::grad(p, sc.grad("grad(" + p.name() + ")"));
    std::unique_ptr<fv::volVectorField> err = std::make_unique<fv::volVectorField>(ctx, name, Vec3{}, "calculated");
    auto sum = [](label n, const Vec3* a, const Vec3* b, const Vec3* d, const Vec3* l, Vec3* o) {
        parallel_for(n, VELA_LAMBDA(label i) { o[i] = a[i] + b[i] + (-d[i] - l[i]); });
    };
    sum(ctx.nCells(), conv.internal().data(), gp.internal().data(), divTau.internal().data(), lap.internal().data(),
        err->internal().data());
    sum(ctx.nBoundaryFaces(), conv.boundary().data(), gp.boundary().data(), divTau.boundary().data(),
        lap.boundary().data(), err->boundary().data());
    return err;
}

void MomentumError::write() {
    if (!err_) execute();
    if (log_)
        host_.log() << "    functionObjects::momentumError " << name_ << " writing field: " << err_->name() << "\n";
    const bool mass = host_.compressible() && host_.rho();
    writeField(solvers::toFieldData(*err_, mass ? solvers::dimensions(1, -2, -2) : solvers::dimensions(0, 1, -2)));
}

// ============================================================== exprField

ExprField::ExprField(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string where = "functions/" + name_;
    field_ = dict.get<std::string>("field");
    const std::string action = dict.getOrDefault<std::string>("action", "new");
    if (action == "modify")
        modify_ = true;
    else if (action == "none")
        none_ = true;
    else if (action != "new")
        throw std::runtime_error(where + ": unknown action " + action + " (none, new, modify)");
    namespace ex = utilities::expr;
    const int prec = 6;
    expression_ = ex::expandExpression(dict.get<std::string>("expression"), dict, nullptr, prec, "exprField");
    if (modify_ && dict.found("fieldMask"))
        mask_ = ex::expandExpression(dict.get<std::string>("fieldMask"), dict, nullptr, prec, "exprField");
    else
        dict.findEntry("fieldMask");
    if (dict.found("variables")) variables_ = ex::variableStrings(dict, nullptr, prec, "exprField");
    if (dict.found("dimensions")) {
        io::TokenStream ts(dict.lookupStream("dimensions"), dict.path() + "/dimensions");
        dims_ = io::readDimensions(ts);
        hasDims_ = true;
    }
    if (dict.getOrDefault<bool>("autowrite", false))
        io::refuse("functionObjects", where + ": exprField autowrite true");
    if (!dict.getOrDefault<bool>("store", true)) io::refuse("functionObjects", where + ": exprField store false");
    // The scoped name (prefix ignored by modify, as OpenFOAM).
    if (dict.getOrDefault<bool>("useNamePrefix", false) && !modify_) field_ = name_ + ":" + field_;
    // Preloaded fields only matter in post-processing.
    dict.findEntry("readFields");
    for (const char* k : {"functions", "functions<scalar>", "functions<vector>"})
        if (dict.found(k)) io::refuse("functionObjects", where + ": exprField " + k);
}

void ExprField::perform() {
    namespace ex = utilities::expr;
    if (none_) return;
    const fv::FvContext& ctx = host_.context();
    const PolyMesh& pm = host_.polyMesh();
    const MeshGeometry& g = ctx.mesh().hostGeometry();
    // FvMesh numbering (hostGeometry, boundary data): the PolyMesh patch
    // starts do not count the coupled faces moved after the internal faces.
    std::vector<label> starts;
    for (const Patch& p : ctx.patches()) starts.push_back(p.start);
    if (faceCentres_.empty()) {
        for (std::size_t pi = 0; pi < pm.patches.size(); ++pi) {
            const Patch& p = pm.patches[pi];
            std::vector<double> c;
            if (p.type != "empty")
                for (label i = 0; i < p.size; ++i) {
                    const Vec3 x = g.faceCentres[static_cast<std::size_t>(starts[pi] + i)];
                    c.insert(c.end(), {static_cast<double>(x.x), static_cast<double>(x.y), static_cast<double>(x.z)});
                }
            faceCentres_.push_back(std::move(c));
        }
    }
    const label nIn = ctx.nInternalFaces();
    auto values = [&](const auto* f, ex::VolValue& out) {
        using V = std::decay_t<decltype(f->internal().data()[0])>;
        constexpr int nc = std::is_same_v<V, Vec3> ? 3 : 1;
        out.kind = nc == 3 ? ex::Kind::vector : ex::Kind::scalar;
        auto flat = [&](const V* d, label n, std::vector<double>& o) {
            std::vector<V> h(static_cast<std::size_t>(n));
            if (n > 0) mem::copyBackendToHost(h.data(), d, sizeof(V) * static_cast<std::size_t>(n));
            for (const V& x : h) {
                if constexpr (nc == 3)
                    o.insert(o.end(), {static_cast<double>(x.x), static_cast<double>(x.y), static_cast<double>(x.z)});
                else
                    o.push_back(static_cast<double>(x));
            }
        };
        flat(f->internal().data(), ctx.nCells(), out.cells);
        for (std::size_t pi = 0; pi < pm.patches.size(); ++pi) {
            const Patch& p = pm.patches[pi];
            std::vector<double> pv;
            if (p.type != "empty") flat(f->boundary().data() + (starts[pi] - nIn), p.size, pv);
            out.patches.push_back(std::move(pv));
        }
        out.known.assign(out.patches.size(), 1);
    };
    ex::VolContext ec;
    ec.mesh = &pm;
    ec.geom = &g;
    ec.time = host_.time();
    ec.faceCentres = &faceCentres_;
    ec.geomPatchStarts = &starts;
    ec.tool = "exprField";
    ec.field = [&](const std::string& n, int patch, ex::VolValue& out) {
        if (patch >= 0) return false;
        if (const fv::volScalarField* f = scalarField(n)) {
            values(f, out);
            return true;
        }
        if (const fv::volVectorField* f = vectorField(n)) {
            values(f, out);
            return true;
        }
        return false;
    };
    ec.cellZone = [this](const std::string& n, std::vector<label>& cells) {
        for (const io::Zone& z : host_.caseRef().meshExtras().cellZones)
            if (z.name == n) {
                cells = z.labels;
                return true;
            }
        return false;
    };
    ex::VolDriver driver(ec);
    driver.addVariables(variables_);
    std::vector<double> mask;
    if (modify_ && !mask_.empty() && mask_ != "true" && mask_ != "1") {
        const ex::VolValue m = driver.parse(mask_);
        if (m.kind != ex::Kind::logical)
            throw std::runtime_error("functions/" + name_ + ": field-mask: " + mask_ +
                                     " does not evaluate to a logical expression");
        mask = m.cells;
    }
    const ex::VolValue v = driver.parse(expression_);
    if (v.kind == ex::Kind::logical)
        io::refuse("functionObjects", "functions/" + name_ + ": exprField with a logical expression");
    fv::volScalarField* sOut = nullptr;
    fv::volVectorField* vOut = nullptr;
    if (s_ || v_ || modify_) {
        // An earlier exprField's field (or this one's).
        sOut = s_ ? s_.get() : const_cast<fv::volScalarField*>(scalarField(field_));
        vOut = v_ ? v_.get() : const_cast<fv::volVectorField*>(vectorField(field_));
        if (!sOut && !vOut) throw std::runtime_error("functions/" + name_ + ": exprField: missing-field: " + field_);
        if (modify_ && !host_.functionObjectScalars.count(field_) && !host_.functionObjectVectors.count(field_))
            io::refuse("functionObjects", "functions/" + name_ + ": exprField modify of " + field_ +
                                              " (only fields of earlier exprField function objects)");
    } else {
        if (scalarField(field_) || vectorField(field_))
            io::refuse("functionObjects", "functions/" + name_ + ": exprField new over the existing field " + field_);
        // The driver's result fields are dimensionless (v2412).
        io::DimensionSet d;
        if (hasDims_) d = dims_;
        if (v.kind == ex::Kind::vector) {
            v_ = std::make_unique<fv::volVectorField>(ctx, field_, Vec3{}, "zeroGradient");
            vOut = v_.get();
            publish(*v_, &d);
        } else {
            s_ = std::make_unique<fv::volScalarField>(ctx, field_, scalar(0), "zeroGradient");
            sOut = s_.get();
            publish(*s_, &d);
        }
    }
    if ((v.kind == ex::Kind::vector) != (vOut != nullptr))
        throw std::runtime_error("functions/" + name_ + ": exprField: the expression's type differs from field " +
                                 field_);
    auto apply = [&](auto* out) {
        using V = std::decay_t<decltype(out->internal().data()[0])>;
        constexpr int nc = std::is_same_v<V, Vec3> ? 3 : 1;
        const label n = ctx.nCells();
        std::vector<V> cells(static_cast<std::size_t>(n));
        mem::copyBackendToHost(cells.data(), out->internal().data(), sizeof(V) * static_cast<std::size_t>(n));
        label changed = 0;
        for (label c = 0; c < n; ++c) {
            if (!mask.empty() && mask[static_cast<std::size_t>(c)] < 0.5) continue;
            ++changed;
            const double* x = &v.cells[static_cast<std::size_t>(c) * nc];
            if constexpr (nc == 3)
                cells[c] = Vec3(static_cast<scalar>(x[0]), static_cast<scalar>(x[1]), static_cast<scalar>(x[2]));
            else
                cells[c] = static_cast<scalar>(x[0]);
        }
        out->setInternal(cells);
        out->correctBoundaryConditions();
        if (modify_ && log_) {
            const long long total = parallel::sum(static_cast<long long>(n));
            const long long nSet = parallel::sum(static_cast<long long>(changed));
            host_.log() << name_ << ": set " << (nSet == total ? std::string("all ") : std::to_string(nSet) + " of ")
                        << total << " values (field: " << field_ << ")\n\n";
        }
    };
    if (vOut)
        apply(vOut);
    else
        apply(sOut);
    if (hasDims_) host_.functionObjectDimensions[field_] = dims_;
}

void ExprField::execute() { perform(); }

void ExprField::write() {
    perform();
    if (none_ || (!s_ && !v_ && !modify_)) return;
    const fv::volScalarField* s = s_ ? s_.get() : scalarField(field_);
    const fv::volVectorField* v = v_ ? v_.get() : vectorField(field_);
    const io::DimensionSet d = dimensionsOf(field_);
    if (s)
        writeField(solvers::toFieldData(*s, d, "zeroGradient"));
    else if (v)
        writeField(solvers::toFieldData(*v, d, "zeroGradient"));
}

// ============================================================== syncObjects

SyncObjects::SyncObjects(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string root = dict.getOrDefault<std::string>("root", "");
    if (!root.empty())
        io::refuse("functionObjects",
                   "functions/" + name_ + ": syncObjects root " + root + " (the time database only)");
}

void SyncObjects::execute() {
    if (parallel::multiWorld()) fv::syncMappedDatabases();
}

// ============================================================== readFields

ReadFields::ReadFields(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict), fields_(dict.get<std::vector<std::string>>("fields")) {
    // v2412 readOnStart (default true): the fields are read at the start.
    if (!dict.getOrDefault<bool>("readOnStart", true))
        io::refuse("functionObjects", "functions/" + name_ + ": readFields readOnStart false");
    load(host.startTimeName());
}

void ReadFields::load(const std::string& t) {
    const io::Case& c = host_.caseRef();
    fv::FieldRegistry& reg = host_.context().registry();
    for (const std::string& f : fields_) {
        // (A field the run already holds, such as the solver's phi, stays as it is.)
        if (reg.scalarField(f) || reg.vectorField(f) || reg.surfaceScalar(f) || !c.hasField(f, t)) continue;
        io::FieldData data = c.readField(f, t);
        data.name = f;  // registered by file name, as OpenFOAM
        if (data.className == "volScalarField") {
            scalars_.push_back(
                std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(host_.context(), data)));
            reg.add(*scalars_.back());
        } else if (data.className == "volVectorField") {
            vectors_.push_back(
                std::make_unique<fv::volVectorField>(solvers::makeVolField<Vec3>(host_.context(), data)));
            reg.add(*vectors_.back());
        } else {
            io::refuse("functionObjects", "functions/" + name_ + ": readFields of " + data.className + " " + f +
                                              " is not supported (volScalarField and volVectorField are)");
        }
        host_.log() << "readFields " << name_ << ": reading " << data.className << " " << f << "\n";
    }
}

ReadFields::~ReadFields() {
    fv::FieldRegistry& reg = host_.context().registry();
    for (const auto& f : scalars_) reg.remove(f->name());
    for (const auto& f : vectors_) reg.remove(f->name());
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

namespace {

// rho: per cell for a mass flux (compressible solvers), else null.
void courant(const FvMeshView m, const scalar* phi, const scalar* rho, scalar deltaT, scalar* Co) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            scalar s = 0;
            for (label i = m.cellFaceOffsets[c]; i < m.cellFaceOffsets[c + 1]; ++i) {
                const scalar f = phi[m.cellFaces[i]];
                s += f < 0 ? -f : f;
            }
            // OpenFOAM v1912: ((0.5 deltaT) sum|phi|) / V, then / rho.
            const scalar co = (scalar(0.5) * deltaT) * s / m.V[c];
            Co[c] = rho ? co / rho[c] : co;
        });
}

void halfMagSqr(label n, const Vec3* v, scalar* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = scalar(0.5) * magSqr(v[i]); });
}

// out = a * (p + b * 0.5 rho |U|^2) + c, rho per element (null: 1).
void pressureKernel(label n, const scalar* p, const Vec3* U, const scalar* rho, scalar a, scalar b, scalar c,
                    scalar* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar r = rho ? rho[i] : scalar(1);
            out[i] = a * (p[i] + b * scalar(0.5) * r * magSqr(U[i])) + c;
        });
}

// ESI pressure with hydrostaticMode, in OpenFOAM's order: pRef, +- rhoS
// (g & C - ghRef), + the static or total part, then the coefficient.
// rho: the density field (null: rhoInf); pScale: rhoInf for a kinematic p.
struct HydroPressure {
    scalar pRef, ghRef, rhoInf, pScale, pInf, pDyn;
    Vec3 g;
    int sign;
    bool total;
    bool coeff;
};
void hydroPressureKernel(label n, const HydroPressure h, const Vec3* C, const scalar* p, const Vec3* U,
                         const scalar* rho, scalar* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar rs = rho ? rho[i] : h.rhoInf;
            scalar r = h.pRef;
            const scalar gh = rs * (dot(h.g, C[i]) - h.ghRef);
            r = h.sign > 0 ? r + gh : r - gh;
            const scalar tp = h.pScale * p[i];
            r += h.total ? tp + rs * (scalar(0.5) * magSqr(U[i])) : tp;
            if (h.coeff) {
                r -= h.pInf;
                r /= h.pDyn;
            }
            out[i] = r;
        });
}

void isentropicKernel(label n, thermo::ThermoProperties props, const scalar* p, const Vec3* U, const scalar* rho,
                      const scalar* T, scalar pRef, scalar* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar g = props.gamma(p[i], T[i]);
            const scalar Ma2 = magSqr(U[i]) * rho[i] / (g * p[i]);
            out[i] = pRef + p[i] * pow(1 + (g - 1) / 2 * Ma2, g / (g - 1));
        });
}

}  // namespace

DerivedField::DerivedField(Host& host, std::string name, const io::Dictionary& dict, Kind kind)
    : FunctionObject(host, std::move(name), dict), kind_(kind) {
    // CourantNo needs only the flux (postProcess may have no velocity).
    UName_ = dict.getOrDefault<std::string>("U", kind == Kind::CourantNo && !host.hasU() ? "U" : host.U().name());
    if (kind == Kind::CourantNo) {
        // (OpenFOAM's fieldExpression `field`, default phi)
        phiName_ = dict.getOrDefault<std::string>("field", dict.getOrDefault<std::string>("phi", "phi"));
        resultName_ = dict.getOrDefault<std::string>("result", "Co");
        // rho is read always and used only with a mass flux, as in OpenFOAM.
        const std::string rhoName = dict.getOrDefault<std::string>("rho", "rho");
        if (host.compressible() && rhoName != "rho") {
            throw std::runtime_error(dict.path() + ": rho " + dict.get<std::string>("rho") +
                                     " (the density field is rho)");
        }
        if (phiName_ != "phi") throw std::runtime_error(dict.path() + ": phi " + phiName_ + " is not a flux here");
    } else if (kind == Kind::enstrophy) {
        resultName_ = dict.getOrDefault<std::string>("result", "enstrophy");
        if (dict.found("field")) UName_ = dict.get<std::string>("field");
    } else {
        // OpenFOAM 13/14: a field expression of `field` (default p), and calcTotal and calcCoeff
        // are required switches (no mode). ESI: p, and without a mode the 1812 switches.
        std::string mode = "static";
        if (io::foundationDialect()) {
            pName_ = dict.getOrDefault<std::string>("field", "p");
            for (const char* k : {"calcTotal", "calcCoeff"})
                if (!dict.found(k)) throw std::runtime_error(dict.path() + ": " + k + " is required (OpenFOAM 13/14)");
            const bool tot = dict.get<bool>("calcTotal");
            const bool cof = dict.get<bool>("calcCoeff");
            mode = std::string(tot ? "total" : "static") + (cof ? "Coeff" : "");
        } else if (const io::Entry* e = dict.findEntry("mode")) {
            pName_ = dict.getOrDefault<std::string>("p", "p");
            mode = dict.get<std::string>("mode");
            (void)e;
        } else {
            pName_ = dict.getOrDefault<std::string>("p", "p");
            const bool tot = dict.getOrDefault<bool>("calcTotal", false);
            const bool cof = dict.getOrDefault<bool>("calcCoeff", false);
            mode = std::string(tot ? "total" : "static") + (cof ? "Coeff" : "");
        }
        static const char* modes[] = {"static", "total", "isentropic", "staticCoeff", "totalCoeff"};
        if (std::find(std::begin(modes), std::end(modes), mode) == std::end(modes)) {
            throw std::runtime_error(dict.path() + ": mode " + mode +
                                     " (static, total, isentropic, staticCoeff or totalCoeff)");
        }
        isentropic_ = mode == "isentropic";
        if (isentropic_ && !host.thermo()) {
            throw std::runtime_error(dict.path() + ": mode isentropic needs a thermophysical model");
        }
        total_ = mode.rfind("total", 0) == 0;
        coeff_ = mode.find("Coeff") != std::string::npos;
        const std::string rho = dict.getOrDefault<std::string>("rho", host.compressible() ? "rho" : "rhoInf");
        if (host.compressible()) {
            // p is in Pa: the static pressure is p itself and the dynamic
            // pressure takes the density field (OpenFOAM v1912, matched
            // black-box).
            if (rho != "rho" && rho != "rhoInf") {
                throw std::runtime_error(dict.path() + ": rho " + rho + " (rho or rhoInf)");
            }
            rhoField_ = rho == "rho";
            rhoInf_ = rhoField_ ? dict.getOrDefault<double>("rhoInf", 1.0) : dict.get<double>("rhoInf");
        } else {
            if (rho != "rhoInf") {
                throw std::runtime_error(dict.path() + ": rho " + rho + " (incompressible solvers need rho rhoInf)");
            }
            rhoInf_ = dict.get<double>("rhoInf");
        }
        pRef_ = dict.getOrDefault<double>("pRef", 0.0);
        if (coeff_) {
            pInf_ = dict.get<double>("pInf");
            UInf_ = dict.get<Vec3>("UInf");
        }
        // ESI (v1912, v2412): hydrostaticMode add/subtract adds or removes
        // rho (g & C - ghRef), ghRef = (g & |g_i|/|g|) hRef; g and hRef from
        // the dictionary or constant/g and constant/hRef. The result name
        // gets +rgh or -rgh before _coeff.
        if (!io::foundationDialect()) {
            const std::string hm = dict.getOrDefault<std::string>("hydrostaticMode", "none");
            if (hm != "none" && hm != "add" && hm != "subtract")
                throw std::runtime_error(dict.path() + ": hydrostaticMode " + hm + " (none, add or subtract)");
            hydro_ = hm == "add" ? 1 : hm == "subtract" ? -1 : 0;
            if (hydro_ != 0 && isentropic_)
                io::refuse("pressure", dict.path() + ": mode isentropic with hydrostaticMode " + hm);
            if (hydro_ != 0) {
                namespace fs = std::filesystem;
                io::ParseOptions po;
                po.caseDir = host.caseRef().dir();
                auto uniform = [&](const char* key, const char* file) -> const io::Dictionary {
                    const fs::path f = fs::path(host.caseRef().constantDir()) / file;
                    if (!fs::exists(f))
                        throw std::runtime_error(dict.path() + ": hydrostaticMode " + hm + " needs " + key +
                                                 " in the dictionary or constant/" + file);
                    return io::readDictionary(f.string(), po);
                };
                if (dict.found("g"))
                    hydroG_ = dict.get<Vec3>("g");
                else
                    hydroG_ = uniform("g", "g").get<Vec3>("value");
                double hRef = 0;
                if (dict.found("hRef"))
                    hRef = dict.get<double>("hRef");
                else
                    hRef = uniform("hRef", "hRef").get<double>("value");
                const double mg = std::sqrt(double(dot(hydroG_, hydroG_)));
                if (mg <= 0) throw std::runtime_error(dict.path() + ": hydrostaticMode with g = 0");
                // g & (cmptMag(g)/mag(g)), then times hRef (OpenFOAM's order)
                hydroGhRef_ = (double(hydroG_.x) * (std::abs(double(hydroG_.x)) / mg) +
                               double(hydroG_.y) * (std::abs(double(hydroG_.y)) / mg) +
                               double(hydroG_.z) * (std::abs(double(hydroG_.z)) / mg)) *
                              hRef;
            }
        }
        const std::string def = std::string(isentropic_ ? "isentropic("
                                            : total_    ? "total("
                                                        : "static(") +
                                pName_ + ")" + (hydro_ > 0 ? "+rgh" : hydro_ < 0 ? "-rgh" : "") +
                                (coeff_ ? "_coeff" : "");
        resultName_ = dict.getOrDefault<std::string>("result", def);
    }
    // The static modes never read U (v1912 looks it up only for total and
    // isentropic pressure), so any name passes there.
    if (kind_ != Kind::CourantNo && UName_ != host.U().name() && (kind_ != Kind::pressure || total_ || isentropic_))
        throw std::runtime_error(dict.path() + ": " + UName_ + " is not the velocity here");
}

void DerivedField::execute() {
    if (!result_) {
        result_ = std::make_unique<fv::volScalarField>(host_.context(), resultName_, scalar(0),
                                                       kind_ == Kind::CourantNo ? "zeroGradient" : "calculated");
        publish(*result_);
    }
    fv::volScalarField& out = *result_;
    if (kind_ == Kind::CourantNo) {
        const fv::volScalarField* rho = host_.compressible() ? host_.findScalarField("rho") : nullptr;
        if (host_.compressible() && !rho) throw std::runtime_error("function object " + name_ + ": no field rho");
        courant(host_.context().mesh().view(), host_.phi().values().data(), rho ? rho->internal().data() : nullptr,
                static_cast<scalar>(host_.deltaT()), out.internal().data());
        out.correctBoundaryConditions();
        return;
    }
    const fv::volVectorField& U = host_.U();
    if (kind_ == Kind::enstrophy) {
        // 0.5 magSqr(fvc::curl(U)): the "curl(U)" gradient scheme.
        const auto G = fv::fvc::grad(U, host_.schemes().grad("curl(" + U.name() + ")"));
        fv::volVectorField c(host_.context(), "curl", Vec3{}, "calculated");
        curlOrQ(G.internal().size(), G.internal().data(), c.internal().data(), nullptr);
        curlOrQ(G.boundary().size(), G.boundary().data(), c.boundary().data(), nullptr);
        halfMagSqr(c.internal().size(), c.internal().data(), out.internal().data());
        halfMagSqr(c.boundary().size(), c.boundary().data(), out.boundary().data());
        correctLocalCoupled(out);
        return;
    }
    const fv::volScalarField* p = host_.findScalarField(pName_);
    if (!p) throw std::runtime_error("function object " + name_ + ": pressure field " + pName_ + " not found");
    if (hydro_ != 0) {
        const bool comp = host_.compressible();
        const fv::volScalarField* rhoF = comp && rhoField_ ? host_.findScalarField("rho") : nullptr;
        if (comp && rhoField_ && !rhoF) throw std::runtime_error("function object " + name_ + ": no field rho");
        HydroPressure h{static_cast<scalar>(pRef_),
                        static_cast<scalar>(hydroGhRef_),
                        static_cast<scalar>(rhoInf_),
                        comp ? scalar(1) : static_cast<scalar>(rhoInf_),
                        static_cast<scalar>(pInf_),
                        static_cast<scalar>(0.5 * rhoInf_ * static_cast<double>(magSqr(UInf_)) + 1e-15),
                        hydroG_,
                        hydro_,
                        total_,
                        coeff_};
        const fv::FvView v = host_.context().view();
        hydroPressureKernel(out.internal().size(), h, v.m.C, p->internal().data(), U.internal().data(),
                            rhoF ? rhoF->internal().data() : nullptr, out.internal().data());
        hydroPressureKernel(out.boundary().size(), h, v.m.Cf + v.m.nInternalFaces, p->boundary().data(),
                            U.boundary().data(), rhoF ? rhoF->boundary().data() : nullptr, out.boundary().data());
        return;
    }
    if (isentropic_) {
        // p (1 + (gamma-1)/2 Ma^2)^(gamma/(gamma-1)) + pRef, Ma = |U| / sqrt(gamma p / rho)
        // with the thermodynamic density (OpenFOAM v1912).
        const thermo::FluidThermo& th = *host_.thermo();
        fv::volScalarField rho(host_.context(), "thermo:rho", scalar(0), "calculated");
        th.rho(rho);
        isentropicKernel(out.internal().size(), th.properties(), p->internal().data(), U.internal().data(),
                         rho.internal().data(), th.T().internal().data(), static_cast<scalar>(pRef_),
                         out.internal().data());
        isentropicKernel(out.boundary().size(), th.properties(), p->boundary().data(), U.boundary().data(),
                         rho.boundary().data(), th.T().boundary().data(), static_cast<scalar>(pRef_),
                         out.boundary().data());
        return;
    }
    // Incompressible: rhoInf (p + 0.5|U|^2 [total]) + pRef. Compressible:
    // p + 0.5 rho |U|^2 [total] + pRef, rho the field or rhoInf.
    const bool comp = host_.compressible();
    const fv::volScalarField* rhoF = comp && rhoField_ ? host_.findScalarField("rho") : nullptr;
    if (comp && rhoField_ && !rhoF) throw std::runtime_error("function object " + name_ + ": no field rho");
    double a = comp ? 1.0 : rhoInf_, c = pRef_;
    double b = total_ ? 1.0 : 0.0;
    if (comp && !rhoField_) b *= rhoInf_;
    if (coeff_) {
        const double pDyn = 0.5 * rhoInf_ * static_cast<double>(magSqr(UInf_));
        a /= pDyn;
        c = (pRef_ - pInf_) / pDyn;
    }
    pressureKernel(out.internal().size(), p->internal().data(), U.internal().data(),
                   rhoF ? rhoF->internal().data() : nullptr, static_cast<scalar>(a), static_cast<scalar>(b),
                   static_cast<scalar>(c), out.internal().data());
    pressureKernel(out.boundary().size(), p->boundary().data(), U.boundary().data(),
                   rhoF ? rhoF->boundary().data() : nullptr, static_cast<scalar>(a), static_cast<scalar>(b),
                   static_cast<scalar>(c), out.boundary().data());
}

void DerivedField::write() {
    if (!result_) execute();
    if (log_)
        host_.log() << "    functionObjects::" << type() << " " << name_ << " writing field: " << resultName_ << "\n";
    if (kind_ == Kind::CourantNo) {
        writeField(solvers::toFieldData(*result_, solvers::dimensions(0, 0, 0), "zeroGradient"));
    } else if (kind_ == Kind::enstrophy) {
        writeField(solvers::toFieldData(*result_, solvers::dimensions(0, 0, -2)));
    } else {
        writeField(
            solvers::toFieldData(*result_, coeff_ ? solvers::dimensions(0, 0, 0) : solvers::dimensions(1, -1, -2)));
    }
}

WriteObjects::WriteObjects(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    objects_ = dict.get<std::vector<std::string>>("objects");
    // OpenFOAM Foundation #includeFunc writeObjects(a, b) sets field/fields
    // from its arguments beside objects; writeObjects ignores them.
    if (io::foundationDialect()) {
        (void)dict.findEntry("field");
        (void)dict.findEntry("fields");
    }
    const std::string opt = dict.getOrDefault<std::string>("writeOption", "anyWrite");
    if (opt != "anyWrite" && opt != "autoWrite") {
        io::notices().approximated(dict.sourceName(), "functions/" + name_ + "/writeOption",
                                   "writeObjects: writeOption " + opt + " is written as anyWrite");
    }
}

void WriteObjects::write() {
    namespace fs = std::filesystem;
    const fs::path dir = fs::path(host_.caseRef().dataDir()) / host_.timeName();
    if (log_) host_.log() << "writeObjects " << name_ << " write:\n";
    for (const std::string& o : objects_) {
        if (log_) host_.log() << "    writing object " << o << "\n";
        if (fs::exists(dir / o)) continue;  // written by the solver or another function object
        const std::array<double, 7>* src = host_.context().registry().modelSource(o);
        if (const fv::volScalarField* sf = host_.context().registry().scalarField(o); src && sf) {
            // An OpenFOAM 13 cached rate (a volScalarField::Internal):
            // written as tmp<name>, cell values only.
            const std::vector<scalar> v = sf->internal().toHost();
            const std::size_t n = static_cast<std::size_t>(host_.context().nCells());
            io::FieldData d;
            d.name = "tmp<" + o + ">";
            d.className = "volScalarField::Internal";
            d.nComponents = 1;
            d.dimensions.exponents = *src;
            d.internalUniform = true;
            for (std::size_t c = 1; c < n && d.internalUniform; ++c) d.internalUniform = v[c] == v[0];
            for (std::size_t c = 0; c < (d.internalUniform ? std::min<std::size_t>(n, 1) : n); ++c)
                d.internal.push_back(double(v[c]));
            writeField(d);
        } else if (const fv::volScalarField* f = host_.findScalarField(o) ? host_.findScalarField(o)
                                                                          : host_.context().registry().scalarField(o)) {
            // Dimensions of the fields a run can hold but not write.
            io::DimensionSet dims = solvers::dimensions(0, 0, 0);
            if (o == "nut" || o == "nuEff" || o == "nuTilda" || o == "nu")
                dims = solvers::dimensions(0, 2, -1);
            else if (o == "p" || o == "k")
                dims = solvers::dimensions(0, 2, -2);
            else if (o == "epsilon")
                dims = solvers::dimensions(0, 2, -3);
            else if (o == "omega")
                dims = solvers::dimensions(0, 0, -1);
            else if (o.rfind("continuityError.", 0) == 0)
                dims = solvers::dimensions(1, -3, -1);
            else if (o.rfind("h.", 0) == 0 || o.rfind("e.", 0) == 0)
                dims = solvers::dimensions(0, 2, -2);
            else if (o.rfind("rho.", 0) == 0)
                dims = solvers::dimensions(1, -3, 0);
            else if (o.rfind("mu.", 0) == 0)
                dims = solvers::dimensions(1, -1, -1);
            else if (o.rfind("psi.", 0) == 0)
                dims = solvers::dimensions(0, -2, 2);
            else if (o.rfind("kappa.", 0) == 0) {
                dims = solvers::dimensions(1, 1, -3);
                dims.exponents[3] = -1;
            }
            // Under the requested name: a phase's thermo field can be found
            // by its OpenFOAM name (h.liquid) while it carries another. A
            // field read at the start keeps that file's conditions.
            const bool read = host_.caseRef().hasField(o, host_.startTimeName());
            io::FieldData d = read ? solvers::toFieldData(*f, readStartField(o)) : solvers::toFieldData(*f, dims);
            d.name = o;
            writeField(d);
        } else if (const std::array<double, 7>* sd = host_.context().registry().modelSource(o);
                   sd && host_.context().registry().vectorField(o)) {
            // An OpenFOAM 13 fvModel source: written as OpenFOAM 13 does,
            // the cell values under "tmp<name>".
            const std::vector<Vec3> v = host_.context().registry().vectorField(o)->internalToHost();
            const std::size_t n = static_cast<std::size_t>(host_.context().nCells());
            io::FieldData d;
            d.name = "tmp<" + o + ">";
            d.className = "volVectorField::Internal";
            d.nComponents = 3;
            d.dimensions.exponents = *sd;
            d.internalUniform = true;
            for (std::size_t c = 1; c < n && d.internalUniform; ++c)
                d.internalUniform = v[c].x == v[0].x && v[c].y == v[0].y && v[c].z == v[0].z;
            for (std::size_t c = 0; c < (d.internalUniform ? std::min<std::size_t>(n, 1) : n); ++c)
                d.internal.insert(d.internal.end(), {double(v[c].x), double(v[c].y), double(v[c].z)});
            writeField(d);
        } else if (const fv::volVectorField* vf = o == "U" && host_.hasU()
                                                       ? &host_.U()
                                                       : host_.context().registry().vectorField(o)) {
            // A vector field (U between write times, ...), under its name,
            // with the conditions of its start-time file when there is one.
            const bool read = host_.caseRef().hasField(o, host_.startTimeName());
            io::FieldData d = read ? solvers::toFieldData(*vf, readStartField(o))
                                   : solvers::toFieldData(*vf, dimensionsOf(o));
            d.name = o;
            writeField(d);
        } else {
            io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/objects/" + o,
                                  "writeObjects: " + o + " is not a field of this run");
        }
    }
    if (log_) host_.log() << "\n";
}

}  // namespace vela::functionObjects
