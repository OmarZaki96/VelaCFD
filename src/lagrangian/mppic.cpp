// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// MPPIC models of a kinematic cloud: the algorithms of OpenFOAM v1912's
// MPPICCloud sub-models (averaging methods, packing, damping and isotropy
// models), written from their documented equations.
#include "vela/lagrangian/mppic.hpp"

#include <algorithm>
#include <cmath>
#include <type_traits>
#include <stdexcept>

#include "buckets.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/tensor.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/lagrangian/kinematic_cloud.hpp"
#include "vela/lagrangian/mppic_kernels.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/parallel/shared_points.hpp"

namespace vela::lagrangian {

namespace {

constexpr scalar kPi = scalar(3.14159265358979323846);

[[noreturn]] void refuse(const std::string& key, const std::string& msg) { io::refuse(key, msg); }

// KinematicParcel::volume and mass.
VELA_HD inline scalar volumeOf(scalar d) { return kPi / scalar(6) * (d * d * d); }
VELA_HD inline scalar massOf(scalar np, scalar rho, scalar d) { return np * (rho * volumeOf(d)); }

int timeScaleKind(const io::Dictionary& d, const std::string& rel, scalar& alphaPacked, scalar& a) {
    const std::string type = d.get<std::string>("type");
    alphaPacked = static_cast<scalar>(d.get<double>("alphaPacked"));
    const double e = d.get<double>("e");
    const double pi = 3.14159265358979323846;
    // The models' constant a (a function static in OpenFOAM).
    if (type == "isotropic") {
        a = static_cast<scalar>(8.0 * std::sqrt(2.0) / (5.0 * pi) * 0.25 * (3.0 - e) * (1.0 + e));
        return 0;
    }
    if (type == "nonEquilibrium") {
        a = static_cast<scalar>(8.0 * std::sqrt(2.0) / (3.0 * pi) * 0.25 * (1.0 - e * e));
        return 1;
    }
    if (type == "equilibrium") {
        a = static_cast<scalar>(16.0 / std::sqrt(3.0 * pi) * 0.25 * (1.0 - e * e));
        return 2;
    }
    refuse("timeScaleModel", rel + ": time scale model " + type + " (isotropic, nonEquilibrium, equilibrium)");
}

}  // namespace

MPPIC::MPPIC(const io::Dictionary& dict, const TrackMesh& mesh, const std::string& rel, const std::string& cloudName,
             const Vec3& g, CloudRandom& rnd)
    : mesh_(mesh), g_(g), rnd_(rnd) {
    if (io::foundationDialect()) small_ = scalar(2.2204460492503131e-16);
    const io::Dictionary& sol = dict.subDict("solution");
    // AveragingMethod::New: required up to v2006 and in OpenFOAM 13/14;
    // "basic" when absent from v2106.
    const std::string am = io::esiSince(2106) && !sol.found("averagingMethod")
                               ? std::string("basic")
                               : sol.get<std::string>("averagingMethod");
    if (am == "dual")
        dual_ = 1;
    else if (am == "basic")
        dual_ = 0;
    else
        refuse("averagingMethod", rel + ": averaging method " + am + " is not supported yet (basic, dual)");

    const io::Dictionary& sm = dict.subDict("subModels");
    const std::string pm = sm.getOrDefault<std::string>("packingModel", "none");
    if (pm == "explicit" || pm == "implicit") {
        packing_ = pm == "explicit" ? 1 : 2;
        const io::Dictionary& cd = sm.subDict(pm + "Coeffs");
        const io::Dictionary& ps = cd.subDict("particleStressModel");
        const std::string pst = ps.get<std::string>("type");
        if (pst != "HarrisCrighton")
            refuse("particleStressModel",
                   rel + ": particle stress model " + pst + " is not supported yet (HarrisCrighton)");
        stressAlphaPacked_ = static_cast<scalar>(ps.get<double>("alphaPacked"));
        pSolid_ = static_cast<scalar>(ps.get<double>("pSolid"));
        beta_ = static_cast<scalar>(ps.get<double>("beta"));
        eps_ = static_cast<scalar>(ps.get<double>("eps"));
    }
    if (pm == "implicit") {
        const io::Dictionary& cd = sm.subDict("implicitCoeffs");
        applyLimiting_ = cd.get<bool>("applyLimiting");
        applyGravity_ = cd.get<bool>("applyGravity");
        alphaMin_ = static_cast<scalar>(cd.get<double>("alphaMin"));
        rhoMin_ = static_cast<scalar>(cd.get<double>("rhoMin"));
        ipd_.alphaName = cloudName + ":alpha";
        ipd_.applyLimiting = applyLimiting_;
        ipd_.applyGravity = applyGravity_;
        ipd_.g = g;
    } else if (pm == "explicit") {
        const io::Dictionary& cd = sm.subDict("explicitCoeffs");
        const io::Dictionary& cl = cd.subDict("correctionLimitingMethod");
        const std::string clt = cl.get<std::string>("type");
        if (clt == "noCorrectionLimiting") {
            limiting_ = 0;
        } else if (clt == "absolute" || clt == "relative") {
            limiting_ = clt == "absolute" ? 1 : 2;
            limitE_ = static_cast<scalar>(cl.get<double>("e"));
        } else {
            refuse("correctionLimitingMethod",
                   rel + ": correction limiting method " + clt + " (noCorrectionLimiting, absolute, relative)");
        }
        if (!dual_)
            refuse("packingModel", rel +
                                       ": the explicit packing model with averagingMethod basic is not supported "
                                       "yet (use dual)");
    } else if (pm != "none") {
        refuse("packingModel", rel + ": packing model " + pm + " is not supported yet (none, explicit, implicit)");
    }
    const std::string dm = sm.getOrDefault<std::string>("dampingModel", "none");
    if (dm == "relaxation") {
        damping_ = 1;
        dampingTs_ = timeScaleKind(sm.subDict("relaxationCoeffs").subDict("timeScaleModel"), rel, dampingAlphaPacked_,
                                   dampingA_);
    } else if (dm != "none") {
        refuse("dampingModel", rel + ": damping model " + dm + " is not supported yet (none, relaxation)");
    }
    const std::string im = sm.getOrDefault<std::string>("isotropyModel", "none");
    if (im == "stochastic") {
        isotropy_ = 1;
        isotropyTs_ = timeScaleKind(sm.subDict("stochasticCoeffs").subDict("timeScaleModel"), rel, isotropyAlphaPacked_,
                                    isotropyA_);
        // The constant is a static of the time scale model's oneByTau: the
        // damping model (evaluated first) sets it if it has the same type.
        if (damping_ && dampingTs_ == isotropyTs_) isotropyA_ = dampingA_;
    } else if (im != "none") {
        refuse("isotropyModel", rel + ": isotropy model " + im + " is not supported yet (none, stochastic)");
    }

    // Cell volumes and the dual (point) volumes: the tets' volumes summed
    // at their face-triangle points, cell by cell and face by face.
    const MeshGeometry& geo = mesh_.geometry();
    const PolyMesh& pmesh = mesh_.mesh();
    V_.assign(geo.cellVolumes);
    if (dual_) {
        std::vector<scalar> vd(static_cast<std::size_t>(pmesh.nPoints()), 0);
        const auto& co = mesh_.cellOffsets();
        const auto& cf = mesh_.cellFaces();
        const auto& base = mesh_.tetBasePtIs();
        for (label c = 0; c < pmesh.nCells; ++c) {
            const Vec3 C = geo.cellCentres[static_cast<std::size_t>(c)];
            for (label j = co[static_cast<std::size_t>(c)]; j < co[static_cast<std::size_t>(c) + 1]; ++j) {
                const label f = cf[static_cast<std::size_t>(j)];
                const label* fv = pmesh.faceVertices.data() + pmesh.faceOffsets[static_cast<std::size_t>(f)];
                const label n =
                    pmesh.faceOffsets[static_cast<std::size_t>(f) + 1] - pmesh.faceOffsets[static_cast<std::size_t>(f)];
                label b = base[static_cast<std::size_t>(f)];
                if (b < 0) b = 0;
                for (label tp = 1; tp < n - 1; ++tp) {
                    label facePt = (tp + b) % n;
                    label otherPt = facePt == n - 1 ? 0 : facePt + 1;
                    if (pmesh.owner[static_cast<std::size_t>(f)] != c) std::swap(facePt, otherPt);
                    const label t0 = fv[b], t1 = fv[facePt], t2 = fv[otherPt];
                    const Vec3 p0 = pmesh.points[static_cast<std::size_t>(t0)];
                    const Vec3 p1 = pmesh.points[static_cast<std::size_t>(t1)];
                    const Vec3 p2 = pmesh.points[static_cast<std::size_t>(t2)];
                    const scalar v = scalar(1.0 / 6.0) * dotOF(crossOF(p0 - C, p1 - C), p2 - C);
                    vd[static_cast<std::size_t>(t0)] += v;
                    vd[static_cast<std::size_t>(t1)] += v;
                    vd[static_cast<std::size_t>(t2)] += v;
                }
            }
        }
        Vdual_.assign(vd);
        buildCyclicGroups();
        if (!cycStart_.empty()) {
            // Dual's constructor syncs the point volumes too.
            std::vector<scalar> h = Vdual_.toHost();
            syncCyclic(h);
            Vdual_.assign(h);
        }
    }
    if (packing_ == 2) {
        // The face area vectors as face::areaNormal sums them: one triangle
        // for a triangle, else the triangles about the mean point.
        std::vector<Vec3> fa(static_cast<std::size_t>(pmesh.nFaces()));
        for (label f = 0; f < pmesh.nFaces(); ++f) {
            const label* fv = pmesh.faceVertices.data() + pmesh.faceOffsets[static_cast<std::size_t>(f)];
            const label n =
                pmesh.faceOffsets[static_cast<std::size_t>(f) + 1] - pmesh.faceOffsets[static_cast<std::size_t>(f)];
            auto P = [&](label k) { return pmesh.points[static_cast<std::size_t>(fv[k])]; };
            if (n == 3) {
                fa[static_cast<std::size_t>(f)] = scalar(0.5) * crossOF(P(1) - P(0), P(2) - P(0));
                continue;
            }
            Vec3 c{0, 0, 0};
            for (label k = 0; k < n; ++k) c += P(k);
            c /= static_cast<scalar>(n);
            Vec3 a{0, 0, 0};
            for (label k = 0; k < n; ++k) {
                const Vec3 next = k < n - 1 ? P(k + 1) : P(0);
                a += scalar(0.5) * crossOF(next - P(k), c - P(k));
            }
            fa[static_cast<std::size_t>(f)] = a;
        }
        faceArea_.assign(fa);
        // The constructor's alpha (theta of the cloud before its parcels are
        // read) is the first step's old level: zero.
        alphaOld_.assign(std::vector<scalar>(static_cast<std::size_t>(pmesh.nCells), scalar(0)));
    }
    for (AvgField<scalar>* f :
         {&volume_, &radius_, &rhoAvg_, &uSqr_, &frequency_, &mass_, &weight_, &work_, &work2_, &dampTau_, &stress_})
        allocate(*f);
    allocate(u_);
    allocate(uTilde_);
}

MPPIC::~MPPIC() = default;

namespace {
Tensor tmul(const Tensor& a, const Tensor& b) {
    return {a.xx * b.xx + a.xy * b.yx + a.xz * b.zx, a.xx * b.xy + a.xy * b.yy + a.xz * b.zy,
            a.xx * b.xz + a.xy * b.yz + a.xz * b.zz, a.yx * b.xx + a.yy * b.yx + a.yz * b.zx,
            a.yx * b.xy + a.yy * b.yy + a.yz * b.zy, a.yx * b.xz + a.yy * b.yz + a.yz * b.zz,
            a.zx * b.xx + a.zy * b.yx + a.zz * b.zx, a.zx * b.xy + a.zy * b.yy + a.zz * b.zy,
            a.zx * b.xz + a.zy * b.yz + a.zz * b.zz};
}
}  // namespace

// The coupled point groups of the cyclic patches (cyclicPolyPatch::
// coupledPoints: face i of one side against face i of the other, vertex j
// against vertex (n - j) % n), joined over all cyclic pairs, so a point on
// two cyclic pairs (an edge of a doubly periodic box) groups its four
// copies.
void MPPIC::buildCyclicGroups() {
    using sz = std::size_t;
    const PolyMesh& m = mesh_.mesh();
    const label np = m.nPoints();
    struct Edge {
        label to;
        Tensor F;  // value at `from` (its frame) = F . value at `to`
    };
    std::vector<std::vector<Edge>> adj(static_cast<sz>(np));
    bool any = false;
    for (std::size_t pi = 0; pi < m.patches.size(); ++pi) {
        const Patch& p = m.patches[pi];
        if (p.type != "cyclic" || p.size == 0) continue;
        std::size_t ni = m.patches.size();
        for (std::size_t k = 0; k < m.patches.size(); ++k)
            if (m.patches[k].name == p.coupling.neighbourPatch) ni = k;
        if (ni == m.patches.size() || ni < pi || m.patches[ni].size != p.size) continue;
        const Patch& n = m.patches[ni];
        bool identity = true;
        const Tensor F = cyclicForwardTransform(m, mesh_.geometry(), p, n, identity);
        // Rotational cyclics turn the dual averages of vectors: not checked
        // against OpenFOAM yet.
        if (!identity)
            refuse("patches", "MPPIC parcels on rotational cyclic patch " + p.name + " are not supported yet");
        for (label i = 0; i < p.size; ++i) {
            const label fa = p.start + i, fb = n.start + i;
            const label na = m.faceSize(fa);
            if (na != m.faceSize(fb)) continue;
            const label* va = m.face(fa);
            const label* vb = m.face(fb);
            for (label j = 0; j < na; ++j) {
                const label a = va[j], b = vb[(na - j) % na];
                adj[static_cast<sz>(a)].push_back({b, F});
                adj[static_cast<sz>(b)].push_back({a, transpose(F)});
                any = true;
            }
        }
    }
    if (!any) return;
    const Tensor I{1, 0, 0, 0, 1, 0, 0, 0, 1};
    std::vector<char> seen(static_cast<sz>(np), 0);
    cycR_.assign(static_cast<sz>(np), I);
    for (label p0 = 0; p0 < np; ++p0) {
        if (seen[static_cast<sz>(p0)] || adj[static_cast<sz>(p0)].empty()) continue;
        // p0 is the group's lowest label (ascending scan): its frame.
        std::vector<label> group{p0}, queue{p0};
        seen[static_cast<sz>(p0)] = 1;
        for (std::size_t q = 0; q < queue.size(); ++q) {
            const label x = queue[q];
            for (const Edge& e : adj[static_cast<sz>(x)]) {
                if (seen[static_cast<sz>(e.to)]) continue;
                seen[static_cast<sz>(e.to)] = 1;
                // value in p0's frame = R_x . value at x = R_x . F . value at e.to
                cycR_[static_cast<sz>(e.to)] = tmul(cycR_[static_cast<sz>(x)], e.F);
                queue.push_back(e.to);
                group.push_back(e.to);
            }
        }
        std::sort(group.begin() + 1, group.end());
        cycStart_.push_back(static_cast<label>(cycPoints_.size()));
        cycPoints_.insert(cycPoints_.end(), group.begin(), group.end());
    }
    cycStart_.push_back(static_cast<label>(cycPoints_.size()));
}

// globalMeshData::syncPointData with plusEqOp over the cyclic groups: the
// first point's value plus the others' (turned into its frame), then the
// sum back to every point (turned into each one's frame).
template <class T>
void MPPIC::syncCyclic(std::vector<T>& v) const {
    if (cycStart_.empty()) return;
    for (std::size_t g = 0; g + 1 < cycStart_.size(); ++g) {
        const label b = cycStart_[g], e = cycStart_[g + 1];
        T sum = v[static_cast<std::size_t>(cycPoints_[static_cast<std::size_t>(b)])];
        for (label k = b + 1; k < e; ++k) {
            const label p = cycPoints_[static_cast<std::size_t>(k)];
            if constexpr (std::is_same_v<T, Vec3>)
                sum += dot(cycR_[static_cast<std::size_t>(p)], v[static_cast<std::size_t>(p)]);
            else
                sum += v[static_cast<std::size_t>(p)];
        }
        for (label k = b; k < e; ++k) {
            const label p = cycPoints_[static_cast<std::size_t>(k)];
            if constexpr (std::is_same_v<T, Vec3>)
                v[static_cast<std::size_t>(p)] = dot(transpose(cycR_[static_cast<std::size_t>(p)]), sum);
            else
                v[static_cast<std::size_t>(p)] = sum;
        }
    }
}

void MPPIC::setProcessorPatches(const std::vector<parallel::ProcessorPatch>& patches) {
    if (!dual_) return;
    if (parallel::rotationalProcessorCyclics(patches, mesh_.geometry()))
        refuse("patches", "MPPIC parcels on rotational cyclic patches split between processors are not supported yet");
    shared_ = std::make_unique<parallel::SharedPoints>(mesh_.mesh(), patches, true);
    // Dual: the point volumes summed over the processors sharing a point.
    const auto h = Vdual_.toHost();
    std::vector<double> v(h.begin(), h.end());
    shared_->sum(v, 1);
    Vdual_.assign(std::vector<scalar>(v.begin(), v.end()));
}

template <class T>
void MPPIC::syncDual(AvgField<T>& f) const {
    if (dual_ && !cycStart_.empty()) {
        std::vector<T> h = f.dual.toHost();
        syncCyclic(h);
        f.dual.assign(h);
    }
    if (!dual_ || !shared_) return;
    constexpr int nComp = sizeof(T) / sizeof(scalar);
    const auto h = f.dual.toHost();
    std::vector<double> v(h.size() * nComp);
    for (std::size_t i = 0; i < h.size(); ++i) {
        const scalar* p = reinterpret_cast<const scalar*>(&h[i]);
        for (int k = 0; k < nComp; ++k) v[i * nComp + k] = static_cast<double>(p[k]);
    }
    shared_->sum(v, nComp);
    std::vector<T> out(h.size());
    for (std::size_t i = 0; i < h.size(); ++i) {
        scalar* p = reinterpret_cast<scalar*>(&out[i]);
        for (int k = 0; k < nComp; ++k) p[k] = static_cast<scalar>(v[i * nComp + k]);
    }
    f.dual.assign(out);
}

template <class T>
void MPPIC::allocate(AvgField<T>& f) const {
    f.cell.resize(mesh_.mesh().nCells);
    if (dual_) f.dual.resize(mesh_.mesh().nPoints());
}

template <class T>
void MPPIC::fill(AvgField<T>& f, T v) const {
    T* c = f.cell.data();
    parallel_for(f.cell.size(), VELA_LAMBDA(label i) { c[i] = v; });
    if (dual_) {
        T* d = f.dual.data();
        parallel_for(f.dual.size(), VELA_LAMBDA(label i) { d[i] = v; });
    }
}

template <class T>
void MPPIC::copy(AvgField<T>& to, const AvgField<T>& from) const {
    T* c = to.cell.data();
    const T* fc = from.cell.data();
    parallel_for(to.cell.size(), VELA_LAMBDA(label i) { c[i] = fc[i]; });
    if (dual_) {
        T* d = to.dual.data();
        const T* fd = from.dual.data();
        parallel_for(to.dual.size(), VELA_LAMBDA(label i) { d[i] = fd[i]; });
    }
}

void MPPIC::buildLists(const ParcelArrays& P) {
    // The parcels of each cell, and the face-triangle point entries of each
    // point, in entry order (device counting sort).
    const label n = P.size();
    const label nc = mesh_.mesh().nCells;
    const TrackState* st = P.state.data();
    detail::deviceBuckets(
        n, nc, VELA_LAMBDA(label e) { return st[e].cell; }, cellOff_, cellList_, bucketFill_, bucketTot_);
    tri_.resize(n > 0 ? 3 * n : 3);
    if (n > 0) {
        const TrackMeshView m = mesh_.view();
        label* tri = tri_.data();
        parallel_for(n, VELA_LAMBDA(label i) { faceTriIs(m, st[i].cell, st[i].tetFace, st[i].tetPt, tri + 3 * i); });
    }
    if (!dual_) return;
    // A parcel adds to its three face-triangle points, in that order.
    const label* tri = tri_.data();
    detail::deviceBuckets(
        3 * n, mesh_.mesh().nPoints(), VELA_LAMBDA(label e) { return tri[e]; }, ptOff_, ptList_, bucketFill_,
        bucketTot_);
}

template <class T>
void MPPIC::add(AvgField<T>& f, const Array<T>& value, const ParcelArrays& P) const {
    // AveragingMethod::add for every parcel in order.
    if (P.size() == 0) return;
    const TrackState* st = P.state.data();
    const T* v = value.data();
    const int dualM = dual_;
    {
        const label* o = cellOff_.data();
        const label* l = cellList_.data();
        const scalar* V = V_.data();
        T* fc = f.cell.data();
        parallel_for(
            mesh_.mesh().nCells, VELA_LAMBDA(label c) {
                T s = fc[c];
                for (label j = o[c]; j < o[c + 1]; ++j) {
                    const label i = l[j];
                    if (dualM)
                        s += (st[i].y.a * v[i]) / (scalar(0.25) * V[c]);
                    else
                        s += v[i] / V[c];
                }
                fc[c] = s;
            });
    }
    if (!dualM) return;
    const label* o = ptOff_.data();
    const label* l = ptList_.data();
    const scalar* Vd = Vdual_.data();
    T* fd = f.dual.data();
    parallel_for(
        mesh_.mesh().nPoints(), VELA_LAMBDA(label p) {
            T s = fd[p];
            for (label j = o[p]; j < o[p + 1]; ++j) {
                const label e = l[j];
                const label i = e / 3;
                s += (st[i].y[e - 3 * i + 1] * v[i]) / (scalar(0.25) * Vd[p]);
            }
            fd[p] = s;
        });
}

template <class T>
void MPPIC::average(AvgField<T>& f, const AvgField<scalar>* weight) const {
    const scalar kSmall = small_;  // OpenFOAM's SMALL (1e-15, DBL_EPSILON in OpenFOAM 13)
    // AveragingMethod::average: divided by max(weight, SMALL) if weighted.
    syncDual(f);
    if (!weight) return;
    T* c = f.cell.data();
    const scalar* wc = weight->cell.data();
    parallel_for(f.cell.size(), VELA_LAMBDA(label i) { c[i] /= (wc[i] > kSmall ? wc[i] : kSmall); });
    if (dual_) {
        T* d = f.dual.data();
        const scalar* wd = weight->dual.data();
        parallel_for(f.dual.size(), VELA_LAMBDA(label i) { d[i] /= (wd[i] > kSmall ? wd[i] : kSmall); });
    }
}

void MPPIC::updateAverages(const ParcelArrays& P) {
    // MPPICParcel::trackingData::updateAverages.
    buildLists(P);
    const label n = P.size();
    for (AvgField<scalar>* f : {&volume_, &radius_, &rhoAvg_, &uSqr_, &frequency_, &mass_}) fill(*f, scalar(0));
    fill(u_, Vec3{0, 0, 0});
    if (pv_.size() < n) pv_.resize(n);
    if (pvv_.size() < n) pvv_.resize(n);
    Array<scalar> v2(n > 0 ? n : 1);
    const TrackState* st = P.state.data();
    const Vec3* U = P.U.data();
    const scalar* d = P.d.data();
    const scalar* rho = P.rho.data();
    const scalar* np = P.nParticle.data();
    scalar* pv = pv_.data();
    Vec3* pvv = pvv_.data();
    scalar* w2 = v2.data();
    const label* tri = tri_.data();
    const int dualM = dual_;

    // Sums of volume, mass-weighted density and velocity, and mass.
    parallel_for(n, VELA_LAMBDA(label i) { pv[i] = np[i] * volumeOf(d[i]); });
    add(volume_, pv_, P);
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar m = massOf(np[i], rho[i], d[i]);
            pv[i] = m * rho[i];
            pvv[i] = m * U[i];
        });
    add(rhoAvg_, pv_, P);
    add(u_, pvv_, P);
    parallel_for(n, VELA_LAMBDA(label i) { pv[i] = massOf(np[i], rho[i], d[i]); });
    add(mass_, pv_, P);
    // Each average syncs its own shared points (OpenFOAM's order).
    average(volume_, static_cast<const AvgField<scalar>*>(nullptr));
    average(mass_, static_cast<const AvgField<scalar>*>(nullptr));
    average(rhoAvg_, &mass_);
    average(u_, &mass_);

    // Squared velocity deviation.
    {
        const Vec3* uc = u_.cell.data();
        const Vec3* ud = dualM ? u_.dual.data() : nullptr;
        parallel_for(
            n, VELA_LAMBDA(label i) {
                const Vec3 u = avgInterp(uc, ud, dualM, st[i].cell, tri + 3 * i, st[i].y);
                pv[i] = massOf(np[i], rho[i], d[i]) * magSqrOF(U[i] - u);
            });
        add(uSqr_, pv_, P);
        average(uSqr_, &mass_);
    }

    // Sauter mean radius: the volume average weighted by np V^(2/3).
    copy(radius_, volume_);
    fill(weight_, scalar(0));
    parallel_for(n, VELA_LAMBDA(label i) { pv[i] = np[i] * std::pow(volumeOf(d[i]), scalar(2.0 / 3.0)); });
    add(weight_, pv_, P);
    average(weight_, static_cast<const AvgField<scalar>*>(nullptr));
    // radius is a copy of the synced volume, synced again (as OpenFOAM's
    // Dual does); the collision frequency's weight is not synced.
    average(radius_, &weight_);

    // Collision frequency.
    fill(weight_, scalar(0));
    {
        const scalar* ac = volume_.cell.data();
        const scalar* ad = dualM ? volume_.dual.data() : nullptr;
        const scalar* rc = radius_.cell.data();
        const scalar* rd = dualM ? radius_.dual.data() : nullptr;
        const Vec3* uc = u_.cell.data();
        const Vec3* ud = dualM ? u_.dual.data() : nullptr;
        parallel_for(
            n, VELA_LAMBDA(label i) {
                const label* t = tri + 3 * i;
                const scalar a = avgInterp(ac, ad, dualM, st[i].cell, t, st[i].y);
                const scalar r = avgInterp(rc, rd, dualM, st[i].cell, t, st[i].y);
                const Vec3 u = avgInterp(uc, ud, dualM, st[i].cell, t, st[i].y);
                const scalar s = scalar(0.5) * d[i] + r;
                const scalar f = scalar(0.75) * a / (r * r * r) * (s * s) * std::sqrt(magSqrOF(U[i] - u));
                pv[i] = np[i] * f * f;
                w2[i] = np[i] * f;
            });
    }
    add(frequency_, pv_, P);
    add(weight_, v2, P);
    average(frequency_, &weight_);
}

void MPPIC::oneByTau(int kind, scalar alphaPacked, scalar a, AvgField<scalar>& out, scalar factor, bool expo) const {
    const scalar kSmall = small_;  // OpenFOAM's SMALL (1e-15, DBL_EPSILON in OpenFOAM 13)
    // TimeScaleModel::oneByTau(volume, radius, uSqr, frequency) on the cell
    // and point values; exp(factor oneByTau) if expo.
    for (int part = 0; part < (dual_ ? 2 : 1); ++part) {
        const label n = part ? volume_.dual.size() : volume_.cell.size();
        const scalar* al = part ? volume_.dual.data() : volume_.cell.data();
        const scalar* r32 = part ? radius_.dual.data() : radius_.cell.data();
        const scalar* us = part ? uSqr_.dual.data() : uSqr_.cell.data();
        const scalar* fr = part ? frequency_.dual.data() : frequency_.cell.data();
        scalar* o = part ? out.dual.data() : out.cell.data();
        parallel_for(
            n, VELA_LAMBDA(label i) {
                const scalar den0 = alphaPacked - al[i];
                const scalar den = den0 > kSmall ? den0 : kSmall;
                scalar v;
                if (kind == 2) {
                    const scalar u2 = us[i] > 0 ? us[i] : scalar(0);
                    const scalar r = r32[i] > kSmall ? r32[i] : kSmall;
                    v = a * al[i] * std::sqrt(u2) / r * alphaPacked / den;
                } else {
                    v = a * fr[i] * alphaPacked / den;
                }
                o[i] = expo ? std::exp(factor * v) : v;
            });
    }
}

void MPPIC::dampingCorrection(ParcelArrays& P, scalar deltaT) {
    // DampingModels::Relaxation: (u - U) x/(x + 2), x = deltaT/tau.
    const label n = P.size();
    if (P.UCorrect.size() != n) P.UCorrect.resize(n);
    if (n == 0) return;
    oneByTau(dampingTs_, dampingAlphaPacked_, dampingA_, work_, 1, false);
    const TrackState* st = P.state.data();
    const Vec3* U = P.U.data();
    Vec3* UC = P.UCorrect.data();
    const label* tri = tri_.data();
    const int dualM = dual_;
    const scalar* wc = work_.cell.data();
    const scalar* wd = dualM ? work_.dual.data() : nullptr;
    const Vec3* uc = u_.cell.data();
    const Vec3* ud = dualM ? u_.dual.data() : nullptr;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label* t = tri + 3 * i;
            const scalar x = deltaT * avgInterp(wc, wd, dualM, st[i].cell, t, st[i].y);
            const Vec3 u = avgInterp(uc, ud, dualM, st[i].cell, t, st[i].y);
            UC[i] = (u - U[i]) * x / (x + scalar(2));
        });
}

void MPPIC::packingCorrection(ParcelArrays& P, scalar deltaT) {
    const scalar kSmall = small_;  // OpenFOAM's SMALL (1e-15, DBL_EPSILON in OpenFOAM 13)
    if (packing_ == 2) {
        implicitCorrection(P, deltaT);
        return;
    }
    // PackingModels::Explicit: the particle stress (HarrisCrighton) from
    // the volume average, its gradient where the parcel moves up the
    // volume-fraction gradient, then the correction limiting method.
    const label n = P.size();
    if (P.UCorrect.size() != n) P.UCorrect.resize(n);
    if (n == 0) return;
    const scalar aP = stressAlphaPacked_, pS = pSolid_, be = beta_, ep = eps_;
    for (int part = 0; part < 2; ++part) {
        const label nv = part ? volume_.dual.size() : volume_.cell.size();
        const scalar* al = part ? volume_.dual.data() : volume_.cell.data();
        scalar* o = part ? work_.dual.data() : work_.cell.data();
        parallel_for(
            nv, VELA_LAMBDA(label i) {
                const scalar a = al[i];
                const scalar e1 = ep * (scalar(1) - a);
                const scalar e2 = e1 > kSmall ? e1 : kSmall;
                const scalar d0 = aP - a;
                const scalar den = d0 > e2 ? d0 : e2;
                o[i] = pS * std::pow(a, be) / den;
            });
    }
    const TrackState* st = P.state.data();
    const Vec3* U = P.U.data();
    const scalar* rho = P.rho.data();
    Vec3* UC = P.UCorrect.data();
    const label* tri = tri_.data();
    const TrackMeshView m = mesh_.view();
    const Vec3* pts = m.points;
    const Vec3* cc = m.cellCentres;
    const scalar* ac = volume_.cell.data();
    const scalar* ad = volume_.dual.data();
    const scalar* sc = work_.cell.data();
    const scalar* sd = work_.dual.data();
    const Vec3* uc = u_.cell.data();
    const Vec3* ud = u_.dual.data();
    const int lim = limiting_;
    const scalar le = limitE_;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label* t = tri + 3 * i;
            const label c = st[i].cell;
            const scalar alpha = avgInterp(ac, ad, 1, c, t, st[i].y);
            const Vec3 alphaGrad = avgGrad(ac, ad, pts, cc, c, t);
            const Vec3 uMean = avgInterp(uc, ud, 1, c, t, st[i].y);
            const Vec3 tauGrad = avgGrad(sc, sd, pts, cc, c, t);
            const Vec3 uRel = U[i] - uMean;
            Vec3 dU{0, 0, 0};
            if (dotOF(uRel, alphaGrad) > 0) dU = (-deltaT) * tauGrad / (rho[i] * alpha);
            if (lim == 0) {
                UC[i] = dU;
                return;
            }
            Vec3 b = (-(scalar(1) + le)) * uRel;
            if (lim == 1) {
                const scalar mr = std::sqrt(magSqrOF(uRel));
                b = b * std::sqrt(magSqrOF(U[i])) / (mr > kSmall ? mr : kSmall);
            }
            UC[i] = Vec3{minModS(dU.x, b.x), minModS(dU.y, b.y), minModS(dU.z, b.z)};
        });
}

void MPPIC::implicitCorrection(ParcelArrays& P, scalar deltaT) {
    // PackingModels::Implicit: the volume-fraction solve (cacheFields), then
    // each parcel takes uCorrect plus the difference between the face flux
    // and uCorrect's normal component, weighted by its distance from the
    // cell centre.
    const label n = P.size();
    if (P.UCorrect.size() != n) P.UCorrect.resize(n);
    implicitCacheFields(P, deltaT);
    const ImplicitPackingData& d = ipd_;
    if (n == 0) return;
    const TrackState* st = P.state.data();
    Vec3* UC = P.UCorrect.data();
    const Vec3* fa = faceArea_.data();
    const scalar* phi = d.phiCorrect.data();
    const Vec3* uc = d.uCorrect.data();
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const Vec3 U = uc[st[i].cell];
            const label f = st[i].tetFace;
            Vec3 nHat = fa[f];
            const scalar nMag = std::sqrt(magSqrOF(nHat));
            nHat /= nMag;
            const scalar t = st[i].y.a;
            UC[i] = U + (scalar(1) - t) * nHat * (phi[f] / nMag - dotOF(U, nHat));
        });
}

void MPPIC::implicitCacheFields(const ParcelArrays& P, scalar deltaT) {
    // alpha = max(theta, alphaMin), rho = max(rhoAverage, rhoMin) and
    // tauPrime = dTaudTheta on the cells; the solver solves the
    // volume-fraction equation for phiCorrect and uCorrect.
    const scalar kSmall = small_;  // OpenFOAM's SMALL (1e-15, DBL_EPSILON in OpenFOAM 13)
    if (!implicitSolver_)
        throw std::logic_error("MPPIC: the implicit packing model needs the solver's volume-fraction equation");
    const label n = P.size();
    const label nc = mesh_.mesh().nCells;
    ImplicitPackingData& d = ipd_;
    d.deltaT = deltaT;
    d.alphaOld = &alphaOld_;
    if (d.alpha.size() != nc) {
        d.alpha.resize(nc);
        d.rho.resize(nc);
        d.tauPrime.resize(nc);
        d.uAverage.resize(nc);
    }
    {
        const label* o = cellOff_.data();
        const label* l = cellList_.data();
        const scalar* V = V_.data();
        const scalar* dp = n ? P.d.data() : nullptr;
        const scalar* oa = haveOwnerAlpha_ ? ownerAlpha_.data() : nullptr;
        const scalar* np = n ? P.nParticle.data() : nullptr;
        const scalar* ra = rhoAvg_.cell.data();
        const Vec3* ua = u_.cell.data();
        scalar* al = d.alpha.data();
        scalar* rh = d.rho.data();
        scalar* tp = d.tauPrime.data();
        Vec3* uo = d.uAverage.data();
        const scalar aMin = alphaMin_, rMin = rhoMin_, aP = stressAlphaPacked_, pS = pSolid_, be = beta_, ep = eps_;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                scalar th = 0;  // KinematicCloud::theta
                if (oa) {
                    th = oa[c];
                } else {
                    for (label j = o[c]; j < o[c + 1]; ++j) th += np[l[j]] * volumeOf(dp[l[j]]);
                    th /= V[c];
                }
                const scalar a = th > aMin ? th : aMin;
                al[c] = a;
                rh[c] = ra[c] > rMin ? ra[c] : rMin;
                // HarrisCrighton::dTaudTheta
                const scalar e1 = ep * (scalar(1) - a);
                const scalar e2 = e1 > kSmall ? e1 : kSmall;
                const scalar d0 = aP - a;
                const scalar den = d0 > e2 ? d0 : e2;
                tp[c] = pS * std::pow(a, be) / den * (be / a + scalar(1) / den);
                uo[c] = ua[c];
            });
    }
    implicitSolver_(d);
    haveOwnerAlpha_ = false;
    {
        const scalar* al = d.alpha.data();
        scalar* ao = alphaOld_.data();
        parallel_for(nc, VELA_LAMBDA(label c) { ao[c] = al[c]; });
    }
}

void MPPIC::prepareV2412(const ParcelArrays& P, scalar deltaT) {
    if (!dampingActive() && !packingActive()) return;
    const scalar kSmall = small_;  // OpenFOAM's SMALL (1e-15, DBL_EPSILON in OpenFOAM 13)
    updateAverages(P);
    if (dampingActive()) oneByTau(dampingTs_, dampingAlphaPacked_, dampingA_, dampTau_, 1, false);
    if (packing_ == 1) {
        // PackingModels::Explicit::cacheFields: the particle stress
        // (HarrisCrighton) of the volume average.
        const scalar aP = stressAlphaPacked_, pS = pSolid_, be = beta_, ep = eps_;
        for (int part = 0; part < 2; ++part) {
            const label nv = part ? volume_.dual.size() : volume_.cell.size();
            const scalar* al = part ? volume_.dual.data() : volume_.cell.data();
            scalar* o = part ? stress_.dual.data() : stress_.cell.data();
            parallel_for(
                nv, VELA_LAMBDA(label i) {
                    const scalar a = al[i];
                    const scalar e1 = ep * (scalar(1) - a);
                    const scalar e2 = e1 > kSmall ? e1 : kSmall;
                    const scalar d0 = aP - a;
                    const scalar den = d0 > e2 ? d0 : e2;
                    o[i] = pS * std::pow(a, be) / den;
                });
        }
    } else if (packing_ == 2) {
        implicitCacheFields(P, deltaT);
    }
}

MppicCorrView MPPIC::view2412() const {
    MppicCorrView v;
    v.damping = dampingActive() ? 1 : 0;
    v.packing = packing_;
    v.dual = dual_;
    v.limiting = limiting_;
    v.limitE = limitE_;
    v.tauC = dampTau_.cell.data();
    v.tauD = dual_ ? dampTau_.dual.data() : nullptr;
    v.uC = u_.cell.data();
    v.uD = dual_ ? u_.dual.data() : nullptr;
    v.volC = volume_.cell.data();
    v.volD = volume_.dual.data();
    v.strC = stress_.cell.data();
    v.strD = stress_.dual.data();
    if (packing_ == 2) {
        v.faceArea = faceArea_.data();
        v.phiCorrect = ipd_.phiCorrect.data();
        v.uCorrect = ipd_.uCorrect.data();
    }
    return v;
}

void MPPIC::storeOwnerAlpha(const ParcelArrays& P) {
    // MomentumCloud::alpha(): nParticle volume summed per cell in parcel
    // order, then divided by the cell volume.
    const label nc = mesh_.mesh().nCells;
    std::vector<scalar> a(static_cast<std::size_t>(nc), scalar(0));
    if (P.size() > 0) {
        const auto st = P.state.toHost();
        const auto np = P.nParticle.toHost();
        const auto d = P.d.toHost();
        for (std::size_t i = 0; i < st.size(); ++i) a[std::size_t(st[i].cell)] += np[i] * volumeOf(d[i]);
    }
    const auto V = V_.toHost();
    for (label c = 0; c < nc; ++c) a[std::size_t(c)] /= V[std::size_t(c)];
    ownerAlpha_.assign(a);
    haveOwnerAlpha_ = true;
}

double MPPIC::sampleGauss() {
    // IsotropyModels::Stochastic::sampleGauss (Marsaglia polar method, the
    // second value kept for the next call).
    if (gaussCached_) {
        gaussCached_ = false;
        return gaussX_;
    }
    double f, m, x, y;
    do {
        x = 2.0 * sample01() - 1.0;
        y = 2.0 * sample01() - 1.0;
        m = x * x + y * y;
    } while (m >= 1.0 || m == 0.0);
    f = std::sqrt(-2.0 * std::log(m) / m);
    gaussX_ = x * f;
    gaussCached_ = true;
    return y * f;
}

void MPPIC::isotropy(ParcelArrays& P, scalar deltaT) {
    const scalar kSmall = small_;  // OpenFOAM's SMALL (1e-15, DBL_EPSILON in OpenFOAM 13)
    // IsotropyModels::Stochastic::calculate.
    const label n = P.size();
    // The averages below are collective in decomposed runs (shared dual
    // points): a processor without parcels still takes part.
    if (n == 0 && !shared_) return;
    oneByTau(isotropyTs_, isotropyAlphaPacked_, isotropyA_, work_, -deltaT, true);
    const TrackState* st = P.state.data();
    Vec3* U = P.U.data();
    const scalar* d = P.d.data();
    const scalar* rho = P.rho.data();
    const scalar* np = P.nParticle.data();
    const label* tri = tri_.data();
    const int dualM = dual_;
    scalar* pv = pv_.data();
    Vec3* pvv = pvv_.data();
    {
        const scalar* wc = work_.cell.data();
        const scalar* wd = dualM ? work_.dual.data() : nullptr;
        parallel_for(n, VELA_LAMBDA(label i) { pv[i] = avgInterp(wc, wd, dualM, st[i].cell, tri + 3 * i, st[i].y); });
    }
    // Random sampling, in parcel order: a parcel is redrawn if the
    // exponent is below a uniform sample. The three Gaussian samples of a
    // vector are drawn z first (the argument order of the build OpenFOAM's
    // results come from).
    std::vector<scalar> xh(static_cast<std::size_t>(n));
    {
        const auto all = pv_.toHost();
        for (label i = 0; i < n; ++i) xh[static_cast<std::size_t>(i)] = all[static_cast<std::size_t>(i)];
    }
    std::vector<Vec3> rh(static_cast<std::size_t>(n), Vec3{0, 0, 0});
    std::vector<label> hit(static_cast<std::size_t>(n), 0);
    bool any = false;
    for (label i = 0; i < n; ++i) {
        if (xh[static_cast<std::size_t>(i)] < sample01()) {
            const double z = sampleGauss();
            const double y = sampleGauss();
            const double x = sampleGauss();
            rh[static_cast<std::size_t>(i)] = Vec3{scalar(x), scalar(y), scalar(z)};
            hit[static_cast<std::size_t>(i)] = 1;
            any = true;
        }
    }
    const scalar* uSc = uSqr_.cell.data();
    const scalar* uSd = dualM ? uSqr_.dual.data() : nullptr;
    const Vec3* uc = u_.cell.data();
    const Vec3* ud = dualM ? u_.dual.data() : nullptr;
    const scalar oneBySqrtThree = std::sqrt(scalar(1.0 / 3.0));
    if (any) {
        Array<Vec3> rD(rh);
        Array<label> hD(hit);
        const Vec3* r = rD.data();
        const label* h = hD.data();
        parallel_for(
            n, VELA_LAMBDA(label i) {
                if (!h[i]) return;
                const label* t = tri + 3 * i;
                const Vec3 u = avgInterp(uc, ud, dualM, st[i].cell, t, st[i].y);
                const scalar s = avgInterp(uSc, uSd, dualM, st[i].cell, t, st[i].y);
                const scalar uRms = std::sqrt(s > 0 ? s : scalar(0));
                U[i] = u + r[i] * uRms * oneBySqrtThree;
            });
    }
    // The mean and variance of the new velocities, then the correction
    // that restores the old ones.
    fill(uTilde_, Vec3{0, 0, 0});
    parallel_for(n, VELA_LAMBDA(label i) { pvv[i] = massOf(np[i], rho[i], d[i]) * U[i]; });
    add(uTilde_, pvv_, P);
    average(uTilde_, &mass_);
    fill(work2_, scalar(0));
    const Vec3* tc = uTilde_.cell.data();
    const Vec3* td = dualM ? uTilde_.dual.data() : nullptr;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const Vec3 ut = avgInterp(tc, td, dualM, st[i].cell, tri + 3 * i, st[i].y);
            pv[i] = massOf(np[i], rho[i], d[i]) * magSqrOF(U[i] - ut);
        });
    add(work2_, pv_, P);
    average(work2_, &mass_);
    const scalar* t2c = work2_.cell.data();
    const scalar* t2d = dualM ? work2_.dual.data() : nullptr;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label* t = tri + 3 * i;
            const Vec3 u = avgInterp(uc, ud, dualM, st[i].cell, t, st[i].y);
            const scalar s = avgInterp(uSc, uSd, dualM, st[i].cell, t, st[i].y);
            const scalar uRms = std::sqrt(s > 0 ? s : scalar(0));
            const Vec3 ut = avgInterp(tc, td, dualM, st[i].cell, t, st[i].y);
            const scalar s2 = avgInterp(t2c, t2d, dualM, st[i].cell, t, st[i].y);
            const scalar utRms = std::sqrt(s2 > 0 ? s2 : scalar(0));
            U[i] = u + (U[i] - ut) * uRms / (utRms > kSmall ? utRms : kSmall);
        });
}

}  // namespace vela::lagrangian
