// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "vela/lagrangian/point_interpolation.hpp"

#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <vector>

#include "vela/core/exec.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/parallel/shared_points.hpp"

namespace vela::lagrangian {

PointInterpolation::~PointInterpolation() = default;

namespace {

// One term of the separated contributions: point `to` gets coeff times
// the value of point `from` (on the neighbour side of a cyclicAMI patch).
struct SeparatedLink {
    label to, from;
    double coeff;
};

bool linkedPoint(const std::vector<SeparatedLink>& links, label p) {
    for (const SeparatedLink& l : links)
        if (l.to == p) return true;
    return false;
}

// The terms of cyclicAMIPointPatchField::swapAddSeparated for every
// untransformed cyclicAMI couple: owner points from the neighbour's points
// and back (primitivePatchInterpolation: point-to-face is the face's point
// average, face-to-point the inverse face-centre distance weights).
std::vector<SeparatedLink> separatedLinks(const PolyMesh& mesh, const MeshGeometry& g) {
    using sz = std::size_t;
    std::vector<SeparatedLink> links;
    struct Side {
        std::vector<label> pts;                                  // patch points
        std::vector<std::vector<label>> facePts;                 // per face: local points
        std::vector<std::vector<std::pair<label, double>>> f2p;  // per local point: (face, weight)
    };
    auto side = [&](const Patch& pt) {
        Side s;
        std::vector<long> local(static_cast<sz>(mesh.nPoints()), -1);
        s.facePts.resize(static_cast<sz>(pt.size));
        for (label i = 0; i < pt.size; ++i) {
            const label f = pt.start + i;
            for (label k = mesh.faceOffsets[static_cast<sz>(f)]; k < mesh.faceOffsets[static_cast<sz>(f) + 1]; ++k) {
                const label q = mesh.faceVertices[static_cast<sz>(k)];
                if (local[static_cast<sz>(q)] < 0) {
                    local[static_cast<sz>(q)] = static_cast<long>(s.pts.size());
                    s.pts.push_back(q);
                }
                s.facePts[static_cast<sz>(i)].push_back(static_cast<label>(local[static_cast<sz>(q)]));
            }
        }
        s.f2p.resize(s.pts.size());
        for (label i = 0; i < pt.size; ++i)
            for (const label lq : s.facePts[static_cast<sz>(i)]) {
                const Vec3 d = mesh.points[static_cast<sz>(s.pts[static_cast<sz>(lq)])] -
                               g.faceCentres[static_cast<sz>(pt.start + i)];
                s.f2p[static_cast<sz>(lq)].push_back(
                    {i, 1.0 / std::sqrt(double(d.x) * d.x + double(d.y) * d.y + double(d.z) * d.z)});
            }
        for (auto& l : s.f2p) {
            double sum = 0;
            for (const auto& x : l) sum += x.second;
            for (auto& x : l) x.second /= sum;
        }
        return s;
    };
    // to-side points from the from-side points through the AMI weights of
    // the to-side faces.
    auto addLinks = [&](const Side& to, const Side& from, const AmiPatchWeights& w) {
        for (std::size_t lp = 0; lp < to.pts.size(); ++lp) {
            std::vector<std::pair<label, double>> acc;
            for (const auto& [face, wf] : to.f2p[lp])
                for (label k = w.offsets[static_cast<sz>(face)]; k < w.offsets[static_cast<sz>(face) + 1]; ++k) {
                    const label nf = w.faces[static_cast<sz>(k)];
                    const std::vector<label>& fp = from.facePts[static_cast<sz>(nf)];
                    const double c = wf * w.weights[static_cast<sz>(k)] / double(fp.size());
                    for (const label lq : fp) {
                        const label q = from.pts[static_cast<sz>(lq)];
                        auto it = std::find_if(acc.begin(), acc.end(), [q](const auto& x) { return x.first == q; });
                        if (it == acc.end())
                            acc.push_back({q, c});
                        else
                            it->second += c;
                    }
                }
            for (const auto& [q, c] : acc) links.push_back({to.pts[lp], q, c});
        }
    };
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        const Patch& p = mesh.patches[i];
        if (p.type != "cyclicAMI" || p.size == 0 || p.coupling.transform == "rotational" ||
            p.coupling.transform == "translational")
            continue;
        const auto it = std::find_if(mesh.patches.begin(), mesh.patches.end(),
                                     [&](const Patch& q) { return q.name == p.coupling.neighbourPatch; });
        if (it == mesh.patches.end()) continue;
        const std::size_t j = static_cast<std::size_t>(it - mesh.patches.begin());
        if (j < i) continue;  // the owner side does both directions
        const Side a = side(p), b = side(*it);
        addLinks(a, b, amiPatchWeights(mesh, g, static_cast<label>(i)));
        addLinks(b, a, amiPatchWeights(mesh, g, static_cast<label>(j)));
    }
    return links;
}

}  // namespace

PointInterpolation::PointInterpolation(const PolyMesh& mesh, const MeshGeometry& geometry,
                                       const io::MeshExtras* extras) {
    using sz = std::size_t;
    if (parallel::active()) {
        if (!extras) throw std::logic_error("PointInterpolation: a decomposed run needs the boundary-file entries");
        shared_ = std::make_unique<parallel::SharedPoints>(mesh, parallel::processorPatches(mesh, *extras));
    }
    nPoints_ = mesh.nPoints();
    nCells_ = mesh.nCells;
    const label ni = mesh.nInternalFaces(), nf = mesh.nFaces();
    // Proper patch faces: neither empty nor coupled.
    std::vector<char> proper(static_cast<sz>(nf - ni), 0), patchPoint(static_cast<sz>(nPoints_), 0);
    for (const Patch& p : mesh.patches) {
        const std::string& t = p.type;
        if (t == "wedge") constrained_ = true;
        const bool coupled = t == "cyclic" || t == "cyclicAMI" || t == "cyclicACMI" || t == "processor" ||
                             t == "processorCyclic" || t == "cyclicSlip";
        if (t == "empty" || coupled) continue;
        for (label f = p.start; f < p.start + p.size; ++f) {
            proper[static_cast<sz>(f - ni)] = 1;
            for (label k = mesh.faceOffsets[static_cast<sz>(f)]; k < mesh.faceOffsets[static_cast<sz>(f) + 1]; ++k)
                patchPoint[static_cast<sz>(mesh.faceVertices[static_cast<sz>(k)])] = 1;
        }
    }
    // A point on a proper patch of any processor is a patch point on all.
    if (shared_) shared_->orFlags(patchPoint);
    // Sources per point: cells (non-patch points) or proper boundary faces.
    std::vector<std::vector<label>> src(static_cast<sz>(nPoints_));
    for (label f = 0; f < nf; ++f) {
        const label o = mesh.owner[static_cast<sz>(f)];
        const label nb = f < ni ? mesh.neighbour[static_cast<sz>(f)] : -1;
        for (label k = mesh.faceOffsets[static_cast<sz>(f)]; k < mesh.faceOffsets[static_cast<sz>(f) + 1]; ++k) {
            const label pt = mesh.faceVertices[static_cast<sz>(k)];
            auto& s = src[static_cast<sz>(pt)];
            if (patchPoint[static_cast<sz>(pt)]) {
                if (f >= ni && proper[static_cast<sz>(f - ni)]) s.push_back(nCells_ + (f - ni));
            } else {
                s.push_back(o);
                if (nb >= 0) s.push_back(nb);
            }
        }
    }
    std::vector<label> off(static_cast<sz>(nPoints_) + 1, 0), ids;
    std::vector<scalar> w;
    // Inverse distances and their sum per point (summed over the copies of
    // a shared point).
    std::vector<std::vector<double>> wps(static_cast<sz>(nPoints_));
    std::vector<double> sums(static_cast<sz>(nPoints_), 0.0);
    for (label p = 0; p < nPoints_; ++p) {
        auto& s = src[static_cast<sz>(p)];
        std::sort(s.begin(), s.end());
        s.erase(std::unique(s.begin(), s.end()), s.end());
        const Vec3& x = mesh.points[static_cast<sz>(p)];
        double sum = 0;
        std::vector<double>& wp = wps[static_cast<sz>(p)];
        for (label id : s) {
            const Vec3& c = id < nCells_ ? geometry.cellCentres[static_cast<sz>(id)]
                                         : geometry.faceCentres[static_cast<sz>(ni + id - nCells_)];
            const double dx = double(x.x) - c.x, dy = double(x.y) - c.y, dz = double(x.z) - c.z;
            wp.push_back(1.0 / std::sqrt(dx * dx + dy * dy + dz * dz));
            sum += wp.back();
        }
        sums[static_cast<sz>(p)] = sum;
    }
    if (shared_) shared_->sum(sums, 1);
    // Separated coupled patches (cyclicAMIPointPatchField::swapAddSeparated):
    // each side's point sums go to the neighbour's faces (face average of
    // its points), are AMI-interpolated across and spread to the points
    // (inverse face-centre distances), and are added: to the weight sums
    // first, then to the interpolated values. All linear, so the
    // neighbour's normalised point weights are folded into each point's.
    const std::vector<SeparatedLink> links =
        parallel::active() ? std::vector<SeparatedLink>{} : separatedLinks(mesh, geometry);
    if (!links.empty()) {
        std::vector<double> add(static_cast<sz>(nPoints_), 0.0);
        for (const SeparatedLink& l : links) add[static_cast<sz>(l.to)] += l.coeff * sums[static_cast<sz>(l.from)];
        for (label p = 0; p < nPoints_; ++p) sums[static_cast<sz>(p)] += add[static_cast<sz>(p)];
    }
    std::vector<std::vector<std::pair<label, double>>> eff(static_cast<sz>(nPoints_));
    for (label p = 0; p < nPoints_; ++p) {
        const auto& s = src[static_cast<sz>(p)];
        const std::vector<double>& wp = wps[static_cast<sz>(p)];
        for (std::size_t i = 0; i < s.size(); ++i)
            eff[static_cast<sz>(p)].push_back({s[i], wp[i] / sums[static_cast<sz>(p)]});
    }
    if (!links.empty()) {
        const std::vector<std::vector<std::pair<label, double>>> own = eff;
        for (const SeparatedLink& l : links)
            for (const auto& [id, wq] : own[static_cast<sz>(l.from)]) {
                auto& e = eff[static_cast<sz>(l.to)];
                auto it = std::find_if(e.begin(), e.end(), [id = id](const auto& x) { return x.first == id; });
                if (it == e.end())
                    e.push_back({id, l.coeff * wq});
                else
                    it->second += l.coeff * wq;
            }
        // v2412 (volPointInterpolation::interpolateOne): the boundary
        // points' values are scaled by the inverse of the interpolated one.
        if (io::v2412Dialect())
            for (label p = 0; p < nPoints_; ++p) {
                auto& e = eff[static_cast<sz>(p)];
                double one = 0;
                for (const auto& x : e) one += x.second;
                if (!linkedPoint(links, p) || one <= 0) continue;
                for (auto& x : e) x.second /= one;
            }
    }
    for (label p = 0; p < nPoints_; ++p) {
        for (const auto& [id, wv] : eff[static_cast<sz>(p)]) {
            ids.push_back(id);
            w.push_back(static_cast<scalar>(wv));
        }
        off[static_cast<sz>(p) + 1] = static_cast<label>(ids.size());
    }
    offsets_.assign(off);
    sources_.assign(ids);
    weights_.assign(w);

    // Point constraints (pointConstraints): symmetry point normals, and the
    // combined constraint of every point on an edge of a proper patch.
    std::vector<label> symP, cornerP;
    std::vector<Vec3> symN;
    std::vector<Tensor> cornerT;
    std::vector<int> cFirst(static_cast<sz>(nPoints_), 0);
    std::vector<Vec3> cSecond(static_cast<sz>(nPoints_), Vec3{0, 0, 0});
    std::vector<char> onEdge(static_cast<sz>(nPoints_), 0);
    std::vector<label> edgeOrder;  // patch-edge points in first-seen order
    for (const Patch& p : mesh.patches) {
        const std::string& t = p.type;
        const bool coupled = t == "cyclic" || t == "cyclicAMI" || t == "cyclicACMI" || t == "processor" ||
                             t == "processorCyclic" || t == "cyclicSlip";
        if (t == "empty" || coupled) continue;
        const bool sym = t == "symmetry" || t == "symmetryPlane";
        // Point normals: the sum of the face unit normals around each patch
        // point (patch face order), normalised.
        std::vector<label> pts;
        std::vector<Vec3> nsum;
        std::vector<long> local(static_cast<sz>(nPoints_), -1);
        // Edges of the patch faces: those used by one face are its boundary.
        std::vector<std::pair<std::pair<label, label>, int>> edges;
        for (label f = p.start; f < p.start + p.size; ++f) {
            const label k0 = mesh.faceOffsets[static_cast<sz>(f)], k1 = mesh.faceOffsets[static_cast<sz>(f) + 1];
            const Vec3 a = geometry.faceAreas[static_cast<sz>(f)];
            const scalar ma = std::sqrt(a.x * a.x + a.y * a.y + a.z * a.z);
            const Vec3 un = ma < scalar(1e-150) ? Vec3{0, 0, 0} : a / ma;
            for (label k = k0; k < k1; ++k) {
                const label pt = mesh.faceVertices[static_cast<sz>(k)];
                const label nx = mesh.faceVertices[static_cast<sz>(k + 1 < k1 ? k + 1 : k0)];
                edges.push_back({{std::min(pt, nx), std::max(pt, nx)}, 1});
                if (local[static_cast<sz>(pt)] < 0) {
                    local[static_cast<sz>(pt)] = static_cast<long>(pts.size());
                    pts.push_back(pt);
                    nsum.push_back(Vec3{0, 0, 0});
                }
                nsum[static_cast<sz>(local[static_cast<sz>(pt)])] += un;
            }
        }
        std::vector<Vec3> pn(pts.size());
        for (sz i = 0; i < pts.size(); ++i) {
            const Vec3 n = nsum[i];
            pn[i] = n / (std::sqrt(n.x * n.x + n.y * n.y + n.z * n.z) + scalar(1e-300));
        }
        if (sym) {
            symStarts_.push_back(static_cast<label>(symP.size()));
            for (sz i = 0; i < pts.size(); ++i) {
                symP.push_back(pts[i]);
                symN.push_back(pn[i]);
            }
        }
        // The patch's boundary points (on edges used by one patch face),
        // each once: pointConstraint::applyConstraint(point normal) for
        // symmetry patches.
        std::sort(edges.begin(), edges.end());
        std::vector<label> bp;
        for (sz i = 0; i < edges.size();) {
            sz j = i;
            while (j < edges.size() && edges[j].first == edges[i].first) ++j;
            if (j - i == 1) {
                bp.push_back(edges[i].first.first);
                bp.push_back(edges[i].first.second);
            }
            i = j;
        }
        std::sort(bp.begin(), bp.end());
        bp.erase(std::unique(bp.begin(), bp.end()), bp.end());
        for (label pt : bp) {
            if (!onEdge[static_cast<sz>(pt)]) {
                onEdge[static_cast<sz>(pt)] = 1;
                edgeOrder.push_back(pt);
            }
            if (!sym) continue;
            const Vec3 cd = pn[static_cast<sz>(local[static_cast<sz>(pt)])];
            int& first = cFirst[static_cast<sz>(pt)];
            Vec3& second = cSecond[static_cast<sz>(pt)];
            if (first == 0) {
                first = 1;
                second = cd;
            } else if (first == 1) {
                const Vec3 pnrm = cross(cd, second);
                const scalar m = std::sqrt(pnrm.x * pnrm.x + pnrm.y * pnrm.y + pnrm.z * pnrm.z);
                if (m > scalar(1e-3)) {
                    first = 2;
                    second = pnrm / m;
                }
            } else if (first == 2) {
                if (std::abs(dot(cd, second)) > scalar(1e-3)) {
                    first = 3;
                    second = Vec3{0, 0, 0};
                }
            }
        }
    }
    if (shared_) {
        // A shared point takes the combined constraint of all its copies, the
        // copies folded in rank order: a plane and a different plane leave
        // the line both contain, a line and a plane that crosses it a fixed
        // point. A copy without a constraint takes the others'.
        const std::vector<label>& sp = shared_->points();
        std::vector<double> mine;
        for (label pt : sp) {
            const Vec3 n = cSecond[static_cast<sz>(pt)];
            mine.push_back(cFirst[static_cast<sz>(pt)]);
            mine.push_back(static_cast<double>(n.x));
            mine.push_back(static_cast<double>(n.y));
            mine.push_back(static_cast<double>(n.z));
        }
        const std::vector<long long> ids = parallel::allGathervOf(shared_->gids());
        const std::vector<double> all = parallel::allGathervOf(mine);
        struct Constraint {
            int kind = 0;  // 0 free, 1 plane (normal), 2 line (direction), 3 fixed
            Vec3 v{0, 0, 0};
            void plane(const Vec3& n) {
                if (kind == 0) {
                    kind = 1;
                    v = n;
                } else if (kind == 1) {
                    const Vec3 l = cross(n, v);
                    const scalar m = std::sqrt(dot(l, l));
                    if (m > scalar(1e-3)) {
                        kind = 2;
                        v = l / m;
                    }
                } else if (kind == 2 && std::abs(dot(n, v)) > scalar(1e-3)) {
                    kind = 3;
                    v = Vec3{0, 0, 0};
                }
            }
        };
        std::unordered_map<long long, Constraint> joined;
        for (sz e = 0; e < ids.size(); ++e) {
            const Constraint c{static_cast<int>(all[4 * e]),
                               Vec3{static_cast<scalar>(all[4 * e + 1]), static_cast<scalar>(all[4 * e + 2]),
                                    static_cast<scalar>(all[4 * e + 3])}};
            if (c.kind == 0) continue;
            Constraint& a = joined[ids[e]];
            if (a.kind < 2) {
                const Constraint old = a;
                a = c;
                if (old.kind == 1) a.plane(old.v);
            } else if (a.kind == 2) {
                if (c.kind == 1) {
                    a.plane(c.v);
                } else if (c.kind == 3 || std::abs(dot(a.v, c.v)) <= scalar(1.0 - 1e-3)) {
                    a = Constraint{3, Vec3{0, 0, 0}};
                }
            }
        }
        for (sz q = 0; q < sp.size(); ++q) {
            const auto it = joined.find(shared_->gids()[q]);
            if (it == joined.end()) continue;
            const sz pt = static_cast<sz>(sp[q]);
            cFirst[pt] = it->second.kind;
            cSecond[pt] = it->second.v;
            if (!onEdge[pt]) {
                onEdge[pt] = 1;
                edgeOrder.push_back(sp[q]);
            }
        }
    }
    for (label pt : edgeOrder) {
        const int first = cFirst[static_cast<sz>(pt)];
        if (first == 0) continue;
        const Vec3 n = cSecond[static_cast<sz>(pt)];
        Tensor T{};
        if (first == 1) {
            T = Tensor{1 - n.x * n.x, 0 - n.x * n.y, 0 - n.x * n.z, 0 - n.y * n.x, 1 - n.y * n.y,
                       0 - n.y * n.z, 0 - n.z * n.x, 0 - n.z * n.y, 1 - n.z * n.z};
        } else if (first == 2) {
            T = Tensor{n.x * n.x, n.x * n.y, n.x * n.z, n.y * n.x, n.y * n.y, n.y * n.z, n.z * n.x, n.z * n.y, n.z * n.z};
        }
        cornerP.push_back(pt);
        cornerT.push_back(T);
    }
    symPoints_.assign(symP);
    symNormals_.assign(symN);
    symmetryAnywhere_ = !symP.empty();
    if (shared_) {
        symmetryAnywhere_ = false;
        for (label n : parallel::allGathervOf(std::vector<label>{static_cast<label>(symP.size())}))
            symmetryAnywhere_ = symmetryAnywhere_ || n > 0;
    }
    cornerPoints_.assign(cornerP);
    cornerT_.assign(cornerT);
}

namespace {
template <class T>
void interp(label n, label nCells, const label* off, const label* ids, const scalar* w, const T* in, const T* bnd,
            T* out) {
    parallel_for(
        n, VELA_LAMBDA(label p) {
            T s = T{};
            for (label k = off[p]; k < off[p + 1]; ++k) {
                const label id = ids[k];
                s += w[k] * (id < nCells ? in[id] : bnd[id - nCells]);
            }
            out[p] = s;
        });
}
}  // namespace

template <class T>
void PointInterpolation::syncShared(Array<T>& out, bool largest) const {
    // syncPointList: each shared point's value is the sum of its copies'
    // partial sums (plusEqOp), or the copy of largest magnitude.
    if (!shared_) return;
    constexpr int nc = sizeof(T) / sizeof(scalar);
    std::vector<T> h = out.toHost();
    std::vector<double> v(h.size() * nc);
    for (std::size_t p = 0; p < h.size(); ++p)
        for (int c = 0; c < nc; ++c)
            v[p * nc + static_cast<std::size_t>(c)] = reinterpret_cast<const scalar*>(&h[p])[c];
    if (largest)
        shared_->maxMagSqr(v, nc);
    else
        shared_->sum(v, nc);
    for (label p : shared_->points())
        for (int c = 0; c < nc; ++c)
            reinterpret_cast<scalar*>(&h[static_cast<std::size_t>(p)])[c] =
                static_cast<scalar>(v[static_cast<std::size_t>(p) * nc + static_cast<std::size_t>(c)]);
    out.assign(h);
}

void PointInterpolation::interpolate(const Array<scalar>& in, const Array<scalar>& b, Array<scalar>& out) const {
    if (out.size() != nPoints_) out.resize(nPoints_);
    interp(nPoints_, nCells_, offsets_.data(), sources_.data(), weights_.data(), in.data(), b.data(), out.data());
    syncShared(out);
}

void PointInterpolation::interpolate(const Array<Vec3>& in, const Array<Vec3>& b, Array<Vec3>& out) const {
    if (out.size() != nPoints_) out.resize(nPoints_);
    interp(nPoints_, nCells_, offsets_.data(), sources_.data(), weights_.data(), in.data(), b.data(), out.data());
    syncShared(out);
    // pointConstraints::constrain: the symmetry patch fields' evaluate (in
    // patch order), then constrainCorners.
    Vec3* o = out.data();
    const label nSym = symPoints_.size();
    for (std::size_t k = 0; k < symStarts_.size(); ++k) {
        const label s0 = symStarts_[k];
        const label s1 = k + 1 < symStarts_.size() ? symStarts_[k + 1] : nSym;
        const label* sp = symPoints_.data();
        const Vec3* sn = symNormals_.data();
        parallel_for(
            s1 - s0, VELA_LAMBDA(label i) {
                const label pt = sp[s0 + i];
                const Vec3 n = sn[s0 + i];
                const Vec3 v = o[pt];
                // transform(I - 2 sqr(n), v)
                const scalar xx = 1 - 2 * (n.x * n.x), xy = 0 - 2 * (n.x * n.y), xz = 0 - 2 * (n.x * n.z);
                const scalar yx = 0 - 2 * (n.y * n.x), yy = 1 - 2 * (n.y * n.y), yz = 0 - 2 * (n.y * n.z);
                const scalar zx = 0 - 2 * (n.z * n.x), zy = 0 - 2 * (n.z * n.y), zz = 1 - 2 * (n.z * n.z);
                const Vec3 tv{xx * v.x + xy * v.y + xz * v.z, yx * v.x + yy * v.y + yz * v.z,
                              zx * v.x + zy * v.y + zz * v.z};
                o[pt] = (v + tv) / scalar(2);
            });
    }
    // pointConstraints::constrain: on a curved symmetry patch each processor
    // has its own point normals along the split; the largest value wins.
    if (symmetryAnywhere_) syncShared(out, true);
    o = out.data();
    const label nCorner = cornerPoints_.size();
    if (nCorner) {
        const label* cp = cornerPoints_.data();
        const Tensor* ct = cornerT_.data();
        parallel_for(
            nCorner, VELA_LAMBDA(label i) {
                const Tensor& T = ct[i];
                const Vec3 v = o[cp[i]];
                o[cp[i]] = Vec3{T.xx * v.x + T.xy * v.y + T.xz * v.z, T.yx * v.x + T.yy * v.y + T.yz * v.z,
                                T.zx * v.x + T.zy * v.y + T.zz * v.z};
            });
    }
}

}  // namespace vela::lagrangian
