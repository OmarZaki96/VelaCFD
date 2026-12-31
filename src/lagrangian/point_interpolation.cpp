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

// Matched points of translational cyclic patches (cyclicPolyPatch::
// coupledPoints: face i of the owner side against face i of the neighbour,
// vertex j against vertex (n - j) % n), one list per pair in patch order.
// cyclicPointPatchField::swapAddSeparated adds each side's value to the
// other's (rotated by forwardT/reverseT on rotational ones), pair after
// pair. v1912/v2412 leave out translational pairs with a point on a proper
// patch (rotational ones keep them); OpenFOAM 13 sums those too.
struct CyclicPairs {
    std::vector<std::pair<label, label>> pairs;
    bool rotated = false;
    Tensor forwardT{}, reverseT{};  // neighbour -> owner side, and back
};
std::vector<CyclicPairs> cyclicPairs(const PolyMesh& mesh, const MeshGeometry& g,
                                     const std::vector<char>& patchPoint) {
    using sz = std::size_t;
    const bool foundation = io::foundationDialect() || io::foundationLegacy();
    std::vector<CyclicPairs> all;
    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
        const Patch& p = mesh.patches[pi];
        if (p.type != "cyclic") continue;
        std::size_t ni = mesh.patches.size();
        for (std::size_t k = 0; k < mesh.patches.size(); ++k)
            if (mesh.patches[k].name == p.coupling.neighbourPatch) ni = k;
        if (ni == mesh.patches.size() || ni < pi || mesh.patches[ni].size != p.size) continue;
        const Patch& n = mesh.patches[ni];
        CyclicPairs cp;
        bool identity = true;
        cp.forwardT = cyclicForwardTransform(mesh, g, p, n, identity);
        cp.rotated = !identity;
        cp.reverseT = Tensor{cp.forwardT.xx, cp.forwardT.yx, cp.forwardT.zx, cp.forwardT.xy, cp.forwardT.yy,
                             cp.forwardT.zy, cp.forwardT.xz, cp.forwardT.yz, cp.forwardT.zz};
        std::vector<std::pair<label, label>>& pairs = cp.pairs;
        std::vector<char> seen(static_cast<sz>(mesh.nPoints()), 0);
        for (label i = 0; i < p.size; ++i) {
            const label fa = p.start + i, fb = n.start + i;
            const label na = mesh.faceSize(fa);
            if (na != mesh.faceSize(fb)) continue;
            const label* va = mesh.face(fa);
            const label* vb = mesh.face(fb);
            for (label j = 0; j < na; ++j) {
                const label a = va[j], b = vb[(na - j) % na];
                // A point both sides share (a baffle pair from createBaffles)
                // is one point already: nothing to swap.
                if (a == b) continue;
                if (seen[static_cast<sz>(a)]) continue;
                seen[static_cast<sz>(a)] = 1;
                if (!foundation && identity && (patchPoint[static_cast<sz>(a)] || patchPoint[static_cast<sz>(b)]))
                    continue;
                pairs.emplace_back(a, b);
            }
        }
        all.push_back(std::move(cp));
    }
    return all;
}

}  // namespace

PointInterpolation::PointInterpolation(const PolyMesh& mesh, const MeshGeometry& geometry,
                                       const io::MeshExtras* extras) {
    using sz = std::size_t;
    std::vector<parallel::ProcessorPatch> pps;
    if (parallel::active()) {
        if (!extras) throw std::logic_error("PointInterpolation: a decomposed run needs the boundary-file entries");
        pps = parallel::processorPatches(mesh, *extras);
        // processorCyclic copies are images, added by addSeparated below.
        // OpenFOAM 13/14 clouds: only baffles whose halves coincide are
        // supported across processors; their points are joined like
        // processor points (others are refused there).
        shared_ = std::make_unique<parallel::SharedPoints>(
            mesh, pps,
            io::foundationLibraries() ? parallel::SharedPoints::Cyclics::refuse : parallel::SharedPoints::Cyclics::skip);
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
    // Translational cyclics: the weight sums, then (below) the weights.
    const auto allCycPairs = cyclicPairs(mesh, geometry, patchPoint);
    bool anyCycPair = false;
    for (const auto& cp : allCycPairs) anyCycPair = anyCycPair || !cp.pairs.empty();
    bool anyProcCyclic = false;
    for (const parallel::ProcessorPatch& pp : pps) anyProcCyclic = anyProcCyclic || pp.tag != 0;
    // Decomposed with separated coupled patches anywhere (hasSeparated is
    // reduced over the processors): the cyclic sums run on the point values
    // after the processor sums, as volPointInterpolation does, instead of
    // being folded into the weights.
    separatedRuntime_ = parallel::active() && parallel::any(anyCycPair || (anyProcCyclic && !io::foundationLibraries()));
    if (separatedRuntime_) {
        if (io::foundationLibraries())
            io::refuse("parallel", "cellPoint interpolation in a cloud across cyclic patches of a decomposed "
                                   "OpenFOAM 13/14 case is not supported yet (use cell interpolation, or run it on one "
                                   "processor)");
        for (const auto& cp : allCycPairs)
            if (!cp.pairs.empty()) cyclicPairs_.push_back({cp.pairs, cp.rotated, cp.forwardT, cp.reverseT});
        // processorCyclic transforms (processorCyclicPolyPatch::calcGeometry:
        // the refer patch's cyclicPolyPatch::calcTransforms with this
        // patch's face centres as half 0 and the neighbour's as half 1).
        // A rotation without the rotational keyword is refused.
        std::vector<std::vector<Vec3>> nbrCentres(pps.size());
        std::vector<Vec3> nbrNormal0(pps.size(), Vec3{0, 0, 0}), ownNormal0(pps.size(), Vec3{0, 0, 0});
        {
            std::vector<std::vector<Vec3>> ownCentres(pps.size());
            parallel::Exchange ex;
            for (sz i = 0; i < pps.size(); ++i) {
                const parallel::ProcessorPatch& pp = pps[i];
                if (pp.tag == 0) continue;
                for (label f = pp.start; f < pp.start + pp.size; ++f)
                    ownCentres[i].push_back(geometry.faceCentres[static_cast<sz>(f)]);
                if (pp.size > 0) {
                    const Vec3 S = geometry.faceAreas[static_cast<sz>(pp.start)];
                    ownNormal0[i] = S / mag(S);
                }
                ownCentres[i].push_back(ownNormal0[i]);
                nbrCentres[i].resize(ownCentres[i].size());
                ex.receive(pp.neighbProcNo, 7950 + pp.tag, nbrCentres[i].data(), nbrCentres[i].size() * sizeof(Vec3));
            }
            for (sz i = 0; i < pps.size(); ++i)
                if (pps[i].tag != 0)
                    ex.send(pps[i].neighbProcNo, 7950 + pps[i].tag, ownCentres[i].data(),
                            ownCentres[i].size() * sizeof(Vec3));
            ex.waitAll();
            for (sz i = 0; i < pps.size(); ++i)
                if (pps[i].tag != 0) {
                    nbrNormal0[i] = nbrCentres[i].back();
                    nbrCentres[i].pop_back();
                }
        }
        bool unsupportedRotation = false;
        // processorCyclicPointPatchField: the neighbour sends its patch
        // points in the order of its reversed faces (reverseMeshPoints),
        // which is this side's patch point order; all points are added.
        for (const parallel::ProcessorPatch& pp : pps) {
            if (pp.tag == 0) continue;
            CyclicLink l;
            l.neighbour = pp.neighbProcNo;
            l.tag = 7900 + pp.tag;
            std::vector<char> seenS(static_cast<sz>(nPoints_), 0), seenR(static_cast<sz>(nPoints_), 0);
            for (label f = pp.start; f < pp.start + pp.size; ++f) {
                const label n = mesh.faceSize(f);
                const label* v = mesh.face(f);
                for (label j = 0; j < n; ++j) {
                    const label r = v[j], s = v[j == 0 ? 0 : n - j];
                    if (!seenR[static_cast<sz>(r)]) {
                        seenR[static_cast<sz>(r)] = 1;
                        l.receivePoints.push_back(r);
                    }
                    if (!seenS[static_cast<sz>(s)]) {
                        seenS[static_cast<sz>(s)] = 1;
                        l.sendPoints.push_back(s);
                    }
                }
            }
            const PatchCoupling& c = mesh.patches[static_cast<sz>(pp.referPatch)].coupling;
            const sz i = static_cast<sz>(&pp - pps.data());
            if (c.transform == "rotational" && pp.size > 0) {
                const Vec3 axis = c.rotationAxis / mag(c.rotationAxis);
                auto maxRadius = [&](const std::vector<Vec3>& ctrs) {
                    Vec3 best{0, 0, 0};
                    scalar bestR = -1;
                    for (const Vec3& x : ctrs) {
                        const Vec3 n = cross(x - c.rotationCentre, axis);
                        if (magSqr(n) > bestR) {
                            bestR = magSqr(n);
                            best = n;
                        }
                    }
                    return best;
                };
                std::vector<Vec3> own;
                for (label f = pp.start; f < pp.start + pp.size; ++f)
                    own.push_back(geometry.faceCentres[static_cast<sz>(f)]);
                Vec3 n0 = maxRadius(own), n1 = -maxRadius(nbrCentres[i]);
                n0 = n0 / mag(n0);
                n1 = n1 / mag(n1);
                const Vec3 m1 = -n1, b0 = cross(n0, axis), b1 = cross(m1, axis);
                // E0 = (axis, n0 ^ axis, n0), E1 = (axis, -n1 ^ axis, -n1) as rows;
                // revT = E1^T & E0, forwardT = revT^T.
                const Tensor e0{axis.x, axis.y, axis.z, b0.x, b0.y, b0.z, n0.x, n0.y, n0.z};
                const Tensor e1{axis.x, axis.y, axis.z, b1.x, b1.y, b1.z, m1.x, m1.y, m1.z};
                const Tensor t1 = transpose(e1);
                Tensor revT{};
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) {
                        scalar s = 0;
                        for (int k = 0; k < 3; ++k) s += t1[3 * a + k] * e0[3 * k + b];
                        revT[3 * a + b] = s;
                    }
                l.rotated = true;
                l.forwardT = transpose(revT);
            } else if (pp.size > 0 && mag(ownNormal0[i] + nbrNormal0[i]) > scalar(1e-6)) {
                unsupportedRotation = true;
            }
            cyclicLinks_.push_back(std::move(l));
        }
        if (parallel::any(unsupportedRotation))
            io::refuse("parallel", "cellPoint interpolation in a cloud across a processorCyclic patch that rotates "
                                   "without the rotational transform keyword is not supported yet (use cell "
                                   "interpolation, or run it on one processor)");
        addSeparated(sums, 1);
        shared_->first(sums, 1);
    }
    static const std::vector<CyclicPairs> noPairs;
    const std::vector<CyclicPairs>& cycPairs = separatedRuntime_ ? noPairs : allCycPairs;
    for (const auto& cp : cycPairs) {
        const auto& pairs = cp.pairs;
        std::vector<double> a(pairs.size()), b(pairs.size());
        for (std::size_t i = 0; i < pairs.size(); ++i) {
            a[i] = sums[static_cast<sz>(pairs[i].first)];
            b[i] = sums[static_cast<sz>(pairs[i].second)];
        }
        for (std::size_t i = 0; i < pairs.size(); ++i)
            sums[static_cast<sz>(pairs[i].first)] = sums[static_cast<sz>(pairs[i].second)] = a[i] + b[i];
    }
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
    // Per point: (source, weight, transform), the transform an index into
    // rotT (-1: none) that turns a vector source value into this point's
    // frame (rotational cyclics, transform(forwardT, nbr) in
    // cyclicPointPatchField::swapAddSeparated).
    struct Entry {
        label id;
        double w;
        int t;
    };
    std::vector<Tensor> rotT;
    std::vector<std::pair<std::pair<int, int>, int>> composed;
    auto compose = [&](int outer, int inner) -> int {  // outer . inner
        if (inner < 0) return outer;
        for (const auto& c : composed)
            if (c.first.first == outer && c.first.second == inner) return c.second;
        const Tensor& A = rotT[static_cast<sz>(outer)];
        const Tensor& B = rotT[static_cast<sz>(inner)];
        rotT.push_back(Tensor{A.xx * B.xx + A.xy * B.yx + A.xz * B.zx, A.xx * B.xy + A.xy * B.yy + A.xz * B.zy,
                              A.xx * B.xz + A.xy * B.yz + A.xz * B.zz, A.yx * B.xx + A.yy * B.yx + A.yz * B.zx,
                              A.yx * B.xy + A.yy * B.yy + A.yz * B.zy, A.yx * B.xz + A.yy * B.yz + A.yz * B.zz,
                              A.zx * B.xx + A.zy * B.yx + A.zz * B.zx, A.zx * B.xy + A.zy * B.yy + A.zz * B.zy,
                              A.zx * B.xz + A.zy * B.yz + A.zz * B.zz});
        composed.push_back({{outer, inner}, static_cast<int>(rotT.size()) - 1});
        return static_cast<int>(rotT.size()) - 1;
    };
    std::vector<std::vector<Entry>> eff(static_cast<sz>(nPoints_));
    for (label p = 0; p < nPoints_; ++p) {
        const auto& s = src[static_cast<sz>(p)];
        const std::vector<double>& wp = wps[static_cast<sz>(p)];
        for (std::size_t i = 0; i < s.size(); ++i)
            eff[static_cast<sz>(p)].push_back({s[i], wp[i] / sums[static_cast<sz>(p)], -1});
    }
    auto addInto = [](std::vector<Entry>& x, label id, double wq, int t) {
        auto it = std::find_if(x.begin(), x.end(), [&](const Entry& e) { return e.id == id && e.t == t; });
        if (it == x.end())
            x.push_back({id, wq, t});
        else
            it->w += wq;
    };
    for (const auto& cp : cycPairs) {
        const auto& pairs = cp.pairs;
        int fwd = -1, rev = -1;
        if (cp.rotated) {
            rotT.push_back(cp.forwardT);
            fwd = static_cast<int>(rotT.size()) - 1;
            rotT.push_back(cp.reverseT);
            rev = static_cast<int>(rotT.size()) - 1;
        }
        std::vector<std::vector<Entry>> a(pairs.size()), b(pairs.size());
        for (std::size_t i = 0; i < pairs.size(); ++i) {
            a[i] = eff[static_cast<sz>(pairs[i].first)];
            b[i] = eff[static_cast<sz>(pairs[i].second)];
        }
        for (std::size_t i = 0; i < pairs.size(); ++i) {
            auto& ea = eff[static_cast<sz>(pairs[i].first)];
            auto& eb = eff[static_cast<sz>(pairs[i].second)];
            for (const Entry& e : b[i]) addInto(ea, e.id, e.w, cp.rotated ? compose(fwd, e.t) : e.t);
            for (const Entry& e : a[i]) addInto(eb, e.id, e.w, cp.rotated ? compose(rev, e.t) : e.t);
        }
    }
    if (!links.empty()) {
        const std::vector<std::vector<Entry>> own = eff;
        for (const SeparatedLink& l : links)
            for (const Entry& e : own[static_cast<sz>(l.from)]) addInto(eff[static_cast<sz>(l.to)], e.id, l.coeff * e.w, e.t);
    }
    // From v2012 (volPointInterpolation::makeWeights/interpolateOne): with
    // separated coupled patches, every boundary point's value is divided by
    // the interpolation of one there.
    if (separatedRuntime_ && io::esiSince(2012)) {
        // The interpolation of one at the boundary points, through the
        // same sums; its inverse scales them (volPointInterpolation::
        // makeWeights, interpolateOne).
        std::vector<double> one(static_cast<sz>(nPoints_), 0.0);
        for (label p = 0; p < nPoints_; ++p)
            for (const Entry& x : eff[static_cast<sz>(p)]) one[static_cast<sz>(p)] += x.w;
        shared_->sum(one, 1);
        addSeparated(one, 1);
        std::vector<char> boundaryPoint(static_cast<sz>(nPoints_), 0);
        for (label f = ni; f < nf; ++f)
            for (label k = mesh.faceOffsets[static_cast<sz>(f)]; k < mesh.faceOffsets[static_cast<sz>(f) + 1]; ++k)
                boundaryPoint[static_cast<sz>(mesh.faceVertices[static_cast<sz>(k)])] = 1;
        for (label p = 0; p < nPoints_; ++p)
            if (boundaryPoint[static_cast<sz>(p)]) {
                normPoints_.push_back(p);
                norm_.push_back(1.0 / one[static_cast<sz>(p)]);
            }
    }
    if (!separatedRuntime_ && io::esiSince(2012) && (!links.empty() || anyCycPair)) {
        std::vector<char> boundaryPoint(static_cast<sz>(nPoints_), 0);
        for (label f = ni; f < nf; ++f)
            for (label k = mesh.faceOffsets[static_cast<sz>(f)]; k < mesh.faceOffsets[static_cast<sz>(f) + 1]; ++k)
                boundaryPoint[static_cast<sz>(mesh.faceVertices[static_cast<sz>(k)])] = 1;
        for (label p = 0; p < nPoints_; ++p) {
            auto& e = eff[static_cast<sz>(p)];
            double one = 0;
            for (const auto& x : e) one += x.w;
            if (!boundaryPoint[static_cast<sz>(p)] || one <= 0) continue;
            for (auto& x : e) x.w /= one;
        }
    }
    std::vector<label> rp, roff{0}, rsrc, rti;
    std::vector<scalar> rw;
    for (label p = 0; p < nPoints_; ++p) {
        bool any = false;
        for (const Entry& e : eff[static_cast<sz>(p)]) {
            ids.push_back(e.id);
            w.push_back(static_cast<scalar>(e.w));
            if (e.t < 0) continue;
            any = true;
            rsrc.push_back(e.id);
            rw.push_back(static_cast<scalar>(e.w));
            rti.push_back(e.t);
        }
        if (any) {
            rp.push_back(p);
            roff.push_back(static_cast<label>(rsrc.size()));
        }
        off[static_cast<sz>(p) + 1] = static_cast<label>(ids.size());
    }
    offsets_.assign(off);
    sources_.assign(ids);
    weights_.assign(w);
    rotPoints_.assign(rp);
    rotOffsets_.assign(roff);
    rotSources_.assign(rsrc);
    rotTransforms_.assign(rti);
    rotWeights_.assign(rw);
    rotT_.assign(rotT);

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

void PointInterpolation::addSeparated(std::vector<double>& v, int nComp) const {
    // volPointInterpolation::addSeparated: every coupled point patch's
    // initSwapAddSeparated (the processorCyclic sends, taken before any
    // addition), then in patch order the cyclic swaps (each side gets the
    // other's value added) and the processorCyclic additions.
    using sz = std::size_t;
    const sz nc = static_cast<sz>(nComp);
    std::vector<std::vector<double>> send(cyclicLinks_.size()), recv(cyclicLinks_.size());
    parallel::Exchange ex;
    for (sz i = 0; i < cyclicLinks_.size(); ++i) {
        const CyclicLink& l = cyclicLinks_[i];
        for (label p : l.sendPoints)
            for (sz c = 0; c < nc; ++c) send[i].push_back(v[static_cast<sz>(p) * nc + c]);
        recv[i].resize(l.receivePoints.size() * nc);
        ex.receive(l.neighbour, l.tag, recv[i].data(), recv[i].size() * sizeof(double));
    }
    for (sz i = 0; i < cyclicLinks_.size(); ++i)
        ex.send(cyclicLinks_[i].neighbour, cyclicLinks_[i].tag, send[i].data(), send[i].size() * sizeof(double));
    auto turn = [nc](const Tensor& R, double* x) {
        if (nc != 3) return;
        const double v0 = x[0], v1 = x[1], v2 = x[2];
        x[0] = static_cast<double>(R.xx * v0 + R.xy * v1 + R.xz * v2);
        x[1] = static_cast<double>(R.yx * v0 + R.yy * v1 + R.yz * v2);
        x[2] = static_cast<double>(R.zx * v0 + R.zy * v1 + R.zz * v2);
    };
    for (const CyclicPairList& cl : cyclicPairs_) {
        const auto& pairs = cl.pairs;
        std::vector<double> a(pairs.size() * nc), b(pairs.size() * nc);
        for (sz i = 0; i < pairs.size(); ++i)
            for (sz c = 0; c < nc; ++c) {
                a[i * nc + c] = v[static_cast<sz>(pairs[i].first) * nc + c];
                b[i * nc + c] = v[static_cast<sz>(pairs[i].second) * nc + c];
            }
        for (sz i = 0; i < pairs.size(); ++i) {
            // pf[a] = transform(forwardT, nbr[b]), nbrPf[b] = transform(reverseT, own[a])
            double ta[3] = {0, 0, 0}, tb[3] = {0, 0, 0};
            for (sz c = 0; c < nc; ++c) {
                ta[c] = a[i * nc + c];
                tb[c] = b[i * nc + c];
            }
            if (cl.rotated) {
                turn(cl.forwardT, tb);
                turn(cl.reverseT, ta);
            }
            for (sz c = 0; c < nc; ++c) {
                v[static_cast<sz>(pairs[i].first) * nc + c] = a[i * nc + c] + tb[c];
                v[static_cast<sz>(pairs[i].second) * nc + c] = b[i * nc + c] + ta[c];
            }
        }
    }
    ex.waitAll();
    for (sz i = 0; i < cyclicLinks_.size(); ++i) {
        const CyclicLink& l = cyclicLinks_[i];
        for (sz j = 0; j < l.receivePoints.size(); ++j) {
            if (l.rotated) turn(l.forwardT, &recv[i][j * nc]);
            for (sz c = 0; c < nc; ++c) v[static_cast<sz>(l.receivePoints[j]) * nc + c] += recv[i][j * nc + c];
        }
    }
}

template <class T>
void PointInterpolation::syncSeparated(Array<T>& out) const {
    // interpolateBoundaryField: syncUntransformedData (plus), addSeparated,
    // the normalisation, pushUntransformedData.
    using sz = std::size_t;
    constexpr int nc = sizeof(T) / sizeof(scalar);
    std::vector<T> h = out.toHost();
    std::vector<double> v(h.size() * nc);
    for (sz p = 0; p < h.size(); ++p)
        for (int c = 0; c < nc; ++c) v[p * nc + static_cast<sz>(c)] = reinterpret_cast<const scalar*>(&h[p])[c];
    shared_->sum(v, nc);
    addSeparated(v, nc);
    for (sz k = 0; k < normPoints_.size(); ++k)
        for (int c = 0; c < nc; ++c) v[static_cast<sz>(normPoints_[k]) * nc + static_cast<sz>(c)] *= norm_[k];
    shared_->first(v, nc);
    for (sz p = 0; p < h.size(); ++p)
        for (int c = 0; c < nc; ++c)
            reinterpret_cast<scalar*>(&h[p])[c] = static_cast<scalar>(v[p * nc + static_cast<sz>(c)]);
    out.assign(h);
}

void PointInterpolation::interpolate(const Array<scalar>& in, const Array<scalar>& b, Array<scalar>& out) const {
    if (out.size() != nPoints_) out.resize(nPoints_);
    interp(nPoints_, nCells_, offsets_.data(), sources_.data(), weights_.data(), in.data(), b.data(), out.data());
    if (separatedRuntime_)
        syncSeparated(out);
    else
        syncShared(out);
}

void PointInterpolation::interpolate(const Array<Vec3>& in, const Array<Vec3>& b, Array<Vec3>& out) const {
    if (out.size() != nPoints_) out.resize(nPoints_);
    interp(nPoints_, nCells_, offsets_.data(), sources_.data(), weights_.data(), in.data(), b.data(), out.data());
    if (const label nr = rotPoints_.size()) {
        // Rotational cyclics: the transformed sources (counted untransformed
        // above) turned into this side's frame.
        const label *rpp = rotPoints_.data(), *ro = rotOffsets_.data(), *rs = rotSources_.data(),
                    *rt = rotTransforms_.data();
        const scalar* rwp = rotWeights_.data();
        const Tensor* T = rotT_.data();
        const Vec3* vi = in.data();
        const Vec3* vb = b.data();
        Vec3* o = out.data();
        const label nc = nCells_;
        parallel_for(
            nr, VELA_LAMBDA(label i) {
                Vec3 d{0, 0, 0};
                for (label k = ro[i]; k < ro[i + 1]; ++k) {
                    const label id = rs[k];
                    const Vec3 v = id < nc ? vi[id] : vb[id - nc];
                    const Tensor& R = T[rt[k]];
                    const Vec3 rv{R.xx * v.x + R.xy * v.y + R.xz * v.z, R.yx * v.x + R.yy * v.y + R.yz * v.z,
                                  R.zx * v.x + R.zy * v.y + R.zz * v.z};
                    d += rwp[k] * (rv - v);
                }
                o[rpp[i]] += d;
            });
    }
    if (separatedRuntime_)
        syncSeparated(out);
    else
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
