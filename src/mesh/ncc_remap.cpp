// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/mesh/ncc_remap.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include "ncc/stitcher.hpp"
#include "vela/mesh/fv_mesh.hpp"
#include "vela/parallel/comm.hpp"

namespace vela {

namespace {

template <class T>
std::vector<T> fetch(const Array<T>& a, label start, label n) {
    std::vector<T> v(static_cast<std::size_t>(n));
    if (n > 0) mem::copyBackendToHost(v.data(), a.data() + start, sizeof(T) * static_cast<std::size_t>(n));
    return v;
}

template <class T>
void put(Array<T>& a, label start, const std::vector<T>& v) {
    if (!v.empty()) mem::copyHostToBackend(a.data() + start, v.data(), sizeof(T) * v.size());
}

label findPatch(const std::vector<Patch>& patches, const std::string& name) {
    for (std::size_t i = 0; i < patches.size(); ++i)
        if (patches[i].name == name) return static_cast<label>(i);
    return -1;
}

// OpenFOAM 13 small (DBL_EPSILON), vSmall (DBL_MIN) and rootVSmall in the
// working precision.
constexpr scalar kSmall = std::numeric_limits<scalar>::epsilon();
constexpr scalar kVSmall = std::numeric_limits<scalar>::min();

using Lists = std::vector<std::vector<scalar>>;

bool isCouplePatch(const Patch& p) { return p.type == "nonConformalCyclic" || p.type == "nonConformalProcessorCyclic"; }

// The other side's values of each nonConformalProcessorCyclic side (empty
// for the others): the sides to each processor are sent in the order of
// their (couple patch, its neighbour) names, received in the order of
// (neighbour, couple patch), so that each side meets its partner.
// Collective among the processors that share couples.
template <class T>
std::vector<std::vector<T>> remoteSides(const NonConformalStitchLayout& L, const std::vector<std::vector<T>>& side) {
    std::vector<std::vector<T>> remote(L.sides.size());
    std::map<int, std::vector<std::size_t>> to;
    for (std::size_t i = 0; i < L.sides.size(); ++i)
        if (L.sides[i].nbrProc >= 0) to[L.sides[i].nbrProc].push_back(i);
    if (to.empty()) return remote;
    auto reversed = [](const std::string& k) {
        const std::size_t c = k.find('\n');
        return k.substr(c + 1) + '\n' + k.substr(0, c);
    };
    std::vector<std::vector<T>> sendBufs, recvBufs;
    std::vector<std::vector<std::size_t>> recvOrders;
    parallel::Exchange ex;
    for (auto& [r, list] : to) {
        std::vector<std::size_t> send = list, recv = list;
        std::sort(send.begin(), send.end(),
                  [&](std::size_t a, std::size_t b) { return L.sides[a].key < L.sides[b].key; });
        std::sort(recv.begin(), recv.end(),
                  [&](std::size_t a, std::size_t b) { return reversed(L.sides[a].key) < reversed(L.sides[b].key); });
        std::vector<T> sb;
        for (const std::size_t i : send) sb.insert(sb.end(), side[i].begin(), side[i].end());
        std::size_t n = 0;
        for (const std::size_t i : recv) n += side[i].size();
        sendBufs.push_back(std::move(sb));
        recvBufs.emplace_back(n);
        recvOrders.push_back(std::move(recv));
    }
    std::size_t j = 0;
    for (auto& [r, list] : to) {
        constexpr int tag = 7341;
        ex.receive(r, tag, recvBufs[j].data(), recvBufs[j].size() * sizeof(T));
        ex.send(r, tag, sendBufs[j].data(), sendBufs[j].size() * sizeof(T));
        ++j;
    }
    ex.waitAll();
    for (j = 0; j < recvOrders.size(); ++j) {
        std::size_t at = 0;
        for (const std::size_t i : recvOrders[j]) {
            remote[i].assign(recvBufs[j].begin() + static_cast<std::ptrdiff_t>(at),
                             recvBufs[j].begin() + static_cast<std::ptrdiff_t>(at + side[i].size()));
            at += side[i].size();
        }
    }
    return remote;
}

// The values of a field on the stitched faces, the error faces and the
// original faces.
template <class T>
struct Faces {
    std::vector<std::vector<T>> side, error, orig;
};

template <class T>
Faces<T> fetchFaces(const NonConformalStitchLayout& L, const Array<T>& a) {
    Faces<T> f;
    for (const auto& s : L.sides) f.side.push_back(fetch(a, s.ghost0, s.nActive));
    for (const auto& o : L.origs) {
        f.orig.push_back(fetch(a, o.face0, o.size));
        f.error.push_back(fetch(a, o.error0, 2 * o.size));
    }
    return f;
}

template <class T>
void putFaces(const NonConformalStitchLayout& L, const Faces<T>& f, Array<T>& a) {
    for (std::size_t i = 0; i < L.sides.size(); ++i) put(a, L.sides[i].ghost0, f.side[i]);
    for (std::size_t i = 0; i < L.origs.size(); ++i) {
        put(a, L.origs[i].face0, f.orig[i]);
        put(a, L.origs[i].error0, f.error[i]);
    }
}

// fvMeshStitcherTools::fieldRMapSum of the nonConformal patches into their
// original faces: the nonConformalCyclic patches, then the
// nonConformalError patches (patch order), each sum starting from zero and
// added to the result. `error` per original patch, two faces per face.
template <class T>
std::vector<std::vector<T>> sumIntoOrig(const NonConformalStitchLayout& L, const std::vector<std::vector<T>>& side,
                                        const std::vector<std::vector<T>>& error, bool areaWeighted) {
    std::vector<std::vector<T>> r;
    for (const auto& o : L.origs) r.emplace_back(static_cast<std::size_t>(o.size), T{});
    for (std::size_t i = 0; i < L.sides.size(); ++i) {
        const auto& s = L.sides[i];
        auto& t = r[static_cast<std::size_t>(s.orig)];
        std::vector<T> sum(t.size(), T{});
        for (label k = 0; k < s.nActive; ++k) {
            const std::size_t kk = static_cast<std::size_t>(k);
            sum[static_cast<std::size_t>(s.origFace[kk])] += areaWeighted ? side[i][kk] * s.magSf[kk] : side[i][kk];
        }
        for (std::size_t j = 0; j < t.size(); ++j) t[j] += sum[j];
    }
    std::vector<std::size_t> order(L.origs.size());
    for (std::size_t j = 0; j < order.size(); ++j) order[j] = j;
    std::sort(order.begin(), order.end(),
              [&](std::size_t x, std::size_t y) { return L.origs[x].errorPatch < L.origs[y].errorPatch; });
    for (const std::size_t j : order) {
        const auto& o = L.origs[j];
        auto& t = r[j];
        std::vector<T> sum(t.size(), T{});
        for (std::size_t k = 0; k < o.errorMagSf.size(); ++k)
            sum[k / 2] += areaWeighted ? error[j][k] * o.errorMagSf[k] : error[j][k];
        for (std::size_t k = 0; k < t.size(); ++k) t[k] += sum[k];
    }
    return r;
}

// synchronisedBoundaryField: w*self + v*other on both sides, w = v = 1/2,
// v negated for a flux.
template <class T>
void synchronise(const NonConformalStitchLayout& L, std::vector<std::vector<T>>& side, bool flux) {
    const std::vector<std::vector<T>> before = side;
    const std::vector<std::vector<T>> remote = remoteSides(L, side);
    const scalar w = scalar(0.5), v = flux ? scalar(-0.5) : scalar(0.5);
    for (std::size_t i = 0; i < L.sides.size(); ++i) {
        const auto& s = L.sides[i];
        if (s.nbr < 0 && s.nbrProc < 0) continue;
        const auto& other = s.nbrProc >= 0 ? remote[i] : before[static_cast<std::size_t>(s.nbr)];
        if (other.size() != side[i].size())
            throw std::logic_error("non-conformal couple: the two sides have different stitched faces");
        for (std::size_t k = 0; k < side[i].size(); ++k) side[i][k] = side[i][k] * w + other[k] * v;
    }
}

// unconformedBoundaryField of a flux: each stitched face takes its original
// face's conformed value times its share of the whole face's area, the
// original face its own share, the error faces nothing.
void unconformFlux(const NonConformalStitchLayout& L, const Lists& nc, Faces<scalar>& f) {
    f.side.assign(L.sides.size(), {});
    f.error.assign(L.origs.size(), {});
    for (std::size_t i = 0; i < L.sides.size(); ++i) {
        const auto& s = L.sides[i];
        const auto& o = L.origs[static_cast<std::size_t>(s.orig)];
        auto& v = f.side[i];
        v.resize(static_cast<std::size_t>(s.nActive));
        for (std::size_t k = 0; k < v.size(); ++k) {
            const std::size_t of = static_cast<std::size_t>(s.origFace[k]);
            const scalar total = o.magSf[of] + o.ncMagSf[of];
            v[k] = nc[static_cast<std::size_t>(s.orig)][of] * (s.magSf[k] / total);
        }
    }
    for (std::size_t j = 0; j < L.origs.size(); ++j) f.error[j].assign(L.origs[j].errorMagSf.size(), scalar(0));
    for (std::size_t j = 0; j < L.origs.size(); ++j) {
        const auto& o = L.origs[j];
        for (std::size_t k = 0; k < f.orig[j].size(); ++k) {
            const scalar total = o.magSf[k] + o.ncMagSf[k];
            f.orig[j][k] *= o.magSf[k] / total;
        }
    }
}

void checkSameOrigs(const NonConformalStitchLayout& a, const NonConformalStitchLayout& b) {
    if (a.origs.size() != b.origs.size() || a.sides.size() != b.sides.size())
        throw std::logic_error("non-conformal couples: the stitch layouts do not match");
    for (std::size_t j = 0; j < a.origs.size(); ++j)
        if (a.origs[j].face0 != b.origs[j].face0 || a.origs[j].size != b.origs[j].size)
            throw std::logic_error("non-conformal couples: the original patches moved");
}

}  // namespace

NonConformalStitchLayout nonConformalStitchLayout(const FvMesh& mesh) {
    NonConformalStitchLayout L;
    const std::vector<Patch>& patches = mesh.patches();
    const Couplings& cp = mesh.couplings();
    const label np = static_cast<label>(patches.size());
    const label nG = cp.nGhosts, nPI = mesh.nPolyInternalFaces();
    std::vector<label> sideOfPatch(static_cast<std::size_t>(np), -1), origOfPatch(static_cast<std::size_t>(np), -1);
    bool any = false;
    // Couples between regions (nonConformalMappedWall): their stitched faces
    // are boundary faces of the patch; the other side is in another region.
    auto movingSide = [](const Patch& p) {
        return (isCouplePatch(p) || p.type == "nonConformalMappedWall") && p.coupling.stitchMoving;
    };
    for (const Patch& p : patches) any = any || movingSide(p);
    if (!any) return L;
    // (|Sf| of the patches' faces alone: the geometry may be on the device)
    if (!mesh.stitchResult()) throw std::logic_error("non-conformal couples: the mesh was not stitched");
    const ncc::StitchResult& st = *mesh.stitchResult();
    std::unordered_map<label, std::size_t> changed;
    for (std::size_t i = 0; i < st.changedFaces.size(); ++i) changed[st.changedFaces[i]] = i;
    for (label pi = 0; pi < np; ++pi) {
        const Patch& p = patches[static_cast<std::size_t>(pi)];
        if (!movingSide(p)) continue;
        const bool mapped = p.type == "nonConformalMappedWall";
        const label oi = findPatch(patches, p.coupling.originalPatch);
        if (oi < 0) throw std::runtime_error(p.type + " patch " + p.name + ": no original patch");
        const Patch& op = patches[static_cast<std::size_t>(oi)];
        const label origPolyStart = op.start - nG;
        if (origOfPatch[static_cast<std::size_t>(oi)] < 0) {
            NonConformalStitchLayout::Orig o;
            o.patch = oi;
            o.face0 = op.start;
            o.size = op.size;
            o.magSf = mesh.magSfAt(op.start, op.size);
            for (label i = 0; i < op.size; ++i) {
                const auto it = changed.find(origPolyStart + i);
                if (it == changed.end()) throw std::logic_error("non-conformal couples: original face not stitched");
                const ncc::D3 a = st.changedPolySf[it->second], c = st.changedPolyCf[it->second];
                o.polySf.push_back(Vec3(scalar(a.x), scalar(a.y), scalar(a.z)));
                o.polyCf.push_back(Vec3(scalar(c.x), scalar(c.y), scalar(c.z)));
            }
            o.ncMagSf.assign(static_cast<std::size_t>(op.size), scalar(0));
            for (label ei = 0; ei < np; ++ei) {
                const Patch& ep = patches[static_cast<std::size_t>(ei)];
                if (ep.type == "nonConformalError" && ep.coupling.stitchMoving && ep.coupling.originalPatch == op.name)
                    o.errorPatch = ei;
            }
            if (o.errorPatch < 0 || patches[static_cast<std::size_t>(o.errorPatch)].size != 2 * op.size)
                throw std::runtime_error("nonConformalCyclic patch " + p.name + ": no nonConformalError patch on " +
                                         op.name);
            o.error0 = patches[static_cast<std::size_t>(o.errorPatch)].start;
            o.errorMagSf = mesh.magSfAt(o.error0, 2 * op.size);
            origOfPatch[static_cast<std::size_t>(oi)] = static_cast<label>(L.origs.size());
            L.origs.push_back(std::move(o));
        }
        NonConformalStitchLayout::Side s;
        s.patch = pi;
        s.mapped = mapped;
        s.nActive = cp.stitchedPatchSize[static_cast<std::size_t>(pi)];
        s.orig = origOfPatch[static_cast<std::size_t>(oi)];
        if (mapped) {
            s.ghost0 = p.start;
            for (label k = 0; k < s.nActive; ++k)
                s.origFace.push_back(mesh.polyFaces()[static_cast<std::size_t>(p.start + k)] - origPolyStart);
            s.magSf = mesh.magSfAt(p.start, s.nActive);
        } else {
            const label gs = cp.patchGhostStart[static_cast<std::size_t>(pi)];
            s.ghost0 = nPI + gs;
            for (label k = 0; k < s.nActive; ++k)
                s.origFace.push_back(cp.ghostFace[static_cast<std::size_t>(gs + k)] - origPolyStart);
            s.magSf = mesh.magSfAt(s.ghost0, s.nActive);
        }
        if (p.type == "nonConformalProcessorCyclic") {
            // Its couple patch (referPatch) and that patch's neighbour.
            const label ri = findPatch(patches, p.coupling.referPatch);
            if (ri < 0)
                throw std::runtime_error("nonConformalProcessorCyclic patch " + p.name + ": no patch " +
                                         p.coupling.referPatch);
            s.nbrProc = p.coupling.neighbProcNo;
            s.key = p.coupling.referPatch + '\n' + patches[static_cast<std::size_t>(ri)].coupling.neighbourPatch;
        }
        sideOfPatch[static_cast<std::size_t>(pi)] = static_cast<label>(L.sides.size());
        L.sides.push_back(std::move(s));
    }
    for (label pi = 0; pi < np; ++pi) {
        const label si = sideOfPatch[static_cast<std::size_t>(pi)];
        if (si < 0 || L.sides[static_cast<std::size_t>(si)].nbrProc >= 0) continue;
        if (patches[static_cast<std::size_t>(pi)].type == "nonConformalMappedWall") continue;  // other region
        const label ni = findPatch(patches, patches[static_cast<std::size_t>(pi)].coupling.neighbourPatch);
        L.sides[static_cast<std::size_t>(si)].nbr = ni < 0 ? -1 : sideOfPatch[static_cast<std::size_t>(ni)];
    }
    // origNcMagSfb
    Lists magSfs, errMagSfs;
    for (const auto& s : L.sides) magSfs.push_back(s.magSf);
    for (const auto& o : L.origs) errMagSfs.push_back(o.errorMagSf);
    const Lists nc = sumIntoOrig(L, magSfs, errMagSfs, false);
    for (std::size_t j = 0; j < L.origs.size(); ++j) L.origs[j].ncMagSf = nc[j];
    return L;
}

std::vector<NonConformalPatchFaceMap> nonConformalMappedPatchMaps(const NonConformalStitchLayout& before,
                                                                  const NonConformalStitchLayout& after) {
    std::vector<NonConformalPatchFaceMap> maps;
    if (after.empty()) return maps;
    checkSameOrigs(before, after);
    for (std::size_t i = 0; i < after.sides.size(); ++i) {
        const auto& s = after.sides[i];
        if (!s.mapped) continue;
        const auto& s0 = before.sides.at(i);
        if (s0.patch != s.patch) throw std::logic_error("non-conformal couples: the stitch layouts do not match");
        // The faces before on each original face, and their area.
        std::unordered_map<label, std::vector<label>> onOrig;
        for (label k = 0; k < s0.nActive; ++k) onOrig[s0.origFace[static_cast<std::size_t>(k)]].push_back(k);
        NonConformalPatchFaceMap m;
        m.patch = s.patch;
        m.nFaces = s.nActive;
        m.offsets.push_back(0);
        for (label k = 0; k < s.nActive; ++k) {
            const auto it = onOrig.find(s.origFace[static_cast<std::size_t>(k)]);
            if (it != onOrig.end()) {
                scalar total = 0;
                for (const label j : it->second) total += s0.magSf[static_cast<std::size_t>(j)];
                for (const label j : it->second) {
                    m.from.push_back(j);
                    m.weight.push_back(s0.magSf[static_cast<std::size_t>(j)] / std::max(total, std::sqrt(kVSmall)));
                }
            }
            m.offsets.push_back(static_cast<label>(m.from.size()));
        }
        maps.push_back(std::move(m));
    }
    return maps;
}

template <class T>
void remapNonConformalValues(const NonConformalStitchLayout& before, const NonConformalStitchLayout& after,
                             Array<T>& field) {
    if (after.empty()) return;
    checkSameOrigs(before, after);
    // conformedNcBoundaryField: the area-weighted mean of the stitched and
    // error faces.
    Faces<T> old = fetchFaces(before, field);
    std::vector<std::vector<T>> nc = sumIntoOrig(before, old.side, old.error, true);
    for (std::size_t j = 0; j < nc.size(); ++j)
        for (std::size_t k = 0; k < nc[j].size(); ++k)
            nc[j][k] = nc[j][k] / std::max(before.origs[j].ncMagSf[k], kVSmall);
    // unconformedBoundaryField + synchronisedBoundaryField: the original
    // faces keep their values, the error faces take them.
    Faces<T> f;
    f.orig = std::move(old.orig);
    for (const auto& s : after.sides) {
        std::vector<T> v(static_cast<std::size_t>(s.nActive));
        for (std::size_t k = 0; k < v.size(); ++k)
            v[k] = nc[static_cast<std::size_t>(s.orig)][static_cast<std::size_t>(s.origFace[k])];
        f.side.push_back(std::move(v));
    }
    for (std::size_t j = 0; j < after.origs.size(); ++j) {
        std::vector<T> e(after.origs[j].errorMagSf.size());
        for (std::size_t k = 0; k < e.size(); ++k) e[k] = f.orig[j][k / 2];
        f.error.push_back(std::move(e));
    }
    synchronise(after, f.side, false);
    putFaces(after, f, field);
}

template void remapNonConformalValues<scalar>(const NonConformalStitchLayout&, const NonConformalStitchLayout&,
                                              Array<scalar>&);
template void remapNonConformalValues<Vec3>(const NonConformalStitchLayout&, const NonConformalStitchLayout&,
                                            Array<Vec3>&);

void remapNonConformalFlux(const NonConformalStitchLayout& before, const NonConformalStitchLayout& after,
                           Array<scalar>& flux, const std::vector<char>* fixedOrigs) {
    if (after.empty()) return;
    checkSameOrigs(before, after);
    Faces<scalar> old = fetchFaces(before, flux);
    // conformedOrigBoundaryField and conformedNcBoundaryField: each scaled
    // from its own area to the whole face's.
    Lists nc = sumIntoOrig(before, old.side, old.error, false);
    for (std::size_t j = 0; j < before.origs.size(); ++j) {
        const auto& o = before.origs[j];
        if (fixedOrigs && j < fixedOrigs->size() && (*fixedOrigs)[j]) {
            std::fill(nc[j].begin(), nc[j].end(), scalar(0));
            continue;
        }
        for (std::size_t k = 0; k < nc[j].size(); ++k) {
            const scalar total = o.magSf[k] + o.ncMagSf[k];
            old.orig[j][k] *= total / std::max(o.magSf[k], kSmall * total);
            nc[j][k] *= total / std::max(o.ncMagSf[k], kSmall * total);
        }
    }
    Faces<scalar> f;
    f.orig = std::move(old.orig);
    unconformFlux(after, nc, f);
    synchronise(after, f.side, true);
    putFaces(after, f, flux);
}

void remapNonConformalMeshFlux(const NonConformalStitchLayout* before, const NonConformalStitchLayout& after,
                               Array<scalar>& meshFlux, const NonConformalMeshPhiCorrection* correct) {
    if (after.empty()) return;
    Lists orig;
    if (before) {
        // conformCorrectMeshPhi: the stitched and error faces' fluxes added
        // to their original faces (patch by patch).
        checkSameOrigs(*before, after);
        Faces<scalar> old = fetchFaces(*before, meshFlux);
        orig = std::move(old.orig);
        Lists noSide(before->sides.size()), noError(before->origs.size());
        for (std::size_t i = 0; i < before->sides.size(); ++i)
            noSide[i].assign(static_cast<std::size_t>(before->sides[i].nActive), scalar(0));
        for (std::size_t j = 0; j < before->origs.size(); ++j)
            noError[j].assign(before->origs[j].errorMagSf.size(), scalar(0));
        const Lists parts = sumIntoOrig(*before, old.side, noError, false);
        const Lists errors = sumIntoOrig(*before, noSide, old.error, false);
        for (std::size_t j = 0; j < orig.size(); ++j)
            for (std::size_t k = 0; k < orig[j].size(); ++k) {
                orig[j][k] += parts[j][k];
                orig[j][k] += errors[j][k];
            }
    } else {
        for (const auto& o : after.origs) orig.push_back(fetch(meshFlux, o.face0, o.size));
    }
    // unconformedBoundaryField(phi, phi), then unconformErrorFaceCorrectMeshPhi:
    // the two sides synchronised, the change shared between the error faces.
    Faces<scalar> f;
    const Lists nc = orig;
    f.orig = std::move(orig);
    unconformFlux(after, nc, f);
    if (correct && !before) {
        const Lists remote = remoteSides(after, f.side);
        correctNonConformalMeshPhi(*correct, after, f.side, remote, f.orig, f.error, meshFlux);
    }
    const Lists unsynced = f.side;
    synchronise(after, f.side, true);
    for (std::size_t i = 0; i < after.sides.size(); ++i) {
        const auto& s = after.sides[i];
        for (std::size_t k = 0; k < f.side[i].size(); ++k) {
            const scalar err = unsynced[i][k] - f.side[i][k];
            const std::size_t e0 = 2 * static_cast<std::size_t>(s.origFace[k]);
            auto& e = f.error[static_cast<std::size_t>(s.orig)];
            e[e0] += err / 2;
            e[e0 + 1] += err / 2;
        }
    }
    putFaces(after, f, meshFlux);
}

std::vector<std::pair<label, Vec3>> nonConformalErrorAreas(const NonConformalStitchLayout& before,
                                                           const NonConformalStitchLayout& after,
                                                           const Array<scalar>& meshFlux, double deltaT) {
    std::vector<std::pair<label, Vec3>> areas;
    if (after.empty()) return areas;
    checkSameOrigs(before, after);
    // The mesh velocity of each stitched face: the larger of its two
    // original faces' centre speeds, then the area-weighted mean per
    // original face (the error faces count with no speed, and so do the
    // faces of couples between regions, which are not coupled patches).
    Lists speed;
    for (const auto& s : after.sides) {
        std::vector<scalar> v(static_cast<std::size_t>(s.nActive), scalar(0));
        if (s.mapped) {
            speed.push_back(std::move(v));
            continue;
        }
        const auto& o = after.origs[static_cast<std::size_t>(s.orig)];
        const auto& o0 = before.origs[static_cast<std::size_t>(s.orig)];
        for (std::size_t k = 0; k < v.size(); ++k) {
            const std::size_t of = static_cast<std::size_t>(s.origFace[k]);
            v[k] = mag(o.polyCf[of] - o0.polyCf[of]) / static_cast<scalar>(deltaT);
        }
        speed.push_back(std::move(v));
    }
    Lists maxSpeed = speed;
    const Lists remoteSpeed = remoteSides(after, speed);
    for (std::size_t i = 0; i < after.sides.size(); ++i) {
        const label n = after.sides[i].nbr;
        if (n < 0 && after.sides[i].nbrProc < 0) continue;
        const auto& other = after.sides[i].nbrProc >= 0 ? remoteSpeed[i] : speed[static_cast<std::size_t>(n)];
        for (std::size_t k = 0; k < maxSpeed[i].size(); ++k) maxSpeed[i][k] = std::max(speed[i][k], other[k]);
    }
    Lists noError;
    for (const auto& o : after.origs) noError.emplace_back(o.errorMagSf.size(), scalar(0));
    Lists magUf = sumIntoOrig(after, maxSpeed, noError, true);
    for (std::size_t j = 0; j < magUf.size(); ++j)
        for (std::size_t k = 0; k < magUf[j].size(); ++k)
            magUf[j][k] = magUf[j][k] / std::max(after.origs[j].ncMagSf[k], kVSmall);
    const scalar rootVSmall = std::sqrt(kVSmall);
    for (std::size_t j = 0; j < after.origs.size(); ++j) {
        const auto& o = after.origs[j];
        const std::vector<scalar> e = fetch(meshFlux, o.error0, 2 * o.size);
        for (label i = 0; i < o.size; ++i) {
            const std::size_t ii = static_cast<std::size_t>(i);
            const scalar polyMag = mag(o.polySf[ii]);
            const Vec3 n = o.polySf[ii] / polyMag;
            const Vec3 errorSf = n * std::min(std::abs(e[2 * ii]) / std::max(magUf[j][ii], kVSmall), polyMag);
            areas.push_back({o.error0 + 2 * i, n * rootVSmall + errorSf});
            areas.push_back({o.error0 + 2 * i + 1, n * (-rootVSmall) - errorSf});
        }
    }
    return areas;
}

}  // namespace vela
