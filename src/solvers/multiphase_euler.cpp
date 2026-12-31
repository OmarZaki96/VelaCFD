// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// N-phase Euler-Euler solver (OpenFOAM multiphaseEulerFoam, v1912), written
// from the published algorithm. The term order follows OpenFOAM's
// expressions so that the round-off of the two codes stays comparable;
// every field operation runs in device kernels.

#include "vela/solvers/multiphase_euler.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <ostream>
#include <stdexcept>

#include "euler_cn.hpp"
#include "euler_kernels.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/mules.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

using namespace euler;  // NOLINT(google-build-using-namespace)

#ifdef VELA_SINGLE_PRECISION
constexpr scalar kSmall = 1e-6f;  // OpenFOAM SMALL (float)
#else
constexpr scalar kSmall = 1e-15;  // OpenFOAM SMALL (double)
#endif

// ------------------------------------------------------------ pair tables

// OpenFOAM keeps its phase-pair tables in hash tables of 128 buckets
// (Bob Jenkins' lookup3 hash of the phase names). Which entry a lookup
// finds, and the order the drag models are visited in, follow from it.
std::uint32_t rot(std::uint32_t x, int k) { return (x << k) | (x >> (32 - k)); }

std::uint32_t lookup3(const std::string& s, std::uint32_t seed) {
    std::uint32_t a, b, c;
    std::size_t len = s.size();
    a = b = c = 0xdeadbeefu + static_cast<std::uint32_t>(len) + seed;
    const auto* k = reinterpret_cast<const unsigned char*>(s.data());
    const auto byteAt = [&](std::size_t i) { return static_cast<std::uint32_t>(k[i]); };
    while (len > 12) {
        a += byteAt(0) + (byteAt(1) << 8) + (byteAt(2) << 16) + (byteAt(3) << 24);
        b += byteAt(4) + (byteAt(5) << 8) + (byteAt(6) << 16) + (byteAt(7) << 24);
        c += byteAt(8) + (byteAt(9) << 8) + (byteAt(10) << 16) + (byteAt(11) << 24);
        a -= c;
        a ^= rot(c, 4);
        c += b;
        b -= a;
        b ^= rot(a, 6);
        a += c;
        c -= b;
        c ^= rot(b, 8);
        b += a;
        a -= c;
        a ^= rot(c, 16);
        c += b;
        b -= a;
        b ^= rot(a, 19);
        a += c;
        c -= b;
        c ^= rot(b, 4);
        b += a;
        len -= 12;
        k += 12;
    }
    switch (len) {
        case 12:
            c += byteAt(11) << 24;
            [[fallthrough]];
        case 11:
            c += byteAt(10) << 16;
            [[fallthrough]];
        case 10:
            c += byteAt(9) << 8;
            [[fallthrough]];
        case 9:
            c += byteAt(8);
            [[fallthrough]];
        case 8:
            b += byteAt(7) << 24;
            [[fallthrough]];
        case 7:
            b += byteAt(6) << 16;
            [[fallthrough]];
        case 6:
            b += byteAt(5) << 8;
            [[fallthrough]];
        case 5:
            b += byteAt(4);
            [[fallthrough]];
        case 4:
            a += byteAt(3) << 24;
            [[fallthrough]];
        case 3:
            a += byteAt(2) << 16;
            [[fallthrough]];
        case 2:
            a += byteAt(1) << 8;
            [[fallthrough]];
        case 1:
            a += byteAt(0);
            break;
        case 0:
            return c;
        default:
            break;
    }
    c ^= b;
    c -= rot(b, 14);
    a ^= c;
    a -= rot(c, 11);
    b ^= a;
    b -= rot(a, 25);
    c ^= b;
    c -= rot(b, 16);
    a ^= c;
    a -= rot(c, 4);
    b ^= a;
    b -= rot(a, 14);
    c ^= b;
    c -= rot(b, 24);
    return c;
}

constexpr std::uint32_t kBuckets = 128;
// Symmetric hash (sigmas, compression, drag). v1912: h(a) + h(b). ESI
// since v2106 (Pair::symmHasher) chains the two names, the greater one
// last: h(max, seed h(min)).
std::uint32_t bucketSymm(const std::string& a, const std::string& b) {
    if (io::esiSince(2106)) {
        const bool swap = b < a;
        const std::string& lo = swap ? b : a;
        const std::string& hi = swap ? a : b;
        return lookup3(hi, lookup3(lo, 0)) & (kBuckets - 1);
    }
    return (lookup3(a, 0) + lookup3(b, 0)) & (kBuckets - 1);
}
// Ordered hash (virtual mass). v1912: h(a, seed h(b)); ESI since v2106
// (Pair::hasher) chains the names in order: h(b, seed h(a)).
std::uint32_t bucketOrdered(const std::string& a, const std::string& b) {
    if (io::esiSince(2106)) return lookup3(b, lookup3(a, 0)) & (kBuckets - 1);
    return lookup3(a, lookup3(b, 0)) & (kBuckets - 1);
}

bool samePair(const std::pair<std::string, std::string>& k, const std::string& a, const std::string& b) {
    return (k.first == a && k.second == b) || (k.first == b && k.second == a);
}

// Value of a plain or dimensioned entry: "x 1;", "x [dims] 1;" or
// "x x [dims] 1;".
scalar entryValue(const io::Dictionary& d, const std::string& key) {
    const io::Entry* e = d.findEntry(key);
    if (!e || !e->isStream()) throw std::runtime_error(d.sourceName() + ": " + key + " not found");
    const io::TokenList& t = e->stream();
    for (auto it = t.rbegin(); it != t.rend(); ++it) {
        if (it->isNumber()) return static_cast<scalar>(it->number());
        if (it->isPunct(']')) break;
    }
    throw std::runtime_error(d.sourceName() + ": cannot read a value for " + key);
}

// "( (a b) value ... )" or "( (a b) { ... } ... )".
struct PairItem {
    std::string a, b;
    scalar value = 0;
    io::Dictionary dict;
};

std::vector<PairItem> pairList(const io::Dictionary& d, const std::string& key, bool dicts) {
    const io::Entry* e = d.findEntry(key);
    if (!e) throw std::runtime_error(d.sourceName() + ": " + key + " not found");
    if (!e->isStream()) throw std::runtime_error(d.sourceName() + ": " + key + " must be a list of phase pairs");
    const io::TokenList& t = e->stream();
    const auto bad = [&] { throw std::runtime_error(d.sourceName() + ": cannot read the phase-pair list " + key); };
    std::vector<PairItem> out;
    std::size_t i = 0;
    if (i >= t.size() || !t[i].isPunct('(')) bad();
    ++i;
    while (i < t.size() && !t[i].isPunct(')')) {
        PairItem p;
        if (i + 3 >= t.size() || !t[i].isPunct('(') || !t[i + 1].isWord() || !t[i + 2].isWord() ||
            !t[i + 3].isPunct(')'))
            bad();
        p.a = t[i + 1].text;
        p.b = t[i + 2].text;
        i += 4;
        if (!dicts) {
            if (i >= t.size() || !t[i].isNumber()) bad();
            p.value = static_cast<scalar>(t[i].number());
            ++i;
        } else {
            if (i >= t.size() || !t[i].isPunct('{')) bad();
            std::size_t depth = 0, j = i;
            std::string text;
            for (; j < t.size(); ++j) {
                if (t[j].isPunct('{')) ++depth;
                if (t[j].isPunct('}') && --depth == 0) break;
                if (j > i) text += t[j].toString() + (t[j].isPunct(';') ? "\n" : " ");
            }
            if (j >= t.size()) bad();
            p.dict = io::parseDictionary(text, d.sourceName() + ": " + key + " (" + p.a + " " + p.b + ")");
            i = j + 1;
        }
        out.push_back(std::move(p));
    }
    if (i >= t.size()) bad();
    e->markUsed();
    return out;
}

MultiphaseEulerSolver::DragKind dragKind(const std::string& type, const std::string& where) {
    using K = MultiphaseEulerSolver::DragKind;
    if (type == "SchillerNaumann") return K::SchillerNaumann;
    if (type == "Ergun") return K::Ergun;
    if (type == "Gibilaro") return K::Gibilaro;
    if (type == "GidaspowErgunWenYu") return K::GidaspowErgunWenYu;
    if (type == "GidaspowSchillerNaumann") return K::GidaspowSchillerNaumann;
    if (type == "SyamlalOBrien") return K::SyamlalOBrien;
    if (type == "WenYu") return K::WenYu;
    if (type == "interface") return K::interface;
    if (type == "blended") return K::blended;
    io::refuse("multiphaseEulerFoamDrag", where + ": drag model " + type + " is not implemented");
}

// K of a drag model for phase 1 dispersed in phase 2 (multiphaseEulerFoam's
// own interfacial models).
VELA_HD inline scalar posz(scalar x) { return x >= 0 ? scalar(1) : scalar(0); }
VELA_HD inline scalar negs(scalar x) { return x < 0 ? scalar(1) : scalar(0); }
VELA_HD inline scalar cdsSN(scalar Re) {
    return negs(Re - 1000) * (scalar(24) * (scalar(1) + scalar(0.15) * powS(Re, scalar(0.687))) / Re) +
           posz(Re - 1000) * scalar(0.44);
}
VELA_HD inline scalar dragK(MultiphaseEulerSolver::DragKind kind, scalar a1, scalar a2in, scalar Ur, scalar d1,
                            scalar nu2, scalar rho2) {
    using K = MultiphaseEulerSolver::DragKind;
    switch (kind) {
        case K::SchillerNaumann: {
            const scalar Re = maxS(Ur * d1 / nu2, scalar(1e-3));
            return scalar(0.75) * cdsSN(Re) * rho2 * Ur / d1;
        }
        case K::Ergun: {
            const scalar a2 = maxS(a2in, scalar(1e-6));
            return scalar(150) * a1 * nu2 * rho2 / sqrS(a2 * d1) + scalar(1.75) * rho2 * Ur / (a2 * d1);
        }
        case K::Gibilaro: {
            const scalar a2 = maxS(a2in, scalar(1e-6));
            const scalar bp = powS(a2, scalar(-2.8));
            const scalar Re = maxS(a2 * Ur * d1 / nu2, scalar(1e-3));
            return (scalar(17.3) / Re + scalar(0.336)) * rho2 * Ur * bp / d1;
        }
        case K::GidaspowErgunWenYu: {
            const scalar a2 = maxS(a2in, scalar(1e-6));
            const scalar bp = powS(a2, scalar(-2.65));
            const scalar Re = maxS(Ur * d1 / nu2, scalar(1e-3));
            const scalar Cds = cdsSN(Re);
            return posz(a2 - scalar(0.8)) * (scalar(0.75) * Cds * rho2 * Ur * bp / d1) +
                   negs(a2 - scalar(0.8)) *
                       (scalar(150) * a1 * nu2 * rho2 / sqrS(a2 * d1) + scalar(1.75) * rho2 * Ur / (a2 * d1));
        }
        case K::GidaspowSchillerNaumann: {
            const scalar a2 = maxS(a2in, scalar(1e-6));
            const scalar bp = powS(a2, scalar(-2.65));
            const scalar Re = maxS(a2 * Ur * d1 / nu2, scalar(1e-3));
            return scalar(0.75) * cdsSN(Re) * rho2 * Ur * bp / d1;
        }
        case K::SyamlalOBrien: {
            const scalar a2 = maxS(a2in, scalar(1e-6));
            const scalar A = powS(a2, scalar(4.14));
            const scalar B = negs(a2 - scalar(0.85)) * (scalar(0.8) * powS(a2, scalar(1.28))) +
                             posz(a2 - scalar(0.85)) * powS(a2, scalar(2.65));
            const scalar Re = maxS(Ur * d1 / nu2, scalar(1e-3));
            const scalar Vr =
                scalar(0.5) * (A - scalar(0.06) * Re +
                               sqrtS(sqrS(scalar(0.06) * Re) + scalar(0.12) * Re * (scalar(2) * B - A) + sqrS(A)));
            const scalar Cds = sqrS(scalar(0.63) + scalar(4.8) * sqrtS(Vr / Re));
            return scalar(0.75) * Cds * rho2 * Ur / (d1 * sqrS(Vr));
        }
        case K::WenYu: {
            const scalar a2 = maxS(a2in, scalar(1e-6));
            const scalar bp = powS(a2, scalar(-2.65));
            const scalar Re = maxS(Ur * d1 / nu2, scalar(1e-3));
            return scalar(0.75) * cdsSN(Re) * rho2 * Ur * bp / d1;
        }
        default:
            return 0;
    }
}

// 1 on boundary faces whose value an arithmetic update (+=, -=) changes:
// OpenFOAM's fixedValue, mixed and directionMixed conditions (and the
// conditions derived from them) ignore these updates.
template <class T>
Array<scalar> arithmeticFaces(const fv::VolField<T>& f) {
    std::vector<scalar> m(static_cast<std::size_t>(f.context().nBoundaryFaces()), scalar(1));
    for (label i = 0; i < f.nPatches(); ++i) {
        const fv::PatchField<T>& pf = f.patchField(i);
        bool ignores = pf.fixesValue() && !pf.assignable();
        if (auto* mp = dynamic_cast<const fv::MixedPatchField<T>*>(&pf)) {
            using K = typename fv::MixedPatchField<T>::Kind;
            const K k = mp->kind();
            ignores = k == K::fixedValue || k == K::mixed || k == K::inletOutlet || k == K::outletInlet;
        }
        if constexpr (std::is_same_v<T, Vec3>) {
            if (dynamic_cast<const fv::PressureInletOutletVelocityPatchField*>(&pf)) ignores = true;
        }
        if (!ignores) continue;
        for (label k = 0; k < pf.size(); ++k) m[static_cast<std::size_t>(pf.boundaryStart() + k)] = 0;
    }
    return Array<scalar>(m);
}

}  // namespace

// ============================================================== set-up

MultiphaseEulerSolver::MultiphaseEulerSolver(const std::string& caseDir, std::ostream& log)
    : IncompressibleSolver(caseDir, log, "PIMPLE", [] {
          Setup s{"p_rgh", false, true};
          s.pressureReference = true;
          s.readU = false;
          return s;
      }()) {
    // Cyclic, cyclicAMI (also rotational cyclicPeriodicAMI) patches and
    // decomposed runs (processor, processorCyclic) are supported; other
    // coupled patches (cyclicACMI, ...) are not validated.
    for (const Patch& pt : ctx_->patches())
        if (ctx_->coupledPatch(ctx_->patchIndex(pt.name)) && pt.type != "cyclic" && pt.type != "processor" &&
            pt.type != "processorCyclic" && pt.type != "cyclicAMI" && pt.type != "cyclicPeriodicAMI")
            io::refuse(
                "multiphaseEulerFoamCoupled",
                "patch " + pt.name + ": " + pt.type + " patches in multiphaseEulerFoam cases are not implemented yet");
    {
        const fv::DdtScheme::Kind k = schemes_.ddt("default").kind;
        cn_ = k == fv::DdtScheme::Kind::CrankNicolson;
        if (k != fv::DdtScheme::Kind::Euler && !cn_)
            io::refuse("multiphaseEulerFoamDdt", case_.fvSchemes().sourceName() +
                                                     ": multiphaseEulerFoam cases need the Euler or CrankNicolson "
                                                     "ddt scheme (others are not implemented yet)");
    }
    if (!fvOptions_->empty())
        io::refuse("multiphaseEulerFoamFvOptions", "fvOptions in multiphaseEulerFoam cases are not implemented yet");
    // p_rgh.relax() after the fluxes: the PIMPLE loop stores p_rgh's
    // previous iteration only when a factor for "p_rgh" (or a default)
    // exists; OpenFOAM stops when only "p_rghFinal" asks for relaxation.
    {
        const double a = fv::relaxFactor(case_.fvSolution(), "fields", p_->name(), false);
        const double af = fv::relaxFactor(case_.fvSolution(), "fields", p_->name(), true);
        pRelaxStore_ = a >= 0;
        if (!pRelaxStore_ && af >= 0 && af < 1)
            io::refuse("multiphaseEulerFoamPRelax",
                       "a p_rghFinal field relaxation factor without a p_rgh one has no reference behaviour "
                       "(OpenFOAM v1912 stops: the previous iteration of p_rgh is not stored)");
    }
    readTransportProperties();
    readGravity();
    makeGh();
    initFields();
    // createMRFZones: the rotating walls of the zones move with them.
    for (Phase& ph : phases_) mrf_->correctBoundaryVelocity(*ph.U);
    if (cn_ && ctx_->nGhosts() > 0)
        io::refuse("multiphaseEulerFoamDdt",
                   "CrankNicolson with coupled patches or decomposed runs in multiphaseEulerFoam cases is not "
                   "implemented yet");
    if (cn_ && !mrf_->empty())
        io::refuse("multiphaseEulerFoamDdt",
                   "CrankNicolson with MRF zones in multiphaseEulerFoam cases is not implemented yet");
    // The momentum transport of the mixture (laminar: no stress of its
    // own; the phases' viscous stresses are formed here).
    createTurbulence();
    correctPhiInitial();
    reportNotices(false);
    mem::synchronize();
    resetProfileMark();
    loopStart_ = lastMark_;
    setupSeconds_ = std::chrono::duration<double>(loopStart_ - start_).count();
}

MultiphaseEulerSolver::~MultiphaseEulerSolver() {
    for (const Phase& ph : phases_) {
        if (ph.alpha) ctx_->registry().remove(ph.alpha->name());
        if (ph.U) ctx_->registry().remove(ph.U->name());
        if (ph.phi) ctx_->registry().remove(ph.phi->name());
    }
    if (rho_) ctx_->registry().remove("rho");
    if (pStatic_) ctx_->registry().remove("p");
}

void MultiphaseEulerSolver::readTransportProperties() {
    log_ << "Reading transportProperties\n\n";
    const std::string file = case_.constantDir() + "/transportProperties";
    if (!io::fileExists(file)) throw std::runtime_error(file + " not found");
    static thread_local io::Dictionary tp;  // kept alive for the unread-keyword scan
    tp = io::readDictionary(file, case_.parseOptions());
    io::notices().watch(tp, file, {});
    // The mixture's own transport entries (read by OpenFOAM's
    // incompressible momentum transport, unused when laminar).
    for (const char* k : {"transportModel", "nu"})
        if (const io::Entry* e = tp.findEntry(k)) e->markUsed();

    const io::Entry* pe = tp.findEntry("phases");
    if (!pe || !pe->isStream()) throw std::runtime_error(file + ": phases ( <name> { ... } ... ) expected");
    const std::string text = io::toString(pe->stream());
    const auto a = text.find('('), b = text.rfind(')');
    if (a == std::string::npos || b == std::string::npos || b < a)
        throw std::runtime_error(file + ": phases ( <name> { ... } ... ) expected");
    static thread_local io::Dictionary pd;
    pd = io::parseDictionary(text.substr(a + 1, b - a - 1), file + "/phases");
    pe->markUsed();
    for (const io::Entry* e : pd.entries()) {
        if (!e->isDict()) throw std::runtime_error(file + ": phases: " + e->keyword() + " is not a dictionary");
        const io::Dictionary& d = e->dict();
        Phase ph;
        ph.name = e->keyword();
        ph.nu = entryValue(d, "nu");
        ph.rho = entryValue(d, "rho");
        (void)entryValue(d, "kappa");
        (void)entryValue(d, "Cp");
        const std::string dm = d.get<std::string>("diameterModel");
        log_ << "Selecting diameterModel for phase " << ph.name << ": " << dm << "\n";
        const io::Dictionary* c = d.findDict(dm + "Coeffs");
        const io::Dictionary& cd = c ? *c : d;
        if (dm == "constant") {
            ph.d = entryValue(cd, "d");
        } else if (dm == "isothermal") {
            ph.isothermal = true;
            ph.d0 = entryValue(cd, "d0");
            ph.p0 = entryValue(cd, "p0");
        } else {
            io::refuse("multiphaseEulerFoamDiameter",
                       file + ": phase " + ph.name + ": diameterModel " + dm + " is not implemented");
        }
        phases_.push_back(std::move(ph));
    }
    if (phases_.size() < 2) throw std::runtime_error(file + ": phases must name at least two phases");
    const auto phaseIndex = [&](const std::string& n, const std::string& where) {
        for (std::size_t i = 0; i < phases_.size(); ++i)
            if (phases_[i].name == n) return static_cast<int>(i);
        throw std::runtime_error(file + ": " + where + ": no phase " + n);
    };

    for (const PairItem& p : pairList(tp, "sigmas", false)) {
        phaseIndex(p.a, "sigmas");
        phaseIndex(p.b, "sigmas");
        sigmas_.push_back({{p.a, p.b}, p.value});
    }
    for (const PairItem& p : pairList(tp, "interfaceCompression", false)) {
        phaseIndex(p.a, "interfaceCompression");
        phaseIndex(p.b, "interfaceCompression");
        cAlphas_.push_back({{p.a, p.b}, p.value});
    }
    for (const PairItem& p : pairList(tp, "virtualMass", false)) {
        phaseIndex(p.a, "virtualMass");
        phaseIndex(p.b, "virtualMass");
        cvms_.push_back({{p.a, p.b}, p.value});
    }

    // Drag models, in the iteration order of OpenFOAM's model table
    // (buckets ascending; within a bucket, file order), and that of its
    // coefficient table (within a bucket, reversed).
    std::vector<Drag> dm;
    std::vector<std::uint32_t> bucket;
    for (const PairItem& p : pairList(tp, "drag", true)) {
        Drag m;
        m.a = phaseIndex(p.a, "drag");
        m.b = phaseIndex(p.b, "drag");
        const std::string where = file + ": drag (" + p.a + " " + p.b + ")";
        m.kind = dragKind(p.dict.get<std::string>("type"), where);
        m.residualPhaseFraction = entryValue(p.dict, "residualPhaseFraction");
        m.residualSlip = entryValue(p.dict, "residualSlip");
        if (m.kind == DragKind::blended) {
            for (int s = 0; s < 2; ++s) {
                const std::string& n = s == 0 ? p.a : p.b;
                const io::Dictionary* sd = p.dict.findDict(n);
                if (!sd) throw std::runtime_error(where + ": blended drag needs a dictionary for " + n);
                const DragKind k = dragKind(sd->get<std::string>("type"), where + " " + n);
                if (k == DragKind::blended) io::refuse("multiphaseEulerFoamDrag", where + ": nested blended drag");
                (void)entryValue(*sd, "residualPhaseFraction");
                (void)entryValue(*sd, "residualSlip");
                (s == 0 ? m.kindAB : m.kindBA) = k;
            }
        }
        dm.push_back(m);
        bucket.push_back(bucketSymm(p.a, p.b));
    }
    std::vector<int> order(dm.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = static_cast<int>(i);
    std::stable_sort(order.begin(), order.end(), [&](int x, int y) {
        return bucket[static_cast<std::size_t>(x)] < bucket[static_cast<std::size_t>(y)];
    });
    for (int k : order) drag_.push_back(dm[static_cast<std::size_t>(k)]);
    // Coefficient order: the same buckets, each one's entries reversed.
    for (std::size_t s = 0; s < order.size();) {
        std::size_t e = s;
        const std::uint32_t bk = bucket[static_cast<std::size_t>(order[s])];
        while (e < order.size() && bucket[static_cast<std::size_t>(order[e])] == bk) ++e;
        for (std::size_t k = e; k > s; --k) dragCoeffOrder_.push_back(static_cast<int>(k - 1));
        s = e;
    }

    // The tutorials set maxAlphaCo, which multiphaseEulerFoam never reads
    // (its time-step control has maxCo only) and OpenFOAM does not report.
    (void)case_.control().dict.findEntry("maxAlphaCo");

    slamDampCoeff_ = tp.findEntry("slamDampCoeff") ? entryValue(tp, "slamDampCoeff") : scalar(1);
    if (tp.findEntry("maxSlamVelocity")) {
        slamDamp_ = true;
        maxSlamVelocity_ = entryValue(tp, "maxSlamVelocity");
    }

    // alphaControls (solverDict "alpha"); MULES reads each phase's own.
    const std::string alphaKey = "alpha";
    const io::Dictionary& ad = io::solverDict(case_.fvSolution(), alphaKey);
    nAlphaSubCycles_ = ad.get<label>("nAlphaSubCycles");
    if (nAlphaSubCycles_ < 1) throw std::runtime_error(ad.sourceName() + ": nAlphaSubCycles must be at least 1");
    for (Phase& ph : phases_) {
        const std::string key = "alpha." + ph.name;
        const io::Dictionary& d = io::solverDict(case_.fvSolution(), key);
        ph.mules = fv::mules::readControls(d, false);
    }
}

const scalar* MultiphaseEulerSolver::cvmLookup(int i, int j) const {
    // OpenFOAM's virtual-mass table hashes the ordered pair but compares
    // pairs either way round: (i j) is found if its entry, written either
    // way, sits in the bucket of (i j).
    const std::string& a = phases_[static_cast<std::size_t>(i)].name;
    const std::string& b = phases_[static_cast<std::size_t>(j)].name;
    const std::uint32_t bk = bucketOrdered(a, b);
    for (const auto& e : cvms_)
        if (samePair(e.first, a, b) && bucketOrdered(e.first.first, e.first.second) == bk) return &e.second;
    return nullptr;
}

scalar MultiphaseEulerSolver::sigma(int i, int j) const {
    const std::string& a = phases_[static_cast<std::size_t>(i)].name;
    const std::string& b = phases_[static_cast<std::size_t>(j)].name;
    for (const auto& e : sigmas_)
        if (samePair(e.first, a, b)) return e.second;
    return std::numeric_limits<scalar>::quiet_NaN();
}

const scalar* MultiphaseEulerSolver::cAlpha(int i, int j) const {
    const std::string& a = phases_[static_cast<std::size_t>(i)].name;
    const std::string& b = phases_[static_cast<std::size_t>(j)].name;
    for (const auto& e : cAlphas_)
        if (samePair(e.first, a, b)) return &e.second;
    return nullptr;
}

void MultiphaseEulerSolver::initFields() {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces();

    for (Phase& ph : phases_) {
        const std::string an = "alpha." + ph.name;
        log_ << "Reading field " << an << "\n\n";
        ph.alphaData = case_.readField(an, startTimeName_);
        ph.alpha = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, ph.alphaData));
        ctx_->registry().add(*ph.alpha);
        // alphaContactAngle: the angles of each pair (thetaProperties
        // ( (a b) theta0 uTheta thetaA thetaR ... )).
        ph.theta.resize(static_cast<std::size_t>(ph.alpha->nPatches()));
        for (label i = 0; i < ph.alpha->nPatches(); ++i) {
            if (ph.alpha->patchField(i).type() != "alphaContactAngle") continue;
            const io::PatchFieldData& pd = ph.alphaData.patches.at(static_cast<std::size_t>(i));
            const io::Entry* te = pd.dict.findEntry("thetaProperties");
            if (!te || !te->isStream())
                throw std::runtime_error(an + ": patch " + pd.name + ": alphaContactAngle needs thetaProperties");
            io::TokenStream ts(te->stream(), an + ": patch " + pd.name + ": thetaProperties");
            ts.expectPunct('(');
            while (!ts.peek().isPunct(')')) {
                ts.expectPunct('(');
                ThetaProps tp;
                std::string p2;
                io::readValue(ts, tp.first);
                io::readValue(ts, p2);
                ts.expectPunct(')');
                double x[4];
                for (double& y : x) io::readValue(ts, y);
                tp.theta0 = static_cast<scalar>(x[0]);
                tp.uTheta = static_cast<scalar>(x[1]);
                tp.thetaA = static_cast<scalar>(x[2]);
                tp.thetaR = static_cast<scalar>(x[3]);
                ph.theta[static_cast<std::size_t>(i)].push_back({{tp.first, p2}, tp});
            }
            ts.expectPunct(')');
        }
        log_ << "Reading field U." << ph.name << "\n\n";
        ph.UData = case_.readField("U." + ph.name, startTimeName_);
        ph.U = std::make_unique<fv::volVectorField>(makeVolField<Vec3>(ctx, ph.UData));
        ctx_->registry().add(*ph.U);
        // phi.<phase>: read, or flux(U) with fixed values where U is fixed,
        // slip or partialSlip (and types derived from it, as OpenFOAM tests isA).
        {
            std::vector<scalar> fixed(static_cast<std::size_t>(nb), scalar(0));
            for (label p = 0; p < ph.U->nPatches(); ++p) {
                const fv::PatchField<Vec3>& pf = ph.U->patchField(p);
                const std::string t = pf.type();
                const bool fx =
                    t == "slip" || dynamic_cast<const fv::PartialSlipPatchField*>(&pf) != nullptr ||
                    (pf.fixesValue() && !pf.assignable() && t != "calculated");
                if (!fx) continue;
                for (label k = 0; k < pf.size(); ++k) fixed[static_cast<std::size_t>(pf.boundaryStart() + k)] = 1;
            }
            ph.phiFixed = Array<scalar>(fixed);
        }
        const std::string phiName = "phi." + ph.name;
        ph.phi = std::make_unique<fv::surfaceScalarField>(ctx, phiName, scalar(0));
        if (case_.hasField(phiName, startTimeName_)) {
            log_ << "Reading face flux field " << phiName << "\n\n";
            ph.phi->values() = makeSurfaceField(ctx, case_.readField(phiName, startTimeName_)).values().clone();
        } else {
            log_ << "Calculating face flux field " << phiName << "\n\n";
            ph.phi->values() = fv::fvc::flux(*ph.U).values().clone();
        }
        ctx_->registry().add(*ph.phi);
        ph.alphaPhi = std::make_unique<fv::surfaceScalarField>(ctx, "alphaPhi." + ph.name, scalar(0));
        ph.DDtU = Array<Vec3>(nc);
        {
            Vec3* o = ph.DDtU.data();
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = Vec3{}; });
        }
        ph.alphaStep0 = ph.alpha->internal().clone();
        ph.alphaOld = ph.alpha->internal().clone();
        ph.U0B = ph.U->boundary().clone();
        ph.phi0 = ph.phi->values().clone();
    }
    alphas_ = std::make_unique<fv::volScalarField>(calculated(ctx, "alphas"));
    calcAlphas();
    {
        scalar s[2] = {parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return v.m.V[c]; }), static_cast<scalar>(nc)};
        parallel::sum(s, 2);
        deltaN_ = scalar(1e-8) / std::cbrt(s[0] / s[1]);
    }

    // U = sum alpha_i U_i, phi = sum interpolate(alpha_i) phi_i.
    {
        const VW u = wr(*U_);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { u(k, b) = Vec3{}; });
        scalar* p = phi_->values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { p[f] = 0; });
        for (const Phase& ph : phases_) {
            const SP a = rd(*ph.alpha);
            const VP ui = rd(*ph.U);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { u(k, b) += a(k, b) * ui(k, b); });
            const auto af = fv::fvc::interpolate(*ph.alpha);
            const scalar* x = af.values().data();
            const scalar* q = ph.phi->values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) p[f] += x[f] * q[f];
                });
        }
    }
    rho_ = std::make_unique<fv::volScalarField>(calculated(ctx, "rho"));
    mixtureDensity();
    ctx_->registry().add(*rho_);

    // p = p_rgh + rho gh.
    pStatic_ = std::make_unique<fv::volScalarField>(calculated(ctx, "p"));
    {
        const SP pr = rd(*p_);
        const SP r = rd(*rho_);
        const SP gh = rd(*gh_);
        const SW o = wr(*pStatic_);
        cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = pr(k, b) + r(k, b) * gh(k, b); });
    }
    ctx_->registry().add(*pStatic_);
    // The total-pressure conditions of p_rgh are in Pa.
    for (label i = 0; i < p_->nPatches(); ++i)
        if (auto* tp = dynamic_cast<fv::TotalPressurePatchField*>(&p_->patchField(i))) tp->useDensity();
    UEqn_.resize(phases_.size());
}

void MultiphaseEulerSolver::correctPhiInitial() {
    // pcorr is fixed (zero) where p_rgh fixes the value and zero-gradient
    // elsewhere; phi -= the flux of laplacian(1, pcorr) == div(phi).
    const fv::FvContext& ctx = *ctx_;
    fv::volScalarField pcorr(ctx, "pcorr", scalar(0), "zeroGradient");
    for (label i = 0; i < p_->nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = p_->patchField(i);
        if (pf.isEmpty() || pf.coupled() || !pf.fixesValue()) continue;
        fv::PatchFieldSpec<scalar> spec;
        spec.type = "fixedValue";
        spec.fieldName = "pcorr";
        spec.value.assign(static_cast<std::size_t>(pf.size()), scalar(0));
        pcorr.setPatchField(i, fv::makePatchField<scalar>(ctx, i, spec));
    }
    pcorr.correctBoundaryConditions();
    if (pcorr.needReference()) adjustPhi(*phi_);
    const io::Dictionary* pd = case_.fvSolution().findDict(algorithm_);
    const label nNonOrth = pd ? pd->getOrDefault<label>("nNonOrthogonalCorrectors", 0) : 0;
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rAUf,pcorr)");
    const fv::GradScheme gradS = schemes_.grad("grad(pcorr)");
    for (label n = 0; n <= nNonOrth; ++n) {
        const bool final = n == nNonOrth;
        const auto divPhi = fv::fvc::div(*phi_);
        fv::fvScalarMatrix eqn = fv::fvm::laplacian(scalar(1), pcorr, lapS, gradS) == divPhi.internal();
        if (pcorr.needReference()) eqn.setReference(0, 0);
        logSolve(eqn.solve(linearSolver(final ? "pcorrFinal" : "pcorr")), false);
        if (final) {
            const auto fl = eqn.flux();
            scalar* ph = phi_->values().data();
            const scalar* b = fl.values().data();
            parallel_for(ctx.nFaces(), VELA_LAMBDA(label f) { ph[f] -= b[f]; });
        }
    }
    logContinuityErrors();
}

// ============================================================== properties

void MultiphaseEulerSolver::phaseDiameter(int i, fv::volScalarField& d) const {
    const Phase& ph = phases_[static_cast<std::size_t>(i)];
    const SW o = wr(d);
    if (!ph.isothermal) {
        const scalar dv = ph.d;
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = dv; });
        return;
    }
    const SP p = rd(*pStatic_);
    const scalar d0 = ph.d0, p0 = ph.p0;
    cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = d0 * cbrtS(p0 / p(k, b)); });
}

void MultiphaseEulerSolver::dragCoefficient(const Drag& m, fv::volScalarField& K) const {
    const Phase& pa = phases_[static_cast<std::size_t>(m.a)];
    const Phase& pb = phases_[static_cast<std::size_t>(m.b)];
    fv::volScalarField da = calculated(*ctx_, "d." + pa.name);
    fv::volScalarField db = calculated(*ctx_, "d." + pb.name);
    phaseDiameter(m.a, da);
    phaseDiameter(m.b, db);
    const SP aa = rd(*pa.alpha);
    const SP ab = rd(*pb.alpha);
    const VP ua = rd(*pa.U);
    const VP ub = rd(*pb.U);
    const SP dA = rd(da);
    const SP dB = rd(db);
    const SW o = wr(K);
    const scalar rpf = m.residualPhaseFraction, rs = m.residualSlip;
    const scalar nuA = pa.nu, nuB = pb.nu, rhoA = pa.rho, rhoB = pb.rho;
    const DragKind kind = m.kind, kAB = m.kindAB, kBA = m.kindBA;
    cellsAndFaces(
        *ctx_, VELA_LAMBDA(label k, bool b) {
            const scalar Ur = maxS(magV(ua(k, b) - ub(k, b)), rs);
            const scalar a1 = aa(k, b), a2 = ab(k, b);
            scalar Kd;
            if (kind == DragKind::blended) {
                Kd =
                    a2 * dragK(kAB, a1, a2, Ur, dA(k, b), nuB, rhoB) + a1 * dragK(kBA, a2, a1, Ur, dB(k, b), nuA, rhoA);
            } else {
                Kd = dragK(kind, a1, a2, Ur, dA(k, b), nuB, rhoB);
            }
            o(k, b) = maxS(a1 * a2, rpf) * Kd;
        });
    // No drag on the faces where phi_a is fixed.
    scalar* kb = K.boundary().data();
    const scalar* fx = pa.phiFixed.data();
    parallel_for(
        ctx_->nBoundaryFaces(), VELA_LAMBDA(label b) {
            if (fx[b] != 0) kb[b] = 0;
        });
}

void MultiphaseEulerSolver::virtualMass(int i, Array<scalar>& Cvm, Array<Vec3>& Svm) const {
    // Cvm = sum_j C(i j) rho_j alpha_j, or C(j i) rho_i alpha_j where only
    // (j i) is found; Svm likewise with alpha_j DDtU_j (cells).
    const label nc = ctx_->nCells();
    Cvm = Array<scalar>(nc);
    Svm = Array<Vec3>(nc);
    scalar* c = Cvm.data();
    Vec3* s = Svm.data();
    parallel_for(
        nc, VELA_LAMBDA(label k) {
            c[k] = 0;
            s[k] = Vec3{};
        });
    const Phase& pi = phases_[static_cast<std::size_t>(i)];
    for (int j = 0; j < nPhases(); ++j) {
        if (j == i) continue;
        const Phase& pj = phases_[static_cast<std::size_t>(j)];
        scalar coef = 0, rho = 0;
        if (const scalar* v = cvmLookup(i, j)) {
            coef = *v;
            rho = pj.rho;
        } else if (const scalar* w = cvmLookup(j, i)) {
            coef = *w;
            rho = pi.rho;
        } else {
            continue;
        }
        const scalar* a = pj.alpha->internal().data();
        const Vec3* d = pj.DDtU.data();
        parallel_for(
            nc, VELA_LAMBDA(label k) {
                c[k] += coef * rho * a[k];
                s[k] += coef * rho * a[k] * d[k];
            });
    }
}

void MultiphaseEulerSolver::mixtureDensity() {
    // rho = alpha_0 rho_0 + alpha_1 rho_1 + ...
    const SW o = wr(*rho_);
    bool first = true;
    for (const Phase& ph : phases_) {
        const SP a = rd(*ph.alpha);
        const scalar r = ph.rho;
        if (first) {
            cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = a(k, b) * r; });
            first = false;
        } else {
            cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) += a(k, b) * r; });
        }
    }
}

void MultiphaseEulerSolver::calcAlphas() {
    // alphas = sum_i i alpha_i
    const SW o = wr(*alphas_);
    cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = 0; });
    scalar level = 0;
    for (const Phase& ph : phases_) {
        const SP a = rd(*ph.alpha);
        const scalar l = level;
        cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) += l * a(k, b); });
        level += 1;
    }
}

// ============================================================== interfaces

fv::surfaceScalarField MultiphaseEulerSolver::nHatf(int i, int j, bool contactAngle) const {
    // gradAlphaf = interpolate(alpha_j) interpolate(grad(alpha_i))
    //            - interpolate(alpha_i) interpolate(grad(alpha_j)),
    // nHatfv = gradAlphaf/(|gradAlphaf| + deltaN), nHatf = nHatfv . Sf.
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const Phase& pi = phases_[static_cast<std::size_t>(i)];
    const fv::volScalarField& ai = *pi.alpha;
    const fv::volScalarField& aj = *phases_[static_cast<std::size_t>(j)].alpha;
    const auto gi = fv::fvc::interpolate(fv::fvc::grad(ai, schemes_.grad("grad(" + ai.name() + ")")));
    const auto gj = fv::fvc::interpolate(fv::fvc::grad(aj, schemes_.grad("grad(" + aj.name() + ")")));
    const auto aif = fv::fvc::interpolate(ai);
    const auto ajf = fv::fvc::interpolate(aj);
    fv::surfaceScalarField out(ctx, "nHatf", scalar(0));
    scalar* o = out.values().data();
    const Vec3* gip = gi.values().data();
    const Vec3* gjp = gj.values().data();
    const scalar* aip = aif.values().data();
    const scalar* ajp = ajf.values().data();
    const scalar dN = deltaN_;
    parallel_for(
        v.m.nFaces, VELA_LAMBDA(label f) {
            if (v.active(f) == 0) {
                o[f] = 0;
                return;
            }
            const Vec3 g = ajp[f] * gip[f] - aip[f] * gjp[f];
            const Vec3 n = g / (magV(g) + dN);
            o[f] = dot(n, v.m.Sf[f]);
        });
    if (!contactAngle) return out;
    // correctContactAngle: on walls where alpha_i is an alphaContactAngle
    // condition, the normal is turned to make the pair's angle with the
    // wall (dynamic with uTheta > 0, from phase i's wall slip velocity).
    const std::string& nj = phases_[static_cast<std::size_t>(j)].name;
    for (std::size_t p = 0; p < pi.theta.size(); ++p) {
        if (pi.theta[p].empty()) continue;
        const ThetaProps* tpp = nullptr;
        for (const auto& e : pi.theta[p])
            if (samePair(e.first, pi.name, nj)) tpp = &e.second;
        if (!tpp)
            throw std::runtime_error(ai.name() + ": patch " + ctx.patches()[p].name +
                                     ": thetaProperties has no entry for the interface (" + pi.name + " " + nj + ")");
        const ThetaProps& tp = *tpp;
        const bool matched = tp.first == pi.name;
        const scalar deg = scalar(M_PI / 180.0);
        const scalar theta0 = (matched ? tp.theta0 : 180 - tp.theta0) * deg;
        const scalar thetaA = (matched ? tp.thetaA : 180 - tp.thetaA) * deg;
        const scalar thetaR = (matched ? tp.thetaR : 180 - tp.thetaR) * deg;
        const scalar uTheta = tp.uTheta;
        const bool dynamic = uTheta > kSmall;
        const fv::PatchField<scalar>& pf = ai.patchField(static_cast<label>(p));
        const label start = ctx.patches()[p].start, nInt = v.m.nInternalFaces;
        const Vec3* Ui = pi.U->internal().data();
        const Vec3* Ub = pi.U->boundary().data();
        parallel_for(
            pf.size(), VELA_LAMBDA(label k) {
                const label f = start + k;
                const Vec3 g = ajp[f] * gip[f] - aip[f] * gjp[f];
                Vec3 nP = g / (magV(g) + dN);
                const Vec3 Af = v.m.Sf[f] / v.m.magSf[f];
                scalar theta = theta0;
                if (dynamic) {
                    Vec3 uw = Ui[v.m.owner[f]] - Ub[f - nInt];
                    uw = uw - dot(Af, uw) * Af;
                    Vec3 nw = nP - dot(Af, nP) * Af;
                    nw = nw / (magV(nw) + kSmall);
                    theta += (thetaA - thetaR) * std::tanh(dot(nw, uw) / uTheta);
                }
                const scalar a12 = dot(nP, Af);
                const scalar b1 = std::cos(theta);
                const scalar b2 = std::cos(std::acos(a12) - theta);
                const scalar det = scalar(1) - a12 * a12;
                const scalar a = (b1 - a12 * b2) / det;
                const scalar b = (b2 - a12 * b1) / det;
                nP = a * Af + b * nP;
                nP = nP / (magV(nP) + dN);
                o[f] = dot(nP, v.m.Sf[f]);
            });
    }
    return out;
}

fv::volScalarField MultiphaseEulerSolver::curvature(int i, int j) const {
    const auto divN = fv::fvc::div(nHatf(i, j, true));
    fv::volScalarField K = calculated(*ctx_, "K");
    const SP d = rd(divN);
    const SW o = wr(K);
    cellsAndFaces(*ctx_, VELA_LAMBDA(label k, bool b) { o(k, b) = -d(k, b); });
    return K;
}

fv::surfaceScalarField MultiphaseEulerSolver::surfaceTension(int i) const {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nf = ctx.nFaces();
    fv::surfaceScalarField out(ctx, "surfaceTension", scalar(0));
    scalar* o = out.values().data();
    const fv::volScalarField& ai = *phases_[static_cast<std::size_t>(i)].alpha;
    for (int j = 0; j < nPhases(); ++j) {
        if (j == i) continue;
        const scalar s = sigma(i, j);
        if (std::isnan(static_cast<double>(s)) || s == 0) continue;
        const fv::volScalarField& aj = *phases_[static_cast<std::size_t>(j)].alpha;
        const auto Kf = fv::fvc::interpolate(curvature(i, j));
        const auto aif = fv::fvc::interpolate(ai);
        const auto ajf = fv::fvc::interpolate(aj);
        const auto sni =
            fv::fvc::snGrad(ai, schemes_.snGrad("snGrad(" + ai.name() + ")"), schemes_.grad("grad(" + ai.name() + ")"));
        const auto snj =
            fv::fvc::snGrad(aj, schemes_.snGrad("snGrad(" + aj.name() + ")"), schemes_.grad("grad(" + aj.name() + ")"));
        const scalar* k = Kf.values().data();
        const scalar* ip = aif.values().data();
        const scalar* jp = ajf.values().data();
        const scalar* si = sni.values().data();
        const scalar* sj = snj.values().data();
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) != 0) o[f] += s * k[f] * (jp[f] * si[f] - ip[f] * sj[f]);
            });
    }
    return out;
}

// ============================================================== alpha

void MultiphaseEulerSolver::solvePhaseFractions(bool laterOuter) {
    // multiphaseSystem::solve (the phases' models need no correction).
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const label nf = ctx_->nFaces();
    if (nAlphaSubCycles_ > 1) {
        std::vector<fv::surfaceScalarField> sums;
        for (const Phase& ph : phases_) sums.emplace_back(*ctx_, "phiSum" + ph.alpha->name(), scalar(0));
        const scalar dts = dt / static_cast<scalar>(nAlphaSubCycles_);
        const scalar n = static_cast<scalar>(nAlphaSubCycles_);
        // OpenFOAM's sub-cycle stores the phase fractions' old levels at
        // every sub-step after the first step (the old-old level takes the
        // old one) and restores only the old level afterwards: with
        // Crank-Nicolson the old-old level is then the old level (two
        // sub-steps) or the result of sub-step n - 2.
        for (Phase& ph : phases_)
            if (cn_ && ph.alpha00.has && nAlphaSubCycles_ == 2) ph.alpha00.v = ph.alphaStep0.clone();
        // OpenFOAM's sub-cycles store alpha's old level at each sub-cycle's
        // time index, so a later outer corrector starts from the previous
        // corrector's fractions; except in the run's first time step, where
        // the first sub-cycle's index equals the global one: there alpha
        // keeps the step's starting level as its old one.
        const bool keepStart = laterOuter && time_->timeIndex() == 1;
        for (label k = 0; k < nAlphaSubCycles_; ++k) {
            for (Phase& ph : phases_)
                if (cn_ && ph.alpha00.has && nAlphaSubCycles_ > 2 && k == nAlphaSubCycles_ - 2)
                    ph.alpha00.v = ph.alpha->internal().clone();
            // Each sub-cycle starts from the previous one.
            for (Phase& ph : phases_)
                ph.alphaOld = k == 0 && keepStart ? ph.alphaStep0.clone() : ph.alpha->internal().clone();
            solveAlphas(dts);
            for (std::size_t i = 0; i < phases_.size(); ++i) {
                scalar* s = sums[i].values().data();
                const scalar* a = phases_[i].alphaPhi->values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { s[f] += a[f] / n; });
            }
        }
        for (std::size_t i = 0; i < phases_.size(); ++i) phases_[i].alphaPhi->values() = std::move(sums[i].values());
    } else {
        for (Phase& ph : phases_) ph.alphaOld = ph.alphaStep0.clone();
        solveAlphas(dt);
    }
    profileMark("alpha equation");
}

void MultiphaseEulerSolver::solveAlphas(scalar dt) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), nf = ctx.nFaces(), ni = ctx.nInternalFaces();
    const fv::surfaceScalarField& phi = *phi_;
    const int n = nPhases();
    const scalar rDt = scalar(1) / dt;

    std::vector<fv::surfaceScalarField> corrs;
    corrs.reserve(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        Phase& pi = phases_[static_cast<std::size_t>(i)];
        fv::volScalarField& ai = *pi.alpha;
        const fv::GradScheme gradI = schemes_.grad("grad(" + ai.name() + ")");
        // flux(phi, alpha_i, "div(phi,alpha_i)")
        const fv::DivScheme alphaScheme = schemes_.div("div(phi," + ai.name() + ")");
        const auto aif = fv::fvc::interpolate(phi, ai, alphaScheme.interp, gradI);
        corrs.emplace_back(ctx, "phi" + ai.name() + "Corr");
        fv::surfaceScalarField& c = corrs.back();
        {
            scalar* o = c.values().data();
            const scalar* ph = phi.values().data();
            const scalar* af = aif.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? ph[f] * af[f] : scalar(0); });
        }
        for (int j = 0; j < n; ++j) {
            if (j == i) continue;
            const Phase& pj = phases_[static_cast<std::size_t>(j)];
            const fv::volScalarField& aj = *pj.alpha;
            const fv::GradScheme gradJ = schemes_.grad("grad(" + aj.name() + ")");
            const fv::DivScheme phirScheme = schemes_.div("div(phir," + aj.name() + "," + ai.name() + ")");
            // phir = phi_i - phi_j (+ min(cAlpha phic, max(phic)) nHatf with
            // phic = (|phi| + |phir|)/|Sf| where compression is asked).
            fv::surfaceScalarField mphir(ctx, "-phir", scalar(0));
            {
                scalar* m = mphir.values().data();
                const scalar* p1 = pi.phi->values().data();
                const scalar* p2 = pj.phi->values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { m[f] = v.active(f) != 0 ? p1[f] - p2[f] : scalar(0); });
            }
            if (const scalar* ca = cAlpha(i, j)) {
                Array<scalar> phic(nf);
                scalar* pc = phic.data();
                const scalar* m = mphir.values().data();
                const scalar* ph = phi.values().data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        pc[f] = v.active(f) != 0 ? (absS(ph[f]) + absS(m[f])) / v.m.magSf[f] : scalar(0);
                    });
                const scalar mx = parallel::max(parallel_max<scalar>(
                    nf,
                    VELA_LAMBDA(label f) { return v.active(f) != 0 ? pc[f] : std::numeric_limits<scalar>::lowest(); },
                    std::numeric_limits<scalar>::lowest()));
                const auto nh = nHatf(i, j, false);
                const scalar* h = nh.values().data();
                scalar* mw = mphir.values().data();
                const scalar cA = *ca;
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        if (v.active(f) != 0) mw[f] += minS(cA * pc[f], mx) * h[f];
                    });
            }
            {
                scalar* m = mphir.values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { m[f] = -m[f]; });
            }
            // + flux(-flux(-phir, alpha_j), alpha_i)
            const auto ajf = fv::fvc::interpolate(mphir, aj, phirScheme.interp, gradJ);
            fv::surfaceScalarField mflux(ctx, "-flux(-phir,alpha)", scalar(0));
            {
                scalar* m = mflux.values().data();
                const scalar* p = mphir.values().data();
                const scalar* a = ajf.values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { m[f] = v.active(f) != 0 ? -(p[f] * a[f]) : scalar(0); });
            }
            const auto air = fv::fvc::interpolate(mflux, ai, phirScheme.interp, gradI);
            scalar* o = c.values().data();
            const scalar* m = mflux.values().data();
            const scalar* a = air.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) o[f] += m[f] * a[f];
                });
        }
        // correctInflowOutflow: boundary faces take phi_i alpha_i.
        {
            scalar* o = c.values().data();
            const scalar* p = pi.phi->values().data();
            const scalar* ab = ai.boundary().data();
            if (nb > 0)
                parallel_for(
                    nb, VELA_LAMBDA(label b) {
                        if (v.boundaryActive[b] != 0) o[ni + b] = p[ni + b] * ab[b];
                    });
        }
        fv::mules::limitCorr(ai, pi.alphaOld, rDt, phi, c, scalar(1), scalar(0), pi.mules);
    }
    {
        std::vector<fv::surfaceScalarField*> ptrs;
        for (auto& c : corrs) ptrs.push_back(&c);
        fv::mules::limitSum(ptrs);
    }

    Array<scalar> sumI(nc), sumB(nb);
    scalar* si = sumI.data();
    scalar* sb = sumB.data();
    parallel_for(nc, VELA_LAMBDA(label c) { si[c] = 0; });
    if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { sb[b] = 0; });
    for (int i = 0; i < n; ++i) {
        Phase& pi = phases_[static_cast<std::size_t>(i)];
        fv::volScalarField& ai = *pi.alpha;
        fv::surfaceScalarField& ap = corrs[static_cast<std::size_t>(i)];
        {
            // += upwind flux(phi, alpha_i); boundary faces then take
            // phi_i alpha_i (correctInflowOutflow).
            scalar* o = ap.values().data();
            const scalar* ph = phi.values().data();
            const scalar* pp = pi.phi->values().data();
            const scalar* a = ai.internal().data();
            const scalar* ab = ai.boundary().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        return;
                    }
                    if (f < ni) {
                        o[f] += ph[f] * (ph[f] >= 0 ? a[v.m.owner[f]] : a[v.m.neighbour[f]]);
                    } else {
                        o[f] = pp[f] * ab[f - ni];
                    }
                });
        }
        fv::mules::explicitUpdate(ai, pi.alphaOld, rDt, ap);
        pi.alphaPhi->values() = ap.values().clone();
        const SP a = rd(ai);
        cellsAndFaces(
            ctx, VELA_LAMBDA(label k, bool b) {
                if (b)
                    sb[k] += a(k, b);
                else
                    si[k] += a(k, b);
            });
    }
    // Log (volume-weighted mean, min, max per phase and of the sum).
    {
        const label ncl = nc;
        const scalar big = std::numeric_limits<scalar>::max();
        const auto stats = [&](const scalar* a, scalar& mean, scalar& mn, scalar& mx) {
            // Sums, max and -min in one reduction (one host wait instead of
            // four; the same values as separate reductions).
            const SumsMaxes<2> r = parallel_sum<SumsMaxes<2>>(
                ncl, VELA_LAMBDA(label c) {
                    SumsMaxes<2> e;
                    e.v[0] = a[c] * v.m.V[c];
                    e.v[1] = v.m.V[c];
                    e.v[2] = a[c];
                    e.v[3] = -a[c];
                    return e;
                });
            scalar s[2] = {r.v[0], r.v[1]};
            parallel::sum(s, 2);
            mean = s[0] / s[1];
            mx = parallel::max(ncl > 0 ? r.v[2] : -big);
            mn = -parallel::max(ncl > 0 ? r.v[3] : -big);
        };
        scalar mean = 0, mn = 0, mx = 0;
        for (const Phase& ph : phases_) {
            stats(ph.alpha->internal().data(), mean, mn, mx);
            log_ << ph.name << " volume fraction, min, max = " << num(mean) << ' ' << num(mn) << ' ' << num(mx) << "\n";
        }
        stats(si, mean, mn, mx);
        log_ << "Phase-sum volume fraction, min, max = " << num(mean) << ' ' << num(mn) << ' ' << num(mx) << "\n";
    }
    // alpha += alpha (1 - sumAlpha) against drift (fixed-value and mixed
    // boundary faces keep their values: OpenFOAM's ignore +=).
    for (Phase& pi : phases_) {
        fv::volScalarField& ai = *pi.alpha;
        const Array<scalar> upd = arithmeticFaces(ai);
        scalar* x = ai.internal().data();
        scalar* xb = ai.boundary().data();
        const scalar* u = upd.data();
        parallel_for(nc, VELA_LAMBDA(label c) { x[c] += x[c] * (scalar(1) - si[c]); });
        if (nb > 0)
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    if (u[b] != 0) xb[b] += xb[b] * (scalar(1) - sb[b]);
                });
    }
    calcAlphas();
}

// ============================================================== momentum

void MultiphaseEulerSolver::assembleMomentum(int i, const Array<scalar>& Cvm, const Array<Vec3>& Svm) {
    // fvm::ddt(alpha, U) + fvm::div(alphaPhi, U)
    //   + (alpha/rho) Cvm (fvm::ddt(U) + fvm::div(phi, U) - fvm::Sp(div(phi), U))
    //   - fvm::laplacian(alpha nuEff, U) - fvc::div(alpha (nuEff dev(T(grad(U)))))
    //   == (alpha/rho) Svm - fvm::Sp(slamDamp, U)
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nb = ctx.nBoundaryFaces(), ni = ctx.nInternalFaces();
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    fv::volVectorField& U = *ph.U;
    const std::string un = U.name();
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    const fv::GradScheme gs = schemes_.grad("grad(" + un + ")");
    const scalar rho = ph.rho, nu = ph.nu;

    const fv::DivScheme ds = schemes_.div("div(" + ph.alphaPhi->name() + "," + un + ")");
    auto M = std::make_unique<fv::fvVectorMatrix>(fv::fvm::div(*ph.alphaPhi, U, ds, schemes_.divGrad(ds, un)));
    {
        scalar* D = M->ldu().diag().data();
        Vec3* S = M->source().data();
        const scalar* a = ph.alpha->internal().data();
        const scalar* a0 = ph.alphaStep0.data();
        const Vec3* u0 = U.oldTime().data();
        if (cn_) {
            // Crank-Nicolson fvm::ddt(alpha, U): diag rDtCoef alpha V, source
            // (rDtCoef alpha0 U0 + oc ddt0) V. The scheme creates the
            // old-old levels of alpha and U (U's with its boundary values).
            const std::string k = ph.alpha->name() + "," + un;
            CnDdt0<Vec3>& z = cnVector("ddt0(" + k + ")", 0);
            const CnStep st = cnStep("ddt(" + k + ")", z);
            const Vec3* u00 = ph.U00.use(U.oldTime());
            ph.U00B.use(ph.U0B);
            const scalar* a00 = ph.alpha00.use(ph.alphaStep0);
            if (st.evaluate)
                euler::cnAdvanceProduct<Vec3>(z.c, nc, st.rDtCoef0, st.oc, nullptr, a0, u0, nullptr, a00, u00);
            const Vec3* d0 = z.c.data();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    D[c] = st.rDtCoef * a[c] * V + D[c];
                    S[c] = (st.rDtCoef * a0[c] * u0[c] + st.oc * d0[c]) * V + S[c];
                });
        } else {
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    D[c] = rDt * a[c] * V + D[c];
                    S[c] = rDt * a0[c] * u0[c] * V + S[c];
                });
        }
    }
    // + (alpha/rho) Cvm (ddt(U) + div(phi, U) - Sp(div(phi), U)): row scaling.
    {
        const fv::DivScheme dsp = schemes_.div("div(" + ph.phi->name() + "," + un + ")");
        fv::fvVectorMatrix B = fv::fvm::div(*ph.phi, U, dsp, schemes_.divGrad(dsp, un));
        const auto divPhi = fv::fvc::div(*ph.phi);
        {
            scalar* D = B.ldu().diag().data();
            Vec3* S = B.source().data();
            const Vec3* u0 = U.oldTime().data();
            const scalar* dp = divPhi.internal().data();
            // Crank-Nicolson fvm::ddt(U): diag rDtCoef V, source (rDtCoef U0
            // + oc ddt0(U)) V (ddt0(U) shared with DDtU's fvc::ddt(U)).
            CnStep st;
            st.rDtCoef = rDt;
            const Vec3* d0 = nullptr;
            if (cn_) {
                CnDdt0<Vec3>& z = cnVector("ddt0(" + un + ")", 0);
                st = cnStep("ddt(" + un + ")", z);
                const Vec3* u00 = ph.U00.use(U.oldTime());
                if (st.evaluate)
                    euler::cnAdvanceProduct<Vec3>(z.c, nc, st.rDtCoef0, st.oc, nullptr, nullptr, u0, nullptr, nullptr,
                                                  u00);
                d0 = z.c.data();
            }
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    const scalar V = v.m.V[c];
                    if (d0) {
                        D[c] = st.rDtCoef * V + D[c];
                        S[c] = (st.rDtCoef * u0[c] + st.oc * d0[c]) * V + S[c];
                    } else {
                        D[c] = rDt * V + D[c];
                        S[c] = rDt * u0[c] * V + S[c];
                    }
                    D[c] -= V * dp[c];
                });
        }
        Array<scalar> sc(nc);
        {
            scalar* o = sc.data();
            const scalar* a = ph.alpha->internal().data();
            const scalar* cv = Cvm.data();
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = a[c] / rho * cv[c]; });
        }
        const label nlf = B.ldu().nFaces();
        const auto addr = ctx.ldu().view();
        const label* lo = addr.lowerAddr;
        const label* up = addr.upperAddr;
        scalar* L = B.ldu().lower().data();
        scalar* Uu = B.ldu().upper().data();
        scalar* D = B.ldu().diag().data();
        Vec3* S = B.source().data();
        const scalar* vm = sc.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                D[c] *= vm[c];
                S[c] = S[c] * vm[c];
            });
        // Coupled faces are interface coefficients nlf.. (one-sided, in the
        // row of the patch cell = the mesh owner).
        const label nif = ctx.nInternalFaces();
        const label* fo = ctx.view().m.owner;
        if (nif > 0)
            parallel_for(
                nif, VELA_LAMBDA(label f) {
                    if (f < nlf) {
                        Uu[f] *= vm[lo[f]];
                        L[f] *= vm[up[f]];
                    } else {
                        Uu[f] *= vm[fo[f]];
                        L[f] *= vm[fo[f]];
                    }
                });
        Vec3* ic = B.internalCoeffs().data();
        Vec3* bc = B.boundaryCoeffs().data();
        if (nb > 0)
            parallel_for(
                nb, VELA_LAMBDA(label b) {
                    const scalar s = vm[v.m.owner[ni + b]];
                    ic[b] = ic[b] * s;
                    bc[b] = bc[b] * s;
                });
        *M += B;
    }
    // - laplacian(alpha nuEff, U) - div(alpha (nuEff dev(T(grad(U))))),
    // nuEff = nut + nu with nut = 0 (laminar).
    {
        const std::string gname = "(" + ph.alpha->name() + "*nuEff)";
        fv::volScalarField gamma = calculated(ctx, gname);
        {
            const SP a = rd(*ph.alpha);
            const SW o = wr(gamma);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = a(k, b) * nu; });
        }
        const auto gradUp = fv::fvc::gradShared(U, gs);
        const fv::volTensorField& gradU = *gradUp;
        (void)schemes_.div("div(Rc)");
        fv::volTensorField tau(ctx, "Rc", Tensor{}, "calculated");
        {
            const SP a = rd(*ph.alpha);
            const Tensor* gi = gradU.internal().data();
            const Tensor* gb = gradU.boundary().data();
            Tensor* ti = tau.internal().data();
            Tensor* tb = tau.boundary().data();
            const auto devT = [=] VELA_HD(scalar al, const Tensor& g) {
                // alpha (nu dev(T(g))), dev(t) = t - (1/3) tr(t) I.
                const scalar t3 = scalar(1.0 / 3.0) * (g.xx + g.yy + g.zz);
                return Tensor(al * (nu * (g.xx - t3)), al * (nu * g.yx), al * (nu * g.zx), al * (nu * g.xy),
                              al * (nu * (g.yy - t3)), al * (nu * g.zy), al * (nu * g.xz), al * (nu * g.yz),
                              al * (nu * (g.zz - t3)));
            };
            parallel_for(nc, VELA_LAMBDA(label c) { ti[c] = devT(a(c, false), gi[c]); });
            if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { tb[b] = devT(a(b, true), gb[b]); });
        }
        const auto divTau = fv::fvc::div(tau);
        *M -= fv::fvm::laplacian(gamma, U, schemes_.laplacian("laplacian(" + gname + "," + un + ")"), gs);
        Vec3* S = M->source().data();
        const Vec3* d = divTau.internal().data();
        parallel_for(nc, VELA_LAMBDA(label c) { S[c] += v.m.V[c] * d[c]; });
    }
    // == (alpha/rho) Svm - fvm::Sp(slamDamp, U)
    {
        scalar* D = M->ldu().diag().data();
        Vec3* S = M->source().data();
        const scalar* a = ph.alpha->internal().data();
        const Vec3* sv = Svm.data();
        const Vec3* u = U.internal().data();
        const bool slam = slamDamp_;
        const scalar sdc = slamDampCoeff_, msv = maxSlamVelocity_;
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                const scalar V = v.m.V[c];
                S[c] += V * (a[c] / rho * sv[c]);
                if (slam) D[c] += V * (sdc * maxS(magV(u[c]) - msv, scalar(0)) / cbrtS(V));
            });
    }
    // MRF.addAcceleration(alpha (1 + Cvm/rho), UEqn)
    if (!mrf_->empty()) {
        fv::volScalarField w = calculated(ctx, "alpha*(1+Cvm/rho)");
        scalar* o = w.internal().data();
        const scalar* a = ph.alpha->internal().data();
        const scalar* cv = Cvm.data();
        const scalar rr = scalar(1) / rho;
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = a[c] * (scalar(1) + rr * cv[c]); });
        mrf_->addCoriolis(w, *M);
    }
    UEqn_[static_cast<std::size_t>(i)] = std::move(M);
}

// ============================================================== pressure

void MultiphaseEulerSolver::correctPressure(const std::vector<std::unique_ptr<fv::volScalarField>>& dragCoeffs,
                                            bool finalIter) {
    const fv::FvContext& ctx = *ctx_;
    const fv::FvView v = ctx.view();
    const label nc = ctx.nCells(), nf = ctx.nFaces(), nb = ctx.nBoundaryFaces(), ni = ctx.nInternalFaces();
    fv::volScalarField& p = *p_;
    const std::string pName = p.name();
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const scalar rDt = scalar(1) / dt;
    const label* own = v.m.owner;
    const int n = nPhases();
    const Vec3 g = g_;

    // rho, ghSnGradRho = ghf snGrad(rho) |Sf|, interpolate(rho).
    mixtureDensity();
    const fv::surfaceScalarField snGradRho =
        fv::fvc::snGrad(*rho_, schemes_.snGrad("snGrad(rho)"), schemes_.grad("grad(rho)"));
    const fv::surfaceScalarField rhof = fv::fvc::interpolate(*rho_);
    Array<scalar> ghSnGradRho(nf);
    {
        scalar* o = ghSnGradRho.data();
        const scalar* gh = ghf_->values().data();
        const scalar* sg = snGradRho.values().data();
        parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? gh[f] * sg[f] * v.m.magSf[f] : scalar(0); });
    }

    std::vector<fv::surfaceScalarField> alphaf, phiHbyAs, rAlphaAUf;
    std::vector<fv::volScalarField> rAU;
    std::vector<fv::volVectorField> HbyA;
    std::vector<fv::surfaceScalarField> AplusDf;
    fv::surfaceScalarField phiHbyA(ctx, "phiHbyA", scalar(0));
    const scalar* ghsg = ghSnGradRho.data();
    // MRF.makeAbsolute of every phase's flux (old and current); each is
    // made relative again in its own turn below, so the drag of a later
    // phase sees the absolute flux of the earlier ones, as in OpenFOAM.
    const bool mrf = !mrf_->empty();
    if (mrf)
        for (Phase& ph : phases_) {
            mrf_->makeAbsolute(ph.phi0);
            mrf_->makeAbsolute(*ph.phi);
        }
    for (int i = 0; i < n; ++i) {
        Phase& ph = phases_[static_cast<std::size_t>(i)];
        const scalar rho = ph.rho;
        alphaf.push_back(fv::fvc::interpolate(*ph.alpha));
        // dragCoeffi = dragCoeff(phase)/rho (zeroGradient).
        Array<scalar> dci(nc);
        {
            scalar* o = dci.data();
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = 0; });
            for (std::size_t k = 0; k < drag_.size(); ++k) {
                const Drag& m = drag_[k];
                if (m.a != i && m.b != i) continue;
                const scalar* d = dragCoeffs[static_cast<std::size_t>(dragCoeffOrder_[k])]->internal().data();
                parallel_for(nc, VELA_LAMBDA(label c) { o[c] += d[c]; });
            }
            parallel_for(nc, VELA_LAMBDA(label c) { o[c] = o[c] / rho; });
        }
        // A + dragCoeffi (extrapolated to the boundary), rAU, rAlphaAUf.
        const Array<scalar> A = UEqn_[static_cast<std::size_t>(i)]->A();
        fv::volScalarField AD = calculated(ctx, "A+dragCoeffi");
        rAU.push_back(calculated(ctx, "rAU." + ph.name));
        {
            const scalar* pa = A.data();
            const scalar* pd = dci.data();
            const SW o = wr(AD);
            const SW r = wr(rAU.back());
            cellsAndFaces(
                ctx, VELA_LAMBDA(label k, bool b) {
                    const label c = b ? own[ni + k] : k;
                    o(k, b) = pa[c] + pd[c];
                    r(k, b) = scalar(1) / (pa[c] + pd[c]);
                });
        }
        AplusDf.push_back(fv::fvc::interpolate(AD));
        rAlphaAUf.emplace_back(ctx, "rAlphaAUf." + ph.name, scalar(0));
        {
            scalar* o = rAlphaAUf.back().values().data();
            const scalar* a = alphaf.back().values().data();
            const scalar* d = AplusDf.back().values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { o[f] = v.active(f) != 0 ? a[f] / d[f] : scalar(0); });
        }
        // HbyA = rAU H (U's assignment rules on the boundary).
        HbyA.push_back(calculatedV(ctx, "HbyA." + ph.name));
        {
            fv::volVectorField& Hb = HbyA.back();
            Hb.boundary() = ph.U->boundary().clone();
            const Array<Vec3> H = UEqn_[static_cast<std::size_t>(i)]->H();
            const Vec3* hp = H.data();
            const SP r = rd(rAU.back());
            Array<Vec3> tb(nb);
            const VW o = {Hb.internal().data(), tb.data()};
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = r(k, b) * hp[b ? own[ni + k] : k]; });
            assignBoundaryLike(*ph.U, Hb.boundary().data(), tb);
            evaluateSymmetryPatches(Hb);
        }
        // phiHbyA_i = flux(HbyA) + rAlphaAUf ddtCorr(U, phi) (a calculated
        // field: OpenFOAM's starts as 1.0*phi_i, which drops phi_i's fixed
        // conditions).
        phiHbyAs.emplace_back(ctx, "phiHbyA." + ph.name, scalar(0));
        {
            fv::volVectorField U0 = calculatedV(ctx, "U0");
            U0.internal() = ph.U->oldTime().clone();
            U0.boundary() = ph.U0B.clone();
            const auto flU0 = fv::fvc::flux(U0);
            const auto flH = fv::fvc::flux(HbyA.back());
            const Array<scalar> fixU = [&] {
                std::vector<scalar> m(static_cast<std::size_t>(nb), scalar(0));
                for (label q = 0; q < ph.U->nPatches(); ++q) {
                    const fv::PatchField<Vec3>& pf = ph.U->patchField(q);
                    if (!pf.fixesValue()) continue;
                    for (label k = 0; k < pf.size(); ++k) m[static_cast<std::size_t>(pf.boundaryStart() + k)] = 1;
                }
                return Array<scalar>(m);
            }();
            // The ddtCorr term, zeroed in the MRF zones (MRF.zeroFilter).
            fv::surfaceScalarField corr(ctx, "ddtCorr", scalar(0));
            scalar* o = corr.values().data();
            const scalar* f0 = flU0.values().data();
            const scalar* p0 = ph.phi0.data();
            const scalar* ra = rAlphaAUf.back().values().data();
            const scalar* fu = fixU.data();
            // Crank-Nicolson: coeff ((rDtCoef phi0 + oc ddtCorrDdt0(phi))
            //   - Sf & interpolate(rDtCoef U0 + oc ddtCorrDdt0(U))), both
            // histories advanced at every call (every corrector) after the
            // step that created them; phi's old-old level appears at the
            // first advance, a copy of the old one.
            std::unique_ptr<fv::surfaceScalarField> flW;
            const scalar* dph = nullptr;
            CnStep cs;
            if (cn_) {
                const std::string un = ph.U->name();
                CnDdt0<Vec3>& zu = cnVector("ddtCorrDdt0(" + un + ")", nb);
                CnDdt0<scalar>& zp = cnScalar("ddtCorrDdt0(" + ph.phi->name() + ")", 0);
                cs = cnStep("ddt(" + un + ")", zu);
                const CnStep sp = cnStep("ddt(" + un + ")", zp);
                if (cs.evaluate) {
                    euler::cnAdvanceProduct<Vec3>(zu.c, nc, cs.rDtCoef0, cs.oc, nullptr, nullptr,
                                                  ph.U->oldTime().data(), nullptr, nullptr,
                                                  ph.U00.use(ph.U->oldTime()));
                    euler::cnAdvanceProduct<Vec3>(zu.b, nb, cs.rDtCoef0, cs.oc, nullptr, nullptr, ph.U0B.data(),
                                                  nullptr, nullptr, ph.U00B.use(ph.U0B));
                }
                if (sp.evaluate)
                    euler::cnAdvanceProduct<scalar>(zp.c, nf, sp.rDtCoef0, sp.oc, nullptr, nullptr, ph.phi0.data(),
                                                    nullptr, nullptr, ph.phi00.use(ph.phi0));
                fv::volVectorField W = calculatedV(ctx, "W");
                {
                    const scalar c1 = cs.rDtCoef, oc = cs.oc;
                    Vec3* wc = W.internal().data();
                    Vec3* wb = W.boundary().data();
                    const Vec3* uc = ph.U->oldTime().data();
                    const Vec3* ub = ph.U0B.data();
                    const Vec3* dc = zu.c.data();
                    const Vec3* db = zu.b.data();
                    parallel_for(nc, VELA_LAMBDA(label c) { wc[c] = c1 * uc[c] + oc * dc[c]; });
                    if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { wb[b] = c1 * ub[b] + oc * db[b]; });
                }
                flW = std::make_unique<fv::surfaceScalarField>(fv::fvc::flux(W));
                dph = zp.c.data();
            }
            const scalar* fw = flW ? flW->values().data() : nullptr;
            const scalar c1 = cs.rDtCoef, oc = cs.oc;
            // ddtCouplingCoeff is zero on cyclicAMI faces.
            const scalar* gm = ddtCorrGhostMask();
            const label npi = mesh_->nPolyInternalFaces();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) {
                        o[f] = 0;
                        return;
                    }
                    const bool bf = f >= ni;
                    const scalar phiCorr = p0[f] - f0[f];
                    scalar coeff = scalar(1) - minS(absS(phiCorr) / (absS(p0[f]) + kSmall), scalar(1));
                    if (bf && fu[f - ni] != 0) coeff = 0;
                    if (gm != nullptr && !bf && f >= npi) coeff *= gm[f - npi];
                    if (fw)
                        o[f] = ra[f] * (coeff * ((c1 * p0[f] + oc * dph[f]) - fw[f]));
                    else
                        o[f] = ra[f] * (coeff * rDt * phiCorr);
                });
            if (mrf) mrf_->zeroFilter(corr);
            scalar* h = phiHbyAs.back().values().data();
            const scalar* fh = flH.values().data();
            parallel_for(nf, VELA_LAMBDA(label f) { h[f] = v.active(f) != 0 ? fh[f] + o[f] : scalar(0); });
            if (mrf) {
                mrf_->makeRelative(phiHbyAs.back());
                mrf_->makeRelative(ph.phi0);
                mrf_->makeRelative(*ph.phi);
            }
        }
        // += rAlphaAUf (surfaceTension |Sf| + (rho_i - rhof)(g & Sf) - ghSnGradRho)/rho_i
        {
            const auto st = surfaceTension(i);
            scalar* o = phiHbyAs.back().values().data();
            const scalar* s = st.values().data();
            const scalar* ra = rAlphaAUf.back().values().data();
            const scalar* rf = rhof.values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) return;
                    o[f] += ra[f] * ((s[f] * v.m.magSf[f] + (rho - rf[f]) * dot(g, v.m.Sf[f])) - ghsg[f]) / rho;
                });
        }
        // Drag of the other phases: phiHbyA_i += interpolate(K/rho_i)/
        // interpolate(A + dragCoeffi) phi_j; HbyA_i += (1/rho_i) rAU K U_j.
        const Array<scalar> addU = arithmeticFaces(*ph.U);
        for (std::size_t k = 0; k < drag_.size(); ++k) {
            const Drag& m = drag_[k];
            int other = -1;
            if (m.a == i)
                other = m.b;
            else if (m.b == i)
                other = m.a;
            else
                continue;
            const Phase& po = phases_[static_cast<std::size_t>(other)];
            const fv::volScalarField& Kc = *dragCoeffs[static_cast<std::size_t>(dragCoeffOrder_[k])];
            fv::volScalarField Kr = calculated(ctx, "K/rho");
            {
                const SP kk = rd(Kc);
                const SW o = wr(Kr);
                cellsAndFaces(ctx, VELA_LAMBDA(label j, bool b) { o(j, b) = kk(j, b) / rho; });
            }
            const auto Krf = fv::fvc::interpolate(Kr);
            {
                scalar* o = phiHbyAs.back().values().data();
                const scalar* kf = Krf.values().data();
                const scalar* d = AplusDf.back().values().data();
                const scalar* pj = po.phi->values().data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        if (v.active(f) == 0) return;
                        o[f] += kf[f] / d[f] * pj[f];
                    });
            }
            {
                const SP r = rd(rAU.back());
                const SP kk = rd(Kc);
                const VP uj = rd(*po.U);
                const VW o = wr(HbyA.back());
                const scalar* ad = addU.data();
                const scalar rr = scalar(1) / rho;
                cellsAndFaces(
                    ctx, VELA_LAMBDA(label j, bool b) {
                        if (b && ad[j] == 0) return;
                        o(j, b) += rr * r(j, b) * kk(j, b) * uj(j, b);
                    });
            }
        }
        // phiHbyA += alphaf phiHbyA_i
        {
            scalar* o = phiHbyA.values().data();
            const scalar* a = alphaf.back().values().data();
            const scalar* h = phiHbyAs.back().values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) != 0) o[f] += a[f] * h[f];
                });
        }
    }

    // rAUf = sum |alphaf_i rAlphaAUf_i|/rho_i
    fv::surfaceScalarField rAUf(ctx, "rAUf", scalar(0));
    for (int i = 0; i < n; ++i) {
        scalar* o = rAUf.values().data();
        const scalar* a = alphaf[static_cast<std::size_t>(i)].values().data();
        const scalar* r = rAlphaAUf[static_cast<std::size_t>(i)].values().data();
        const scalar rho = phases_[static_cast<std::size_t>(i)].rho;
        parallel_for(
            nf, VELA_LAMBDA(label f) {
                if (v.active(f) != 0) o[f] += absS(a[f] * r[f]) / rho;
            });
    }
    // fixedFluxPressure: snGrad = (phiHbyA - sum alphaf_i (Sf & U_i))/(|Sf| rAUf)
    {
        Array<scalar> phib(nb);
        scalar* pb = phib.data();
        if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { pb[b] = 0; });
        for (int i = 0; i < n; ++i) {
            const scalar* a = alphaf[static_cast<std::size_t>(i)].values().data();
            const Vec3* ub = phases_[static_cast<std::size_t>(i)].U->boundary().data();
            if (nb > 0) parallel_for(nb, VELA_LAMBDA(label b) { pb[b] += a[ni + b] * dot(v.m.Sf[ni + b], ub[b]); });
        }
        if (mrf) mrf_->makeRelativeBoundary(phib);
        for (label q = 0; q < p.nPatches(); ++q) {
            auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&p.patchField(q));
            if (!mp || !fv::isFixedFluxPressure(*mp) || mp->size() == 0) continue;
            const label s0 = mp->start(), b0 = mp->boundaryStart();
            const scalar* ph = phiHbyA.values().data();
            const scalar* ra = rAUf.values().data();
            scalar* gr = mp->refGrad().data();
            parallel_for(
                mp->size(), VELA_LAMBDA(label k) {
                    const label f = s0 + k;
                    gr[k] = (ph[f] - pb[b0 + k]) / (v.m.magSf[f] * ra[f]);
                });
        }
    }

    const io::Dictionary* pd = case_.fvSolution().findDict(algorithm_);
    const label nNonOrth = pd ? pd->getOrDefault<label>("nNonOrthogonalCorrectors", 0) : 0;
    const fv::LaplacianScheme lapS = schemes_.laplacian("laplacian(rAUf," + pName + ")");
    const fv::GradScheme gradP = schemes_.grad("grad(" + pName + ")");
    const fv::volScalarField divPhiHbyA = fv::fvc::div(phiHbyA);
    for (label nonOrth = 0; nonOrth <= nNonOrth; ++nonOrth) {
        const bool finalNonOrth = nonOrth == nNonOrth;
        // fvc::div(phiHbyA) - fvm::laplacian(rAUf, p_rgh)
        fv::fvScalarMatrix M = fv::fvm::laplacian(rAUf, p, lapS, gradP);
        M.negate();
        {
            scalar* S = M.source().data();
            const scalar* dv = divPhiHbyA.internal().data();
            parallel_for(nc, VELA_LAMBDA(label c) { S[c] -= v.m.V[c] * dv[c]; });
        }
        if (p.needReference()) M.setReference(pRefCell_, pRefValue_);
        // pimpleControl::finalInnerIter (v1912): the last corrector of EVERY outer iteration.
        // (v2412 finalOnLastPimpleIterOnly: the last outer iteration only.)
        const bool finalInner = finalCorr_ && (finalIter || !io::finalOnLastPimpleIterOnly()) && finalNonOrth;
        profileMark("pressure assembly");
        logSolve(M.solve(linearSolver(finalInner ? pName + "Final" : pName)));
        profileMark("pressure solve");
        if (!finalNonOrth) continue;

        // mSfGradp = flux/rAUf; phi_i = phiHbyA_i + rAlphaAUf_i mSfGradp/rho_i;
        // phi = sum alphaf_i phiHbyA_i + |alphaf_i rAlphaAUf_i| mSfGradp/rho_i.
        const auto fl = M.flux();
        fv::surfaceScalarField mSfGradp(ctx, "mSfGradp", scalar(0));
        {
            const scalar* b = fl.values().data();
            const scalar* ra = rAUf.values().data();
            scalar* m = mSfGradp.values().data();
            scalar* ph = phi_->values().data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    m[f] = v.active(f) != 0 ? b[f] / ra[f] : scalar(0);
                    ph[f] = 0;
                });
        }
        for (int i = 0; i < n; ++i) {
            Phase& ph = phases_[static_cast<std::size_t>(i)];
            const scalar rho = ph.rho;
            scalar* pi = ph.phi->values().data();
            scalar* pm = phi_->values().data();
            const scalar* h = phiHbyAs[static_cast<std::size_t>(i)].values().data();
            const scalar* r = rAlphaAUf[static_cast<std::size_t>(i)].values().data();
            const scalar* a = alphaf[static_cast<std::size_t>(i)].values().data();
            const scalar* m = mSfGradp.values().data();
            const scalar* fx = ph.phiFixed.data();
            parallel_for(
                nf, VELA_LAMBDA(label f) {
                    if (v.active(f) == 0) return;
                    if (f < ni || fx[f - ni] == 0) pi[f] = h[f] + r[f] * m[f] / rho;
                    pm[f] += a[f] * h[f] + absS(a[f] * r[f]) * m[f] / rho;
                });
        }
        // p_rgh.relax(): prevIter + a (p_rgh - prevIter), boundary included.
        {
            const double a = fv::relaxFactor(case_.fvSolution(), "fields", pName, finalIter);
            if (a >= 0 && a < 1 && pRelaxStore_) {
                const scalar al = static_cast<scalar>(a);
                const SP q = {pRghPrev_.data(), pRghPrevB_.data()};
                const SW o = wr(p);
                cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = q(k, b) + al * (o(k, b) - q(k, b)); });
                // mSfGradp = pEqnIncomp.flux()/rAUf again: the matrix flux
                // of the relaxed p_rgh (the phase fluxes keep the solved one).
                const auto fl2 = M.flux();
                const scalar* b2 = fl2.values().data();
                const scalar* ra = rAUf.values().data();
                scalar* m = mSfGradp.values().data();
                parallel_for(nf, VELA_LAMBDA(label f) { m[f] = v.active(f) != 0 ? b2[f] / ra[f] : scalar(0); });
            }
        }
        // p = p_rgh + rho gh
        {
            const SP pr = rd(p);
            const SP r = rd(*rho_);
            const SP gh = rd(*gh_);
            const SW o = wr(*pStatic_);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = pr(k, b) + r(k, b) * gh(k, b); });
        }
        // U_i = HbyA_i + reconstruct(rAlphaAUf_i ((rho_i - rhof)(g & Sf)
        //   - ghSnGradRho + mSfGradp))/rho_i; U = sum alpha_i U_i.
        {
            const VW u = wr(*U_);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { u(k, b) = Vec3{}; });
        }
        for (int i = 0; i < n; ++i) {
            Phase& ph = phases_[static_cast<std::size_t>(i)];
            const scalar rho = ph.rho;
            fv::surfaceScalarField q(ctx, "rAlphaAUf*(...)", scalar(0));
            {
                scalar* o = q.values().data();
                const scalar* r = rAlphaAUf[static_cast<std::size_t>(i)].values().data();
                const scalar* rf = rhof.values().data();
                const scalar* m = mSfGradp.values().data();
                parallel_for(
                    nf, VELA_LAMBDA(label f) {
                        o[f] = v.active(f) != 0 ? r[f] * (((rho - rf[f]) * dot(g, v.m.Sf[f]) - ghsg[f]) + m[f])
                                                : scalar(0);
                    });
            }
            const fv::volVectorField rec = fv::fvc::reconstruct(q, emulateV1912Aliasing());
            const VP h = rd(HbyA[static_cast<std::size_t>(i)]);
            const VP rc = rd(rec);
            Array<Vec3> tb(nb);
            const VW o = {ph.U->internal().data(), tb.data()};
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { o(k, b) = h(k, b) + rc(k, b) / rho; });
            assignBoundary(*ph.U, tb);
            ph.U->correctBoundaryConditions();
            const SP a = rd(*ph.alpha);
            const VP ui = rd(*ph.U);
            const VW um = wr(*U_);
            cellsAndFaces(ctx, VELA_LAMBDA(label k, bool b) { um(k, b) += a(k, b) * ui(k, b); });
        }
    }
    logContinuityErrors();
}

void MultiphaseEulerSolver::logContinuityErrors() {
    // contErr = div(phi); sum local = dt <|contErr|>, global = dt <contErr>.
    const fv::FvView v = ctx_->view();
    const label nc = ctx_->nCells();
    const auto d = fv::fvc::div(*phi_);
    const scalar* c = d.internal().data();
    scalar s[3] = {parallel_sum<scalar>(
                       nc, VELA_LAMBDA(label k) { return absS(c[k]) * v.m.V[k]; }),
                   parallel_sum<scalar>(
                       nc, VELA_LAMBDA(label k) { return c[k] * v.m.V[k]; }),
                   parallel_sum<scalar>(nc, VELA_LAMBDA(label k) { return v.m.V[k]; })};
    parallel::sum(s, 3);
    const scalar dt = static_cast<scalar>(time_->deltaT());
    const scalar local = dt * s[0] / s[2], global = dt * s[1] / s[2];
    cumulativeContErr_ += global;
    log_ << "time step continuity errors : sum local = " << num(local) << ", global = " << num(global)
         << ", cumulative = " << num(cumulativeContErr_) << "\n";
}

void MultiphaseEulerSolver::substantiveDerivative(int i) {
    // DDtU = (ddt(U) + div(phi, U)) - div(phi) U
    Phase& ph = phases_[static_cast<std::size_t>(i)];
    const label nc = ctx_->nCells();
    const std::string un = ph.U->name();
    const fv::DivScheme ds = schemes_.div("div(" + ph.phi->name() + "," + un + ")");
    const auto divPhiU = fv::fvc::div(*ph.phi, *ph.U, ds, schemes_.divGrad(ds, un));
    const auto divPhi = fv::fvc::div(*ph.phi);
    const scalar rDt = scalar(1) / static_cast<scalar>(time_->deltaT());
    Vec3* o = ph.DDtU.data();
    const Vec3* u = ph.U->internal().data();
    const Vec3* u0 = ph.U->oldTime().data();
    const Vec3* dpu = divPhiU.internal().data();
    const scalar* dp = divPhi.internal().data();
    if (cn_) {
        // fvc::ddt(U) = rDtCoef (U - U0) - oc ddt0(U) (ddt0 advanced again
        // after the momentum matrix's use from the second step on).
        CnDdt0<Vec3>& z = cnVector("ddt0(" + un + ")", 0);
        const CnStep st = cnStep("ddt(" + un + ")", z);
        if (st.evaluate)
            euler::cnAdvanceProduct<Vec3>(z.c, nc, st.rDtCoef0, st.oc, nullptr, nullptr, u0, nullptr, nullptr,
                                          ph.U00.use(ph.U->oldTime()));
        const Vec3* d0 = z.c.data();
        parallel_for(
            nc,
            VELA_LAMBDA(label c) { o[c] = ((st.rDtCoef * (u[c] - u0[c]) - st.oc * d0[c]) + dpu[c]) - dp[c] * u[c]; });
    } else {
        parallel_for(nc, VELA_LAMBDA(label c) { o[c] = (rDt * (u[c] - u0[c]) + dpu[c]) - dp[c] * u[c]; });
    }
    mrf_->addAcceleration(*ph.U, ph.DDtU);
}

// ============================================================== time loop

void MultiphaseEulerSolver::storeStepOldTimes() {
    // Crank-Nicolson: the old-old levels that exist take the old ones.
    if (cn_)
        for (Phase& ph : phases_) {
            ph.U00.shift(ph.U->oldTime());
            ph.U00B.shift(ph.U0B);
            ph.alpha00.shift(ph.alphaStep0);
            ph.phi00.shift(ph.phi0);
        }
    for (Phase& ph : phases_) {
        ph.U->storeOldTime();
        ph.U0B = ph.U->boundary().clone();
        ph.alphaStep0 = ph.alpha->internal().clone();
        ph.phi0 = ph.phi->values().clone();
    }
}

void MultiphaseEulerSolver::step() {
    clearSolverRecords();
    storeStepOldTimes();
    const io::Dictionary* d = case_.fvSolution().findDict(algorithm_);
    static const io::Dictionary empty;
    if (!d) d = &empty;
    const label nOuter = std::max<label>(1, d->getOrDefault<label>("nOuterCorrectors", 1));
    const label nCorr = d->getOrDefault<label>("nCorrectors", 1);
    for (label outer = 1; outer <= nOuter; ++outer) {
        if (nOuter > 1) log_ << "PIMPLE: iteration " << outer << "\n";
        const bool final = outer == nOuter;
        // pimple.loop(): storePrevIterFields.
        if (pRelaxStore_) {
            pRghPrev_ = p_->internal().clone();
            pRghPrevB_ = p_->boundary().clone();
        }
        solvePhaseFractions(outer > 1);
        mixtureDensity();
        // MRFCorrectBCs.H
        for (Phase& ph : phases_) mrf_->correctBoundaryVelocity(*ph.U);
        // Drag coefficients of the models (OpenFOAM's model-table order).
        std::vector<std::unique_ptr<fv::volScalarField>> dragCoeffs;
        for (const Drag& m : drag_) {
            dragCoeffs.push_back(std::make_unique<fv::volScalarField>(calculated(*ctx_, "dragCoeff")));
            dragCoefficient(m, *dragCoeffs.back());
        }
        for (int i = 0; i < nPhases(); ++i) {
            Array<scalar> Cvm;
            Array<Vec3> Svm;
            virtualMass(i, Cvm, Svm);
            assembleMomentum(i, Cvm, Svm);
        }
        profileMark("momentum");
        for (label corr = 1; corr <= nCorr; ++corr) {
            finalCorr_ = corr == nCorr;
            correctPressure(dragCoeffs, final);
            profileMark("pressure correction");
        }
        for (int i = 0; i < nPhases(); ++i) substantiveDerivative(i);
    }
}

void MultiphaseEulerSolver::courant(scalar& mean, scalar& co) const {
    // sumPhi = max over the mixture and the phases of surfaceSum(|phi|);
    // CoNum = 0.5 max(sumPhi/V) deltaT.
    const fv::FvView v = ctx_->view();
    const label nc = v.m.nCells;
    Array<scalar> sum(nc);
    scalar* s = sum.data();
    const auto addSum = [&](const fv::surfaceScalarField& phi, bool first) {
        const scalar* F = phi.values().data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                scalar t = 0;
                for (label k = v.m.cellFaceOffsets[c]; k < v.m.cellFaceOffsets[c + 1]; ++k) {
                    const label f = v.m.cellFaces[k];
                    t += v.active(f) * absS(F[f]);
                }
                s[c] = first ? t : maxS(s[c], t);
            });
    };
    addSum(*phi_, true);
    for (const Phase& ph : phases_) addSum(*ph.phi, false);
    const scalar mx = parallel::max(parallel_max<scalar>(
        nc, VELA_LAMBDA(label c) { return s[c] / v.m.V[c]; }, std::numeric_limits<scalar>::lowest()));
    scalar sums[2] = {parallel_sum<scalar>(
                          nc, VELA_LAMBDA(label c) { return s[c]; }),
                      parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return v.m.V[c]; })};
    parallel::sum(sums, 2);
    const scalar dt = static_cast<scalar>(time_->deltaT());
    co = scalar(0.5) * mx * dt;
    mean = scalar(0.5) * (sums[0] / sums[1]) * dt;
    log_ << "Courant Number mean: " << num(mean) << " max: " << num(co) << "\n";
}

void MultiphaseEulerSolver::setDeltaT(bool initial, scalar co) {
    const io::ControlDict& c = case_.control();
    const bool adjust = c.dict.getOrDefault<bool>("adjustTimeStep", false);
    if (!adjust) return;
    const double maxCo = c.dict.getOrDefault<double>("maxCo", 1.0);
    const double maxDeltaT = c.dict.getOrDefault<double>("maxDeltaT", 1e300);
    const double dt = time_->deltaT();
    if (initial) {
        if (time_->timeIndex() == 0 && co > kSmallValue)
            time_->setDeltaT(std::min(maxCo * dt / co, std::min(dt, maxDeltaT)));
        return;
    }
    const double maxFact = maxCo / (co + 1e-15);
    const double fact = std::min(std::min(maxFact, 1.0 + 0.1 * maxFact), 1.2);
    time_->setDeltaT(std::min(fact * dt, maxDeltaT));
    log_ << "deltaT = " << num(time_->deltaT()) << "\n";
}

int MultiphaseEulerSolver::run() {
    scalar mean = 0, co = 0;
    courant(mean, co);
    setDeltaT(true, co);
    log_ << "\nStarting time loop\n\n" << std::flush;
    startFunctionObjects();
    while (time_->running()) {
        courant(mean, co);
        setDeltaT(false, co);
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        mem::orderFreeBlocks();
        profileMark("other (logging, time control)");
        step();
        ++nIterations_;
        if (time_->writeTime()) writeFields();
        logExecutionTime();
        executeFunctionObjects();
        if (stopAfterFunctionObjects(false, [this] { writeFields(); })) break;
        if (nIterations_ == 1) reportNotices(true);
    }
    endFunctionObjects();
    reportNotices(true);
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

// ============================================================== output

const fv::volScalarField* MultiphaseEulerSolver::findExtraScalarField(const std::string& name) const {
    if (name == "p") return pStatic_.get();
    if (name == "rho") return rho_.get();
    if (alphas_ && name == "alphas") return alphas_.get();
    for (const Phase& ph : phases_)
        if (name == ph.alpha->name()) return ph.alpha.get();
    return nullptr;
}

void MultiphaseEulerSolver::extraWriteData(std::vector<io::FieldData>& data) const {
    // The mixture velocity and flux (no U file: the base writes neither).
    // The fluxes are oriented: v1912's phase models read phi.<phase> without
    // setting it, and refuse to add it to an unoriented flux.
    data.push_back(toFieldData(*U_, dimensions(0, 1, -1), "calculated"));
    data.push_back(toFieldData(*phi_, dimensions(0, 3, -1)));
    data.back().extra.setText("oriented", "oriented");
    for (const Phase& ph : phases_) {
        data.push_back(toFieldData(*ph.alpha, ph.alphaData));
        data.push_back(toFieldData(*ph.U, ph.UData));
        io::FieldData f = toFieldData(*ph.phi, dimensions(0, 3, -1));
        f.extra.setText("oriented", "oriented");
        // The phase model's flux types (fixedValue where U is fixed, slip or
        // partialSlip): v1912 reads them back from the file on a restart.
        for (label p = 0; p < ph.U->nPatches() && static_cast<std::size_t>(p) < f.patches.size(); ++p) {
            const fv::PatchField<Vec3>& pf = ph.U->patchField(p);
            const std::string t = pf.type();
            if (t == "slip" || t == "partialSlip" || (pf.fixesValue() && !pf.assignable() && t != "calculated"))
                if (f.patches[static_cast<std::size_t>(p)].type == "calculated")
                    f.patches[static_cast<std::size_t>(p)].type = "fixedValue";
        }
        f.name = ph.phi->name();
        data.push_back(std::move(f));
    }
    data.push_back(toFieldData(*alphas_, dimensions(0, 0, 0), "calculated"));
    data.push_back(toFieldData(*pStatic_, dimensions(1, -1, -2), "calculated"));
    data.push_back(toFieldData(*rho_, dimensions(1, -3, 0), "calculated"));
}

void MultiphaseEulerSolver::appendOldTimeData(std::vector<io::FieldData>& data) const {
    if (!cn_) {
        IncompressibleSolver::appendOldTimeData(data);
        return;
    }
    // Crank-Nicolson: <field>_0 of the fields whose old-old level existed
    // when the old levels were stored (U from the first step, alpha from
    // the second, the phase fluxes from the third), and the DDt0Fields.
    const auto find = [&](const std::string& name) -> const io::FieldData* {
        for (const io::FieldData& d : data)
            if (d.name == name) return &d;
        return nullptr;
    };
    std::vector<io::FieldData> add;
    for (const Phase& ph : phases_) {
        if (ph.U00.has || ph.U00.writeOld)
            if (const io::FieldData* w = find(ph.U->name())) {
                add.push_back(toOldTimeFieldData(*ph.U, *w));
                add.back().patches = cellFieldData<Vec3>(*ctx_, ph.U->name() + "_0", w->dimensions,
                                                         ph.U->oldTime().toHost(), ph.U0B.toHost())
                                         .patches;
                for (std::size_t q = 0; q < add.back().patches.size() && q < w->patches.size(); ++q)
                    add.back().patches[q].type = w->patches[q].type;
            }
        if (ph.alpha00.writeOld)
            if (const io::FieldData* w = find(ph.alpha->name()))
                add.push_back(cellFieldData<scalar>(*ctx_, ph.alpha->name() + "_0", w->dimensions,
                                                    ph.alphaStep0.toHost(), ph.alpha->boundary().toHost()));
        if (ph.phi00.writeOld)
            if (const io::FieldData* w = find(ph.phi->name())) {
                fv::surfaceScalarField f0(*ctx_, ph.phi->name() + "_0");
                f0.values() = ph.phi0.clone();
                io::FieldData d0 = toFieldData(f0, w->dimensions);
                d0.name = ph.phi->name() + "_0";
                d0.extra.setText("oriented", "oriented");
                for (std::size_t q = 0; q < d0.patches.size() && q < w->patches.size(); ++q)
                    d0.patches[q].type = w->patches[q].type;
                add.push_back(std::move(d0));
            }
    }
    // ddt0(...) and ddtCorrDdt0(...): AUTO_WRITE from the step that creates
    // them (cell fields with their boundary values, the flux one oriented).
    for (const auto& [key, z] : cnVector_) {
        std::vector<Vec3> b(static_cast<std::size_t>(ctx_->nBoundaryFaces()), Vec3{});
        if (z.b.size() == ctx_->nBoundaryFaces()) b = z.b.toHost();
        add.push_back(cellFieldData<Vec3>(*ctx_, key, euler::ddt0Dimensions(key), z.c.toHost(), b));
    }
    for (const auto& [key, z] : cnScalar_) {
        fv::surfaceScalarField f(*ctx_, key);
        f.values() = z.c.clone();
        io::FieldData d = toFieldData(f, euler::ddt0Dimensions(key));
        d.name = key;
        d.extra.setText("oriented", "oriented");
        add.push_back(std::move(d));
    }
    for (io::FieldData& d : add) data.push_back(std::move(d));
}

void MultiphaseEulerSolver::readExtraRestartOldTimes() {
    if (!cn_) return;
    const std::string& t = startTimeName_;
    const long long run = time_->startTimeIndex();
    // DDt0Fields read on a restart (their first use is in the first step):
    // off-centred from the first step, advanced at every use.
    for (const Phase& ph : phases_) {
        const std::string un = ph.U->name();
        for (const std::string& key :
             {"ddt0(" + un + ")", "ddt0(" + ph.alpha->name() + "," + un + ")", "ddtCorrDdt0(" + un + ")"}) {
            if (!case_.hasField(key, t)) continue;
            std::vector<Vec3> c, b;
            readCellFieldValues<Vec3>(*ctx_, case_.readField(key, t), c, b);
            CnDdt0<Vec3>& z = cnVector_[key];
            z.c.assign(c);
            z.b.assign(b);
            z.start = -2;
            z.index = run;
        }
        const std::string pk = "ddtCorrDdt0(" + ph.phi->name() + ")";
        if (case_.hasField(pk, t)) {
            CnDdt0<scalar>& z = cnScalar_[pk];
            z.c = makeSurfaceField(*ctx_, case_.readField(pk, t)).values().clone();
            z.start = -2;
            z.index = run;
        }
    }
    // <field>_0 (readOldTimeIfPresent): the old level at the start, the
    // old-old one from the first step.
    for (Phase& ph : phases_) {
        if (case_.hasField(ph.alpha->name() + "_0", t)) {
            std::vector<scalar> c, b;
            readCellFieldValues<scalar>(*ctx_, case_.readField(ph.alpha->name() + "_0", t), c, b);
            ph.alpha00.pending.assign(c);
        }
        if (case_.hasField(ph.U->name() + "_0", t)) {
            std::vector<Vec3> c, b;
            readCellFieldValues<Vec3>(*ctx_, case_.readField(ph.U->name() + "_0", t), c, b);
            ph.U00.pending.assign(c);
            ph.U00B.pending.assign(b);
        }
        if (case_.hasField(ph.phi->name() + "_0", t))
            ph.phi00.pending = makeSurfaceField(*ctx_, case_.readField(ph.phi->name() + "_0", t)).values().clone();
    }
}

}  // namespace vela::solvers
