// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/io/notices.hpp"

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <functional>
#include <iostream>
#include <ostream>
#include <set>
#include <sstream>

#include "vela/io/case.hpp"
#include "vela/io/file_handler.hpp"
#include "vela/io/parser.hpp"
#include "vela/parallel/comm.hpp"

namespace fs = std::filesystem;

namespace vela::io {

void refuse(const std::string& code, const std::string& message) { throw UnsupportedError(code, message); }

const char* noticeKindName(NoticeKind k) {
    switch (k) {
        case NoticeKind::ignored:
            return "ignored";
        case NoticeKind::approximated:
            return "approximated";
        case NoticeKind::defaulted:
            return "defaulted";
        case NoticeKind::unread:
            return "unread";
    }
    return "?";
}

Notices& notices() {
    static thread_local Notices n;
    return n;
}

// ---- glob matching on scoped keyword paths ----------------------------------------

namespace {

std::vector<std::string> splitPath(const std::string& s) {
    std::vector<std::string> out;
    std::size_t b = 0;
    for (;;) {
        const std::size_t e = s.find('/', b);
        out.push_back(s.substr(b, e == std::string::npos ? std::string::npos : e - b));
        if (e == std::string::npos) break;
        b = e + 1;
    }
    return out;
}

// '*' within one segment.
bool segmentMatch(const char* p, const char* s) {
    if (*p == '\0') return *s == '\0';
    if (*p == '*') {
        for (const char* t = s;; ++t) {
            if (segmentMatch(p + 1, t)) return true;
            if (*t == '\0') return false;
        }
    }
    return *s != '\0' && *p == *s && segmentMatch(p + 1, s + 1);
}

bool globSegments(const std::vector<std::string>& p, std::size_t i, const std::vector<std::string>& s, std::size_t j) {
    if (i == p.size()) return j == s.size();
    if (p[i] == "**") {
        for (std::size_t k = j; k <= s.size(); ++k)
            if (globSegments(p, i + 1, s, k)) return true;
        return false;
    }
    return j < s.size() && segmentMatch(p[i].c_str(), s[j].c_str()) && globSegments(p, i + 1, s, j + 1);
}

}  // namespace

bool globMatch(const std::string& pattern, const std::string& path) {
    // Keywords may contain '/' only in exotic cases (e.g. "div(phi,U)" does
    // not); splitting on it is good enough for the rules used here.
    return globSegments(splitPath(pattern), 0, splitPath(path), 0);
}

// ---- recording --------------------------------------------------------------------

std::string Notices::relative(const std::string& file) const {
    if (caseDir_.empty() || file.empty()) return file;
    // Paths recorded by solver code ("system/fvSchemes") are already
    // relative to the case.
    if (fs::path(file).is_relative() && file.rfind(caseDir_, 0) != 0) return file;
    std::error_code ec;
    const fs::path rel = fs::relative(fs::absolute(fs::path(file), ec), fs::absolute(fs::path(caseDir_), ec), ec);
    if (ec || rel.empty() || rel.generic_string().rfind("..", 0) == 0) return file;
    return rel.generic_string();
}

void Notices::add(Notice n) {
    n.file = relative(n.file);
    if (!seen_.emplace(static_cast<int>(n.kind), n.file, n.key).second) return;
    notices_.push_back(std::move(n));
}

void Notices::ignored(const std::string& file, const std::string& key, const std::string& message) {
    add({NoticeKind::ignored, file, key, message});
}

void Notices::approximated(const std::string& file, const std::string& key, const std::string& message) {
    add({NoticeKind::approximated, file, key, message});
}

void Notices::defaulted(const std::string& file, const std::string& key, const std::string& value) {
    add({NoticeKind::defaulted, file, key, "not set, using " + value});
}

namespace {
std::string scopedKey(const Dictionary& d, const std::string& key) {
    const std::string p = d.path();
    return p.empty() ? key : p + "/" + key;
}
}  // namespace

void Notices::ignored(const Dictionary& d, const std::string& key, const std::string& message) {
    if (d.findEntry(key, false, false)) ignored(d.sourceName(), scopedKey(d, key), message);
}

void Notices::approximated(const Dictionary& d, const std::string& key, const std::string& message) {
    if (d.findEntry(key, false, false)) approximated(d.sourceName(), scopedKey(d, key), message);
}

// ---- unread keywords ------------------------------------------------------------------

namespace {
// Entries of `from` that were used mark the same entries of `to` used (a
// re-read file keeps what was read from the earlier copy: a rebuilt solver).
void carryUsed(const Dictionary& from, const Dictionary& to) {
    for (const Entry* e : from.entries()) {
        if (!e->used()) continue;
        const Entry* t = to.findEntry(e->keyword(), false, false, false);
        // Quoted (pattern) keywords such as "volIntegrate(...)" are kept as
        // patterns: find them by their text.
        if (!t)
            for (const Entry* c : to.entries())
                if (c->keyword() == e->keyword()) t = c;
        if (!t) continue;
        // A "$name;"-only entry stays so in the re-read copy.
        if (e->referencedOnly())
            t->markReferenced();
        else
            t->markUsed();
        if (e->isDict() && t->isDict()) carryUsed(e->dict(), t->dict());
    }
}
}  // namespace

void Notices::watch(const Dictionary& d, const std::string& file, std::vector<UnreadRule> rules) {
    for (auto& w : watched_) {
        if (w.file == file) {
            carryUsed(w.dict, d);
            w.earlier.push_back(w.dict);
            w.dict = d;
            w.rules = std::move(rules);
            return;
        }
    }
    watched_.push_back({file, d, std::move(rules), {}});
}

void Notices::scan(const Dictionary& d, const std::string& prefix, const Watched& w, UnreadLevel floor) {
    for (const Entry* e : d.entries()) {
        const std::string path = prefix.empty() ? e->keyword() : prefix + "/" + e->keyword();
        UnreadLevel level = floor;
        // A top-level entry that an #include brought from another file and
        // nothing read holds $variables for the file (OpenFOAM
        // Foundation tutorials: #include "caseSettings").
        const bool fromInclude =
            prefix.empty() && (e->included() || (e->isDict() && e->dict().sourceName() != d.sourceName()));
        if (fromInclude) level = std::max(level, UnreadLevel::quiet);
        for (const auto& r : w.rules) {
            if (globMatch(r.pattern, path)) {
                level = std::max(level, r.level);
                break;
            }
        }
        if (e->used()) {
            // A dictionary only merged into others by "$name;", or one an
            // #include brought whose $variables were partly read
            // (v1912 annularThermalMixer: $:innerInlet.U from
            // caseSettings): what was not read is reported at its own level.
            if (e->isDict()) scan(e->dict(), path, w, (e->referencedOnly() || fromInclude) ? level : floor);
            continue;
        }
        if (level == UnreadLevel::silent) continue;
        Notice n{NoticeKind::unread, w.file, path,
                 e->isDict() ? "this sub-dictionary was not used (misspelt, or not supported?)"
                             : "this keyword was not used (misspelt, or not supported?)",
                 level == UnreadLevel::quiet};
        add(std::move(n));
    }
}

namespace {
std::size_t editDistance(const std::string& a, const std::string& b) {
    std::vector<std::size_t> row(b.size() + 1);
    for (std::size_t j = 0; j <= b.size(); ++j) row[j] = j;
    for (std::size_t i = 1; i <= a.size(); ++i) {
        std::size_t diag = row[0];
        row[0] = i;
        for (std::size_t j = 1; j <= b.size(); ++j) {
            const std::size_t up = row[j];
            row[j] = std::min({row[j] + 1, row[j - 1] + 1, diag + (a[i - 1] == b[j - 1] ? 0 : 1)});
            diag = up;
        }
    }
    return row[b.size()];
}
std::string lowerCase(std::string x) {
    for (char& ch : x) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    return x;
}
std::string parentOf(const std::string& path) {
    const std::size_t s = path.rfind('/');
    return s == std::string::npos ? std::string() : path.substr(0, s);
}
}  // namespace

std::string closestNames(const std::string& name, const std::vector<std::string>& candidates, std::size_t max) {
    const std::string ln = lowerCase(name);
    std::vector<std::pair<std::size_t, std::string>> near;
    for (const auto& c : candidates) {
        const std::string lc = lowerCase(c);
        if (lc == ln) continue;
        if (ln.size() >= 3 && lc.find(ln) != std::string::npos)
            near.emplace_back(0, c);
        else if (const std::size_t d = editDistance(ln, lc); d <= std::max<std::size_t>(2, name.size() / 3))
            near.emplace_back(d, c);
    }
    std::stable_sort(near.begin(), near.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
    std::string out;
    for (std::size_t k = 0; k < near.size() && k < max; ++k) out += (k ? ", " : "") + near[k].second;
    return out;
}

void Notices::scanUnread() {
    for (const auto& w : watched_) {
        for (const Dictionary& e : w.earlier) carryUsed(e, w.dict);
        // The dictionary's own path is the prefix of its entries' paths
        // ("boundaryField" for field files), so rules see full paths.
        scan(w.dict, w.dict.path(), w, UnreadLevel::loud);
    }
    // A misspelt keyword usually shows up twice: unread, and its correct
    // spelling defaulted. Point from one to the other.
    for (auto& u : notices_) {
        if (u.kind != NoticeKind::unread || u.quiet || u.message.find("did you mean") != std::string::npos) continue;
        for (const auto& d : notices_) {
            if (d.kind != NoticeKind::defaulted || d.file != u.file || parentOf(d.key) != parentOf(u.key)) continue;
            const std::string a = u.key.substr(u.key.rfind('/') + 1), b = d.key.substr(d.key.rfind('/') + 1);
            if (editDistance(a, b) <= std::max<std::size_t>(1, std::min(a.size(), b.size()) / 4)) {
                u.message = "this keyword was not used; did you mean " + b + "?";
                break;
            }
        }
    }
}

// ---- output -------------------------------------------------------------------------------

std::size_t Notices::print(std::ostream& os, bool all, bool countHidden) {
    std::size_t n = 0, hiddenDefaults = 0, hiddenQuiet = 0;
    // Decomposed runs: rank 0 reports (the ranks read the same dictionaries).
    if (parallel::active() && !parallel::master()) {
        printed_ = notices_.size();
        return 0;
    }
    // Each line goes out in one write: std::cerr is unbuffered, and under
    // mpirun a line written in pieces can be split by another rank's output.
    std::ostringstream line;
    const auto emit = [&] {
        os << line.str() << std::flush;
        line.str("");
    };
    for (; printed_ < notices_.size(); ++printed_) {
        const Notice& x = notices_[printed_];
        const bool hidden = !all && (x.kind == NoticeKind::defaulted || x.quiet);
        if (hidden) {
            (x.kind == NoticeKind::defaulted ? hiddenDefaults : hiddenQuiet)++;
            continue;
        }
        line << "--> VelaCFD notice [" << noticeKindName(x.kind) << "] " << x.file << (x.file.empty() ? "" : ": ")
             << x.key << (x.key.empty() ? "" : ": ") << x.message << "\n";
        emit();
        ++n;
    }
    if (countHidden && hiddenDefaults + hiddenQuiet > 0) {
        line << "--> VelaCFD notice: " << hiddenDefaults << " defaulted keyword(s) and " << hiddenQuiet
             << " unused entr" << (hiddenQuiet == 1 ? "y" : "ies")
             << " for fields or algorithms this run does not use; list them with -notices all\n";
        emit();
    }
    return n;
}

void Notices::report(std::ostream& log) {
    log << std::flush;
    print(std::cerr, showAll_);
    // Every rank must take the same decision, or the others would wait for it.
    const long long nStrict = strict_ ? parallel::sum(static_cast<long long>(strictCount())) : 0;
    if (nStrict > 0)
        throw UnsupportedError("strict", std::to_string(nStrict) +
                                             " setting(s) are ignored or unread (see the notices above); "
                                             "-strict turns these into errors");
}

void Notices::printSummary(std::ostream& os) {
    // Notices raised later in the run (a solve repeated with another
    // solver, say) would otherwise only be counted.
    if (printed_ < notices_.size()) {
        os << std::flush;
        print(std::cerr, showAll_, false);
    }
    std::size_t c[4] = {0, 0, 0, 0};
    for (const auto& x : notices_)
        if (!x.quiet) ++c[static_cast<int>(x.kind)];
    if (c[0] + c[1] + c[3] == 0) return;
    os << "Notices: " << c[0] << " ignored, " << c[1] << " approximated, " << c[3] << " unread (listed above)\n";
}

std::size_t Notices::strictCount() const {
    std::size_t n = 0;
    for (const auto& x : notices_)
        if (x.kind == NoticeKind::ignored || (x.kind == NoticeKind::unread && !x.quiet)) ++n;
    return n;
}

void Notices::clear() {
    notices_.clear();
    seen_.clear();
    watched_.clear();
    printed_ = 0;
}

// ---- case-level checks --------------------------------------------------------------------

namespace {

bool active(const Dictionary& d) {
    bool a = true;
    d.readIfPresent("active", a);
    return a;
}

// Active source/constraint entries in an fvOptions-style file.
std::vector<std::string> activeEntries(const std::string& file, const ParseOptions& po) {
    std::vector<std::string> names;
    const Dictionary d = readDictionary(file, po);
    for (const Entry* e : d.entries()) {
        e->markUsed();
        if (e->isDict()) {
            if (active(e->dict())) names.push_back(e->keyword());
        } else if (e->keyword() != "FoamFile") {
            names.push_back(e->keyword());
        }
    }
    return names;
}

std::string join(const std::vector<std::string>& v) {
    std::string s;
    for (const auto& x : v) s += (s.empty() ? "" : ", ") + x;
    return s;
}

}  // namespace

bool knownLibraries(const Entry& e) {
    bool allKnown = true;
    for (const Token& t : e.stream()) {
        if (t.type == Token::Type::Punctuation) continue;
        std::string lib = t.text;
        if (lib.rfind("lib", 0) == 0) lib = lib.substr(3);
        if (lib.size() > 3 && lib.compare(lib.size() - 3, 3, ".so") == 0) lib.resize(lib.size() - 3);
        // Libraries whose models VelaCFD selects by type (and refuses by
        // name where it lacks one): function objects, overset, mesh
        // motion and rigid bodies, snappyHexMesh (zeroFixedValue point
        // conditions), thermal baffles, liquid properties, and the
        // core, turbulence, atmospheric and fvOptions libraries.
        static const std::set<std::string> known = {"fieldFunctionObjects",
                                                    "fusedFiniteVolume",  // v2412 fusedGauss = Gauss
                                                    "fusedTurbulenceModels",  // v2606 fused kEpsilon/kOmegaSST
                                                    "solverFunctionObjects",
                                                    "initialisationFunctionObjects",
                                                    "sampling",
                                                    "forces",
                                                    "utilityFunctionObjects",
                                                    "lagrangianFunctionObjects",
                                                    "reactingEulerFoamFunctionObjects",
                                                    "randomProcessesFunctionObjects",
                                                    "sixDoFRigidBodyState",
                                                    "overset",
                                                    "fvMotionSolvers",
                                                    "lumpedPointMotion",
                                                    "meshTools",
                                                    "rigidBodyDynamics",
                                                    "rigidBodyMeshMotion",
                                                    "sixDoFRigidBodyMotion",
                                                    "snappyHexMesh",
                                                    "interfaceTrackingFvMesh",  // dynamicMeshDict refuses by type
                                                    "thermalBaffleModels",
                                                    "semiPermeableBaffle",
                                                    "specieTransfer",  // OpenFOAM 13 membrane conditions
                                                    "liquidPropertiesFvPatchFields",
                                                    "atmosphericModels",
                                                    "incompressibleTurbulenceModels",
                                                    "compressibleTurbulenceModels",
                                                    "turbulenceModels",
                                                    "turbulenceModelSchemes",
                                                    "OpenFOAM",
                                                    "finiteVolume",
                                                    "fvOptions",
                                                    "laserDTRM",  // laserDTRM reflection needs both
                                                    "IncompressibleMultiphaseSystems"};
        if (known.count(lib) == 0) allKnown = false;
    }
    return allKnown;
}

void checkCaseSupport(const std::string& caseDir, const Dictionary& control, bool movingMesh, bool refiningMesh,
                      bool interfaceTracking, bool /*meshToMesh: the solver refuses swaps itself*/, bool staticSolver) {
    ParseOptions po;
    po.caseDir = caseDir;
    const fs::path c(caseDir);

    // fvOptions and MRFProperties are read by the solvers. The OpenFOAM.org
    // (v9+) fvModels/fvConstraints files use other type names and keywords.
    // A Foundation case's are translated where an fvOptions equivalent exists
    // (foundationFvOptions); the others are refused.
    if (foundationDialect() || foundationLegacy()) {
        const FoundationOptions fo = foundationFvOptions(caseDir);
        // `bound` on p: compressibleVoF bounds p after each pressure solve.
        const bool vof = control.getOrDefault<std::string>("solver", "") == "compressibleVoF";
        for (const auto& [field, min] : fo.bounds)
            if (!vof || field != "p")
                refuse("fvConstraints", fo.source + ": bound of " + field +
                                            " is supported only on p with the compressibleVoF solver");
        for (std::size_t i = 0; i < fo.vofCavitation.size(); ++i) {
            // compressible::VoFCavitation is compressibleVoF's, VoFCavitation
            // incompressibleVoF's (OpenFOAM 13 has no other).
            const std::string& t = fo.vofCavitationTypes[i];
            const std::string want = t == "VoFCavitation" ? "incompressibleVoF" : "compressibleVoF";
            if (control.getOrDefault<std::string>("solver", "") != want)
                refuse("fvModels", fo.source + ": " + fo.vofCavitation[i].first + " (" + t +
                                       ") is supported only with the " + want + " solver");
        }
        if (!fo.bXiIgnition.empty() && control.getOrDefault<std::string>("solver", "") != "XiFluid")
            refuse("fvModels", fo.source + ": " + fo.bXiIgnition.front().first +
                                   " (b-Xi ignition) is supported only with the XiFluid solver");
        if (!fo.bXiKernelCorr.empty() &&
            (control.getOrDefault<std::string>("solver", "") != "XiFluid" || foundationVersion() < 14))
            refuse("fvModels", fo.source + ": " + fo.bXiKernelCorr.front().first +
                                   " (bXiKernelCorr) is supported only with OpenFOAM 14's XiFluid");
        for (const auto& [name, phase] : fo.phaseViscousHeating)
            if (control.getOrDefault<std::string>("solver", "") != "XiFluid" || foundationVersion() < 14 ||
                (phase != "u" && phase != "b"))
                refuse("fvModels", fo.source + ": " + name + " (viscousHeating of phase " + phase +
                                       ") is supported only with OpenFOAM 14's XiFluid (phases u and b)");
        if (!fo.parcelClouds.empty() && control.getOrDefault<std::string>("solver", "") != "fluid")
            refuse("fvModels", fo.source + ": " + fo.parcelClouds.front() +
                                   " (parcelCloud) is supported only with the fluid solver");
        if (!fo.untranslated.empty())
            refuse("fvModels", fo.source + " define(s) " + join(fo.untranslated) +
                                   ", which VelaCFD cannot translate to fvOptions; running without them would give "
                                   "a different answer");
    }
    for (const char* f : {"constant/fvModels", "system/fvModels", "constant/fvConstraints", "system/fvConstraints"}) {
        if (foundationDialect() || foundationLegacy()) break;
        const fs::path p = c / f;
        if (!fs::exists(p)) continue;
        const auto names = activeEntries(p.string(), po);
        if (!names.empty()) {
            refuse("fvModels", std::string(f) + " defines " + join(names) +
                                   "; OpenFOAM.org fvModels/fvConstraints files are not supported (VelaCFD reads "
                                   "the OpenFOAM.com form, constant/fvOptions), and running without them would give "
                                   "a different answer");
        }
    }

    // Solvers that v1912 builds on a static mesh (createMesh.H) never read
    // dynamicMeshDict: PDRFoam (the file is for PDRFoamAutoRefine), the
    // SIMPLE solvers, potentialFoam, icoFoam and pisoFoam (a case such as
    // lumpedPointMotion/building keeps the file for its later transient run),
    // DPMFoam and MPPICFoam (v2412's MPPICDyMFoam/column runs MPPICFoam).
    // adjointOptimisationFoam too: its shape optimisations read the file's
    // morphing boxes themselves, and v2412's 3DBox reEval cases keep a
    // dynamicRefineFvMesh dictionary that nothing reads.
    std::string application;
    control.readIfPresent("application", application);
    static const std::set<std::string> staticMeshApps{"PDRFoam",
                                                      "simpleFoam",
                                                      "porousSimpleFoam",
                                                      "SRFSimpleFoam",
                                                      "rhoSimpleFoam",
                                                      "rhoPorousSimpleFoam",
                                                      "buoyantSimpleFoam",
                                                      "potentialFoam",
                                                      "icoFoam",
                                                      "pisoFoam",
                                                      "DPMFoam",
                                                      "MPPICFoam",
                                                      "adjointOptimisationFoam"};
    // (staticSolver: a solver that never moves the mesh, as OpenFOAM 13's
    // potentialFoam, which reads the dynamicMeshDict but does not update.)
    const bool staticApp = staticSolver || staticMeshApps.count(application) > 0;
    if (const fs::path p = c / "constant" / "dynamicMeshDict"; fs::exists(p) && !staticApp) {
        const Dictionary d = readDynamicMeshDict(p.string(), po);
        std::string type = "staticFvMesh";
        d.readIfPresent("dynamicFvMesh", type);
        // OpenFOAM.org 10+: "mover", "topoChanger", "distributor". A
        // distributor alone only rebalances a decomposed run's processors
        // (the mesh and the solution are the same); a serial run has
        // nothing to balance.
        // A refiner kept with a motion (readDynamicMeshDict) is read by
        // solvers that both move and refine meshes.
        // The meshToMesh topology changer: the solver refuses it where it
        // does not swap meshes.
        std::string topoType;
        if (const Dictionary* topo = d.findDict("topoChanger")) topo->readIfPresent("type", topoType);
        const bool movingRefiner = d.found("topoChanger") && type == "dynamicMotionSolverFvMesh" && movingMesh &&
                                   (refiningMesh || topoType == "meshToMesh");
        const bool orgMotion = d.found("mover") || (d.found("topoChanger") && !movingRefiner);
        if (!orgMotion && d.found("distributor")) {
            if (const Entry* e = d.findEntry("distributor")) e->markUsed();
            if (parallel::nRanks() > 1)
                notices().ignored("constant/dynamicMeshDict", "distributor",
                                  "load balancing between processors is not done (the mesh does not change)");
        }
        const bool motionType = type == "dynamicMotionSolverFvMesh" || type == "dynamicMultiMotionSolverFvMesh" ||
                                type == "dynamicOversetFvMesh" || type == "dynamicMotionSolverTopoFvMesh" ||
                                type == "dynamicMotionSolverFvMeshAMI";
        const bool supported = (movingMesh && motionType) || (movingMesh && type == "staticOversetFvMesh") ||
                               (refiningMesh && type == "dynamicRefineFvMesh") ||
                               (interfaceTracking && type == "interfaceTrackingFvMesh");
        if (orgMotion || (type != "staticFvMesh" && !supported))
            refuse(
                "dynamicMesh",
                "constant/dynamicMeshDict selects a moving or changing mesh (" +
                    (orgMotion ? std::string("mover/topoChanger") : type) + "); " +
                    (type == "dynamicRefineFvMesh" ? std::string("only pimpleFoam, rhoPimpleFoam, interFoam (and OpenFOAM 13/14 compressibleVoF, fluid and multiphaseEuler) refine meshes so far")
                     : movingMesh || !motionType   ? std::string("this kind of dynamic mesh is not supported yet")
                                                 : std::string("only pimpleFoam, interFoam, rhoPimpleFoam, XiDyMFoam, "
                                                               "sonicDyMFoam and rhoCentralDyMFoam move meshes so "
                                                               "far")));
    }

    const bool hasProcessors = fs::exists(c / "processor0");
    if (parallel::active()) {
        // Decomposed run: one rank per processor directory.
        // (processor<N>, collated processors<n>[_a-b], or each rank's own
        // directory under its -roots root.)
        int nProc = fileHandler::nProcessors(c.string());
        if (!fileHandler::settings().roots.empty() || fileHandler::staging()) {
            const bool missing = !fs::is_directory(fileHandler::processorDir(c.string(), parallel::myRank()));
            nProc = parallel::any(missing) ? 0 : parallel::nRanks();
        }
        if (nProc == 0)
            refuse("parallel",
                   "-parallel was given but the case has no processor* directories; run decomposePar first");
        // More processor directories than ranks: OpenFOAM runs on the
        // first ones when decomposeParDict asks for that many (a case
        // redistributed to fewer processors keeps empty ones).
        if (nProc > parallel::nRanks() && fileHandler::settings().roots.empty()) {
            int dictN = 0;
            try {
                const fs::path d = c / "system" / "decomposeParDict";
                if (fs::exists(d)) dictN = readDictionary(d.string()).get<int>("numberOfSubdomains");
            } catch (const std::exception&) {
                dictN = 0;
            }
            if (dictN == parallel::nRanks()) nProc = dictN;
        }
        if (nProc != parallel::nRanks())
            refuse("parallel", "the case is decomposed into " + std::to_string(nProc) + " processor directories but " +
                                   std::to_string(parallel::nRanks()) +
                                   " processes were started; run with mpirun -np " + std::to_string(nProc));
    } else if (hasProcessors) {
        const bool hasMesh =
            fs::exists(c / "constant" / "polyMesh" / "faces") || fs::exists(c / "constant" / "polyMesh" / "faces.gz");
        if (!hasMesh)
            refuse("decomposedCase",
                   "the case exists only in decomposed form (processor* directories); run it with "
                   "mpirun -np <n> vela -parallel, or reconstructPar -constant first to run on one GPU");
        notices().ignored((c / "processor0").string(), "processor*",
                          "decomposed data is not read without -parallel; the case runs on the reconstructed mesh on "
                          "one GPU");
    }

    // Function objects are read (and unknown types reported) by
    // functionObjects::FunctionObjectList when the time loop starts.
    // libs: nothing to load. Libraries whose models VelaCFD implements
    // itself (and refuses by name where it does not) are accepted quietly
    // (function objects are checked by type).
    if (const Entry* e = control.findEntry("libs", false, false)) {
        if (knownLibraries(*e))
            e->markUsed();
        else
            notices().ignored(control, "libs",
                              "OpenFOAM libraries cannot be loaded; VelaCFD has its own implementations");
    }
}

}  // namespace vela::io
