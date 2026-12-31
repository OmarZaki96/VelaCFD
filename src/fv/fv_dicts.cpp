// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/core/env.hpp"
#include "vela/fv/fv_dicts.hpp"

#include <cctype>
#include <cstdlib>
#include <stdexcept>

#include "vela/core/case_local.hpp"
#include "vela/fv/function1.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/token.hpp"

namespace vela::fv {

std::string FvSchemes::entry(const std::string& section, const std::string& term) const {
    std::string e = io::toString(io::schemeFor(*dict_, section, term));
    // OpenFOAM 14's cubic names the gradient of its correction ("cubic
    // grad(D)"); v1912's and OpenFOAM 13's always use Gauss linear, which is
    // what VelaCFD has. Accepted when the named gradient is Gauss linear.
    if (io::foundationDialect()) {
        const std::size_t at = e.find(" cubic ");
        if (at != std::string::npos) {
            const std::size_t from = at + 7;
            std::size_t to = e.find(' ', from);
            if (to == std::string::npos) to = e.size();
            const std::string gradName = e.substr(from, to - from);
            const bool number = !gradName.empty() && (std::isdigit(static_cast<unsigned char>(gradName[0])) ||
                                                      gradName[0] == '.' || gradName[0] == '-');
            if (!number) {
                if (gradName == term && section == "gradSchemes")
                    throw std::runtime_error("fvSchemes: gradSchemes/" + term + ": cubic names its own gradient");
                const std::string g = entry("gradSchemes", gradName);
                if (g != "Gauss linear")
                    io::refuse(section, term + " " + e + ": the cubic correction from gradient " + gradName + " (" + g +
                                            ") is not supported (Gauss linear is)");
                e.erase(at + 6, to - (at + 6));
            }
        }
    }
    return e;
}

namespace {
// A scheme that cannot be read: say which entry of which file it is.
template <class F>
auto inEntry(const io::Dictionary& d, const std::string& section, const std::string& term, F&& f) {
    try {
        return f();
    } catch (const io::UnsupportedError&) {
        throw;
    } catch (const std::runtime_error& e) {
        const std::string what = e.what();
        if (what.find("fvSchemes") != std::string::npos) throw;
        throw std::runtime_error(d.sourceName() + ": " + section + "/" + term + ": " + what);
    }
}
}  // namespace

GradScheme FvSchemes::grad(const std::string& term) const {
    return inEntry(*dict_, "gradSchemes", term, [&] { return parseGradScheme(entry("gradSchemes", term)); });
}
DivScheme FvSchemes::div(const std::string& term) const {
    DivScheme s = inEntry(*dict_, "divSchemes", term, [&] { return parseDivScheme(entry("divSchemes", term)); });
    // v2412 DEShybrid reads its optional nutLim with readScalarOrDefault,
    // which takes the token's scalar value: a whole number written without
    // a decimal point (a label token, e.g. `10`) gives 0, which turns the
    // GAM limiter off. The entry text cannot tell `10` from `10.0`, so look
    // at the token: nutLim is the entry's last number.
    if (s.interp.des && s.interp.des->nutLimGiven) {
        const io::TokenList tl = io::schemeFor(*dict_, "divSchemes", term);  // a copy: gcc -Wdangling-reference
        for (auto it = tl.rbegin(); it != tl.rend(); ++it) {
            if (it->type == io::Token::Type::Label) {
                auto d = std::make_shared<DesHybridScheme>(*s.interp.des);
                d->nutLim = 0;
                s.interp.des = d;
                break;
            }
            if (it->type == io::Token::Type::Scalar) break;
        }
    }
    return s;
}
LaplacianScheme FvSchemes::laplacian(const std::string& term) const {
    return inEntry(*dict_, "laplacianSchemes", term,
                   [&] { return parseLaplacianScheme(entry("laplacianSchemes", term)); });
}
LaplacianScheme FvSchemes::viscousLaplacian(const std::string& gamma, const std::string& U) const {
    // OpenFOAM 13 and 14 interpolate the viscosity themselves
    // (linearViscousStress) and pass the face field on: the scheme is looked
    // up under the interpolated field's name, and the interpolation it names
    // is not used.
    if (!io::foundationDialect()) return laplacian("laplacian(" + gamma + "," + U + ")");
    LaplacianScheme s = laplacian("laplacian(interpolate(" + gamma + ")," + U + ")");
    s.harmonic = false;
    return s;
}
SnGradScheme FvSchemes::snGrad(const std::string& term) const {
    // OpenFOAM 13 fvSchemes: no snGradSchemes reads as { default corrected; }.
    if (io::foundationDialect() && !dict_->findDict("snGradSchemes")) return parseSnGradScheme("corrected");
    return inEntry(*dict_, "snGradSchemes", term, [&] { return parseSnGradScheme(entry("snGradSchemes", term)); });
}
DdtScheme FvSchemes::ddt(const std::string& term) const {
    const std::string e = entry("ddtSchemes", term);
    DdtScheme d = inEntry(*dict_, "ddtSchemes", term, [&] { return parseDdtScheme(e); });
    if (!d.ocCoeffDict.empty()) {
        if (!time_)
            io::refuse("ddtSchemes",
                       "CrankNicolson with a time-varying ocCoeff (Function1) is not supported by this "
                       "solver; give the off-centring coefficient as a number (" +
                           e + ")");
        const io::Dictionary od = io::parseDictionary(d.ocCoeffDict, "fvSchemes/ddtSchemes/" + term);
        d.psi = static_cast<scalar>(Function1<scalar>::New("ocCoeff", od)->value(time_()));
        if (d.psi < 0 || d.psi > 1)
            throw std::runtime_error("fvSchemes: ddtSchemes/" + term +
                                     ": CrankNicolson ocCoeff = " + std::to_string(d.psi) + " should be >= 0 and <= 1");
    }
    return d;
}

linalg::SolverControls solverControls(const io::Dictionary& d) {
    linalg::SolverControls c;
    c.solver = d.get<std::string>("solver");
    c.noticeFile = d.sourceName();
    c.noticeKey = d.path();
    // v2412 parProfiling: a wrapper that times the MPI calls of its
    // baseSolver (reported by the parProfiling function object).
    if (c.solver == "parProfiling") {
        if (!d.found("baseSolver")) io::refuse("fvSolution", d.path() + ": solver parProfiling without a baseSolver");
        c.solver = d.get<std::string>("baseSolver");
        io::notices().approximated(d, "solver", "parProfiling runs its baseSolver " + c.solver + " without MPI timing");
    }
    c.dictSolver = c.solver;
    // OpenFOAM's default preconditioner depends on the solver; "none" is
    // what an absent entry means for the Krylov solvers.
    c.preconditioner = "none";
    if (const io::Entry* e = d.findEntry("preconditioner")) {
        if (e->isDict()) {
            c.preconditioner = e->dict().get<std::string>("preconditioner");
            e->dict().findEntry("coupled");  // distributedDIC/DILU option
        } else {
            c.preconditioner = d.get<std::string>("preconditioner");
        }
    }
    // v2412 distributedDIC/DILU: DIC/DILU that also eliminate across
    // processor (and cyclicAMI) faces, processor colour by colour. VelaCFD
    // factorises within each processor, as DIC/DILU: same answer at the
    // tolerances, other iteration counts in decomposed runs.
    if (c.preconditioner == "distributedDIC" || c.preconditioner == "distributedDILU") {
        const std::string base = c.preconditioner.substr(11);
        io::notices().approximated(d, "preconditioner",
                                   c.preconditioner + " runs as " + base +
                                       " (factorised within each processor; iteration counts of decomposed runs "
                                       "differ from OpenFOAM's)");
        c.distributedPreconditioner = c.preconditioner;
        c.preconditioner = base;
    }
    c.dictPreconditioner = c.preconditioner;
    std::string type = "segregated";
    d.readIfPresent("type", type);
    if (type == "coupled") {
        // OpenFOAM's coupled solvers read vector tolerances.
        c.coupled = true;
        if (c.solver != "PBiCCCG") {
            io::refuse("fvSolution", d.path() + ": solver " + c.solver + " with type coupled (PBiCCCG is supported)");
        }
        if (c.preconditioner != "DILU" && c.preconditioner != "diagonal" && c.preconditioner != "none") {
            io::refuse("fvSolution", d.path() + ": preconditioner " + c.preconditioner +
                                         " of a coupled solver (DILU, diagonal and none are supported)");
        }
        Vec3 tol{1e-6, 1e-6, 1e-6}, rel{0, 0, 0};
        d.readIfPresent("tolerance", tol);
        d.readIfPresent("relTol", rel);
        const scalar t3[3] = {tol.x, tol.y, tol.z}, r3[3] = {rel.x, rel.y, rel.z};
        for (int k = 0; k < 3; ++k) {
            c.cmptTolerance[k] = t3[k];
            c.cmptRelTol[k] = r3[k];
        }
    } else if (type == "segregated") {
        d.readIfPresent("tolerance", c.tolerance);
        d.readIfPresent("relTol", c.relTol);
    } else {
        io::refuse("fvSolution", d.path() + ": solver type " + type + " (segregated and coupled are supported)");
    }
    d.readIfPresent("maxIter", c.maxIter);
    d.readIfPresent("minIter", c.minIter);
    c.halfStepCountsIteration = io::foundationDialect();
    // v2412 residual normalisation: default and L1_scaled are OpenFOAM's
    // usual normFactor (the only one v1912 has); none divides by 1.
    if (d.found("norm")) {
        const std::string norm = d.get<std::string>("norm");
        if (norm == "none")
            c.noNorm = true;
        else if (norm != "default" && norm != "L1_scaled")
            io::refuse("fvSolution", d.path() + ": norm " + norm + " is not supported (default, L1_scaled, none)");
    }
    d.readIfPresent("nSweeps", c.nSweeps);
    // GAMG settings sit at the top level for "solver GAMG", and inside the
    // preconditioner sub-dictionary for "preconditioner { preconditioner GAMG; ... }".
    auto readGAMG = [&c](const io::Dictionary& g) {
        g.readIfPresent("smoother", c.smoother);
        g.readIfPresent("nCellsInCoarsestLevel", c.nCellsInCoarsestLevel);
        // OpenFOAM 14's name for it (nCellsInCoarsestLevel is still read).
        g.readIfPresent("minCellsPerProcessor", c.nCellsInCoarsestLevel);
        g.readIfPresent("nPreSweeps", c.nPreSweeps);
        g.readIfPresent("nPostSweeps", c.nPostSweeps);
        g.readIfPresent("nFinestSweeps", c.nFinestSweeps);
        g.readIfPresent("preSweepsLevelMultiplier", c.preSweepsLevelMultiplier);
        g.readIfPresent("maxPreSweeps", c.maxPreSweeps);
        g.readIfPresent("postSweepsLevelMultiplier", c.postSweepsLevelMultiplier);
        g.readIfPresent("maxPostSweeps", c.maxPostSweeps);
        g.readIfPresent("scaleCorrection", c.scaleCorrection);
        g.readIfPresent("directSolveCoarsest", c.directSolveCoarsest);
        g.readIfPresent("maxLevels", c.maxLevels);
        g.readIfPresent("agglomerator", c.agglomerator);
        g.readIfPresent("faceAreaWeights", c.faceAreaWeights);
        if (c.faceAreaWeights != "directional" && c.faceAreaWeights != "magnitude")
            throw std::runtime_error(g.path() + ": faceAreaWeights " + c.faceAreaWeights + " (directional or magnitude)");
        g.readIfPresent("mixedPrecision", c.mixedPrecision);
        g.readIfPresent("nVcycles", c.nVcycles);
    };
    readGAMG(d);
    const io::Entry* pe = d.findEntry("preconditioner");
    const io::Dictionary* pd = pe && pe->isDict() ? &pe->dict() : nullptr;
    if (pd) readGAMG(*pd);
    // A GAMG preconditioner's own tolerance, relTol, maxIter and minIter:
    // OpenFOAM reads them (lduMatrix::solver controls) but always runs
    // nVcycles V-cycles, so they change nothing, here either.
    if (pd && c.preconditioner == "GAMG")
        for (const char* k : {"tolerance", "relTol", "maxIter", "minIter"}) pd->findEntry(k);
    if (c.faceAreaWeights != "directional" && c.faceAreaWeights != "magnitude") {
        throw std::runtime_error(d.path() + ": faceAreaWeights " + c.faceAreaWeights + " (directional or magnitude)");
    }
    if (c.nVcycles < 1) throw std::runtime_error(d.path() + ": nVcycles must be at least 1");
    // VELA_GAMG_FACE_WEIGHTS and VELA_KRYLOV_ACCELERATION fill in what the
    // case leaves out; an entry in the case wins (with a notice if they differ).
    if (const auto w = env::choice("VELA_GAMG_FACE_WEIGHTS", {"directional", "magnitude"})) {
        const bool inCase = d.found("faceAreaWeights") || (pd && pd->found("faceAreaWeights"));
        if (!inCase)
            c.faceAreaWeights = *w;
        else if (*w != c.faceAreaWeights)
            io::notices().add({io::NoticeKind::ignored, d.sourceName(), d.path() + "/faceAreaWeights",
                               "VELA_GAMG_FACE_WEIGHTS=" + *w + " not applied: the case sets faceAreaWeights " +
                                   c.faceAreaWeights,
                               false});
    }
    const bool krylovInCase = d.found("krylovAcceleration");
    d.readIfPresent("krylovAcceleration", c.krylovAcceleration);
    if (const auto f = env::flag("VELA_KRYLOV_ACCELERATION")) {
        if (!krylovInCase)
            c.krylovAcceleration = *f;
        else if (*f != c.krylovAcceleration)
            io::notices().add({io::NoticeKind::ignored, d.sourceName(), d.path() + "/krylovAcceleration",
                               std::string("VELA_KRYLOV_ACCELERATION=") + (*f ? "1" : "0") +
                                   " not applied: the case sets krylovAcceleration " +
                                   (c.krylovAcceleration ? "yes" : "no"),
                               false});
    }
    // With krylovAcceleration, one V-cycle per PCG iteration unless nVcycles
    // is given: the extra cycle costs more than the iterations it saves.
    if (c.krylovAcceleration && c.solver == "GAMG" && !d.found("nVcycles")) c.nVcycles = 1;
    // ... and one sweep per side on every level unless sweeps are set: on
    // pitzDaily r3 (A100) 1.34x the PCG iterations at 0.47x the time each.
    c.krylovSingleSweeps = c.krylovAcceleration && c.solver == "GAMG" && !d.found("nFinestSweeps") &&
                           !d.found("nPostSweeps") && !d.found("maxPostSweeps");
    // VelaCFD extension (opt-in, VELA_PCG_GAMG=1): PCG entries run with a
    // GAMG preconditioner (one V-cycle unless nVcycles is set) instead of
    // their own, which converges in far fewer iterations on large pressure
    // systems. Same tolerances, different iteration path.
    std::string selection = linalg::kDefaultSolverSelection;
    if (const char* env = std::getenv("VELA_SOLVER_SELECTION"); env && *env) selection = env;
    d.readIfPresent("solverSelection", selection);
    if (selection != "exact" && selection != "auto")
        throw std::runtime_error(d.path() + ": solverSelection " + selection + " (exact or auto)");
    const bool pcgFamily = c.solver == "PCG" || c.solver == "PPCG" || c.solver == "PPCR";
    std::string swappedFrom;
    if (env::flag("VELA_PCG_GAMG", false) && pcgFamily && c.preconditioner != "GAMG") {
        swappedFrom = c.preconditioner;
        c.preconditioner = "GAMG";
        if (!d.found("nVcycles") && !(pd && pd->found("nVcycles"))) c.nVcycles = 1;
        // Small systems keep their own preconditioner: there a V-cycle costs
        // more than the iterations it saves.
        c.smallMeshPreconditioner = swappedFrom;
        c.gamgMinCells = 20000;
        c.gamgMinCells = static_cast<label>(env::integer("VELA_PCG_GAMG_MIN_CELLS", c.gamgMinCells, 0));
    }
    // solverSelection auto: the same swap from kAutoPcgGamgMinCells cells
    // (VELA_AUTO_PCG_GAMG_MIN_CELLS, 0: never; VELA_PCG_GAMG set to any
    // value decides instead). The notice comes when a system is large
    // enough to use it.
    if (selection == "auto" && swappedFrom.empty() && !env::flag("VELA_PCG_GAMG").has_value() && pcgFamily &&
        c.preconditioner != "GAMG") {
        const label minCells =
            static_cast<label>(env::integer("VELA_AUTO_PCG_GAMG_MIN_CELLS", linalg::kAutoPcgGamgMinCells, 0));
        if (minCells > 0) {
            c.smallMeshPreconditioner = c.preconditioner;
            c.preconditioner = "GAMG";
            if (!d.found("nVcycles") && !(pd && pd->found("nVcycles"))) c.nVcycles = 1;
            c.gamgMinCells = minCells;
            c.autoPcgGamg = true;
            c.autoNoticeFile = d.sourceName();
            c.autoNoticeKey = d.path().empty() ? "preconditioner" : d.path() + "/preconditioner";
        }
    }

    // solverSelection auto: the fast GAMG variants on large systems
    // (linalg::autoSelectedControls), for what the entry leaves unset.
    if (selection == "auto" && c.solver == "GAMG") {
        const auto envLabel = [](const char* name, label def) {
            return static_cast<label>(env::integer(name, def, 0));
        };
        const bool envKrylov = env::flag("VELA_KRYLOV_ACCELERATION").has_value();
        const auto envWeights = env::choice("VELA_GAMG_FACE_WEIGHTS", {"directional", "magnitude"});
        if (!d.found("krylovAcceleration") && !envKrylov) {
            c.autoKrylovMinCells = envLabel("VELA_AUTO_KRYLOV_MIN_CELLS", linalg::kAutoKrylovMinCells);
            c.autoKrylovOneVcycle = !d.found("nVcycles");
            c.autoKrylovSingleSweeps =
                !d.found("nFinestSweeps") && !d.found("nPostSweeps") && !d.found("maxPostSweeps");
        }
        if (!d.found("faceAreaWeights") && !envWeights && c.agglomerator == "faceAreaPair")
            c.autoWeightsMinCells = envLabel("VELA_AUTO_WEIGHTS_MIN_CELLS", linalg::kAutoWeightsMinCells);
        c.autoNoticeFile = d.sourceName();
        c.autoNoticeKey = d.path().empty() ? "solver" : d.path() + "/solver";
    }

    // Settings VelaCFD reads but applies differently (vela/io/notices.hpp).
    auto& n = io::notices();
    if (c.solver == "PPCG" || c.solver == "PPCR")
        n.approximated(d, "solver", c.solver + " runs as PCG (same answer, different iteration path)");
    if (c.preconditioner == "FDIC")
        n.approximated(d, "preconditioner", "FDIC runs as DIC (same answer, different iteration path)");
    if (!swappedFrom.empty()) {
        n.approximated(d, "preconditioner",
                       "preconditioner " + swappedFrom + " runs as GAMG on systems of at least " +
                           std::to_string(c.gamgMinCells) +
                           " cells (VELA_PCG_GAMG; same tolerances, different iteration path)");
    }
    const bool gamg = c.solver == "GAMG" || c.preconditioner == "GAMG";
    if (c.solver == "GAMG" && c.krylovAcceleration) {
        n.approximated(d, "solver",
                       "GAMG runs as PCG preconditioned by GAMG on symmetric matrices (krylovAcceleration; same "
                       "tolerances, different iteration path)");
    }
    if (gamg) {
        if (c.agglomerator != "faceAreaPair" && c.agglomerator != "algebraicPair") {
            n.approximated(d, "agglomerator",
                           "agglomerator " + c.agglomerator + " runs as faceAreaPair (see docs/numerics.md)");
            c.agglomerator = "faceAreaPair";
        }
        for (const io::Dictionary* g : {&d, pd}) {
            if (!g) continue;
            if (g->found("mergeLevels") && g->get<label>("mergeLevels") != 1)
                n.ignored(*g, "mergeLevels", "only one agglomeration pass per level is used (mergeLevels 1)");
            g->findEntry("cacheAgglomeration");  // agglomeration is always cached
            // v2412: how often a moving mesh re-agglomerates (-1 never);
            // only the iteration path depends on the agglomeration.
            g->findEntry("updateInterval");
        }
    }
    if (c.solver == "smoothSolver" || gamg) {
        // OpenFOAM's smoothers; an unknown name stops OpenFOAM.
        static const char* const known[] = {
            "GaussSeidel", "symGaussSeidel", "nonBlockingGaussSeidel", "DIC",    "DILU",
            "FDIC",        "DICGaussSeidel", "DILUGaussSeidel",        "Jacobi", "diagonal"};
        bool ok = c.smoother.empty() && !gamg;
        for (const char* k : known) ok = ok || c.smoother == k;
        if (!ok)
            throw std::runtime_error(d.path() + "/smoother: unknown smoother '" + c.smoother +
                                     "' (GaussSeidel, symGaussSeidel, nonBlockingGaussSeidel, DIC, DILU, FDIC, "
                                     "DICGaussSeidel, DILUGaussSeidel)");
        c.dictSmoother = c.smoother;
        // smoothSolver: the incomplete-factorisation smoothers do not match
        // OpenFOAM sweep for sweep, so a loose tolerance or relTol stops at
        // a different point (the converged answer is the same).
        if (c.solver == "smoothSolver" && (c.smoother == "DIC" || c.smoother == "DILU" || c.smoother == "FDIC" ||
                                           c.smoother == "DICGaussSeidel" || c.smoother == "DILUGaussSeidel"))
            n.approximated(d, "smoother",
                           "smoothSolver smoother " + c.smoother +
                               " runs as Gauss-Seidel sweeps: with relTol or a loose tolerance the solution stops at "
                               "a different point than OpenFOAM's (use GaussSeidel or symGaussSeidel to match)");
    }
    if (c.smoother == "DICGaussSeidel" || c.smoother == "GaussSeidel" || c.smoother == "symGaussSeidel" ||
        c.smoother == "DIC" || c.smoother == "DILU" || c.preconditioner == "DIC" || c.preconditioner == "DILU") {
        // Not a deviation in the result, only in iteration counts; listed
        // with -notices all.
        io::notices().add({io::NoticeKind::approximated, d.sourceName(), d.path(),
                           "Gauss-Seidel, DIC and DILU run as parallel (multicolour) versions, so iteration counts may "
                           "differ from OpenFOAM; the GAMG smoothers DIC and DICGaussSeidel run as Gauss-Seidel on "
                           "GPUs (VELA_GAMG_DIC=1: DIC over blocks of 1024 cells, as on the CPU backend)",
                           true});
    }
    return c;
}

namespace {
CaseLocal<double> relaxationTimeValue(0);  // per case (vela ensemble)
double& relaxationTime() { return relaxationTimeValue.get(); }
CaseLocal<bool> foundationSteadyRelaxation(false);  // per case (vela ensemble)
double relaxFactorOf(const io::Dictionary& fvSolution, const std::string& kind, const std::string& name, bool final);
}  // namespace

void setRelaxationTime(double t) { relaxationTime() = t; }
void setFoundationSteadyRelaxation(bool on) { foundationSteadyRelaxation.get() = on; }

double relaxFactor(const io::Dictionary& fvSolution, const std::string& kind, const std::string& name, bool final) {
    // (The field factors of p and rho follow the pressure corrector.)
    if (kind == "equations" && foundationSteadyRelaxation.get()) final = true;
    return relaxFactorOf(fvSolution, kind, name, final);
}

double relaxFactorAsNamed(const io::Dictionary& fvSolution, const std::string& kind, const std::string& name) {
    return relaxFactorOf(fvSolution, kind, name, false);
}

namespace {
double relaxFactorOf(const io::Dictionary& fvSolution, const std::string& kind, const std::string& name, bool final) {
    // On the final outer iteration only "<name>Final" applies (patterns and
    // "default" included), so the final iteration is unrelaxed unless a
    // Final factor is given, as in OpenFOAM v1912 and OpenFOAM-dev.
    std::string key = final ? name + "Final" : name;
    // OpenFOAM Foundation (GeometricField/fvMatrix::relaxationFactor): on the
    // final iteration "<name>Final" (or a default) applies when given,
    // otherwise "<name>" itself.
    if (final && io::foundationDialect()) {
        const io::Dictionary* rf = fvSolution.findDict("relaxationFactors");
        const io::Dictionary* sec = rf ? rf->findDict(kind) : nullptr;
        const io::Dictionary* d = sec ? sec : rf;
        const bool finalGiven = d && (d->findEntry(key, false, true, false) || (sec && sec->found("default", false)));
        if (!finalGiven) key = name;
    }
    // OpenFOAM v2412: a factor may be a Function1 of time ("U table ((0
    // 0.4) (0.5 0.7));"), evaluated at the current time.
    if (const io::Dictionary* rf = fvSolution.findDict("relaxationFactors")) {
        const io::Dictionary* sec = rf->findDict(kind);
        const io::Dictionary& d = sec ? *sec : *rf;
        const io::Entry* e = d.findEntry(key);
        std::string k = key;
        if ((!e || !e->isStream()) && sec && sec->found("default", false)) {
            e = sec->findEntry("default");
            k = "default";
        }
        if (e && (e->isDict() || (e->isStream() && !e->stream().empty() && !e->stream().front().isNumber()))) {
            e->markUsed();
            return static_cast<double>(Function1<scalar>::New(k, d)->value(static_cast<scalar>(relaxationTime())));
        }
    }
    return io::relaxationFactor(fvSolution, kind, key, -1);
}
}  // namespace

}  // namespace vela::fv
