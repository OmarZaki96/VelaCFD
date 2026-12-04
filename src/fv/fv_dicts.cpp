// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/fv_dicts.hpp"

#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/token.hpp"

namespace vela::fv {

std::string FvSchemes::entry(const std::string& section, const std::string& term) const {
    return io::toString(io::schemeFor(*dict_, section, term));
}

GradScheme FvSchemes::grad(const std::string& term) const { return parseGradScheme(entry("gradSchemes", term)); }
DivScheme FvSchemes::div(const std::string& term) const { return parseDivScheme(entry("divSchemes", term)); }
LaplacianScheme FvSchemes::laplacian(const std::string& term) const {
    return parseLaplacianScheme(entry("laplacianSchemes", term));
}
SnGradScheme FvSchemes::snGrad(const std::string& term) const {
    return parseSnGradScheme(entry("snGradSchemes", term));
}
DdtScheme FvSchemes::ddt(const std::string& term) const { return parseDdtScheme(entry("ddtSchemes", term)); }

linalg::SolverControls solverControls(const io::Dictionary& d) {
    linalg::SolverControls c;
    c.solver = d.get<std::string>("solver");
    // OpenFOAM's default preconditioner depends on the solver; "none" is
    // what an absent entry means for the Krylov solvers.
    c.preconditioner = "none";
    if (const io::Entry* e = d.findEntry("preconditioner")) {
        if (e->isDict()) {
            c.preconditioner = e->dict().get<std::string>("preconditioner");
        } else {
            c.preconditioner = d.get<std::string>("preconditioner");
        }
    }
    d.readIfPresent("smoother", c.smoother);
    d.readIfPresent("tolerance", c.tolerance);
    d.readIfPresent("relTol", c.relTol);
    d.readIfPresent("maxIter", c.maxIter);
    d.readIfPresent("minIter", c.minIter);
    d.readIfPresent("nSweeps", c.nSweeps);
    d.readIfPresent("nCellsInCoarsestLevel", c.nCellsInCoarsestLevel);
    d.readIfPresent("nPreSweeps", c.nPreSweeps);
    d.readIfPresent("nPostSweeps", c.nPostSweeps);
    d.readIfPresent("nFinestSweeps", c.nFinestSweeps);
    d.readIfPresent("preSweepsLevelMultiplier", c.preSweepsLevelMultiplier);
    d.readIfPresent("maxPreSweeps", c.maxPreSweeps);
    d.readIfPresent("postSweepsLevelMultiplier", c.postSweepsLevelMultiplier);
    d.readIfPresent("maxPostSweeps", c.maxPostSweeps);
    d.readIfPresent("scaleCorrection", c.scaleCorrection);
    d.readIfPresent("directSolveCoarsest", c.directSolveCoarsest);
    d.readIfPresent("maxLevels", c.maxLevels);
    d.readIfPresent("agglomerator", c.agglomerator);
    d.readIfPresent("faceAreaWeights", c.faceAreaWeights);
    if (c.faceAreaWeights != "directional" && c.faceAreaWeights != "magnitude") {
        throw std::runtime_error(d.path() + ": faceAreaWeights " + c.faceAreaWeights + " (directional or magnitude)");
    }
    d.readIfPresent("mixedPrecision", c.mixedPrecision);
    if (const io::Entry* e = d.findEntry("preconditioner"); e && e->isDict()) {
        e->dict().readIfPresent("mixedPrecision", c.mixedPrecision);
    }

    // Settings VelaCFD reads but applies differently (vela/io/notices.hpp).
    auto& n = io::notices();
    if (c.solver == "PPCG" || c.solver == "PPCR")
        n.approximated(d, "solver", c.solver + " runs as PCG (same answer, different iteration path)");
    if (c.solver == "PBiCG")
        n.approximated(d, "solver", "PBiCG runs as PBiCGStab (same answer, different iteration path)");
    if (c.preconditioner == "FDIC")
        n.approximated(d, "preconditioner", "FDIC runs as DIC (same answer, different iteration path)");
    if (c.solver == "GAMG") {
        if (c.agglomerator != "faceAreaPair" && c.agglomerator != "algebraicPair") {
            n.approximated(d, "agglomerator",
                           "agglomerator " + c.agglomerator + " runs as faceAreaPair (see docs/numerics.md)");
            c.agglomerator = "faceAreaPair";
        }
        if (d.found("mergeLevels") && d.get<label>("mergeLevels") != 1)
            n.ignored(d, "mergeLevels", "only one agglomeration pass per level is used (mergeLevels 1)");
        d.findEntry("cacheAgglomeration");  // agglomeration is always cached
    }
    if (c.smoother == "DICGaussSeidel" || c.smoother == "GaussSeidel" || c.smoother == "symGaussSeidel" ||
        c.smoother == "DIC" || c.smoother == "DILU" || c.preconditioner == "DIC" || c.preconditioner == "DILU") {
        // Not a deviation in the result, only in iteration counts; listed
        // with -notices all.
        io::notices().add({io::NoticeKind::approximated, d.sourceName(), d.path(),
                           "Gauss-Seidel, DIC and DILU run as multicolour (parallel) versions, so iteration counts "
                           "may differ slightly from OpenFOAM",
                           true});
    }
    return c;
}

double relaxFactor(const io::Dictionary& fvSolution, const std::string& kind, const std::string& name, bool final) {
    // On the final outer iteration only "<name>Final" applies (patterns and
    // "default" included), so the final iteration is unrelaxed unless a
    // Final factor is given, as in OpenFOAM v1912 and OpenFOAM-dev.
    return io::relaxationFactor(fvSolution, kind, final ? name + "Final" : name, -1);
}

}  // namespace vela::fv
