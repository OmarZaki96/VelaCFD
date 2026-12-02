// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/fv_dicts.hpp"

#include "vela/io/case.hpp"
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
    d.readIfPresent("scaleCorrection", c.scaleCorrection);
    d.readIfPresent("directSolveCoarsest", c.directSolveCoarsest);
    d.readIfPresent("maxLevels", c.maxLevels);
    return c;
}

double relaxFactor(const io::Dictionary& fvSolution, const std::string& kind, const std::string& name, bool final) {
    // On the final outer iteration only "<name>Final" applies (patterns and
    // "default" included), so the final iteration is unrelaxed unless a
    // Final factor is given, as in OpenFOAM v1912 and OpenFOAM-dev.
    return io::relaxationFactor(fvSolution, kind, final ? name + "Final" : name, -1);
}

}  // namespace vela::fv
