// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Discretisation schemes, parsed from OpenFOAM fvSchemes entry strings.

#include <memory>
#include <string>
#include <vector>

#include "vela/core/config.hpp"

namespace vela::fv {

// --------------------------------------------------------------- grad
struct GradScheme {
    // gaussCubic: Gauss with cubic face values (linear plus OpenFOAM's cubic
    // correction from the Gauss linear gradient); scalars and vectors.
    // pointCellsLeastSquares: least squares over the cells and boundary
    // faces that share a point; fourth: leastSquares plus OpenFOAM's
    // fourth-order correction.
    enum class Kind { gaussLinear, leastSquares, gaussCubic, pointCellsLeastSquares, fourth };
    Kind kind = Kind::gaussLinear;
    // cellLimited <base> k  (Barth-Jespersen style minmod limiter, k in [0,1]).
    bool cellLimited = false;
    // cellMDLimited: the limiter moves the gradient face by face (OpenFOAM
    // cellMDLimitedGrad's limitFace) rather than scaling it once.
    bool multiDirectional = false;
    // faceLimited / faceMDLimited (with multiDirectional) <base> k: limits
    // from each face's two cell values (and fixed-value boundary faces).
    bool faceLimited = false;
    scalar limitCoeff = 1;
    // Gauss pointLinear: linear face values plus OpenFOAM's pointLinear
    // correction from the cell-to-point interpolated values.
    bool pointLinear = false;
    // iterativeGauss <interp> <n> (OpenFOAM v2412): Gauss linear (whatever
    // the named interpolation), then n passes that add the skewness
    // correction of the linear face value from the last gradient.
    int iterations = 0;
    // Gauss skewCorrected linear: linear face values plus OpenFOAM's
    // skewness correction (from the Gauss linear gradient).
    bool skewCorrected = false;
    // cellLimited<cubic> rt / cellLimited<Venkatakrishnan>: the limiter
    // function of the ratio r (default minmod, min(r, 1)).
    enum class Limiter { minmod, cubic, Venkatakrishnan };
    Limiter limiter = Limiter::minmod;
    scalar cubicRt = 0;
};
// "Gauss linear", "leastSquares", "cellLimited Gauss linear 1", ...
GradScheme parseGradScheme(const std::string& entry);

// ------------------------------------------------------ interpolation
enum class Interp {
    linear,
    upwind,
    linearUpwind,  // upwind weights + explicit gradient correction
    LUST,          // 0.75 linear + 0.25 linearUpwind
    limitedLinear,
    vanLeer,
    MUSCL,
    Minmod,
    vanAlbada,
    vanAlbadaClipped,  // OpenFOAM 13's vanAlbada: r clipped at 0 first
    SuperBee,
    UMIST,
    limitedCubic,         // limitedCubic k: cubic face value, capped by 2r/k
    limitedCubicHermite,  // the same with v2606's cubic face value
    filteredLinear2,      // filteredLinear2 k l: linear, filtered toward upwind
    QUICK,                // limiter reproducing the quadratic-upwind face value, in [0, 2]
    SFCD,                 // self-filtered central differencing (NVD)
    midPoint,             // weight 0.5 on internal (and coupled) faces
    cubic,                // linear weights + the explicit cubic correction
    // interfaceCompression (scalars): the quartic compression limiter of
    // the cell values, max(0, min(1, 1 - max((1 - 4 P(1-P))^2, (1 - 4 N(1-N))^2))),
    // blending linear and upwind (OpenFOAM v1912's PhiScheme).
    interfaceCompression,
    // DEShybrid <scheme1> <scheme2> <delta> CDES U0 L0 sigmaMin sigmaMax
    // OmegaLim (Travin et al. 2000): (1 - sigma) scheme1 + sigma scheme2 per
    // face, sigma from the velocity gradient, nuEff and the named LES delta.
    DEShybrid,
    // localBlended <scheme1> <scheme2>: f scheme1 + (1 - f) scheme2 per face,
    // f the registered face field <field>BlendingFactor (written by the
    // stabilityBlendingFactor function object).
    localBlended,
    // CoBlended Co1 <scheme1> Co2 <scheme2>: as localBlended with
    // f = 1 - clamp((Co - Co1)/(Co2 - Co1), 0, 1) per face, Co =
    // deltaT deltaCoeffs |phi|/|Sf| (phi divided by the linearly
    // interpolated rho when it is a mass flux).
    CoBlended,
};

struct DesHybridScheme;
struct LocalBlendedScheme;

struct InterpScheme {
    Interp kind = Interp::linear;
    scalar coeff = 1;   // limitedLinear/limitedCubic/filteredLinear2 k
    scalar coeff2 = 0;  // filteredLinear2 l
    // ...V variants: TVD limiter from the direction of steepest change;
    // linearUpwindV: correction limited to the linear-interpolation one.
    bool vectorLimiter = false;
    // ...01 variants (limitedLinear01 etc., OpenFOAM's Limited01Limiter):
    // upwind on faces whose upwind/downwind values leave [0, 1].
    bool bounded01 = false;
    // The bounds of that test: [0, 1], or those of OpenFOAM's LimitedLimiter
    // (limitedVanAlbada <lower> <upper>, limitedLimitedLinear <k> <lower>
    // <upper>, ...).
    scalar boundLo = 0, boundHi = 1;
    // skewCorrected <scheme>: plus OpenFOAM's skewness correction.
    bool skewCorrected = false;
    std::string gradName;  // linearUpwind/LUST gradient name, e.g. grad(U)
    std::shared_ptr<const DesHybridScheme> des;  // DEShybrid: its schemes and coefficients
    std::shared_ptr<const LocalBlendedScheme> local;  // localBlended/CoBlended: its two schemes
    bool isTVD() const {
        return kind == Interp::limitedLinear || kind == Interp::vanLeer || kind == Interp::MUSCL ||
               kind == Interp::Minmod || kind == Interp::vanAlbada || kind == Interp::vanAlbadaClipped ||
               kind == Interp::SuperBee || kind == Interp::UMIST || kind == Interp::QUICK || kind == Interp::SFCD ||
               kind == Interp::limitedCubic || kind == Interp::limitedCubicHermite || kind == Interp::filteredLinear2;
    }
    bool needsGrad() const;
};

struct DesHybridScheme {
    InterpScheme scheme1, scheme2;
    std::string deltaName;  // registered LES delta ("delta", "hmax")
    scalar CDES = 0.65, U0 = 1, L0 = 1, sigmaMin = 0, sigmaMax = 1, OmegaLim = 1e-3;
    // OpenFOAM v2412: the optional nut limiter after OmegaLim (default 1;
    // above 1 the GAM extension raises nut to min((Cs delta)^2 S, nutLim nut)
    // in the turbulent length scale).
    scalar nutLim = 1;
    bool nutLimGiven = false;  // the optional nutLim token is present
};

struct LocalBlendedScheme {
    InterpScheme scheme1, scheme2;
    // cellCoBlended Co1 scheme1 Co2 scheme2: the factor of scheme1 is
    // 1 - clamp((Co_f - Co1)/(Co2 - Co1), 0, 1), Co_f the linear face
    // interpolate of the cell Courant number 0.5 dt sum|phi|/V (a mass flux
    // divided by interpolate(rho) first), instead of a registered field.
    bool cellCo = false;
    scalar Co1 = 0, Co2 = 0;
};

inline bool InterpScheme::needsGrad() const {
    if (kind == Interp::DEShybrid) return des && (des->scheme1.needsGrad() || des->scheme2.needsGrad());
    if (kind == Interp::localBlended || kind == Interp::CoBlended)
        return local && (local->scheme1.needsGrad() || local->scheme2.needsGrad());
    return kind == Interp::linearUpwind || kind == Interp::LUST || isTVD();
}

// ---------------------------------------------------------------- div
struct DivScheme {
    bool bounded = false;  // "bounded Gauss ...": subtracts fvm::Sp(div(phi))
    InterpScheme interp;
};
// "Gauss linearUpwind grad(U)", "bounded Gauss limitedLinear 1", ...
DivScheme parseDivScheme(const std::string& entry);

// -------------------------------------------------------------- snGrad
struct SnGradScheme {
    enum class Kind { corrected, uncorrected, orthogonal, limited };
    Kind kind = Kind::corrected;
    // limited: 0 = uncorrected, 1 = corrected, 0.333/0.5 typical.
    scalar limitCoeff = 1;
    // OpenFOAM v2412 relaxed: the full correction blended with the previous
    // one, factor relaxationFactors/fields/snGrad(<field>) ("relaxed", or
    // inside limited: "limited relaxed 0.33").
    bool relaxed = false;
};
// "corrected", "uncorrected", "orthogonal", "limited corrected 0.33", "limited 0.5",
// "relaxed", "limited relaxed 0.33" (v2412)
SnGradScheme parseSnGradScheme(const std::string& entry);

// ----------------------------------------------------------- laplacian
struct LaplacianScheme {
    SnGradScheme snGrad;
    // Gauss harmonic: a cell-field gamma is interpolated as the reciprocal
    // of the reverse-linear interpolate of 1/gamma (otherwise linear).
    bool harmonic = false;
};
// "Gauss linear corrected", "Gauss harmonic corrected", "Gauss linear limited corrected 0.33", ...
LaplacianScheme parseLaplacianScheme(const std::string& entry);

// ----------------------------------------------------------------- ddt
struct DdtScheme {
    enum class Kind { steadyState, Euler, backward, CrankNicolson, localEuler };
    Kind kind = Kind::Euler;
    scalar psi = 0.9;  // CrankNicolson off-centering coefficient
    // backward <coeff>: the ddtCorr coupling coefficient (OpenFOAM's
    // ddtPhiCoeff); negative (the default) computes it from the old fluxes.
    scalar ddtPhiCoeff = -1;
    // OpenFOAM 13 CrankNicolson ocCoeff given as a Function1 of time: the
    // dictionary text ("ocCoeff { ... }"); FvSchemes::ddt evaluates it.
    std::string ocCoeffDict;
};
DdtScheme parseDdtScheme(const std::string& entry);

// Supported fvSchemes entries, one line per section ("divSchemes: Gauss
// linear, ..."), for `vela -help`. Keep in step with the parsers above.
std::vector<std::string> supportedSchemes();

}  // namespace vela::fv
