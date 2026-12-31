// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fv/schemes.hpp"

#include <cctype>
#include <cmath>
#include <cstdlib>
#include <sstream>
#include <stdexcept>
#include <vector>

#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"

namespace vela::fv {

namespace {

std::vector<std::string> tokens(const std::string& s) {
    std::istringstream is(s);
    std::vector<std::string> t;
    std::string w;
    while (is >> w) {
        if (!w.empty() && w.back() == ';') w.pop_back();
        if (!w.empty()) t.push_back(w);
    }
    return t;
}

scalar toScalar(const std::string& s, const std::string& entry) {
    try {
        std::size_t pos = 0;
        const double v = std::stod(s, &pos);
        if (pos != s.size()) throw std::invalid_argument(s);
        return static_cast<scalar>(v);
    } catch (const std::exception&) {
        throw std::runtime_error("scheme '" + entry + "': expected a number, got '" + s + "'");
    }
}

[[noreturn]] void bad(const std::string& what, const std::string& entry) {
    throw std::runtime_error("Unsupported " + what + " scheme: '" + entry + "'");
}

InterpScheme parseInterp(const std::vector<std::string>& t, std::size_t i, const std::string& entry,
                         std::size_t* used = nullptr);

// DEShybrid <scheme1> <scheme2> <delta> CDES U0 L0 sigmaMin sigmaMax OmegaLim
// (t[i] is DEShybrid).
InterpScheme parseDesHybrid(const std::vector<std::string>& t, std::size_t i, const std::string& entry) {
    auto d = std::make_shared<DesHybridScheme>();
    std::size_t n = 0;
    std::size_t j = i + 1;
    d->scheme1 = parseInterp(t, j, entry, &n);
    j += n;
    d->scheme2 = parseInterp(t, j, entry, &n);
    j += n;
    if (d->scheme1.kind == Interp::DEShybrid || d->scheme2.kind == Interp::DEShybrid ||
        d->scheme1.kind == Interp::localBlended || d->scheme2.kind == Interp::localBlended ||
        d->scheme1.kind == Interp::CoBlended || d->scheme2.kind == Interp::CoBlended)
        bad("interpolation (nested DEShybrid)", entry);
    if (j + 7 > t.size()) bad("interpolation (DEShybrid needs delta CDES U0 L0 sigmaMin sigmaMax OmegaLim)", entry);
    d->deltaName = t[j];
    d->CDES = toScalar(t[j + 1], entry);
    d->U0 = toScalar(t[j + 2], entry);
    d->L0 = toScalar(t[j + 3], entry);
    d->sigmaMin = toScalar(t[j + 4], entry);
    d->sigmaMax = toScalar(t[j + 5], entry);
    d->OmegaLim = toScalar(t[j + 6], entry);
    // v2212 and later read an optional nutLim (readScalarOrDefault).
    if (io::esiSince(2212) && j + 7 < t.size()) {
        char* end = nullptr;
        const std::string& w = t[j + 7];
        std::strtod(w.c_str(), &end);
        if (end && *end == '\0' && !w.empty()) {
            d->nutLim = toScalar(w, entry);
            d->nutLimGiven = true;
        }
    }
    // OpenFOAM's checks.
    if (d->U0 <= 0) throw std::runtime_error("scheme '" + entry + "': DEShybrid U0 coefficient must be > 0");
    if (d->L0 <= 0) throw std::runtime_error("scheme '" + entry + "': DEShybrid L0 coefficient must be > 0");
    if (d->sigmaMin < 0 || d->sigmaMin > 1)
        throw std::runtime_error("scheme '" + entry + "': DEShybrid sigmaMin coefficient must be in [0, 1]");
    if (d->sigmaMax < 0 || d->sigmaMax > 1)
        throw std::runtime_error("scheme '" + entry + "': DEShybrid sigmaMax coefficient must be in [0, 1]");
    const std::string& g1 = d->scheme1.gradName;
    const std::string& g2 = d->scheme2.gradName;
    if (d->scheme1.needsGrad() && d->scheme2.needsGrad() && g1 != g2)
        bad("interpolation (DEShybrid with two schemes on different gradients)", entry);
    InterpScheme s;
    s.kind = Interp::DEShybrid;
    // The callers resolve the gradient scheme of the blended schemes by name.
    s.gradName = d->scheme1.needsGrad() ? g1 : g2;
    s.des = std::move(d);
    return s;
}

// localBlended <scheme1> <scheme2> (t[i] is localBlended).
InterpScheme parseLocalBlended(const std::vector<std::string>& t, std::size_t i, const std::string& entry) {
    auto d = std::make_shared<LocalBlendedScheme>();
    std::size_t n = 0;
    std::size_t j = i + 1;
    d->scheme1 = parseInterp(t, j, entry, &n);
    j += n;
    d->scheme2 = parseInterp(t, j, entry, &n);
    const std::string& g1 = d->scheme1.gradName;
    const std::string& g2 = d->scheme2.gradName;
    if (d->scheme1.needsGrad() && d->scheme2.needsGrad() && g1 != g2)
        bad("interpolation (localBlended with two schemes on different gradients)", entry);
    InterpScheme s;
    s.kind = Interp::localBlended;
    s.gradName = d->scheme1.needsGrad() ? g1 : g2;
    s.local = std::move(d);
    return s;
}

// CoBlended Co1 <scheme1> Co2 <scheme2> (t[i] is CoBlended).
InterpScheme parseCoBlended(const std::vector<std::string>& t, std::size_t i, const std::string& entry) {
    auto d = std::make_shared<LocalBlendedScheme>();
    std::size_t n = 0;
    std::size_t j = i + 1;
    if (j >= t.size()) bad("interpolation (CoBlended Co1 scheme1 Co2 scheme2)", entry);
    d->Co1 = toScalar(t[j++], entry);
    d->scheme1 = parseInterp(t, j, entry, &n);
    j += n;
    if (j >= t.size()) bad("interpolation (CoBlended Co1 scheme1 Co2 scheme2)", entry);
    d->Co2 = toScalar(t[j++], entry);
    d->scheme2 = parseInterp(t, j, entry, &n);
    // OpenFOAM's check.
    if (d->Co1 < 0 || d->Co2 < 0 || d->Co1 >= d->Co2)
        throw std::runtime_error("scheme '" + entry + "': CoBlended coefficients should be > 0 and Co2 > Co1");
    const std::string& g1 = d->scheme1.gradName;
    const std::string& g2 = d->scheme2.gradName;
    // (A TVD scheme names no gradient: it takes grad(<field>), as a
    // linearUpwind grad(<field>) beside it.)
    if (d->scheme1.needsGrad() && d->scheme2.needsGrad() && !g1.empty() && !g2.empty() && g1 != g2)
        bad("interpolation (CoBlended with two schemes on different gradients)", entry);
    InterpScheme s;
    s.kind = Interp::CoBlended;
    s.gradName = !g1.empty() ? g1 : g2;
    s.local = std::move(d);
    return s;
}

// cellCoBlended <Co1> <scheme1> <Co2> <scheme2> (t[i] is cellCoBlended).
InterpScheme parseCellCoBlended(const std::vector<std::string>& t, std::size_t i, const std::string& entry) {
    auto d = std::make_shared<LocalBlendedScheme>();
    d->cellCo = true;
    std::size_t n = 0;
    std::size_t j = i + 1;
    if (j >= t.size()) bad("interpolation (cellCoBlended needs Co1 scheme1 Co2 scheme2)", entry);
    d->Co1 = toScalar(t[j++], entry);
    d->scheme1 = parseInterp(t, j, entry, &n);
    j += n;
    if (j >= t.size()) bad("interpolation (cellCoBlended needs Co1 scheme1 Co2 scheme2)", entry);
    d->Co2 = toScalar(t[j++], entry);
    d->scheme2 = parseInterp(t, j, entry, &n);
    // OpenFOAM's checks.
    if (d->Co1 < 0) throw std::runtime_error("scheme '" + entry + "': cellCoBlended Co1 must be >= 0");
    if (d->Co2 < d->Co1) throw std::runtime_error("scheme '" + entry + "': cellCoBlended Co2 must be >= Co1");
    const std::string& g1 = d->scheme1.gradName;
    const std::string& g2 = d->scheme2.gradName;
    if (d->scheme1.needsGrad() && d->scheme2.needsGrad() && g1 != g2)
        bad("interpolation (cellCoBlended with two schemes on different gradients)", entry);
    InterpScheme s;
    s.kind = Interp::localBlended;
    s.gradName = d->scheme1.needsGrad() ? g1 : g2;
    s.local = std::move(d);
    return s;
}

InterpScheme parseInterp(const std::vector<std::string>& t, std::size_t i, const std::string& entry,
                         std::size_t* used) {
    InterpScheme s;
    if (i >= t.size()) bad("interpolation", entry);
    if (t[i] == "cellCoBlended") {
        if (used) bad("interpolation (nested cellCoBlended)", entry);
        return parseCellCoBlended(t, i, entry);
    }
    if (t[i] == "DEShybrid" || t[i] == "localBlended" || t[i] == "CoBlended") {
        if (used) bad("interpolation (nested " + t[i] + ")", entry);
        if (t[i] == "CoBlended") return parseCoBlended(t, i, entry);
        return t[i] == "DEShybrid" ? parseDesHybrid(t, i, entry) : parseLocalBlended(t, i, entry);
    }
    const std::size_t first = i;
    // skewCorrected <scheme>: OpenFOAM adds an explicit skewness correction
    // to the inner scheme (fv_ops.cpp convectionScheme).
    bool skew = false;
    if (t[i] == "skewCorrected") {
        skew = true;
        if (++i >= t.size()) bad("interpolation", entry);
    }
    std::string n = t[i];
    // Bounded variants of limited schemes (limitedLinear01 etc.).
    if (n.size() > 2 && n.compare(n.size() - 2, 2, "01") == 0) {
        s.bounded01 = true;
        n.erase(n.size() - 2);
    }
    // OpenFOAM's LimitedLimiter forms: limited<Scheme> with the scheme's own
    // coefficients, then the lower and upper bounds (limitedVanAlbada 1 10).
    bool limitedBounds = false;
    for (const char* inner : {"VanAlbada", "VanLeer", "MUSCL", "LimitedLinear", "LimitedCubic"}) {
        if (n == std::string("limited") + inner) {
            limitedBounds = true;
            n = inner;
            n[0] = static_cast<char>(std::tolower(static_cast<unsigned char>(n[0])));
            if (n == "mUSCL") n = "MUSCL";
            break;
        }
    }
    if (n.size() > 1 && n.back() == 'V' && n != "LUST") {
        s.vectorLimiter = true;
        n.pop_back();
    }
    if (n == "linear")
        s.kind = Interp::linear;
    else if (n == "upwind")
        s.kind = Interp::upwind;
    else if (n == "linearUpwind")
        s.kind = Interp::linearUpwind;
    else if (n == "LUST")
        s.kind = Interp::LUST;
    else if (n == "limitedLinear")
        s.kind = Interp::limitedLinear;
    else if (n == "vanLeer")
        s.kind = Interp::vanLeer;
    else if (n == "MUSCL")
        s.kind = Interp::MUSCL;
    else if (n == "Minmod")
        s.kind = Interp::Minmod;
    else if (n == "vanAlbada")  // OpenFOAM 13 clips r at 0 (v1912, v2412 do not)
        s.kind = io::foundationDialect() ? Interp::vanAlbadaClipped : Interp::vanAlbada;
    else if (n == "SuperBee")
        s.kind = Interp::SuperBee;
    else if (n == "UMIST")
        s.kind = Interp::UMIST;
    else if (n == "limitedCubic")
        s.kind = io::esiVersion() >= 2606 ? Interp::limitedCubicHermite : Interp::limitedCubic;
    else if (n == "filteredLinear2")
        s.kind = Interp::filteredLinear2;
    else if (n == "QUICK")
        s.kind = Interp::QUICK;
    else if (n == "SFCD")
        s.kind = Interp::SFCD;
    else if (n == "midPoint" && !s.vectorLimiter)
        s.kind = Interp::midPoint;
    else if (n == "cubic" && !s.vectorLimiter)
        s.kind = Interp::cubic;
    else if (t[i] == "interfaceCompression")
        s.kind = Interp::interfaceCompression;
    else {
        static const std::vector<std::string> known = {
            "CoBlended",     "DEShybrid",      "LUST",      "MUSCL",         "Minmod",        "QUICK",
            "SFCD",          "SuperBee",       "UMIST",     "cellCoBlended", "cubic",         "interfaceCompression",
            "limitedLinear", "limitedLinearV", "linear",    "linearUpwind",  "linearUpwindV", "localBlended",
            "midPoint",      "upwind",         "vanAlbada", "vanLeer",       "vanLeerV",      "limitedLinear01",
            "vanLeer01",     "MUSCL01",        "Minmod01"};
        const std::string near = io::closestNames(t[i], known);
        throw std::runtime_error("unknown interpolation scheme '" + t[i] + "' in '" + entry + "'" +
                                 (near.empty() ? std::string() : " (did you mean " + near + "?)") +
                                 "; docs/numerics.md (Schemes) lists the supported schemes");
    }

    if (s.bounded01 &&
        (s.vectorLimiter || (s.kind != Interp::limitedLinear && s.kind != Interp::vanLeer && s.kind != Interp::MUSCL &&
                             s.kind != Interp::Minmod && s.kind != Interp::limitedCubic &&
                             s.kind != Interp::limitedCubicHermite && s.kind != Interp::vanAlbada &&
                             s.kind != Interp::vanAlbadaClipped)))
        bad("interpolation (01 bounding applies to limitedLinear, limitedCubic, vanLeer, vanAlbada, MUSCL and Minmod)",
            entry);
    if (limitedBounds && (s.vectorLimiter || s.bounded01)) bad("interpolation", entry);
    std::size_t nUsed = i + 1 - first;
    if (s.kind == Interp::limitedLinear) {
        if (i + 1 >= t.size()) bad("interpolation (limitedLinear needs a coefficient)", entry);
        s.coeff = toScalar(t[i + 1], entry);
        ++nUsed;
    }
    if (s.kind == Interp::limitedCubic || s.kind == Interp::limitedCubicHermite || s.kind == Interp::filteredLinear2) {
        const bool two = s.kind == Interp::filteredLinear2;
        if (i + (two ? 2 : 1) >= t.size())
            bad(std::string("interpolation (") +
                    (two ? "filteredLinear2 needs two coefficients" : "limitedCubic needs a coefficient") + ")",
                entry);
        s.coeff = toScalar(t[i + 1], entry);
        // OpenFOAM's checks.
        if (s.coeff < 0 || s.coeff > 1)
            bad("interpolation (coefficient " + t[i + 1] + " should be >= 0 and <= 1)", entry);
        ++nUsed;
        if (two) {
            s.coeff2 = toScalar(t[i + 2], entry);
            if (s.coeff2 < 0 || s.coeff2 > 1)
                bad("interpolation (coefficient " + t[i + 2] + " should be >= 0 and <= 1)", entry);
            ++nUsed;
        }
    }
    if (limitedBounds) {
        // LimitedLimiter(is): the scheme's coefficients, then the bounds.
        const std::size_t at = first + nUsed;
        if (at + 1 >= t.size()) bad("interpolation (" + t[i] + " needs its lower and upper bounds)", entry);
        s.bounded01 = true;
        s.boundLo = toScalar(t[at], entry);
        s.boundHi = toScalar(t[at + 1], entry);
        nUsed += 2;
    }
    if (s.kind == Interp::linearUpwind || s.kind == Interp::LUST) {
        // Inside DEShybrid the gradient name is required (OpenFOAM reads it
        // from the stream).
        if (used && i + 1 >= t.size()) bad("interpolation (" + t[i] + " needs a gradient scheme name)", entry);
        s.gradName = i + 1 < t.size() ? t[i + 1] : "grad";
        ++nUsed;
    }
    s.skewCorrected = skew;
    if (used) *used = nUsed;
    return s;
}

}  // namespace

GradScheme parseGradScheme(const std::string& entry) {
    const auto t = tokens(entry);
    GradScheme g;
    std::size_t i = 0;
    if (i < t.size() && (t[i] == "cellLimited" || t[i] == "cellMDLimited")) {
        g.multiDirectional = t[i] == "cellMDLimited";
        g.cellLimited = true;
        ++i;
        if (i < t.size() && t[i] == "minmod") ++i;  // limiter function (default)
    } else if (i < t.size() && t[i].rfind("cellLimited<", 0) == 0 && t[i].back() == '>') {
        // cellLimited<minmod|cubic|Venkatakrishnan> [rt] <base> k
        const std::string fn = t[i].substr(12, t[i].size() - 13);
        g.cellLimited = true;
        ++i;
        if (fn == "cubic") {
            if (i >= t.size()) bad("grad (cellLimited<cubic> needs a coefficient)", entry);
            g.limiter = GradScheme::Limiter::cubic;
            g.cubicRt = toScalar(t[i++], entry);
            if (g.cubicRt < 1) bad("grad (cellLimited<cubic> coefficient should be > 1)", entry);
        } else if (fn == "Venkatakrishnan") {
            g.limiter = GradScheme::Limiter::Venkatakrishnan;
        } else if (fn != "minmod") {
            bad("grad (gradient limiter " + fn + ")", entry);
        }
    } else if (i < t.size() && (t[i] == "faceLimited" || t[i] == "faceMDLimited")) {
        g.multiDirectional = t[i] == "faceMDLimited";
        g.faceLimited = true;
        ++i;
    }
    if (i < t.size() && t[i] == "Gauss") {
        g.kind = GradScheme::Kind::gaussLinear;
        ++i;
        if (i + 1 < t.size() && t[i] == "skewCorrected" && t[i + 1] == "linear") {
            g.skewCorrected = true;
            i += 2;
        } else if (i < t.size() && t[i] == "cubic") {
            g.kind = GradScheme::Kind::gaussCubic;
            ++i;
        } else if (i < t.size() && (t[i] == "linear" || t[i] == "pointLinear")) {
            g.pointLinear = t[i] == "pointLinear";
            ++i;
        } else if (i < t.size() && !g.cellLimited && !g.faceLimited)
            bad("grad", entry);
    } else if (i < t.size() && t[i] == "iterativeGauss") {
        // OpenFOAM v2412 reads the interpolation scheme but uses linear.
        g.kind = GradScheme::Kind::gaussLinear;
        ++i;
        if (i + 1 >= t.size()) bad("grad (iterativeGauss needs a scheme and an iteration count)", entry);
        ++i;
        const scalar n = toScalar(t[i], entry);
        if (n <= 0 || n != std::floor(n))
            bad("grad (iterativeGauss iteration count must be a whole number > 0)", entry);
        g.iterations = static_cast<int>(n);
        ++i;
    } else if (i < t.size() && t[i] == "leastSquares") {
        g.kind = GradScheme::Kind::leastSquares;
        ++i;
    } else if (i < t.size() && t[i] == "pointCellsLeastSquares") {
        g.kind = GradScheme::Kind::pointCellsLeastSquares;
        ++i;
    } else if (i < t.size() && t[i] == "fourth") {
        g.kind = GradScheme::Kind::fourth;
        ++i;
    } else {
        bad("grad", entry);
    }
    // OpenFOAM v2606's cellLimited computes its base gradient in place
    // (calcGrad(res, vsf)), which iterativeGauss does not override: the
    // iterations are skipped and the base is Gauss linear.
    if (g.cellLimited && !g.multiDirectional && g.iterations > 0 && io::esiSince(2512)) g.iterations = 0;
    if (g.cellLimited || g.faceLimited) {
        if (i >= t.size()) bad("grad (a limited gradient needs a coefficient)", entry);
        g.limitCoeff = toScalar(t[i], entry);
        if (g.faceLimited && (g.limitCoeff < 0 || g.limitCoeff > 1))
            bad("grad (the limiter coefficient must be in [0, 1])", entry);
    }
    return g;
}

DivScheme parseDivScheme(const std::string& entry) {
    const auto t = tokens(entry);
    DivScheme d;
    std::size_t i = 0;
    if (i < t.size() && t[i] == "bounded") {
        d.bounded = true;
        ++i;
    }
    if (i >= t.size() || t[i] != "Gauss") bad("div", entry);
    d.interp = parseInterp(t, i + 1, entry);
    return d;
}

SnGradScheme parseSnGradScheme(const std::string& entry) {
    const auto t = tokens(entry);
    SnGradScheme s;
    if (t.empty()) bad("snGrad", entry);
    // OpenFOAM v2412's relaxedSnGrad (not in v1912 or the Foundation
    // releases, which refuse the name).
    const auto relaxedOk = [&] {
        if (io::esiVersion() < 2412) bad("snGrad (relaxed needs OpenFOAM v2412)", entry);
        return true;
    };
    if (t[0] == "corrected")
        s.kind = SnGradScheme::Kind::corrected;
    else if (t[0] == "relaxed" && t.size() == 1 && relaxedOk())
        s.relaxed = true;
    else if (t[0] == "uncorrected")
        s.kind = SnGradScheme::Kind::uncorrected;
    else if (t[0] == "orthogonal")
        s.kind = SnGradScheme::Kind::orthogonal;
    else if (t[0] == "limited") {
        s.kind = SnGradScheme::Kind::limited;
        std::size_t i = 1;
        if (i < t.size() && t[i] == "corrected")
            ++i;
        else if (i < t.size() && t[i] == "relaxed" && relaxedOk()) {
            s.relaxed = true;
            ++i;
        }
        if (i >= t.size()) bad("snGrad (limited needs a coefficient)", entry);
        s.limitCoeff = toScalar(t[i], entry);
        // limitCoeff 1 leaves the (relaxed) correction whole.
        if (s.limitCoeff >= 1) s.kind = SnGradScheme::Kind::corrected;
        if (s.limitCoeff <= 0) s.kind = SnGradScheme::Kind::uncorrected;
    } else {
        bad("snGrad", entry);
    }
    return s;
}

LaplacianScheme parseLaplacianScheme(const std::string& entry) {
    const auto t = tokens(entry);
    if (t.size() < 3 || t[0] != "Gauss" || (t[1] != "linear" && t[1] != "harmonic")) bad("laplacian", entry);
    std::string rest;
    for (std::size_t i = 2; i < t.size(); ++i) rest += (i > 2 ? " " : "") + t[i];
    LaplacianScheme l;
    l.harmonic = t[1] == "harmonic";
    l.snGrad = parseSnGradScheme(rest);
    return l;
}

DdtScheme parseDdtScheme(const std::string& entry) {
    const auto t = tokens(entry);
    DdtScheme d;
    if (t.empty()) bad("ddt", entry);
    if (t[0] == "steadyState")
        d.kind = DdtScheme::Kind::steadyState;
    else if (t[0] == "Euler")
        d.kind = DdtScheme::Kind::Euler;
    else if (t[0] == "backward") {
        d.kind = DdtScheme::Kind::backward;
        if (t.size() > 1) d.ddtPhiCoeff = toScalar(t[1], entry);
    } else if (t[0] == "localEuler")
        d.kind = DdtScheme::Kind::localEuler;
    else if (t[0] == "CrankNicolson") {
        d.kind = DdtScheme::Kind::CrankNicolson;
        if (t.size() > 1 && t[1] == "ocCoeff") {
            // OpenFOAM 13: a Function1 of time (FvSchemes::ddt evaluates it).
            d.ocCoeffDict = entry.substr(entry.find("ocCoeff"));
            return d;
        }
        if (t.size() > 1) d.psi = toScalar(t[1], entry);
        if (d.psi < 0 || d.psi > 1) bad("ddt (CrankNicolson coefficient must be in [0, 1])", entry);
    } else {
        const std::string near =
            io::closestNames(t[0], {"steadyState", "Euler", "backward", "localEuler", "CrankNicolson"});
        throw std::runtime_error("unknown ddt scheme '" + t[0] + "'" +
                                 (near.empty() ? std::string() : " (did you mean " + near + "?)") +
                                 "; the ddt schemes are steadyState, Euler, backward, CrankNicolson and localEuler");
    }
    return d;
}

std::vector<std::string> supportedSchemes() {
    return {
        "ddtSchemes: steadyState, Euler, backward [ddtPhiCoeff], CrankNicolson <psi>, localEuler (interFoam, "
        "rhoPimpleFoam)",
        "gradSchemes: Gauss linear, Gauss pointLinear, leastSquares, cellLimited/cellMDLimited <grad> <k>",
        "divSchemes: [bounded] Gauss <interpolation>, interpolation = linear, upwind, linearUpwind <grad>, "
        "linearUpwindV <grad>, LUST <grad>, cubic, interfaceCompression, limitedLinear <k>, vanLeer, vanAlbada, MUSCL, "
        "Minmod (and their V "
        "forms; the bounded 01 forms of limitedLinear, vanLeer, vanAlbada, MUSCL and Minmod)",
        "laplacianSchemes: Gauss linear <snGrad>",
        "snGradSchemes: corrected, uncorrected, orthogonal, limited [corrected|relaxed] <k>, relaxed (v2412)",
        "interpolationSchemes: linear",
    };
}

}  // namespace vela::fv
