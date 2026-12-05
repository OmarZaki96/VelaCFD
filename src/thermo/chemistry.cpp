// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "vela/thermo/chemistry.hpp"

#include <cctype>
#include <cmath>
#include <cstdlib>
#include <sstream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_context.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::thermo {

// ============================================================== settings

ChemistrySettings readChemistrySettings(const io::Case& c) {
    ChemistrySettings s;
    const std::string cp = c.constantDir() + "/combustionProperties";
    if (!io::fileExists(cp)) return s;
    const io::Dictionary comb = io::readDictionary(cp, c.parseOptions());
    const std::string model = comb.getOrDefault<std::string>("combustionModel", "none");
    if (model == "none" || !comb.getOrDefault<bool>("active", true)) return s;
    if (model != "laminar") io::refuse("combustionModel", cp + ": combustionModel " + model + " is not supported yet");
    if (const io::Dictionary* lc = comb.findDict("laminarCoeffs")) {
        if (!lc->getOrDefault<bool>("integrateReactionRate", true))
            io::refuse("combustionModel", cp + ": laminar integrateReactionRate false is not supported yet");
    }
    const std::string ch = c.constantDir() + "/chemistryProperties";
    const io::Dictionary d = io::readDictionary(ch, c.parseOptions());
    s.on = d.get<bool>("chemistry");
    if (!s.on) return s;
    const io::Dictionary& type = d.subDict("chemistryType");
    s.solver = type.get<std::string>("solver");
    const std::string method = type.getOrDefault<std::string>("method", "standard");
    if (method != "standard")
        io::refuse("chemistryType", ch + ": chemistry method " + method + " is not supported yet");
    if (s.solver != "EulerImplicit")
        io::refuse("chemistryType", ch + ": chemistry solver " + s.solver + " is not supported yet (EulerImplicit)");
    s.deltaTChemIni = static_cast<scalar>(d.get<double>("initialChemicalTimeStep"));
    s.deltaTChemMax = static_cast<scalar>(d.getOrDefault<double>("maxChemicalTimeStep", 1e15));
    s.Treact = static_cast<scalar>(d.getOrDefault<double>("Treact", 0));
    const io::Dictionary& ei = d.subDict("EulerImplicitCoeffs");
    s.cTauChem = static_cast<scalar>(ei.get<double>("cTauChem"));
    s.eqRateLimiter = ei.get<bool>("equilibriumRateLimiter");
    return s;
}

// ============================================================== reactions

namespace {

// One side of "a A + b B^e = ...": optional stoichiometric coefficient,
// specie name, optional ^exponent (default: the coefficient).
void parseSide(const std::string& text, const std::vector<std::string>& species, const std::string& where,
               ReactionTerm* terms, int& n) {
    std::istringstream is(text);
    std::string tok;
    n = 0;
    bool wantTerm = true;
    scalar pending = 1;
    bool havePending = false;
    while (is >> tok) {
        if (tok == "+") {
            if (wantTerm) throw std::runtime_error(where + ": misplaced '+'");
            wantTerm = true;
            continue;
        }
        if (!wantTerm) throw std::runtime_error(where + ": expected '+' before " + tok);
        // A coefficient written apart ("2 O2") or joined ("2O2").
        std::size_t k = 0;
        while (k < tok.size() && (std::isdigit(static_cast<unsigned char>(tok[k])) || tok[k] == '.')) ++k;
        if (k == tok.size()) {
            pending = static_cast<scalar>(std::atof(tok.c_str()));
            havePending = true;
            continue;
        }
        ReactionTerm t;
        t.stoich = havePending ? pending : scalar(1);
        if (k > 0) t.stoich = static_cast<scalar>(std::atof(tok.substr(0, k).c_str()));
        havePending = false;
        std::string name = tok.substr(k);
        t.exponent = t.stoich;
        const std::size_t caret = name.find('^');
        if (caret != std::string::npos) {
            t.exponent = static_cast<scalar>(std::atof(name.substr(caret + 1).c_str()));
            name.resize(caret);
        }
        for (std::size_t i = 0; i < species.size(); ++i)
            if (species[i] == name) t.index = static_cast<int>(i);
        if (t.index < 0) throw std::runtime_error(where + ": unknown specie " + name);
        if (n >= kMaxReactionTerms)
            throw std::runtime_error(where + ": more than " + std::to_string(kMaxReactionTerms) + " species on a side");
        terms[n++] = t;
        wantTerm = false;
    }
    if (n == 0 || wantTerm) throw std::runtime_error(where + ": incomplete reaction side '" + text + "'");
}

}  // namespace

std::vector<ReactionData> readReactions(const io::Dictionary& chemistryFile, const std::vector<std::string>& species) {
    std::vector<ReactionData> out;
    const io::Dictionary* rd = chemistryFile.findDict("reactions");
    if (!rd) return out;
    for (const std::string& key : rd->keys()) {
        const io::Dictionary& r = rd->subDict(key);
        const std::string where = r.sourceName() + ": reaction " + key;
        const std::string type = r.get<std::string>("type");
        if (type != "irreversibleArrheniusReaction")
            io::refuse("reactions",
                       where + ": reaction type " + type + " is not supported yet (irreversibleArrheniusReaction)");
        const std::string eq = r.get<std::string>("reaction");
        const std::size_t e = eq.find('=');
        if (e == std::string::npos) throw std::runtime_error(where + ": no '=' in \"" + eq + "\"");
        ReactionData d;
        parseSide(eq.substr(0, e), species, where, d.lhs, d.nl);
        parseSide(eq.substr(e + 1), species, where, d.rhs, d.nr);
        d.A = static_cast<scalar>(r.get<double>("A"));
        d.beta = static_cast<scalar>(r.get<double>("beta"));
        d.Ta = static_cast<scalar>(r.get<double>("Ta"));
        out.push_back(d);
    }
    return out;
}

// ============================================================== kernels

namespace {

constexpr scalar kSmall = scalar(1e-15);    // OpenFOAM SMALL
constexpr scalar kGreat = scalar(1e15);     // OpenFOAM GREAT
constexpr scalar kVSmall = scalar(1e-300);  // OpenFOAM VSMALL

VELA_HD inline scalar absS(scalar x) { return x < 0 ? -x : x; }
VELA_HD inline scalar maxS(scalar a, scalar b) { return a > b ? a : b; }
VELA_HD inline scalar minS(scalar a, scalar b) { return a < b ? a : b; }

// Forward rate constant (Arrhenius).
VELA_HD inline scalar arrhenius(const ReactionData& R, scalar T) {
    scalar ak = R.A;
    if (absS(R.beta) > kVSmall) ak *= std::pow(T, R.beta);
    if (absS(R.Ta) > kVSmall) ak *= std::exp(-R.Ta / T);
    return ak;
}

// One side's rate coefficient: k times the product of the concentrations
// to their exponents, except for the reference specie (the lowest
// concentration), which keeps exponent - 1 so that the rate is p*c[ref].
VELA_HD inline scalar sideRate(const ReactionTerm* t, int n, scalar k, const scalar* c, int& ref) {
    int sRef = 0;
    ref = t[0].index;
    scalar p = k;
    for (int s = 1; s < n; ++s) {
        const int si = t[s].index;
        if (c[si] < c[ref]) {
            p *= std::pow(maxS(c[ref], scalar(0)), t[sRef].exponent);
            ref = si;
            sRef = s;
        } else {
            p *= std::pow(maxS(c[si], scalar(0)), t[s].exponent);
        }
    }
    const scalar cr = maxS(c[ref], scalar(0));
    const scalar e = t[sRef].exponent;
    if (e < 1) {
        p = cr > kSmall ? p * std::pow(cr, e - 1) : scalar(0);
    } else {
        p *= std::pow(cr, e - 1);
    }
    return p;
}

// LU decomposition with implicit (row-scaled) partial pivoting and the
// substitutions, in place (Crout's method).
VELA_HD inline void luSolve(scalar* a, int m, scalar* b) {
    scalar vv[kMaxChemSpecies];
    int piv[kMaxChemSpecies];
    for (int i = 0; i < m; ++i) {
        scalar big = 0;
        for (int j = 0; j < m; ++j) {
            const scalar t = absS(a[i * m + j]);
            if (t > big) big = t;
        }
        vv[i] = big == 0 ? scalar(0) : scalar(1) / big;
    }
    for (int j = 0; j < m; ++j) {
        for (int i = 0; i < j; ++i) {
            scalar sum = a[i * m + j];
            for (int k = 0; k < i; ++k) sum -= a[i * m + k] * a[k * m + j];
            a[i * m + j] = sum;
        }
        int iMax = 0;
        scalar big = 0;
        for (int i = j; i < m; ++i) {
            scalar sum = a[i * m + j];
            for (int k = 0; k < j; ++k) sum -= a[i * m + k] * a[k * m + j];
            a[i * m + j] = sum;
            const scalar t = vv[i] * absS(sum);
            if (t >= big) {
                big = t;
                iMax = i;
            }
        }
        piv[j] = iMax;
        if (j != iMax) {
            for (int k = 0; k < m; ++k) {
                const scalar t = a[j * m + k];
                a[j * m + k] = a[iMax * m + k];
                a[iMax * m + k] = t;
            }
            vv[iMax] = vv[j];
        }
        if (a[j * m + j] == 0) a[j * m + j] = kSmall;
        if (j != m - 1) {
            const scalar r = scalar(1) / a[j * m + j];
            for (int i = j + 1; i < m; ++i) a[i * m + j] *= r;
        }
    }
    int ii = 0;
    for (int i = 0; i < m; ++i) {
        const int ip = piv[i];
        scalar sum = b[ip];
        b[ip] = b[i];
        if (ii != 0) {
            for (int j = ii - 1; j < i; ++j) sum -= a[i * m + j] * b[j];
        } else if (sum != 0) {
            ii = i + 1;
        }
        b[i] = sum;
    }
    for (int i = m - 1; i >= 0; --i) {
        scalar sum = b[i];
        for (int j = i + 1; j < m; ++j) sum -= a[i * m + j] * b[j];
        b[i] = sum / a[i * m + i];
    }
}

// The mixture of the species with mass weights w (specie operator+=,
// janaf += ; transport is not needed).
VELA_HD inline ThermoProperties massMixture(const ThermoProperties* sp, int n, const scalar* w) {
    ThermoProperties m = sp[0];
    scalar Ym = w[0];
    for (int k = 1; k < n; ++k) {
        const ThermoProperties& s = sp[k];
        const scalar Yk = w[k];
        const scalar Y1 = Ym;
        const scalar sumY = Ym + Yk;
        if (absS(sumY) > kSmall) m.W = sumY / (Ym / m.W + Yk / s.W);
        Ym = sumY;
        if (absS(Ym) > kSmall) {
            const scalar a = Y1 / Ym, b = Yk / Ym;
            m.Tlow = m.Tlow > s.Tlow ? m.Tlow : s.Tlow;
            m.Thigh = m.Thigh < s.Thigh ? m.Thigh : s.Thigh;
            for (int j = 0; j < 7; ++j) {
                m.hi[j] = a * m.hi[j] + b * s.hi[j];
                m.lo[j] = a * m.lo[j] + b * s.lo[j];
            }
        }
    }
    return m;
}

// Temperature from the absolute enthalpy (Newton, tolerance 1e-4 T0).
VELA_HD inline scalar THa(const ThermoProperties& m, scalar ha, scalar T0) {
    scalar Test = T0, Tnew = T0;
    const scalar Ttol = T0 * scalar(1e-4);
    int iter = 0;
    do {
        Test = Tnew;
        Tnew = m.limit(Test - (m.janafHa(Test) - ha) / m.janafCp(Test));
        if (iter++ > 100) return Test;
    } while (absS(Tnew - Test) > Ttol);
    return Tnew;
}

// One EulerImplicit step from c over min(deltaT, the stable step); returns
// the step taken and updates subDeltaT (the cell's chemical time step) and T.
VELA_HD inline scalar eulerImplicitStep(const ReactionData* reactions, int nR, const ThermoProperties* sp, int n,
                                        scalar* c, scalar& T, scalar deltaT, scalar& subDeltaT, scalar cTauChem,
                                        bool eqRateLimiter) {
    scalar RR[kMaxChemSpecies * kMaxChemSpecies];
    scalar w[kMaxChemSpecies];
    for (int i = 0; i < n * n; ++i) RR[i] = 0;
    for (int i = 0; i < n; ++i) c[i] = maxS(scalar(0), c[i]);
    scalar cTot = 0;
    for (int i = 0; i < n; ++i) cTot += c[i];
    for (int i = 0; i < n; ++i) w[i] = sp[i].W * c[i];
    const scalar ha = massMixture(sp, n, w).janafHa(T);
    const scalar deltaTEst = minS(deltaT, subDeltaT);
    for (int r = 0; r < nR; ++r) {
        const ReactionData& R = reactions[r];
        const scalar kf = arrhenius(R, T);
        int lRef, rRef;
        const scalar pf = sideRate(R.lhs, R.nl, kf, c, lRef);
        const scalar pr = sideRate(R.rhs, R.nr, scalar(0), c, rRef);
        const scalar omegai = pf * maxS(c[lRef], scalar(0)) - pr * maxS(c[rRef], scalar(0));
        scalar corr = 1;
        if (eqRateLimiter) corr = omegai < 0 ? scalar(1) / (1 + pr * deltaTEst) : scalar(1) / (1 + pf * deltaTEst);
        for (int s = 0; s < R.nl; ++s) {
            const int si = R.lhs[s].index;
            const scalar sl = R.lhs[s].stoich;
            RR[si * n + rRef] -= sl * pr * corr;
            RR[si * n + lRef] += sl * pf * corr;
        }
        for (int s = 0; s < R.nr; ++s) {
            const int si = R.rhs[s].index;
            const scalar sr = R.rhs[s].stoich;
            RR[si * n + lRef] -= sr * pf * corr;
            RR[si * n + rRef] += sr * pr * corr;
        }
    }
    scalar tMin = kGreat;
    for (int i = 0; i < n; ++i) {
        scalar d = 0;
        for (int j = 0; j < n; ++j) d -= RR[i * n + j] * c[j];
        if (d < -kSmall) {
            tMin = minS(tMin, -(c[i] + kSmall) / d);
        } else {
            d = maxS(d, kSmall);
            const scalar cm = maxS(cTot - c[i], scalar(1e-5));
            tMin = minS(tMin, cm / d);
        }
    }
    subDeltaT = cTauChem * tMin;
    deltaT = minS(deltaT, subDeltaT);
    for (int i = 0; i < n; ++i) {
        RR[i * n + i] += 1 / deltaT;
        c[i] = c[i] / deltaT;
    }
    luSolve(RR, n, c);
    for (int i = 0; i < n; ++i) c[i] = maxS(scalar(0), c[i]);
    for (int i = 0; i < n; ++i) w[i] = sp[i].W * c[i];
    T = THa(massMixture(sp, n, w), ha, T);
    return deltaT;
}

}  // namespace

// ============================================================== Chemistry

Chemistry::Chemistry(const fv::FvContext& ctx, const FluidThermo& thermo, const ChemistrySettings& settings)
    : ctx_(ctx), thermo_(thermo), settings_(settings) {
    const ThermoSettings& ts = thermo.settings();
    if (ts.mixture != "reactingMixture")
        io::refuse("thermophysicalProperties", ts.file + ": chemistry needs mixture reactingMixture");
    nSpecie_ = static_cast<int>(ts.species.size());
    if (nSpecie_ > kMaxChemSpecies)
        io::refuse("chemistry", "more than " + std::to_string(kMaxChemSpecies) + " species are not supported yet");
    reactions_.assign(readReactions(ts.reactions, ts.species));
    nCells_ = ctx.nCells();
    deltaTChem_ = Array<scalar>(nCells_);
    {
        scalar* d = deltaTChem_.data();
        const scalar v = settings.deltaTChemIni;
        parallel_for(nCells_, VELA_LAMBDA(label c) { d[c] = v; });
    }
    RR_ = Array<scalar>(static_cast<label>(nSpecie_) * nCells_);
    {
        scalar* r = RR_.data();
        parallel_for(RR_.size(), VELA_LAMBDA(label k) { r[k] = 0; });
    }
    std::vector<scalar> hc;
    for (const ThermoProperties& p : ts.speciesProps) hc.push_back(p.janafHc());
    Hc_.assign(hc);
}

void Chemistry::solve(scalar deltaT) {
    if (!settings_.on) return;
    const FluidThermo::MixtureView mv = thermo_.mixtureView();
    const ThermoProperties* sp = mv.species;
    const scalar* const* Y = mv.Yc;
    const int n = nSpecie_;
    const int nR = static_cast<int>(reactions_.size());
    const ReactionData* reactions = reactions_.data();
    const scalar* Tc = thermo_.T().internal().data();
    const scalar* pc = thermo_.p().internal().data();
    const scalar* psi = thermo_.psi().internal().data();
    scalar* dtChem = deltaTChem_.data();
    scalar* RR = RR_.data();
    const label nc = nCells_;
    const scalar Treact = settings_.Treact, dtMax = settings_.deltaTChemMax, cTau = settings_.cTauChem;
    const bool limiter = settings_.eqRateLimiter;
    parallel_for(
        nc, VELA_LAMBDA(label cell) {
            scalar Ti = Tc[cell];
            if (!(Ti > Treact)) {
                for (int i = 0; i < n; ++i) RR[static_cast<std::size_t>(i) * nc + cell] = 0;
                return;
            }
            const scalar rhoi = psi[cell] * pc[cell];
            scalar c[kMaxChemSpecies], c0[kMaxChemSpecies];
            for (int i = 0; i < n; ++i) {
                c[i] = rhoi * Y[i][cell] / sp[i].W;
                c0[i] = c[i];
            }
            scalar timeLeft = deltaT;
            scalar sub = dtChem[cell];
            while (timeLeft > kSmall) {
                const scalar dt = eulerImplicitStep(reactions, nR, sp, n, c, Ti, timeLeft, sub, cTau, limiter);
                timeLeft -= dt;
            }
            dtChem[cell] = minS(sub, dtMax);
            for (int i = 0; i < n; ++i) RR[static_cast<std::size_t>(i) * nc + cell] = (c[i] - c0[i]) * sp[i].W / deltaT;
        });
}

void Chemistry::Qdot(scalar* out) const {
    const label nc = nCells_;
    const int n = nSpecie_;
    const scalar* RR = RR_.data();
    const scalar* hc = Hc_.data();
    const bool on = settings_.on;
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar q = 0;
            if (on)
                for (int i = 0; i < n; ++i) q -= hc[i] * RR[static_cast<std::size_t>(i) * nc + c];
            out[c] = q;
        });
}

}  // namespace vela::thermo
