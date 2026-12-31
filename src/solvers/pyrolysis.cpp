// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/solvers/pyrolysis.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <functional>
#include <limits>
#include <map>
#include <ostream>
#include <sstream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_matrix.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/linalg/solver.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/fv_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/radiation.hpp"
#include "vela/thermo/fluid_thermo.hpp"

// The region is small (a few columns of cells next to a wall) and its
// algorithm is a sequence of per-column and per-cell host loops (the column
// walks of regionModel1D, the reaction rates, the mesh motion): the state
// lives on the host and only the enthalpy equation goes through the
// finite-volume operators and linear solvers.

namespace vela::solvers {

namespace {

constexpr double kSmall = 1e-15;  // OpenFOAM SMALL (double)

std::string fmt(double x, int precision = 6) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", precision, x);
    return buf;
}

// One solid specie (constIso / hConst / rhoConst / specie).
struct Solid {
    std::string name;
    double W = 0, kappa = 0, Cp = 0, Hf = 0, rho = 0;
    // Sensible enthalpy Cp (T - Tref) + Href: v2412 (and v2606) hConst,
    // Tref defaulting to Tstd; v1912's is Cp T (Tref = Href = 0).
    double Tref = 0, Href = 0;
    double hs(double T) const { return Cp * (T - Tref) + Href; }
};

// A mixture of solids as OpenFOAM's weighted sums build it
// (multiComponentMixture cellMixture / cellVolMixture): the first specie
// scaled by its weight, then += for each further one, each += mixing the
// properties with the accumulated weights.
struct Mix {
    double Y = 0, W = 0, kappa = 0, Cp = 0, Hf = 0, rho = 0;
    double Tref = 0, Href = 0;  // Tref is the first specie's (hConstThermo::operator+= keeps it)
    double hs(double T) const { return Cp * (T - Tref) + Href; }
};

Mix mixOf(const std::vector<Solid>& s, const std::vector<double>& w) {
    Mix m;
    m.Y = w[0];
    m.W = s[0].W;
    m.kappa = s[0].kappa;
    m.Cp = s[0].Cp;
    m.Hf = s[0].Hf;
    m.rho = s[0].rho;
    m.Tref = s[0].Tref;
    m.Href = s[0].Href;
    for (std::size_t n = 1; n < s.size(); ++n) {
        const double Y1 = m.Y, Y2 = w[n];
        const double Y = Y1 + Y2;
        if (std::abs(Y) > kSmall) m.W = Y / (Y1 / m.W + Y2 / s[n].W);
        m.Y = Y;
        if (std::abs(Y) > kSmall) {
            const double a = Y1 / Y, b = Y2 / Y;
            m.rho = a * m.rho + b * s[n].rho;
            m.Cp = a * m.Cp + b * s[n].Cp;
            m.Hf = a * m.Hf + b * s[n].Hf;
            m.Href = a * m.Href + b * s[n].Href;
            m.kappa = a * m.kappa + b * s[n].kappa;
        }
    }
    return m;
}

// Volume-fraction weights Y_i/rho_i / sum(Y/rho) (cellVolMixture).
std::vector<double> volWeights(const std::vector<Solid>& s, const std::vector<double>& Y) {
    double rhoInv = 0;
    for (std::size_t i = 0; i < s.size(); ++i) rhoInv += Y[i] / s[i].rho;
    std::vector<double> w(s.size());
    for (std::size_t i = 0; i < s.size(); ++i) w[i] = Y[i] / s[i].rho / rhoInv;
    return w;
}

// Temperature from the sensible enthalpy Cp (T - Tref) + Href
// (species::thermo::T: Newton with relative tolerance 1e-4, at most 100
// iterations).
double THs(const Mix& m, double h, double T0) {
    const double Cp = m.Cp;
    thermo::ThermoProperties tp;
    tp.Tref = static_cast<scalar>(m.Tref);
    tp.heRef = static_cast<scalar>(m.Href);
    tp.capacity = thermo::ThermoProperties::hConst;
    tp.eos = thermo::ThermoProperties::rhoConst;
    tp.transport = thermo::ThermoProperties::constIso;
    tp.c = static_cast<scalar>(Cp);
    const scalar T = tp.THE(static_cast<scalar>(h), 0, static_cast<scalar>(T0));
    if (T < 0)
        throw std::runtime_error("pyrolysis: temperature iteration did not converge (negative temperature or more "
                                 "than 100 Newton iterations)");
    return T;
}

// hConst reads, since v2012, Tref (default Tstd) and Href (default 0);
// v1912 and v2006 neither.
void readSensibleReference(const io::Dictionary& td, Solid& s) {
    if (!io::esiSince(2012)) return;
    s.Tref = td.getOrDefault<double>("Tref", 298.15);
    s.Href = td.getOrDefault<double>("Href", 0.0);
}

struct SpecieCoeff {
    int index = -1;
    bool gas = false;
    double stoich = 1, exponent = 1;
};

// irreversibleArrheniusSolidReaction.
struct SolidReaction {
    std::string text;
    double A = 0, Ta = 0, Tcrit = 0;
    std::vector<SpecieCoeff> lhs, rhs;
};

// "PMMA = gas", "wood = 0.8 char + gas^1": OpenFOAM's specieCoeffs (an
// optional stoichiometric coefficient, the exponent defaulting to it).
std::vector<SpecieCoeff> parseSide(const std::string& side, const std::vector<std::string>& solids,
                                   const std::vector<std::string>& gases, const std::string& where) {
    std::vector<SpecieCoeff> out;
    std::istringstream is(side);
    std::string tok;
    std::vector<std::string> toks;
    while (is >> tok) toks.push_back(tok);
    std::size_t i = 0;
    while (i < toks.size()) {
        if (toks[i] == "+") {
            ++i;
            continue;
        }
        SpecieCoeff c;
        std::string name = toks[i];
        char* end = nullptr;
        const double num = std::strtod(name.c_str(), &end);
        if (end != name.c_str() && *end == '\0') {
            c.stoich = num;
            if (++i >= toks.size()) throw std::runtime_error(where + ": coefficient without a specie");
            name = toks[i];
        } else if (end != name.c_str()) {
            c.stoich = num;
            name = std::string(end);
        }
        c.exponent = c.stoich;
        if (const std::size_t k = name.find('^'); k != std::string::npos) {
            c.exponent = std::stod(name.substr(k + 1));
            name = name.substr(0, k);
        }
        const auto si = std::find(solids.begin(), solids.end(), name);
        const auto gi = std::find(gases.begin(), gases.end(), name);
        if (si != solids.end()) {
            c.index = static_cast<int>(si - solids.begin());
        } else if (gi != gases.end()) {
            c.index = static_cast<int>(gi - gases.begin());
            c.gas = true;
        } else {
            throw std::runtime_error(where + ": unknown specie " + name);
        }
        out.push_back(c);
        ++i;
    }
    return out;
}

// The stiff extrapolation ODE integrator of the solid chemistry
// (useChemistrySolvers true, chemistrySolver ode, solver seulex): linearly
// implicit Euler steps on the sequence 2, 3, 4, 6, 8, ... with polynomial
// extrapolation and order/step control, in double precision on the host,
// following OpenFOAM v1912's ODESolver::solve and seulex step by step so the
// solid concentrations match it to round-off. The integrator keeps its state
// (theta, target order) from call to call as OpenFOAM's one solver object does.
class SolidSeulex {
public:
    using Derivs = std::function<void(const std::vector<double>&, std::vector<double>&)>;
    using Jacobian = std::function<void(const std::vector<double>&, std::vector<double>&)>;  // row-major n*n

    void init(int n, double absTol, double relTol, int maxSteps) {
        n_ = n;
        absTol_ = absTol;
        relTol_ = relTol;
        maxSteps_ = maxSteps;
        jacRedo_ = std::min(1e-4, relTol);
        theta_ = 2 * jacRedo_;
        nSeq_[0] = 2;
        nSeq_[1] = 3;
        for (int i = 2; i < iMaxx; ++i) nSeq_[i] = 2 * nSeq_[i - 2];
        const double cpuFunc = 1, cpuJac = 5, cpuLU = 1, cpuSolve = 1;
        cpu_[0] = cpuJac + cpuLU + nSeq_[0] * (cpuFunc + cpuSolve);
        for (int k = 0; k < kMaxx; ++k) cpu_[k + 1] = cpu_[k] + (nSeq_[k + 1] - 1) * (cpuFunc + cpuSolve) + cpuLU;
        for (int k = 0; k < iMaxx; ++k)
            for (int l = 0; l < k; ++l) coeff_[k][l] = 1 / (double(nSeq_[k]) / nSeq_[l] - 1);
        const std::size_t un = static_cast<std::size_t>(n);
        table_.assign(static_cast<std::size_t>(kMaxx) * un, 0.0);
        dfdy_.assign(un * un, 0.0);
        a_.assign(un * un, 0.0);
        vv_.assign(un, 0.0);
        piv_.assign(un, 0);
        y0_.assign(un, 0.0);
        ySeq_.assign(un, 0.0);
        scale_.assign(un, 0.0);
        dy_.assign(un, 0.0);
        yTemp_.assign(un, 0.0);
        dydx_.assign(un, 0.0);
    }

    // ODESolver::solve(xStart, xEnd, y, dxTry).
    void solve(double xStart, double xEnd, std::vector<double>& y, double& dxTry, const Derivs& f,
               const Jacobian& jac) {
        Step step(dxTry);
        double x = xStart;
        for (int nStep = 0; nStep < maxSteps_; ++nStep) {
            const double dxTry0 = step.dxTry;
            step.reject = false;
            if ((x + step.dxTry - xEnd) * (x + step.dxTry - xStart) > 0) {
                step.last = true;
                step.dxTry = xEnd - x;
            }
            const double xOld = x;
            stepOnce(x, y, step, f, jac);
            step.dxDid = x - xOld;
            if ((x - xEnd) * (xEnd - xStart) >= 0) {
                if (nStep > 0 && step.last) step.dxTry = dxTry0;
                dxTry = step.dxTry;
                return;
            }
            step.first = false;
            if (step.reject) step.prevReject = true;
        }
        throw std::runtime_error("pyrolysis solid chemistry: ODE integration steps greater than maximum " +
                                 std::to_string(maxSteps_));
    }

private:
    static constexpr int kMaxx = 12, iMaxx = kMaxx + 1;
    static constexpr double SMALL = 1e-15, GREAT = 1e15;
    static constexpr double stepFactor1 = 0.6, stepFactor2 = 0.93, stepFactor3 = 0.1, stepFactor4 = 4,
                            stepFactor5 = 0.5, kFactor1 = 0.7, kFactor2 = 0.9;
    struct Step {
        bool forward;
        double dxTry, dxDid = 0;
        bool first = true, last = false, reject = false, prevReject = false;
        explicit Step(double dx) : forward(dx > 0), dxTry(dx) {}
    };

    int n_ = 0, maxSteps_ = 10000, kTarg_ = 1;
    double absTol_ = 0, relTol_ = 0, jacRedo_ = 0, theta_ = 0;
    int nSeq_[iMaxx] = {};
    double cpu_[iMaxx] = {}, coeff_[iMaxx][iMaxx] = {}, dxOpt_[iMaxx] = {}, temp_[iMaxx] = {};
    std::vector<double> table_, dfdy_, a_, vv_, y0_, ySeq_, scale_, dy_, yTemp_, dydx_;
    std::vector<int> piv_;

    double& tab(int k, int i) { return table_[static_cast<std::size_t>(k * n_ + i)]; }
    double& A(int i, int j) { return a_[static_cast<std::size_t>(i * n_ + j)]; }

    // LU decomposition with implicit (row-scaled) partial pivoting (Crout).
    void luDecompose() {
        const int m = n_;
        for (int i = 0; i < m; ++i) {
            double big = 0;
            for (int j = 0; j < m; ++j)
                if (std::abs(A(i, j)) > big) big = std::abs(A(i, j));
            if (big == 0) throw std::runtime_error("pyrolysis solid chemistry: singular matrix");
            vv_[static_cast<std::size_t>(i)] = 1.0 / big;
        }
        for (int j = 0; j < m; ++j) {
            for (int i = 0; i < j; ++i) {
                double sum = A(i, j);
                for (int k = 0; k < i; ++k) sum -= A(i, k) * A(k, j);
                A(i, j) = sum;
            }
            int iMax = 0;
            double big = 0;
            for (int i = j; i < m; ++i) {
                double sum = A(i, j);
                for (int k = 0; k < j; ++k) sum -= A(i, k) * A(k, j);
                A(i, j) = sum;
                const double t = vv_[static_cast<std::size_t>(i)] * std::abs(sum);
                if (t >= big) {
                    big = t;
                    iMax = i;
                }
            }
            piv_[static_cast<std::size_t>(j)] = iMax;
            if (j != iMax) {
                for (int k = 0; k < m; ++k) std::swap(A(j, k), A(iMax, k));
                vv_[static_cast<std::size_t>(iMax)] = vv_[static_cast<std::size_t>(j)];
            }
            if (A(j, j) == 0) A(j, j) = SMALL;
            if (j != m - 1) {
                const double r = 1.0 / A(j, j);
                for (int i = j + 1; i < m; ++i) A(i, j) *= r;
            }
        }
    }

    void luBacksubstitute(std::vector<double>& b) {
        const int m = n_;
        int ii = 0;
        for (int i = 0; i < m; ++i) {
            const std::size_t ip = static_cast<std::size_t>(piv_[static_cast<std::size_t>(i)]);
            double sum = b[ip];
            b[ip] = b[static_cast<std::size_t>(i)];
            if (ii != 0) {
                for (int j = ii - 1; j < i; ++j) sum -= A(i, j) * b[static_cast<std::size_t>(j)];
            } else if (sum != 0) {
                ii = i + 1;
            }
            b[static_cast<std::size_t>(i)] = sum;
        }
        for (int i = m - 1; i >= 0; --i) {
            double sum = b[static_cast<std::size_t>(i)];
            for (int j = i + 1; j < m; ++j) sum -= A(i, j) * b[static_cast<std::size_t>(j)];
            b[static_cast<std::size_t>(i)] = sum / A(i, i);
        }
    }

    // seulex::seul: nSeq[k] linearly implicit Euler steps over dxTot.
    bool seul(const std::vector<double>& y0, double dxTot, int k, std::vector<double>& y,
              const std::vector<double>& scale, const Derivs& f) {
        const int nSteps = nSeq_[k];
        const double dx = dxTot / nSteps;
        const std::size_t un = static_cast<std::size_t>(n_);
        for (int i = 0; i < n_; ++i) {
            for (int j = 0; j < n_; ++j) A(i, j) = -dfdy_[static_cast<std::size_t>(i * n_ + j)];
            A(i, i) += 1 / dx;
        }
        luDecompose();
        f(y0, dy_);
        luBacksubstitute(dy_);
        yTemp_ = y0;
        for (int nn = 1; nn < nSteps; ++nn) {
            for (std::size_t i = 0; i < un; ++i) yTemp_[i] += dy_[i];
            if (nn == 1 && k <= 1) {
                double dy1 = 0;
                for (std::size_t i = 0; i < un; ++i) dy1 += (dy_[i] / scale[i]) * (dy_[i] / scale[i]);
                dy1 = std::sqrt(dy1);
                f(yTemp_, dydx_);
                for (std::size_t i = 0; i < un; ++i) dy_[i] = dydx_[i] - dy_[i] / dx;
                luBacksubstitute(dy_);
                const double denom = std::min(1.0, dy1 + SMALL);
                double dy2 = 0;
                for (std::size_t i = 0; i < un; ++i) {
                    if (std::abs(dy_[i]) > scale[i] * denom) {
                        theta_ = 1;
                        return false;
                    }
                    dy2 += (dy_[i] / scale[i]) * (dy_[i] / scale[i]);
                }
                dy2 = std::sqrt(dy2);
                theta_ = dy2 / denom;
                if (theta_ > 1) return false;
            }
            f(yTemp_, dy_);
            luBacksubstitute(dy_);
        }
        for (std::size_t i = 0; i < un; ++i) y[i] = yTemp_[i] + dy_[i];
        return true;
    }

    void extrapolate(int k, std::vector<double>& y) {
        for (int j = k - 1; j > 0; --j)
            for (int i = 0; i < n_; ++i) tab(j - 1, i) = tab(j, i) + coeff_[k][j] * (tab(j, i) - tab(j - 1, i));
        for (int i = 0; i < n_; ++i)
            y[static_cast<std::size_t>(i)] = tab(0, i) + coeff_[k][0] * (tab(0, i) - y[static_cast<std::size_t>(i)]);
    }

    // seulex::solve(x, y, step): one step with order and step-size control.
    void stepOnce(double& x, std::vector<double>& y, Step& step, const Derivs& f, const Jacobian& jac) {
        const std::size_t un = static_cast<std::size_t>(n_);
        temp_[0] = GREAT;
        double dx = step.dxTry;
        y0_ = y;
        dxOpt_[0] = std::abs(0.1 * dx);
        if (step.first || step.prevReject) theta_ = 2 * jacRedo_;
        if (step.first) {
            const double logTol = -std::log10(relTol_ + absTol_) * 0.6 + 0.5;
            kTarg_ = std::max(1, std::min(kMaxx - 1, int(logTol)));
        }
        for (std::size_t i = 0; i < un; ++i) scale_[i] = absTol_ + relTol_ * std::abs(y[i]);
        bool jacUpdated = false;
        if (theta_ > jacRedo_) {
            jac(y, dfdy_);
            jacUpdated = true;
        }
        int k = 0;
        double dxNew = std::abs(dx);
        bool firstk = true;
        while (firstk || step.reject) {
            dx = step.forward ? dxNew : -dxNew;
            firstk = false;
            step.reject = false;
            double errOld = 0;
            for (k = 0; k <= kTarg_ + 1; ++k) {
                if (!seul(y0_, dx, k, ySeq_, scale_, f)) {
                    step.reject = true;
                    dxNew = std::abs(dx) * stepFactor5;
                    break;
                }
                if (k == 0)
                    y = ySeq_;
                else
                    for (int i = 0; i < n_; ++i) tab(k - 1, i) = ySeq_[static_cast<std::size_t>(i)];
                if (k != 0) {
                    extrapolate(k, y);
                    double err = 0;
                    for (int i = 0; i < n_; ++i) {
                        const std::size_t ui = static_cast<std::size_t>(i);
                        scale_[ui] = absTol_ + relTol_ * std::abs(y0_[ui]);
                        const double e = (y[ui] - tab(0, i)) / scale_[ui];
                        err += e * e;
                    }
                    err = std::sqrt(err / n_);
                    if (err > 1 / SMALL || (k > 1 && err >= errOld)) {
                        step.reject = true;
                        dxNew = std::abs(dx) * stepFactor5;
                        break;
                    }
                    errOld = std::min(4 * err, 1.0);
                    const double expo = 1.0 / (k + 1);
                    const double facmin = std::pow(stepFactor3, expo);
                    double fac;
                    if (err == 0) {
                        fac = 1 / facmin;
                    } else {
                        fac = stepFactor2 / std::pow(err / stepFactor1, expo);
                        fac = std::max(facmin / stepFactor4, std::min(1 / facmin, fac));
                    }
                    dxOpt_[k] = std::abs(dx * fac);
                    temp_[k] = cpu_[k] / dxOpt_[k];
                    if ((step.first || step.last) && err <= 1) break;
                    if (k == kTarg_ - 1 && !step.prevReject && !step.first && !step.last) {
                        if (err <= 1) break;
                        if (err > nSeq_[kTarg_] * nSeq_[kTarg_ + 1] * 4) {
                            step.reject = true;
                            kTarg_ = k;
                            if (kTarg_ > 1 && temp_[k - 1] < kFactor1 * temp_[k]) --kTarg_;
                            dxNew = dxOpt_[kTarg_];
                            break;
                        }
                    }
                    if (k == kTarg_) {
                        if (err <= 1) break;
                        if (err > nSeq_[k + 1] * 2) {
                            step.reject = true;
                            if (kTarg_ > 1 && temp_[k - 1] < kFactor1 * temp_[k]) --kTarg_;
                            dxNew = dxOpt_[kTarg_];
                            break;
                        }
                    }
                    if (k == kTarg_ + 1) {
                        if (err > 1) {
                            step.reject = true;
                            if (kTarg_ > 1 && temp_[kTarg_ - 1] < kFactor1 * temp_[kTarg_]) --kTarg_;
                            dxNew = dxOpt_[kTarg_];
                        }
                        break;
                    }
                }
            }
            if (step.reject) {
                step.prevReject = true;
                if (!jacUpdated) {
                    theta_ = 2 * jacRedo_;
                    jac(y, dfdy_);
                    jacUpdated = true;
                }
            }
        }
        step.dxDid = dx;
        x += dx;
        int kopt;
        if (k == 1) {
            kopt = 2;
        } else if (k <= kTarg_) {
            kopt = k;
            if (temp_[k - 1] < kFactor1 * temp_[k])
                kopt = k - 1;
            else if (temp_[k] < kFactor2 * temp_[k - 1])
                kopt = std::min(k + 1, kMaxx - 1);
        } else {
            kopt = k - 1;
            if (k > 2 && temp_[k - 2] < kFactor1 * temp_[k - 1]) kopt = k - 2;
            if (temp_[k] < kFactor2 * temp_[kopt]) kopt = std::min(k, kMaxx - 1);
        }
        if (step.prevReject) {
            kTarg_ = std::min(kopt, k);
            dxNew = std::min(std::abs(dx), dxOpt_[kTarg_]);
            step.prevReject = false;
        } else {
            if (kopt <= k) {
                dxNew = dxOpt_[kopt];
            } else {
                if (k < kTarg_ && temp_[k] < kFactor2 * temp_[k - 1])
                    dxNew = dxOpt_[k] * cpu_[kopt + 1] / cpu_[k];
                else
                    dxNew = dxOpt_[k] * cpu_[kopt] / cpu_[k];
            }
            kTarg_ = kopt;
        }
        step.dxTry = step.forward ? dxNew : -dxNew;
    }
};

void markAll(const io::Dictionary& d) {
    for (const io::Entry* e : d.entries()) {
        e->markUsed();
        if (e->isDict()) markAll(e->dict());
    }
}

}  // namespace


struct Pyrolysis::Impl {
    std::ostream* log = nullptr;
    std::string region, zone;
    int precision = 6;
    std::unique_ptr<io::Case> rc;
    PolyMesh pm;       // current (moved) region mesh
    MeshGeometry geo;  // its geometry, PolyMesh numbering
    std::unique_ptr<FvMesh> rmesh;
    std::unique_ptr<fv::FvContext> ctx;
    std::vector<label> fvFace;  // PolyMesh face -> FvMesh face (-1: empty patch)
    // Decomposed runs: the processor faces are coupled faces whose
    // neighbours are ghost cells (nCells + haloOffset + slot).
    std::shared_ptr<const parallel::ProcessorHalo> halo;
    label haloOffset = 0;
    bool moved = false;

    // Controls.
    label nNonOrthCorr = 0;
    double maxDi = 10, minimumDelta = 1e-4, hRelax = -1;
    bool qrHSource = false, moveMesh = false, chemistry = true, infoOutput = true;
    fv::LaplacianScheme lapAlpha, lapKappa;
    bool harmonicAlpha = false, harmonicKappa = false;

    // Thermo and chemistry.
    std::vector<Solid> solids;
    std::vector<std::string> gases;
    std::vector<SolidReaction> reactions;
    std::vector<double> emissivity, absorptivity;  // per solid listed in radiationProperties
    std::vector<int> radSpecies;                   // the solids listed there, in order

    // Fields: device fields for the operators, host copies (cells, then
    // boundary faces in FvMesh numbering) for the rest.
    io::FieldData Tdata, pdata, qrData;
    std::vector<io::FieldData> Ydata, Y0data;
    std::unique_ptr<fv::volScalarField> T, h, p, qr;
    std::vector<std::unique_ptr<fv::volScalarField>> Y;
    std::vector<double> TC, TB, hC, hB;
    std::vector<std::vector<double>> YC, YB;
    std::vector<double> pC, pB;
    std::vector<double> rhoTC, rhoTB;    // thermo rho
    std::vector<double> alphaC, alphaB;  // thermo alpha
    std::vector<double> rhoC, rhoB;      // the pyrolysis model's rho
    std::vector<double> qrC, qrB;
    std::vector<std::vector<double>> Ys0;  // per solid, cells
    std::vector<std::vector<double>> RRs, RRg;
    std::vector<double> Qdot;  // chemistryQdot
    std::vector<char> reacting;
    std::vector<double> phiGas;  // per face, set on the coupled patches
    void updatePhiGas();
    // useChemistrySolvers true: the ODE solution of the solid chemistry.
    bool useOde = false;
    double deltaTChemIni = 0, odeAbsTol = 1e-15, odeRelTol = 1e-4;
    int odeMaxSteps = 10000;
    std::vector<double> deltaTChem;  // per cell, the integrator's last step
    SolidSeulex ode;
    enum TKinds : int { tOther = 0, tFixed = 1, tZeroGradient = 2, tIncident = 3, tCoupled = 4, tExternal = 5 };
    // pyrolysisModel thermo: heat conduction in a pure solid (no chemistry,
    // no species, no mesh motion).
    bool thermoModel = false;
    double timeValue = 0;  // the gas's current time (Function1 conditions)
    // externalWallHeatFluxTemperature (mode coefficient) patches.
    struct ExternalWall {
        std::vector<double> h;
        std::unique_ptr<fv::Function1<scalar>> Ta;
        double solidRes = 0, emissivity = 0, relaxation = 1;
    };
    std::vector<ExternalWall> extWall;  // per patch
    std::vector<int> TKind;                       // per patch
    std::vector<std::vector<double>> qrIncident;  // per patch (fixedIncidentRadiation)
    std::vector<int> qrKind;                      // per patch: 0 zeroGradient, 1 assigned (fixedValue, calculated)
    std::unique_ptr<linalg::LinearSolver> hSolver, YSolver, rhoSolver;

    // Coupling to the gas: each mapped patch of the region and the gas
    // patch it samples (nearest face centres both ways).
    struct Link {
        label patch = -1;     // region FvMesh patch
        label gasPatch = -1;  // gas FvMesh patch
        std::vector<label> toGas;    // per region patch face: the gas patch face it samples
        std::vector<label> fromGas;  // per gas patch face: the region patch face it samples
        // Decomposed runs: toGas and fromGas index the other side's patch
        // faces of all processors, in processor order (collective sampling).
        bool global = false;
        // phiGas on the region patch (of all processors): gathered when it
        // changes, because the gas conditions that sample it skip processors
        // without wall faces.
        std::vector<double> phiGas;
    };
    std::vector<Link> links;
    void gatherPhiGas(Link& l) const {
        const Patch& pp = patch(l.patch);
        const auto first = phiGas.begin() + pp.start;
        l.phiGas = gathered(std::vector<double>(first, first + pp.size), l.global);
    }
    std::vector<char> qrNbr;  // per patch: the coupled condition adds the gas qr
    Pyrolysis::GasDataFn gasData;
    // filmPyrolysisRadiativeCoupledMixed patches: the wet/dry thicknesses,
    // the convective scaling and the refGradient (never changed by it).
    struct FilmBC {
        bool on = false;
        double dry = 0, wet = 0, scaling = 1;
        std::vector<double> refGrad;
        // A restart's written refValue and valueFraction: OpenFOAM's first
        // fvc::laplacian(kappa, T) takes the snGrad from them (mixed snGrad),
        // before the condition updates; the written value is THE(h) instead.
        std::vector<double> fileRefValue, fileValueFraction;
    };
    std::vector<FilmBC> filmBC;  // per patch
    std::string filmRegion;
    Pyrolysis::FilmDataFn filmData;
    const Link* linkOfPatch(label i) const {
        for (const Link& l : links)
            if (l.patch == i) return &l;
        return nullptr;
    }
    const Link& linkOfGas(label gp) const {
        for (const Link& l : links)
            if (l.gasPatch == gp) return l;
        throw std::runtime_error("pyrolysis region " + region + ": no mapped patch sampled by gas patch " +
                                 std::to_string(gp));
    }

    // Host copies of the FvMesh geometry and addressing.
    std::vector<label> owner, neighbour;
    std::vector<double> V, weights, deltaCoeffs, magSf;
    std::vector<Vec3> Cf, C;
    std::vector<double> meshPhi;  // swept volume / dt of the last move (FvMesh faces)

    // Columns (regionModel1D::initialise), PolyMesh numbering.
    std::vector<label> coupledPatches;  // PolyMesh patch indices
    std::vector<std::vector<label>> colFaces, colCells;
    std::vector<label> colOpposite;
    std::vector<double> nMagSf;  // FvMesh faces

    double addedGasMass = 0, lostSolidMass = 0, totalHeatRR = 0;

    std::ostream& out() { return *log; }
    label nc() const { return ctx->nCells(); }
    label nb() const { return ctx->nBoundaryFaces(); }
    label nf() const { return ctx->nFaces(); }
    label ni() const { return ctx->nInternalFaces(); }
    // Internal faces of the region's own mesh (decomposed: without the
    // processor faces, which follow them as coupled faces).
    label nPolyInternal() const { return rmesh->nPolyInternalFaces(); }
    // Cell values with the ghost cells of the processor faces filled from
    // the neighbouring processors (the values themselves without them).
    std::vector<double> withHalo(const std::vector<double>& cells) const {
        if (!halo) return cells;
        const std::size_t n = static_cast<std::size_t>(nc());
        Array<double> a(nc() + rmesh->nGhosts());
        std::vector<double> x(static_cast<std::size_t>(nc() + rmesh->nGhosts()), 0.0);
        std::copy(cells.begin(), cells.begin() + static_cast<std::ptrdiff_t>(n), x.begin());
        a.assign(x);
        halo->update(a.data(), haloOffset);
        return a.toHost();
    }
    // A gas or region patch's values, of every processor in a global link.
    template <class V>
    static V gathered(const V& local, bool global) {
        return global ? parallel::allGathervOf(local) : local;
    }
    const Patch& patch(label i) const { return ctx->patches()[static_cast<std::size_t>(i)]; }
    label faceCell(label b) const { return owner[static_cast<std::size_t>(ni() + b)]; }

    std::vector<double> cellY(label c) const {
        std::vector<double> y(solids.size());
        for (std::size_t i = 0; i < solids.size(); ++i) y[i] = YC[i][static_cast<std::size_t>(c)];
        return y;
    }
    std::vector<double> faceY(label b) const {
        std::vector<double> y(solids.size());
        for (std::size_t i = 0; i < solids.size(); ++i) y[i] = YB[i][static_cast<std::size_t>(b)];
        return y;
    }
    Mix massMix(const std::vector<double>& y) const { return mixOf(solids, y); }
    Mix volMix(const std::vector<double>& y) const { return mixOf(solids, volWeights(solids, y)); }

    void refreshGeometry();
    void initColumns();
    void calculateThermo();
    void chemistryCalculate();
    void chemistrySolve(double deltaT);
    std::vector<double> omega(const std::vector<double>& c, double T, std::size_t cell, bool updateC0);
    std::vector<label> moveMeshColumns(const std::vector<double>& deltaV, double deltaT);
    void updateqr();
    void solveContinuity(double deltaT);
    void solveSpecies(double deltaT, const std::vector<double>& rho0, const std::vector<std::vector<double>>& Y0,
                      const std::vector<double>& V0);
    void solveEnergy(double deltaT, const std::vector<double>& rho0, const std::vector<double>& h0,
                     const std::vector<double>& V0);
    // Wall values whose snGrad is that of the mixed coefficients read at a
    // restart, for the first step's explicit terms.
    std::vector<scalar> TBrestart;
    bool firstEnergy = true;  // no energy equation solved yet
    void energyBoundaries();
    void coupledBoundary(label patchi);
    void externalBoundary(label patchi);
    std::vector<double> emission(bool absorption) const;  // greyMeanSolidAbsorptionEmission, cells
    void pushT();
    void pushH();
    void pushY(std::size_t i);
    void logSolve(const std::vector<linalg::SolverPerformance>& perf) {
        for (const auto& pf : perf) out() << pf.str(precision) << "\n";
    }
    // A matrix without off-diagonal coefficients: OpenFOAM picks its
    // diagonal solver whatever fvSolution names (psi = source/diag, zero
    // residuals, no iterations).
    void solveDiagonal(fv::volScalarField& psi, const std::vector<double>& d, const std::vector<double>& s) {
        std::vector<scalar> x(d.size());
        for (std::size_t c = 0; c < d.size(); ++c) x[c] = static_cast<scalar>(s[c] / d[c]);
        psi.setInternal(x);
        psi.correctBoundaryConditions();
        out() << "diagonal:  Solving for " << psi.name()
              << ", Initial residual = 0, Final residual = 0, No Iterations 0\n";
    }
};

namespace {

template <class Vec>
std::vector<scalar> toScalar(const Vec& v) {
    return std::vector<scalar>(v.begin(), v.end());
}
template <class Vec>
std::vector<double> toDouble(const Vec& v) {
    return std::vector<double>(v.begin(), v.end());
}

void setBoundary(fv::volScalarField& f, const std::vector<double>& b) {
    if (!b.empty()) f.boundary().assign(toScalar(b));
}

// Matrix of psi with only a diagonal and a source (the time derivative
// built from host values).
void addDiagSource(fv::fvScalarMatrix& M, const std::vector<double>& diag, const std::vector<double>& src) {
    const std::size_t n = diag.size();
    std::vector<scalar> d(n), s(n);
    mem::copyBackendToHost(d.data(), M.ldu().diag().data(), n * sizeof(scalar));
    mem::copyBackendToHost(s.data(), M.source().data(), n * sizeof(scalar));
    for (std::size_t c = 0; c < n; ++c) {
        d[c] = static_cast<scalar>(d[c] + diag[c]);
        s[c] = static_cast<scalar>(s[c] + src[c]);
    }
    mem::copyHostToBackend(M.ldu().diag().data(), d.data(), n * sizeof(scalar));
    mem::copyHostToBackend(M.source().data(), s.data(), n * sizeof(scalar));
}

}  // namespace

void Pyrolysis::Impl::pushT() {
    T->setInternal(toScalar(TC));
    setBoundary(*T, TB);
}
void Pyrolysis::Impl::pushH() {
    h->setInternal(toScalar(hC));
    setBoundary(*h, hB);
}
void Pyrolysis::Impl::pushY(std::size_t i) {
    Y[i]->setInternal(toScalar(YC[i]));
    setBoundary(*Y[i], YB[i]);
}

void Pyrolysis::Impl::refreshGeometry() {
    const FvMeshView m = rmesh->view();
    const auto host = [](const auto* p, label n) {
        using T = std::remove_const_t<std::remove_pointer_t<decltype(p)>>;
        std::vector<T> v(static_cast<std::size_t>(n));
        if (n > 0) mem::copyBackendToHost(v.data(), p, static_cast<std::size_t>(n) * sizeof(T));
        return v;
    };
    owner = host(m.owner, m.nFaces);
    neighbour = host(m.neighbour, m.nInternalFaces);
    V = toDouble(host(m.V, m.nCells));
    weights = toDouble(host(m.weights, m.nFaces));
    deltaCoeffs = toDouble(host(m.deltaCoeffs, m.nFaces));
    magSf = toDouble(host(m.magSf, m.nFaces));
    Cf = host(m.Cf, m.nFaces);
    C = host(m.C, m.nCells);
    geo = computeGeometry(pm);
}

// regionModel1D::initialise: from each face of the coupled patches, the
// cells of its column through the opposing faces, and nMagSf = Sf & n.
void Pyrolysis::Impl::initColumns() {
    // Cells' faces (PolyMesh).
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(pm.nCells));
    for (label f = 0; f < pm.nFaces(); ++f) {
        cellFaces[static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(f)])].push_back(f);
        if (f < pm.nInternalFaces()) cellFaces[static_cast<std::size_t>(pm.neighbour[static_cast<std::size_t>(f)])].push_back(f);
    }
    const auto opposing = [&](label c, label f) {
        // cell::opposingFaceLabel: the face with the same number of points
        // sharing none with f.
        const label* fv = pm.face(f);
        const label n = pm.faceSize(f);
        label found = -1;
        for (label g : cellFaces[static_cast<std::size_t>(c)]) {
            if (g == f || pm.faceSize(g) != n) continue;
            bool shared = false;
            const label* gv = pm.face(g);
            for (label a = 0; a < n && !shared; ++a)
                for (label b = 0; b < n && !shared; ++b) shared = fv[a] == gv[b];
            if (shared) continue;
            if (found >= 0)
                throw std::runtime_error("region " + region + ": cell " + std::to_string(c) +
                                         " has more than one face opposite face " + std::to_string(f));
            found = g;
        }
        if (found < 0)
            throw std::runtime_error("region " + region + ": cell " + std::to_string(c) + " has no face opposite face " +
                                     std::to_string(f) + " (the region must be a mesh of 1-D columns)");
        return found;
    };
    for (label pi : coupledPatches) {
        const Patch& pp = pm.patches[static_cast<std::size_t>(pi)];
        for (label k = 0; k < pp.size; ++k) {
            label f = pp.start + k, c = -1;
            std::vector<label> faces, cells;
            do {
                const label own = pm.owner[static_cast<std::size_t>(f)];
                c = own != c ? own : pm.neighbour[static_cast<std::size_t>(f)];
                cells.push_back(c);
                faces.push_back(f);
                f = opposing(c, f);
            } while (f < pm.nInternalFaces());
            colOpposite.push_back(f);
            colFaces.push_back(std::move(faces));
            colCells.push_back(std::move(cells));
        }
    }
    nMagSf.assign(static_cast<std::size_t>(nf()), 0.0);
    std::size_t col = 0;
    for (label pi : coupledPatches) {
        const Patch& pp = pm.patches[static_cast<std::size_t>(pi)];
        for (label k = 0; k < pp.size; ++k, ++col) {
            const label f0 = pp.start + k;
            const Vec3 a = geo.faceAreas[static_cast<std::size_t>(f0)];
            const Vec3 n = a / mag(a);
            const label g0 = fvFace[static_cast<std::size_t>(f0)];
            nMagSf[static_cast<std::size_t>(g0)] = static_cast<double>(dot(a, n));
            const auto& faces = colFaces[col];
            for (std::size_t i = 1; i < faces.size(); ++i) {
                const label g = fvFace[static_cast<std::size_t>(faces[i])];
                nMagSf[static_cast<std::size_t>(g)] = static_cast<double>(dot(geo.faceAreas[static_cast<std::size_t>(faces[i])], n));
            }
        }
    }
    if (moveMesh && parallel::active()) {
        // Decomposed, each processor moves the columns it holds: a column
        // cut by a processor boundary would move only in part (as OpenFOAM's
        // decomposed run does, far from its serial result), so every column
        // must lie whole on one processor.
        std::vector<char> inColumn(static_cast<std::size_t>(pm.nCells), 0);
        for (const auto& cells : colCells)
            for (label c : cells) inColumn[static_cast<std::size_t>(c)] = 1;
        bool cut = false;
        for (label c = 0; c < pm.nCells && !cut; ++c) cut = !inColumn[static_cast<std::size_t>(c)];
        for (label f : colOpposite) {
            for (const Patch& pp : pm.patches)
                if (f >= pp.start && f < pp.start + pp.size && (pp.type == "processor" || pp.type == "processorCyclic"))
                    cut = true;
        }
        if (parallel::max(cut ? scalar(1) : scalar(0)) > 0)
            io::refuse("pyrolysisZones",
                       "region " + region +
                           ": moveMesh true in a decomposed run whose processor boundaries cut the region's cell "
                           "columns (decompose the region so that each column through the panel lies on one "
                           "processor, e.g. split it along the panel only)");
    }
}

// greyMeanSolidAbsorptionEmission: e or a = sum over the listed solids of
// the coefficient times the volume fraction X_i = (Y_i/rho_i)/sum(Y/rho).
std::vector<double> Pyrolysis::Impl::emission(bool absorption) const {
    std::vector<double> e(static_cast<std::size_t>(nc()), 0.0);
    for (label c = 0; c < nc(); ++c) {
        double rhoInv = 0;
        for (std::size_t i = 0; i < solids.size(); ++i) rhoInv += YC[i][static_cast<std::size_t>(c)] / solids[i].rho;
        for (std::size_t k = 0; k < radSpecies.size(); ++k) {
            const std::size_t i = static_cast<std::size_t>(radSpecies[k]);
            const double X = YC[i][static_cast<std::size_t>(c)] / solids[i].rho / rhoInv;
            e[static_cast<std::size_t>(c)] += (absorption ? absorptivity[k] : emissivity[k]) * X;
        }
    }
    return e;
}

// heSolidThermo::calculate: T from h in the cells and on the patches that
// do not fix T (whose h is set from T instead: fixedValue and mixed), rho and alpha = kappa/Cp
// from the volume (rho, kappa) and mass (Cp) mixtures.
void Pyrolysis::Impl::calculateThermo() {
    for (label c = 0; c < nc(); ++c) {
        const std::vector<double> y = cellY(c);
        const Mix mm = massMix(y), vm = volMix(y);
        const std::size_t k = static_cast<std::size_t>(c);
        TC[k] = THs(mm, hC[k], TC[k]);
        rhoTC[k] = vm.rho;
        alphaC[k] = vm.kappa / mm.Cp;
    }
    for (label i = 0; i < static_cast<label>(ctx->patches().size()); ++i) {
        const Patch& pp = patch(i);
        if (T->patchField(i).isEmpty()) continue;
        for (label k = 0; k < pp.size; ++k) {
            const label b = pp.start - ni() + k;
            const std::size_t bk = static_cast<std::size_t>(b);
            const std::vector<double> y = faceY(b);
            const Mix mm = massMix(y), vm = volMix(y);
            // Patches that fix T (mixed ones too: OpenFOAM's
            // mixedFvPatchField::fixesValue) set h from T.
            if (TKind[static_cast<std::size_t>(i)] == tFixed || TKind[static_cast<std::size_t>(i)] == tCoupled)
                hB[bk] = mm.hs(TB[bk]);
            else
                TB[bk] = THs(mm, hB[bk], TB[bk]);
            rhoTB[bk] = vm.rho;
            alphaB[bk] = vm.kappa / mm.Cp;
        }
    }
    pushT();
    pushH();
    // fixedEnergy patches hold h = HE(T).
    for (label i = 0; i < static_cast<label>(ctx->patches().size()); ++i) {
        if (TKind[static_cast<std::size_t>(i)] != tFixed) continue;
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(h->patchField(i));
        const label b0 = patch(i).start - ni();
        std::vector<scalar> rv(static_cast<std::size_t>(patch(i).size));
        for (std::size_t k = 0; k < rv.size(); ++k) rv[k] = static_cast<scalar>(hB[static_cast<std::size_t>(b0) + k]);
        mp.refValue().assign(rv);
    }
}

// pyrolysisChemistryModel::omega: the net rates (kg/s) of the solids and the
// gases (then zeros for T and p) for the concentrations c (kg per cell),
// each reaction's rate normalised by the cell's Ys0; updateC0 adds the
// produced solids to Ys0.
std::vector<double> Pyrolysis::Impl::omega(const std::vector<double>& c, double T, std::size_t ck, bool updateC0) {
    const std::size_t nS = solids.size(), nG = gases.size();
    std::vector<double> om(nS + nG + 2, 0.0);
    for (const SolidReaction& R : reactions) {
        double kf = R.A;
        if (T < R.Tcrit)
            kf *= 0.0;
        else
            kf *= std::exp(-R.Ta / T);
        for (const SpecieCoeff& s : R.lhs) {
            const double Y0 = Ys0[static_cast<std::size_t>(s.index)][ck];
            kf *= std::pow(std::max(0.0, c[static_cast<std::size_t>(s.index)]) / Y0, s.exponent) * Y0;
        }
        const double omegai = kf;
        double rhoL = 0;
        for (const SpecieCoeff& s : R.lhs) {
            om[static_cast<std::size_t>(s.index)] -= omegai;
            rhoL = solids[static_cast<std::size_t>(s.index)].rho;
        }
        double sr = 0;
        for (const SpecieCoeff& s : R.rhs) {
            if (s.gas) continue;
            const double rhoR = solids[static_cast<std::size_t>(s.index)].rho;
            sr = rhoR / rhoL;
            om[static_cast<std::size_t>(s.index)] += sr * omegai;
            if (updateC0) Ys0[static_cast<std::size_t>(s.index)][ck] += sr * omegai;
        }
        for (const SpecieCoeff& s : R.rhs) {
            if (!s.gas) continue;
            om[nS + static_cast<std::size_t>(s.index)] += (1.0 - sr) * omegai;
        }
    }
    return om;
}

// pyrolysisChemistryModel::calculate (useChemistrySolvers false): the rates
// of the current state.
void Pyrolysis::Impl::chemistryCalculate() {
    const std::size_t nS = solids.size(), nG = gases.size();
    for (auto& r : RRs) std::fill(r.begin(), r.end(), 0.0);
    for (auto& r : RRg) std::fill(r.begin(), r.end(), 0.0);
    if (!chemistry) return;
    std::vector<double> c(nS + nG);
    for (label cell = 0; cell < nc(); ++cell) {
        const std::size_t ck = static_cast<std::size_t>(cell);
        if (!reacting[ck]) continue;
        const double delta = V[ck];
        std::fill(c.begin(), c.end(), 0.0);
        for (std::size_t i = 0; i < nS; ++i) c[i] = rhoTC[ck] * YC[i][ck] * delta;
        const std::vector<double> om = omega(c, TC[ck], ck, true);
        for (std::size_t i = 0; i < nS; ++i) RRs[i][ck] = om[i] / delta;
        for (std::size_t g = 0; g < nG; ++g) RRg[g][ck] = om[nS + g] / delta;
    }
}

// pyrolysisChemistryModel::solve(deltaT) with the ode chemistry solver: each
// reacting cell's concentrations (and a temperature that follows the heat of
// reaction, clipped to 500 K/s) are integrated over the step; the rates are
// the change over the step. As in OpenFOAM the gas entries of the state are
// not reset from cell to cell (they only enter the error scaling), and Ys0
// is updated with the rates of the initial concentrations at the final
// temperature.
void Pyrolysis::Impl::chemistrySolve(double deltaT) {
    const std::size_t nS = solids.size(), nG = gases.size(), nSp = nS + nG, nE = nSp + 2;
    for (auto& r : RRs) std::fill(r.begin(), r.end(), 0.0);
    for (auto& r : RRg) std::fill(r.begin(), r.end(), 0.0);
    if (!chemistry) return;
    std::vector<double> c(nSp, 0.0), c0(nSp, 0.0), cTp(nE, 0.0);
    std::size_t ck = 0;
    const SolidSeulex::Derivs f = [&](const std::vector<double>& y, std::vector<double>& dydt) {
        const double T = y[nSp];
        dydt = omega(y, T, ck, false);
        double cTot = 0;
        for (std::size_t i = 0; i < nS; ++i) cTot += y[i];
        double newCp = 0, newhi = 0;
        for (std::size_t i = 0; i < nS; ++i) {
            const double dYidt = dydt[i] / cTot;
            const double Yi = y[i] / cTot;
            newCp += Yi * solids[i].Cp;
            newhi -= dYidt * solids[i].Hf;
        }
        const double dTdt = newhi / newCp;
        const double dtMag = std::min(500.0, std::abs(dTdt));
        dydt[nSp] = dTdt * dtMag / (std::abs(dTdt) + 1.0e-10);
        dydt[nSp + 1] = 0.0;
    };
    const SolidSeulex::Jacobian jac = [&](const std::vector<double>& y, std::vector<double>& dfdc) {
        const double T = y[nSp];
        std::vector<double> c2(nSp, 0.0);
        for (std::size_t i = 0; i < nS; ++i) c2[i] = std::max(y[i], 0.0);
        std::fill(dfdc.begin(), dfdc.end(), 0.0);
        auto at = [&](std::size_t i, std::size_t j) -> double& { return dfdc[i * nE + j]; };
        for (const SolidReaction& R : reactions) {
            double kf0 = R.A;
            if (T < R.Tcrit)
                kf0 *= 0.0;
            else
                kf0 *= std::exp(-R.Ta / T);
            // Single-specie left-hand sides (checked when reading).
            const SpecieCoeff& l = R.lhs.front();
            const std::size_t sj = static_cast<std::size_t>(l.index);
            double kf = kf0;
            if (l.exponent < 1.0) {
                if (c2[sj] > 1e-15)
                    kf *= l.exponent * std::pow(c2[sj], l.exponent - 1.0);
                else
                    kf = 0.0;
            } else {
                kf *= l.exponent * std::pow(c2[sj], l.exponent - 1.0);
            }
            at(sj, sj) -= kf;
            for (const SpecieCoeff& s : R.rhs)
                if (!s.gas) at(static_cast<std::size_t>(s.index), sj) += kf;
        }
        const double delta = 1.0e-8;
        const std::vector<double> dcdT0 = omega(c2, T - delta, ck, false);
        const std::vector<double> dcdT1 = omega(c2, T + delta, ck, false);
        for (std::size_t i = 0; i < nE; ++i) at(i, nSp) = 0.5 * (dcdT1[i] - dcdT0[i]) / delta;
    };
    for (label cell = 0; cell < nc(); ++cell) {
        ck = static_cast<std::size_t>(cell);
        if (!reacting[ck]) continue;
        const double delta = V[ck];
        double Ti = TC[ck], pi = pC[ck];
        for (std::size_t i = 0; i < nS; ++i) c[i] = rhoTC[ck] * YC[i][ck] * delta;
        c0 = c;
        double timeLeft = deltaT;
        while (timeLeft > 1e-15) {
            const double dt = timeLeft;
            // ode::solve
            for (std::size_t i = 0; i < nSp; ++i) cTp[i] = c[i];
            cTp[nSp] = Ti;
            cTp[nSp + 1] = pi;
            ode.solve(0, dt, cTp, deltaTChem[ck], f, jac);
            for (std::size_t i = 0; i < nSp; ++i) c[i] = std::max(0.0, cTp[i]);
            Ti = cTp[nSp];
            pi = cTp[nSp + 1];
            timeLeft -= dt;
        }
        for (std::size_t i = 0; i < nS; ++i) RRs[i][ck] = (c[i] - c0[i]) / (deltaT * delta);
        for (std::size_t g = 0; g < nG; ++g) RRg[g][ck] = (c[nS + g] - c0[nS + g]) / (deltaT * delta);
        omega(c0, Ti, ck, true);
    }
}

// regionModel1D::moveMesh: each column's faces (but the opposite one) move
// along the coupled face's normal by the volume change of the cells beyond
// them per unit area; columns' cells thinner than minimumDelta are frozen.
std::vector<label> Pyrolysis::Impl::moveMeshColumns(const std::vector<double>& deltaV, double deltaT) {
    std::vector<label> moveMap(static_cast<std::size_t>(nc()), 0);
    if (!moveMesh) return moveMap;
    const std::vector<Vec3> oldPoints = pm.points;
    std::vector<Vec3> newPoints = oldPoints;
    std::size_t col = 0;
    for (label pi : coupledPatches) {
        const Patch& pp = pm.patches[static_cast<std::size_t>(pi)];
        for (label k = 0; k < pp.size; ++k, ++col) {
            const auto& faces = colFaces[col];
            const auto& cells = colCells[col];
            const label f0 = pp.start + k;
            const Vec3 sf = geo.faceAreas[static_cast<std::size_t>(f0)];
            const Vec3 n = sf / mag(sf);
            const std::size_t N = faces.size();
            std::vector<Vec3> oldCf(N + 1);
            std::vector<char> frozen(N, 0);
            for (std::size_t i = 0; i < N; ++i) oldCf[i] = geo.faceCentres[static_cast<std::size_t>(faces[i])];
            oldCf[N] = geo.faceCentres[static_cast<std::size_t>(colOpposite[col])];
            for (std::size_t i = 0; i < N; ++i) {
                if (mag(oldCf[i + 1] - oldCf[i]) < minimumDelta) {
                    frozen[i] = 1;
                    moveMap[static_cast<std::size_t>(cells[i])] = 1;
                }
            }
            if (io::esiSince(2012)) {
                // v2012 and later: regionModel1D::moveMesh: the deltas add
                // up from the coupled face, the back face moves first by
                // their total, then each column face i by minus the sum over
                // the cells before it (the coupled face stays), each unless
                // frozen. (v1912 summed from the back and moved the faces
                // by plus that.)
                std::vector<Vec3> d(cells.size() + 1, Vec3{0, 0, 0});
                for (std::size_t i = 0; i < cells.size(); ++i) {
                    const double dv = deltaV[static_cast<std::size_t>(cells[i])];
                    d[i + 1] = (static_cast<scalar>(dv / static_cast<double>(mag(sf)))) * n + d[i];
                }
                const label of = colOpposite[col];
                if (!frozen[cells.size() - 1] && static_cast<double>(mag(d[cells.size()])) > 1e-300) {
                    const label* ov = pm.face(of);
                    for (label q = 0; q < pm.faceSize(of); ++q) {
                        const std::size_t pt = static_cast<std::size_t>(ov[q]);
                        newPoints[pt] = oldPoints[pt] - d[cells.size()];
                    }
                }
                for (std::size_t i = 0; i < N; ++i) {
                    if (frozen[i] || !(static_cast<double>(mag(d[i])) > 0)) continue;
                    const label f = faces[i];
                    const label* fv = pm.face(f);
                    for (label q = 0; q < pm.faceSize(f); ++q) {
                        const std::size_t pt = static_cast<std::size_t>(fv[q]);
                        newPoints[pt] = oldPoints[pt] - d[i];
                    }
                }
                continue;
            }
            std::vector<Vec3> newDelta(cells.size() + 1, Vec3{0, 0, 0});
            std::size_t j = 0;
            for (std::size_t r = cells.size(); r-- > 0;) {
                const double dv = deltaV[static_cast<std::size_t>(cells[r])];
                newDelta[j + 1] = (static_cast<scalar>(dv / static_cast<double>(mag(sf)))) * n + newDelta[j];
                ++j;
            }
            for (std::size_t i = 0; i < N; ++i) {
                if (frozen[i]) continue;
                const label f = faces[i];
                const label* fv = pm.face(f);
                for (label q = 0; q < pm.faceSize(f); ++q) {
                    const std::size_t pt = static_cast<std::size_t>(fv[q]);
                    newPoints[pt] = oldPoints[pt] + newDelta[newDelta.size() - 1 - i];
                }
            }
        }
    }
    pm.points = newPoints;
    if (parallel::active()) {
        // Decomposed (collective: every process moves, also one without
        // columns): the processor couplings of the moved mesh.
        const MeshGeometry g = computeGeometry(pm);
        Couplings cp = buildCouplings(pm, g, std::vector<char>(pm.patches.size(), 0));
        parallel::addProcessorCouplings(cp, pm, g, parallel::processorPatches(pm, rc->meshExtras()));
        rmesh->movePoints(pm, oldPoints, true, &cp);
    } else {
        rmesh->movePoints(pm, oldPoints);
    }
    ctx->meshMoved();
    moved = true;
    refreshGeometry();
    // meshPhi = swept volume / deltaT.
    const std::vector<scalar> swept = rmesh->sweptVolumes().toHost();
    meshPhi.assign(static_cast<std::size_t>(nf()), 0.0);
    const double rDt = 1.0 / deltaT;
    for (std::size_t f = 0; f < meshPhi.size() && f < swept.size(); ++f) meshPhi[f] = swept[f] * rDt;
    return moveMap;
}

void Pyrolysis::Impl::solveContinuity(double deltaT) {
    const std::size_t n = static_cast<std::size_t>(nc());
    std::vector<double> RRgT(n, 0.0);
    for (const auto& r : RRg)
        for (std::size_t c = 0; c < n; ++c) RRgT[c] += r[c];
    if (!moveMesh) {
        // fvm::ddt(rho) == -RRg: a diagonal system.
        fv::volScalarField rhoF(*ctx, "rho", scalar(0), "calculated");
        rhoF.setInternal(toScalar(rhoC));
        setBoundary(rhoF, rhoB);
        const double rDt = 1.0 / deltaT;
        std::vector<double> d(n), s(n);
        for (std::size_t c = 0; c < n; ++c) {
            d[c] = rDt * V[c];
            s[c] = rDt * rhoC[c] * V[c] + V[c] * -RRgT[c];
        }
        solveDiagonal(rhoF, d, s);
        rhoC = toDouble(rhoF.internalToHost());
        return;
    }
    std::vector<double> deltaV(n);
    double sum = 0;
    for (std::size_t c = 0; c < n; ++c) {
        deltaV[c] = -RRgT[c] * V[c] * deltaT / rhoC[c];
        sum += deltaV[c];
    }
    if (parallel::active()) sum = static_cast<double>(parallel::sum(static_cast<scalar>(sum)));  // (gSum)
    out() << "Initial/final volumes = " << fmt(sum, precision) << "\n";
    const std::vector<label> moveMap = moveMeshColumns(deltaV, deltaT);
    for (std::size_t c = 0; c < n; ++c)
        if (moveMap[c] == 1) reacting[c] = 0;
}

// The gas each column releases leaves through its coupled face (since
// v2112; before, phiGas was never updated, so there it keeps the values it read).
void Pyrolysis::Impl::updatePhiGas() {
    if (!io::esiSince(2112)) return;
    std::fill(phiGas.begin(), phiGas.end(), 0.0);
    for (const auto& rate : RRg) {
        std::size_t col = 0;
        for (label pi : coupledPatches) {
            const Patch& pp = pm.patches[static_cast<std::size_t>(pi)];
            for (label k = 0; k < pp.size; ++k, ++col) {
                double mass = 0;
                for (auto c = colCells[col].rbegin(); c != colCells[col].rend(); ++c)
                    mass += rate[static_cast<std::size_t>(*c)] * V[static_cast<std::size_t>(*c)];
                phiGas[static_cast<std::size_t>(fvFace[static_cast<std::size_t>(pp.start + k)])] += mass;
            }
        }
    }
    for (Link& l : links) gatherPhiGas(l);
}

// reactingOneDim::updateqr: qr reset to zero (the patch conditions then
// evaluated: zeroGradient takes the zero cells, assigned conditions keep
// the zero), clipped at zero on the coupled patches and attenuated through
// each column with the absorption coefficient.
void Pyrolysis::Impl::updateqr() {
    std::fill(qrC.begin(), qrC.end(), 0.0);
    std::fill(qrB.begin(), qrB.end(), 0.0);
    std::vector<label> coupledFv;
    for (label pi : coupledPatches) coupledFv.push_back(fvFace[static_cast<std::size_t>(pm.patches[static_cast<std::size_t>(pi)].start)]);
    for (label i = 0; i < static_cast<label>(ctx->patches().size()); ++i) {
        const Patch& pp = patch(i);
        if (qr->patchField(i).isEmpty()) continue;
        for (label k = 0; k < pp.size; ++k) {
            const std::size_t b = static_cast<std::size_t>(pp.start - ni() + k);
            if (qrKind[static_cast<std::size_t>(i)] == 0) qrB[b] = qrC[static_cast<std::size_t>(faceCell(static_cast<label>(b)))];
        }
    }
    const std::vector<double> kappa = emission(true);
    std::size_t col = 0;
    for (label pi : coupledPatches) {
        const Patch& pp = pm.patches[static_cast<std::size_t>(pi)];
        for (label k = 0; k < pp.size; ++k, ++col) {
            const label g = fvFace[static_cast<std::size_t>(pp.start + k)];
            const std::size_t b = static_cast<std::size_t>(g - ni());
            qrB[b] = std::max(qrB[b], 0.0);
            const double qr0 = qrB[b];
            Vec3 Cf0 = Cf[static_cast<std::size_t>(g)];
            double kappaInt = 0;
            for (label c : colCells[col]) {
                const Vec3 Cf1 = C[static_cast<std::size_t>(c)];
                const double delta = mag(Cf1 - Cf0);
                kappaInt += kappa[static_cast<std::size_t>(c)] * delta;
                qrC[static_cast<std::size_t>(c)] = qr0 * std::exp(-kappaInt);
                Cf0 = Cf1;
            }
        }
    }
    qr->setInternal(toScalar(qrC));
    setBoundary(*qr, qrB);
}

// reactingOneDim::solveSpeciesMass: every solid but the last from
// ddt(rho, Yi) == RRs_i (minus the mesh flux of rho Yi on a moving mesh),
// the last one 1 - sum of the others.
void Pyrolysis::Impl::solveSpecies(double deltaT, const std::vector<double>& rho0,
                                   const std::vector<std::vector<double>>& Y0, const std::vector<double>& V0) {
    const std::size_t n = static_cast<std::size_t>(nc());
    const std::size_t nS = solids.size();
    std::vector<double> YtC(n), YtB(static_cast<std::size_t>(nb()));
    for (std::size_t c = 0; c < n; ++c) YtC[c] = 0.0 * YC[0][c];
    for (std::size_t b = 0; b < YtB.size(); ++b) YtB[b] = 0.0 * YB[0][b];
    const double rDt = 1.0 / deltaT;
    for (std::size_t i = 0; i + 1 < nS; ++i) {
        std::vector<double> d(n), s(n);
        for (std::size_t c = 0; c < n; ++c) {
            d[c] = rDt * rhoC[c] * V[c];
            s[c] = rDt * rho0[c] * Y0[i][c] * V0[c] + V[c] * RRs[i][c];
        }
        if (moved) {
            // YiEqn -= fvc::div(interpolate(Yi rho) meshPhi)
            std::vector<double> div(n, 0.0);
            // (decomposed: the neighbours of processor faces are ghost cells)
            std::vector<double> aC(n);
            for (std::size_t c = 0; c < n; ++c) aC[c] = YC[i][c] * rhoC[c];
            aC = withHalo(aC);
            for (label f = 0; f < nf(); ++f) {
                const std::size_t fk = static_cast<std::size_t>(f);
                double v;
                if (f < ni()) {
                    const std::size_t o = static_cast<std::size_t>(owner[fk]), nn = static_cast<std::size_t>(neighbour[fk]);
                    const double aO = aC[o], aN = aC[nn];
                    v = (weights[fk] * (aO - aN) + aN) * meshPhi[fk];
                    div[o] += v;
                    if (nn < n) div[nn] -= v;
                } else {
                    const std::size_t b = fk - static_cast<std::size_t>(ni());
                    v = (YB[i][b] * rhoB[b]) * meshPhi[fk];
                    div[static_cast<std::size_t>(owner[fk])] += v;
                }
            }
            for (std::size_t c = 0; c < n; ++c) s[c] += V[c] * (div[c] / V[c]);
        }
        // The mesh flux is explicit: the matrix stays diagonal.
        solveDiagonal(*Y[i], d, s);
        YC[i] = toDouble(Y[i]->internalToHost());
        YB[i] = toDouble(Y[i]->boundaryToHost());
        for (double& y : YC[i]) y = std::max(y, 0.0);
        for (std::size_t b = 0; b < YB[i].size(); ++b) {
            YB[i][b] = std::max(YB[i][b], 0.0);
            YtB[b] += YB[i][b];
        }
        for (std::size_t c = 0; c < n; ++c) YtC[c] += YC[i][c];
        pushY(i);
    }
    const std::size_t last = nS - 1;
    for (std::size_t c = 0; c < n; ++c) YC[last][c] = 1.0 - YtC[c];
    for (std::size_t b = 0; b < YtB.size(); ++b) YB[last][b] = 1.0 - YtB[b];
    pushY(last);
}

// The updateCoeffs of h's conditions when the energy equation is built:
// T's condition evaluated first (fixedIncidentRadiation: its gradient
// emissivity (qrIncident - sigma T^4)/kappa from the current wall T), then
// fixedEnergy h = HE(T), gradientEnergy Cp snGrad(T) + deltaCoeffs (HE of
// the face's mixture - HE of the cell's mixture, both at the wall T).
void Pyrolysis::Impl::energyBoundaries() {
    const double sigma = stefanBoltzmann();
    std::vector<double> e;
    for (label i = 0; i < static_cast<label>(ctx->patches().size()); ++i) {
        const int kind = TKind[static_cast<std::size_t>(i)];
        if (kind == tOther) continue;
        const Patch& pp = patch(i);
        const label b0 = pp.start - ni();
        auto& hp = dynamic_cast<fv::MixedPatchField<scalar>&>(h->patchField(i));
        std::vector<scalar> hv(static_cast<std::size_t>(pp.size)), tg(static_cast<std::size_t>(pp.size));
        if (kind == tIncident && e.empty()) e = emission(false);
        if (kind == tCoupled) {
            coupledBoundary(i);
            continue;
        }
        if (kind == tExternal) {
            externalBoundary(i);
            continue;
        }
        for (label k = 0; k < pp.size; ++k) {
            const std::size_t b = static_cast<std::size_t>(b0 + k);
            const label c = faceCell(b0 + k);
            const std::size_t ck = static_cast<std::size_t>(c);
            const double dc = deltaCoeffs[static_cast<std::size_t>(pp.start + k)];
            const Mix mf = massMix(faceY(b0 + k));
            if (kind == tFixed) {
                hv[static_cast<std::size_t>(k)] = static_cast<scalar>(mf.hs(TB[b]));
                continue;
            }
            double gradT = 0;
            if (kind == tIncident) {
                const double kappa = mf.Cp * alphaB[b];
                const double T2 = TB[b] * TB[b];
                gradT = e[ck] * (qrIncident[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)] - sigma * (T2 * T2)) / kappa;
                TB[b] = TC[ck] + gradT / dc;
                tg[static_cast<std::size_t>(k)] = static_cast<scalar>(gradT);
            } else {
                TB[b] = TC[ck];
            }
            const Mix mc = massMix(cellY(c));
            hv[static_cast<std::size_t>(k)] =
                static_cast<scalar>(mf.Cp * gradT + dc * (mf.hs(TB[b]) - mc.hs(TB[b])));
        }
        if (kind == tFixed) {
            hp.refValue().assign(hv);
        } else {
            hp.refGrad().assign(hv);
            if (kind == tIncident) dynamic_cast<fv::MixedPatchField<scalar>&>(T->patchField(i)).refGrad().assign(tg);
        }
    }
    setBoundary(*T, TB);
}

// compressible::turbulentTemperatureRadCoupledMixed on T, then
// mixedEnergy on h: valueFraction = KDeltaNbr/(KDeltaNbr + KDelta) with
// KDelta = kappa deltaCoeffs (solidThermo: Cp alpha of the face mixture;
// the gas: kappaEff), refValue = the gas face-cell T, refGrad = qrNbr/kappa;
// T evaluated, then h's refValue = HE(refValue), refGrad = Cp refGrad +
// deltaCoeffs (HE of the face's mixture - HE of the cell's, at the wall T).
void Pyrolysis::Impl::coupledBoundary(label i) {
    const Link* l = linkOfPatch(i);
    if (!l || !gasData)
        throw std::runtime_error("pyrolysis region " + region + ", patch " + patch(i).name +
                                 ": the coupled temperature condition needs the gas solved (solvePrimaryRegion true)");
    Pyrolysis::GasPatchData g = gasData(l->gasPatch);
    if (l->global) {
        // (collective: every processor builds its patches' conditions)
        g.Tc = gathered(g.Tc, true);
        g.KDelta = gathered(g.KDelta, true);
        g.qr = gathered(g.qr, true);
    }
    const bool withQr = qrNbr[static_cast<std::size_t>(i)] != 0;
    const FilmBC& fb = filmBC[static_cast<std::size_t>(i)];
    Pyrolysis::FilmPatchData film;
    if (fb.on) {
        if (!filmData)
            throw std::runtime_error("pyrolysis region " + region + ", patch " + patch(i).name +
                                     ": filmPyrolysisRadiativeCoupledMixed needs the surface film");
        film = filmData(l->gasPatch);
        if (l->global) {
            // (indexed like the gathered gas faces)
            film.Ts = gathered(film.Ts, true);
            film.htcw = gathered(film.htcw, true);
            film.delta = gathered(film.delta, true);
        }
    }
    if (withQr && g.qr.empty())
        throw std::runtime_error("pyrolysis region " + region + ", patch " + patch(i).name +
                                 ": qrNbr needs a radiation model in the gas");
    const Patch& pp = patch(i);
    const label b0 = pp.start - ni();
    const std::size_t n = static_cast<std::size_t>(pp.size);
    std::vector<scalar> tv(n), tr(n), tg(n), hv(n), hg(n);
    for (label k = 0; k < pp.size; ++k) {
        const std::size_t kk = static_cast<std::size_t>(k);
        const std::size_t b = static_cast<std::size_t>(b0 + k);
        const std::size_t j = static_cast<std::size_t>(l->toGas[kk]);
        const label c = faceCell(b0 + k);
        const std::size_t ck = static_cast<std::size_t>(c);
        const double dc = deltaCoeffs[static_cast<std::size_t>(pp.start + k)];
        const Mix mf = massMix(faceY(b0 + k));
        const double kappa = mf.Cp * alphaB[b];
        const double KDelta = kappa * dc;
        const double KDeltaNbr = g.KDelta[j];
        double vf, rv, rg;
        if (fb.on) {
            // filmPyrolysisRadiativeCoupledMixed: the film's convection on
            // the wet part, the radiation (qr) on the dry part.
            const double Tp = TB[b];
            const double ratio = std::min(std::max((film.delta[j] - fb.dry) / (fb.wet - fb.dry), 0.0), 1.0);
            const double qConv = ratio * film.htcw[j] * (film.Ts[j] - Tp) * fb.scaling;
            const double qRad = (1.0 - ratio) * (withQr ? g.qr[j] : 0.0);
            const double alpha = KDeltaNbr - (qRad + qConv) / Tp;
            vf = alpha / (alpha + (1.0 - ratio) * KDelta);
            rv = ratio * film.Ts[j] + (1.0 - ratio) * (KDeltaNbr * g.Tc[j]) / alpha;
            rg = fb.refGrad[kk];
        } else {
            vf = KDeltaNbr / (KDeltaNbr + KDelta);
            rv = g.Tc[j];
            rg = (withQr ? g.qr[j] : 0.0) / kappa;
        }
        TB[b] = vf * rv + (1.0 - vf) * (TC[ck] + rg / dc);
        tv[kk] = static_cast<scalar>(vf);
        tr[kk] = static_cast<scalar>(rv);
        tg[kk] = static_cast<scalar>(rg);
        const Mix mc = massMix(cellY(c));
        hv[kk] = static_cast<scalar>(mf.hs(rv));
        hg[kk] = static_cast<scalar>(mf.Cp * rg + dc * (mf.hs(TB[b]) - mc.hs(TB[b])));
    }
    auto& mt = dynamic_cast<fv::MixedPatchField<scalar>&>(T->patchField(i));
    mt.valueFraction().assign(tv);
    mt.refValue().assign(tr);
    mt.refGrad().assign(tg);
    auto& mh = dynamic_cast<fv::MixedPatchField<scalar>&>(h->patchField(i));
    mh.valueFraction().assign(tv);
    mh.refValue().assign(hv);
    mh.refGrad().assign(hg);
}

// externalWallHeatFluxTemperature, mode coefficient (v1912): hp = 1/(1/h
// + layers' resistance), hpTa = hp Ta (plus the radiation to the
// surroundings with an emissivity); valueFraction = hp/(hp + kappa
// deltaCoeffs), refValue = hpTa/hp, refGrad 0, relaxed towards the wall T.
// kappa = Cp alpha of the face (kappaMethod solidThermo), Tp the wall T
// before the update. T evaluated, then mixedEnergy on h as for the coupled
// condition. The condition does not fix T (calculate takes the wall T
// from h after the solve).
void Pyrolysis::Impl::externalBoundary(label i) {
    const ExternalWall& w = extWall[static_cast<std::size_t>(i)];
    const double sigma = stefanBoltzmann();
    const double Ta = static_cast<double>(w.Ta->value(timeValue));
    const Patch& pp = patch(i);
    const label b0 = pp.start - ni();
    const std::size_t n = static_cast<std::size_t>(pp.size);
    std::vector<scalar> tv(n), tr(n), tg(n, scalar(0)), hv(n), hg(n);
    for (label k = 0; k < pp.size; ++k) {
        const std::size_t kk = static_cast<std::size_t>(k);
        const std::size_t b = static_cast<std::size_t>(b0 + k);
        const label c = faceCell(b0 + k);
        const std::size_t ck = static_cast<std::size_t>(c);
        const double dc = deltaCoeffs[static_cast<std::size_t>(pp.start + k)];
        const Mix mf = massMix(faceY(b0 + k));
        const double kappa = mf.Cp * alphaB[b];
        const double Tp = TB[b];
        double hp = 1.0 / (1.0 / w.h[kk] + w.solidRes);
        double hpTa = hp * Ta;
        if (w.emissivity > 0) {
            if (w.solidRes > 0) {
                const double lambda = w.h[kk] / (w.h[kk] + 1.0 / w.solidRes);
                const double Ts = lambda * Tp + (1.0 - lambda) * Ta;
                const double la = (1.0 - lambda) * Ta;
                const double la4 = la * la * la * la;
                hp += w.emissivity * sigma * (Ts * Ts * Ts * Ts - la4) / Tp;
                hpTa += w.emissivity * sigma * (la4 + Ta * Ta * Ta * Ta);
            } else {
                hp += w.emissivity * sigma * Tp * Tp * Tp;
                hpTa += w.emissivity * sigma * Ta * Ta * Ta * Ta;
            }
        }
        const double rv0 = hpTa / hp, vf0 = hp / (hp + kappa * dc);
        const double vf = w.relaxation * vf0 + (1.0 - w.relaxation);
        const double rv = w.relaxation * rv0 + (1.0 - w.relaxation) * Tp;
        TB[b] = vf * rv + (1.0 - vf) * TC[ck];
        tv[kk] = static_cast<scalar>(vf);
        tr[kk] = static_cast<scalar>(rv);
        const Mix mc = massMix(cellY(c));
        hv[kk] = static_cast<scalar>(mf.hs(rv));
        hg[kk] = static_cast<scalar>(dc * (mf.hs(TB[b]) - mc.hs(TB[b])));
    }
    auto& mt = dynamic_cast<fv::MixedPatchField<scalar>&>(T->patchField(i));
    mt.valueFraction().assign(tv);
    mt.refValue().assign(tr);
    mt.refGrad().assign(tg);
    auto& mh = dynamic_cast<fv::MixedPatchField<scalar>&>(h->patchField(i));
    mh.valueFraction().assign(tv);
    mh.refValue().assign(hv);
    mh.refGrad().assign(hg);
}

// reactingOneDim::solveEnergy:
//   ddt(rho, h) - laplacian(alpha, h) + fvc::laplacian(alpha, h)
//     - fvc::laplacian(kappa, T) == chemistryQdot + RRsHs
//   (+ fvc::div(interpolate(qr) nMagSf) with qrHSource)
void Pyrolysis::Impl::solveEnergy(double deltaT, const std::vector<double>& rho0, const std::vector<double>& h0,
                                  const std::vector<double>& V0) {
    const std::size_t n = static_cast<std::size_t>(nc());
    // alpha and kappa = Cp alpha (Cp of the current mass fractions).
    std::vector<double> kC(n), kB(static_cast<std::size_t>(nb()));
    for (label c = 0; c < nc(); ++c)
        kC[static_cast<std::size_t>(c)] = massMix(cellY(c)).Cp * alphaC[static_cast<std::size_t>(c)];
    for (label b = 0; b < nb(); ++b) {
        const std::size_t bk = static_cast<std::size_t>(b);
        kB[bk] = alphaB.empty() ? 0.0 : massMix(faceY(b)).Cp * alphaB[bk];
    }
    const auto faceGamma = [&](const std::vector<double>& gc, const std::vector<double>& gb, bool harmonic) {
        fv::surfaceScalarField g(*ctx, "gamma");
        std::vector<scalar> v(static_cast<std::size_t>(nf()));
        for (label f = 0; f < nf(); ++f) {
            const std::size_t fk = static_cast<std::size_t>(f);
            double x;
            if (f < ni()) {
                const double w = weights[fk];
                const double gO = gc[static_cast<std::size_t>(owner[fk])], gN = gc[static_cast<std::size_t>(neighbour[fk])];
                if (harmonic) {
                    const double iO = 1.0 / gO, iN = 1.0 / gN;
                    x = 1.0 / ((1.0 - w) * (iO - iN) + iN);
                } else {
                    x = w * (gO - gN) + gN;
                }
            } else {
                const double gbv = gb[fk - static_cast<std::size_t>(ni())];
                x = harmonic ? 1.0 / (1.0 / gbv) : gbv;
            }
            v[fk] = static_cast<scalar>(x);
        }
        g.values().assign(v);
        return g;
    };
    const fv::surfaceScalarField alphaf = faceGamma(withHalo(alphaC), alphaB, harmonicAlpha);
    const fv::surfaceScalarField kappaf = faceGamma(withHalo(kC), kB, harmonicKappa);
    // The explicit terms are evaluated before the implicit ones build the
    // matrix (GCC evaluates the operands of OpenFOAM's expression right to
    // left): they see the wall gradients of the previous step, and only
    // fvm::laplacian's matrix construction updates h's conditions (and
    // through them T's).
    // Right after a restart the film-coupled walls' snGrad comes from the
    // written coefficients (see FilmBC): their faces take
    // vf refValue + (1 - vf)(cell + refGrad/deltaCoeffs) for this term only.
    std::vector<double> TBkeep;
    for (label i = 0; i < static_cast<label>(filmBC.size()); ++i) {
        FilmBC& fb = filmBC[static_cast<std::size_t>(i)];
        if (!fb.on || fb.fileRefValue.empty()) continue;
        if (TBkeep.empty()) TBkeep = TB;
        const Patch& pp = patch(i);
        for (label k = 0; k < pp.size; ++k) {
            const std::size_t kk = static_cast<std::size_t>(k);
            const label b = pp.start - ni() + k;
            const double dc = deltaCoeffs[static_cast<std::size_t>(pp.start + k)];
            const double vf = fb.fileValueFraction[kk];
            TB[static_cast<std::size_t>(b)] =
                vf * fb.fileRefValue[kk] + (1.0 - vf) * (TC[static_cast<std::size_t>(faceCell(b))] + fb.refGrad[kk] / dc);
        }
        fb.fileRefValue.clear();
        fb.fileValueFraction.clear();
    }
    if (!TBkeep.empty()) pushT();
    const fv::volScalarField lapT = fv::fvc::laplacian(kappaf, *T, lapKappa);
    if (!TBkeep.empty()) {
        TB = std::move(TBkeep);
        pushT();
    }
    if (firstEnergy && io::esiVersion() >= 2606) {
        // v2606 starts the energy's gradient and mixed conditions with a zero
        // gradient (v2412 and before with that of their values), which holds
        // until the matrix below updates them.
        std::vector<double> hb = hB;
        for (label i = 0; i < static_cast<label>(ctx->patches().size()); ++i) {
            if (TKind[static_cast<std::size_t>(i)] == tFixed || h->patchField(i).isEmpty() || ctx->coupledPatch(i))
                continue;
            const Patch& pp = patch(i);
            for (label k = 0; k < pp.size; ++k) {
                const std::size_t b = static_cast<std::size_t>(pp.start - ni() + k);
                hb[b] = hC[static_cast<std::size_t>(faceCell(static_cast<label>(b)))];
            }
        }
        setBoundary(*h, hb);
    }
    firstEnergy = false;
    const fv::volScalarField lapH = fv::fvc::laplacian(alphaf, *h, lapAlpha);
    energyBoundaries();
    fv::fvScalarMatrix E = fv::fvm::laplacian(alphaf, *h, lapAlpha);
    E.negate();
    const double rDt = 1.0 / deltaT;
    std::vector<double> d(n), s(n);
    for (std::size_t c = 0; c < n; ++c) {
        d[c] = rDt * rhoC[c] * V[c];
        s[c] = rDt * rho0[c] * h0[c] * V0[c];
    }
    addDiagSource(E, d, s);
    E.addSource(lapH.internal(), -1);
    E.addSource(lapT.internal(), 1);
    // chemistryQdot + RRsHs
    std::vector<double> rhs(n);
    for (std::size_t c = 0; c < n; ++c) {
        double rr = 0;
        for (std::size_t i = 0; i < solids.size(); ++i) rr += RRs[i][c] * solids[i].hs(TC[c]);
        rhs[c] = Qdot[c] + rr;
    }
    E.addSource(Array<scalar>(toScalar(rhs)), 1);
    if (qrHSource) {
        std::vector<double> div(n, 0.0);
        const std::vector<double> qrH = withHalo(qrC);
        for (label f = 0; f < nf(); ++f) {
            const std::size_t fk = static_cast<std::size_t>(f);
            if (f < ni()) {
                const std::size_t o = static_cast<std::size_t>(owner[fk]), nn = static_cast<std::size_t>(neighbour[fk]);
                const double v = (weights[fk] * (qrH[o] - qrH[nn]) + qrH[nn]) * nMagSf[fk];
                div[o] += v;
                if (nn < n) div[nn] -= v;
            } else {
                div[static_cast<std::size_t>(owner[fk])] += qrB[fk - static_cast<std::size_t>(ni())] * nMagSf[fk];
            }
        }
        for (std::size_t c = 0; c < n; ++c) div[c] /= V[c];
        E.addSource(Array<scalar>(toScalar(div)), -1);
    }
    if (hRelax > 0) E.relax(static_cast<scalar>(hRelax));
    logSolve(E.solve(*hSolver));
    hC = toDouble(h->internalToHost());
    hB = toDouble(h->boundaryToHost());
}

// ---------------------------------------------------------------- Pyrolysis

bool hasWallLayers(const io::Dictionary& d) {
    for (const char* key : {"thicknessLayers", "kappaLayers"}) {
        const io::Entry* e = d.findEntry(key);
        if (!e) continue;
        e->markUsed();
        bool open = false;
        for (const io::Token& t : e->stream()) {
            const bool punct = t.type == io::Token::Type::Punctuation;
            if (punct && t.punct == ')') break;
            if (open) return true;  // an element
            open = punct && t.punct == '(';
        }
    }
    return false;
}

Pyrolysis::Pyrolysis() : impl_(std::make_unique<Impl>()) {}
Pyrolysis::~Pyrolysis() = default;

std::unique_ptr<Pyrolysis> Pyrolysis::New(const io::Case& primary, const std::string& startTime, std::ostream& log) {
    const std::string zonesFile = primary.constantDir() + "/pyrolysisZones";
    if (!io::fileExists(zonesFile)) return nullptr;
    const io::Dictionary zones = io::readDictionary(zonesFile, primary.parseOptions());
    const io::Dictionary* zd = nullptr;
    std::string zoneName;
    for (const std::string& key : zones.keys()) {
        const io::Dictionary* z = zones.findDict(key);
        if (!z) continue;
        markAll(*z);
        if (!z->get<bool>("active")) continue;
        if (zd) io::refuse("pyrolysisZones", "more than one active pyrolysis zone (" + zoneName + ", " + key + ")");
        zd = z;
        zoneName = key;
    }
    log << "Creating pyrolysis model\n";
    if (!zd) return nullptr;
    const std::string where = "pyrolysisZones " + zoneName + ": ";
    const std::string model = zd->get<std::string>("pyrolysisModel");
    log << "Selecting pyrolysisModel " << model << "\n";
    if (model != "reactingOneDim" && model != "thermo")
        io::refuse("pyrolysisZones",
                   where + "pyrolysisModel " + model + " is not supported yet (reactingOneDim and thermo are)");

    std::unique_ptr<Pyrolysis> py(new Pyrolysis());
    Impl& im = *py->impl_;
    im.log = &log;
    im.zone = zoneName;
    im.region = zd->get<std::string>("region");
    im.precision = std::max(1, primary.control().writePrecision);
    // pyrolysisZones builds the models from their dictionaries: infoOutput
    // defaults to false there (true only for the single-model constructor).
    im.infoOutput = zd->getOrDefault<bool>("infoOutput", false);
    const io::Dictionary* co = zd->findDict(model + "Coeffs");
    const io::Dictionary& coeffs = co ? *co : *zd;
    im.thermoModel = model == "thermo";
    if (im.thermoModel) {
        // thermo reads no coefficients of its own; regionModel1D's moveMesh
        // has no effect (the model never moves the mesh).
        im.useOde = false;
        im.chemistry = false;
        if (const io::Entry* e = coeffs.findEntry("moveMesh")) e->markUsed();
        // thermo reads maxDi (required) but keeps pyrolysisModel's maxDiff
        // (GREAT) and solidRegionDiffNo (-GREAT): no time-step limit.
        (void)primary.control().dict.get<double>("maxDi");
        im.maxDi = 1e300;
    } else {
        im.minimumDelta = coeffs.get<double>("minimumDelta");
        im.qrHSource = coeffs.get<bool>("qrHSource");
        im.moveMesh = coeffs.getOrDefault<bool>("moveMesh", false);
        im.useOde = coeffs.getOrDefault<bool>("useChemistrySolvers", true);
        // Read by v1912's reactingOneDim but without effect: filmCoupled,
        // gasHSource (its source is commented out) and radFluxName (only
        // with qrHSource, which reads qr).
        for (const char* k : {"filmCoupled", "gasHSource", "radFluxName"})
            if (const io::Entry* e = coeffs.findEntry(k)) e->markUsed();
        im.maxDi = primary.control().dict.get<double>("maxDi");
    }

    // Region mesh (moved points of the start time if written).
    im.rc = std::make_unique<io::Case>(primary.dir(), im.region);
    im.pm = im.rc->readMesh();
    {
        const std::string pts = im.rc->dataDir() + "/" + startTime + "/" + im.region + "/polyMesh/points";
        if (io::fileExists(pts)) {
            std::vector<Vec3> p = io::readPoints(pts);
            if (p.size() != im.pm.points.size())
                throw std::runtime_error(pts + ": " + std::to_string(p.size()) + " points, the mesh has " +
                                         std::to_string(im.pm.points.size()));
            im.pm.points = std::move(p);
        }
    }
    if (!parallel::active()) {
        im.rmesh = std::make_unique<FvMesh>(im.pm);
        im.ctx = std::make_unique<fv::FvContext>(*im.rmesh);
    } else {
        // Decomposed: the processor patches become coupled faces to ghost
        // cells filled from the neighbouring processors (every process
        // takes this path: its set-up has collectives).
        const std::vector<parallel::ProcessorPatch> procPatches =
            parallel::processorPatches(im.pm, im.rc->meshExtras());
        const MeshGeometry g = computeGeometry(im.pm);
        Couplings cp = buildCouplings(im.pm, g, std::vector<char>(im.pm.patches.size(), 0));
        im.haloOffset = parallel::addProcessorCouplings(cp, im.pm, g, procPatches);
        im.rmesh = std::make_unique<FvMesh>(im.pm, std::move(cp));
        im.ctx = std::make_unique<fv::FvContext>(*im.rmesh);
        if (!procPatches.empty()) {
            im.halo = std::make_shared<const parallel::ProcessorHalo>(
                procPatches, parallel::processorFaceCells(im.pm, procPatches), im.pm.nCells);
            im.ctx->setProcessorHalo(im.halo, im.haloOffset);
        }
    }
    im.fvFace.assign(static_cast<std::size_t>(im.pm.nFaces()), -1);
    {
        const std::vector<label>& pf = im.rmesh->polyFaces();
        for (std::size_t f = 0; f < pf.size(); ++f) im.fvFace[static_cast<std::size_t>(pf[f])] = static_cast<label>(f);
    }
    for (std::size_t i = 0; i < im.pm.patches.size(); ++i) {
        const std::string& t = im.pm.patches[i].type;
        if (t == "mappedWall" || t == "mappedPatch") im.coupledPatches.push_back(static_cast<label>(i));
    }
    if (im.coupledPatches.empty())
        throw std::runtime_error("region " + im.region + ": no mapped patch coupled to the primary region");

    // Solid thermo (constant/<region>/thermophysicalProperties).
    const std::string tpFile = im.rc->constantDir() + "/thermophysicalProperties";
    const io::Dictionary tp = io::readDictionary(tpFile, primary.parseOptions());
    markAll(tp);
    {
        const io::Dictionary& tt = tp.subDict("thermoType");
        const std::vector<std::pair<std::string, std::string>> need = {
            {"type", "heSolidThermo"},
            {"mixture", im.thermoModel ? "pureMixture" : "reactingMixture"},
            {"transport", "constIso"},
            {"thermo", "hConst"},      {"equationOfState", "rhoConst"}, {"energy", "sensibleEnthalpy"}};
        for (const auto& [k, v] : need)
            if (tt.get<std::string>(k) != v)
                io::refuse("thermophysicalProperties", "region " + im.region + ": thermoType " + k + " " +
                                                           tt.get<std::string>(k) + " (" + v + " is supported)");
    }
    std::vector<std::string> species;
    if (im.thermoModel) {
        // heSolidThermo pureMixture: the "mixture" dictionary.
        const io::Dictionary& d = tp.subDict("mixture");
        Solid s;
        s.name = "mixture";
        s.W = d.subDict("specie").get<double>("molWeight");
        s.kappa = d.subDict("transport").get<double>("kappa");
        s.Cp = d.subDict("thermodynamics").get<double>("Cp");
        s.Hf = d.subDict("thermodynamics").get<double>("Hf");
        readSensibleReference(d.subDict("thermodynamics"), s);
        s.rho = d.subDict("equationOfState").get<double>("rho");
        im.solids.push_back(s);
    } else {
        const auto chemPath = [&](const std::string& key) {
            std::string f = tp.get<std::string>(key);
            for (const auto& [tag, dir] : {std::pair<std::string, std::string>{"<constant>", primary.dir() + "/constant"},
                                           std::pair<std::string, std::string>{"<case>", primary.dir()},
                                           std::pair<std::string, std::string>{"${FOAM_CASE}", primary.dir()},
                                           std::pair<std::string, std::string>{"$FOAM_CASE", primary.dir()}})
                if (f.compare(0, tag.size(), tag) == 0) f = dir + f.substr(tag.size());
            return f;
        };
        const std::string reader = tp.getOrDefault<std::string>("chemistryReader", "foamChemistryReader");
        if (reader != "foamChemistryReader")
            io::refuse("thermophysicalProperties", "region " + im.region + ": chemistryReader " + reader +
                                                       " (foamChemistryReader is supported)");
        const io::Dictionary chem = io::readDictionary(chemPath("foamChemistryFile"), primary.parseOptions());
        const io::Dictionary sthermo = io::readDictionary(chemPath("foamChemistryThermoFile"), primary.parseOptions());
        markAll(chem);
        markAll(sthermo);
        species = chem.get<std::vector<std::string>>("species");
        if (chem.found("gaseousSpecies")) im.gases = chem.get<std::vector<std::string>>("gaseousSpecies");
        if (species.empty()) throw std::runtime_error("region " + im.region + ": the solid mixture has no species");
        for (const std::string& n : species) {
            const io::Dictionary& d = sthermo.subDict(n);
            Solid s;
            s.name = n;
            s.W = d.subDict("specie").get<double>("molWeight");
            s.kappa = d.subDict("transport").get<double>("kappa");
            s.Cp = d.subDict("thermodynamics").get<double>("Cp");
            s.Hf = d.subDict("thermodynamics").get<double>("Hf");
            readSensibleReference(d.subDict("thermodynamics"), s);
            s.rho = d.subDict("equationOfState").get<double>("rho");
            im.solids.push_back(s);
        }
        if (const io::Dictionary* rd = chem.findDict("reactions")) {
            for (const std::string& key : rd->keys()) {
                const io::Dictionary* r = rd->findDict(key);
                if (!r) continue;
                const std::string type = r->get<std::string>("type");
                if (type != "irreversibleArrheniusSolidReaction")
                    io::refuse("reactions", "region " + im.region + ": reaction " + key + " of type " + type +
                                                " (irreversibleArrheniusSolidReaction is supported)");
                SolidReaction R;
                R.text = r->get<std::string>("reaction");
                const std::size_t eq = R.text.find('=');
                if (eq == std::string::npos) throw std::runtime_error("reaction " + key + ": no '=' in " + R.text);
                const std::string w = "region " + im.region + " reaction " + key;
                R.lhs = parseSide(R.text.substr(0, eq), species, im.gases, w);
                R.rhs = parseSide(R.text.substr(eq + 1), species, im.gases, w);
                for (const SpecieCoeff& c : R.lhs)
                    if (c.gas) io::refuse("reactions", w + ": a gas on the left-hand side of a solid reaction");
                R.A = r->get<double>("A");
                R.Ta = r->get<double>("Ta");
                R.Tcrit = r->get<double>("Tcrit");
                im.reactions.push_back(R);
            }
        }
        log << "pyrolysisChemistryModel: \n    Number of solids = " << im.solids.size()
            << "\n    Number of gases = " << im.gases.size() << "\n";
        // chemistryProperties
        {
            const io::Dictionary cp =
                io::readDictionary(im.rc->constantDir() + "/chemistryProperties", primary.parseOptions());
            markAll(cp);
            im.chemistry = cp.get<bool>("chemistry");
            const std::string th = cp.subDict("chemistryType").get<std::string>("chemistryThermo");
            if (th != "pyrolysis")
                io::refuse("chemistryProperties", "region " + im.region + ": chemistryThermo " + th +
                                                      " (pyrolysis is supported)");
            const std::string solver = cp.subDict("chemistryType").get<std::string>("chemistrySolver");
            if (im.useOde && solver != "ode")
                io::refuse("chemistryProperties",
                           "region " + im.region + ": chemistrySolver " + solver + " (ode is supported)");
            const io::Dictionary* ocp = cp.findDict("odeCoeffs");
            const io::Dictionary& oc = ocp ? *ocp : cp;
            const std::string odeSolver = oc.getOrDefault<std::string>("solver", "");
            if (im.useOde && odeSolver != "seulex")
                io::refuse("chemistryProperties",
                           "region " + im.region + ": odeCoeffs solver " + odeSolver + " (seulex is supported)");
            im.odeAbsTol = oc.getOrDefault<double>("absTol", 1e-15);
            im.odeRelTol = oc.getOrDefault<double>("relTol", 1e-4);
            im.odeMaxSteps = static_cast<int>(oc.getOrDefault<double>("maxSteps", 10000));
            im.deltaTChemIni = cp.get<double>("initialChemicalTimeStep");
            if (im.useOde)
                for (const SolidReaction& R : im.reactions)
                    if (R.lhs.size() != 1)
                        io::refuse("reactions", "region " + im.region + ": reaction " + R.text +
                                                    " has several left-hand-side species (OpenFOAM's solid chemistry "
                                                    "Jacobian drops them; only single-specie reactions are supported "
                                                    "with useChemistrySolvers true)");
            im.ode.init(static_cast<int>(im.solids.size() + im.gases.size() + 2), im.odeAbsTol, im.odeRelTol,
                        im.odeMaxSteps);
        }
    }
    // radiationProperties: opaqueSolid with greyMeanSolidAbsorptionEmission.
    {
        const io::Dictionary rp =
            io::readDictionary(im.rc->constantDir() + "/radiationProperties", primary.parseOptions());
        markAll(rp);
        const std::string rm = rp.get<std::string>("radiationModel");
        if (rm != "opaqueSolid")
            io::refuse("radiationProperties", "region " + im.region + ": radiationModel " + rm +
                                                  " (opaqueSolid is supported in pyrolysis regions)");
        const std::string ae = rp.get<std::string>("absorptionEmissionModel");
        if (im.thermoModel && ae != "none")
            io::refuse("radiationProperties", "region " + im.region + ": absorptionEmissionModel " + ae +
                                                  " with pyrolysisModel thermo (none is supported)");
        if (!im.thermoModel && ae != "greyMeanSolidAbsorptionEmission")
            io::refuse("radiationProperties", "region " + im.region + ": absorptionEmissionModel " + ae +
                                                  " (greyMeanSolidAbsorptionEmission is supported)");
        const io::Dictionary* cd = rp.findDict(ae + "Coeffs");
        const io::Dictionary& c = cd ? *cd : rp;
        for (const std::string& key : im.thermoModel ? std::vector<std::string>{} : c.keys()) {
            const io::Dictionary* d = c.findDict(key);
            if (!d) continue;
            const auto it = std::find(species.begin(), species.end(), key);
            const double a = d->get<double>("absorptivity"), e = d->get<double>("emissivity");
            if (it == species.end()) {
                io::notices().ignored(rp, key, "region " + im.region + ": specie " + key +
                                                   " is not found in the solid mixture");
                continue;
            }
            im.radSpecies.push_back(static_cast<int>(it - species.begin()));
            im.absorptivity.push_back(a);
            im.emissivity.push_back(e);
        }
    }
    // Solution controls and schemes.
    const io::Dictionary& sol = im.rc->fvSolution();
    im.nNonOrthCorr = sol.subDict("SIMPLE").get<label>("nNonOrthCorr");
    im.hRelax = fv::relaxFactor(sol, "equations", "h");
    im.hSolver = linalg::makeSolver(fv::solverControls(io::solverDict(sol, "h")));
    if (im.solids.size() > 1) im.YSolver = linalg::makeSolver(fv::solverControls(io::solverDict(sol, "Yi")));
    if (!im.moveMesh && !im.thermoModel) im.rhoSolver = linalg::makeSolver(fv::solverControls(io::solverDict(sol, "rho")));
    {
        const fv::FvSchemes schemes(im.rc->fvSchemes());
        if (schemes.ddt("ddt(rho,h)").kind != fv::DdtScheme::Kind::Euler)
            io::refuse("ddtSchemes", "region " + im.region + ": only Euler is supported in pyrolysis regions");
        const auto lap = [&](const std::string& term, bool& harmonic) {
            const std::string e = schemes.entry("laplacianSchemes", term);
            std::istringstream is(e);
            std::string gauss, interp, rest, t;
            is >> gauss >> interp;
            while (is >> t) rest += (rest.empty() ? "" : " ") + t;
            if (gauss != "Gauss" || (interp != "linear" && interp != "harmonic"))
                io::refuse("laplacianSchemes", "region " + im.region + ": " + term + " " + e +
                                                   " (Gauss linear or Gauss harmonic are supported)");
            harmonic = interp == "harmonic";
            return fv::parseLaplacianScheme("Gauss linear " + rest);
        };
        im.lapAlpha = lap("laplacian(thermo:alpha,h)", im.harmonicAlpha);
        im.lapKappa = lap("laplacian(kappa,T)", im.harmonicKappa);
        for (const fv::LaplacianScheme* l : {&im.lapAlpha, &im.lapKappa})
            if (l->snGrad.kind != fv::SnGradScheme::Kind::uncorrected &&
                l->snGrad.kind != fv::SnGradScheme::Kind::orthogonal && l->snGrad.kind != fv::SnGradScheme::Kind::corrected)
                io::refuse("laplacianSchemes", "region " + im.region + ": snGrad scheme not supported here");
        if (im.qrHSource && schemes.entry("interpolationSchemes", "interpolate(qr)") != "linear")
            io::refuse("interpolationSchemes", "region " + im.region + ": interpolate(qr) must be linear");
    }

    // Fields.
    const fv::FvContext& ctx = *im.ctx;
    const label np = static_cast<label>(ctx.patches().size());
    im.Tdata = im.rc->readField("T", startTime);
    im.TKind.assign(static_cast<std::size_t>(np), Impl::tOther);
    im.qrNbr.assign(static_cast<std::size_t>(np), 0);
    im.filmBC.assign(static_cast<std::size_t>(np), Impl::FilmBC{});
    im.qrIncident.resize(static_cast<std::size_t>(np));
    im.extWall.resize(static_cast<std::size_t>(np));
    std::vector<char> TfileGradient(static_cast<std::size_t>(np), 0);
    for (label i = 0; i < np; ++i) {
        const io::PatchFieldData& pd = im.Tdata.patches[static_cast<std::size_t>(i)];
        const std::size_t ik = static_cast<std::size_t>(i);
        if (pd.type == "empty" || ctx.coupledPatch(i)) continue;
        if (pd.type == "fixedValue") {
            im.TKind[ik] = Impl::tFixed;
        } else if (pd.type == "zeroGradient") {
            im.TKind[ik] = Impl::tZeroGradient;
        } else if (pd.type == fv::radCoupledTemperatureType() || pd.type == fv::coupledTemperatureType()) {
            im.TKind[ik] = Impl::tCoupled;
            const std::string where = "region " + im.region + ": patch " + pd.name + ": ";
            const io::Dictionary& d = pd.dict;
            if (d.getOrDefault<std::string>("Tnbr", "T") != "T")
                io::refuse("T", where + "Tnbr " + d.get<std::string>("Tnbr") + " (T is supported)");
            if (d.getOrDefault<std::string>("kappaMethod", "fluidThermo") != "solidThermo")
                io::refuse("T", where + "kappaMethod " + d.getOrDefault<std::string>("kappaMethod", "fluidThermo") +
                                    " (solidThermo is supported in the pyrolysis region)");
            if (pd.type == fv::radCoupledTemperatureType()) {
                if (d.getOrDefault<std::string>("qr", "none") != "none")
                    io::refuse("T", where + "qr " + d.get<std::string>("qr") +
                                        " (none is supported in the pyrolysis region)");
                const std::string q = d.getOrDefault<std::string>("qrNbr", "none");
                if (q != "none" && q != "qr") io::refuse("T", where + "qrNbr " + q + " (qr or none is supported)");
                im.qrNbr[ik] = q != "none";
                if (d.getOrDefault<bool>("thermalInertia", false))
                    io::refuse("T", where + "thermalInertia true is not supported in the pyrolysis region");
            }
            if (hasWallLayers(d))
                io::refuse("T", where + "thicknessLayers/kappaLayers are not supported in the pyrolysis region");
            markAll(d);
        } else if (pd.type == "filmPyrolysisRadiativeCoupledMixed") {
            im.TKind[ik] = Impl::tCoupled;
            const std::string where = "region " + im.region + ": patch " + pd.name + ": " + pd.type + ": ";
            const io::Dictionary& d = pd.dict;
            if (d.get<std::string>("Tnbr") != "T")
                io::refuse("T", where + "Tnbr " + d.get<std::string>("Tnbr") + " (T is supported)");
            if (d.getOrDefault<std::string>("kappaMethod", "fluidThermo") != "solidThermo")
                io::refuse("T", where + "kappaMethod " + d.getOrDefault<std::string>("kappaMethod", "fluidThermo") +
                                    " (solidThermo is supported in the pyrolysis region)");
            if (d.getOrDefault<std::string>("pyrolysisRegion", "pyrolysisProperties") != im.region)
                io::refuse("T", where + "pyrolysisRegion " +
                                    d.getOrDefault<std::string>("pyrolysisRegion", "pyrolysisProperties") +
                                    " is not this region");
            // qr: the gas's radiative flux on the dry part (none: zero);
            // qrNbr is not read by this condition.
            const std::string q = d.get<std::string>("qr");
            if (q != "none" && q != "qr") io::refuse("T", where + "qr " + q + " (qr or none is supported)");
            im.qrNbr[ik] = q != "none";
            Impl::FilmBC& fb = im.filmBC[ik];
            fb.on = true;
            fb.dry = d.get<double>("filmDeltaDry");
            fb.wet = d.get<double>("filmDeltaWet");
            fb.scaling = d.getOrDefault<double>("convectiveScaling", 1.0);
            const std::size_t n = static_cast<std::size_t>(ctx.patches()[ik].size);
            fb.refGrad = d.found("refValue") ? io::readPatchEntry(d, "refGradient", 1, n) : std::vector<double>(n, 0.0);
            if (d.found("refValue") && d.found("valueFraction")) {
                fb.fileRefValue = io::readPatchEntry(d, "refValue", 1, n);
                fb.fileValueFraction = io::readPatchEntry(d, "valueFraction", 1, n);
            }
            const std::string fr = d.getOrDefault<std::string>("filmRegion", "surfaceFilmProperties");
            if (!im.filmRegion.empty() && im.filmRegion != fr)
                io::refuse("T", where + "filmRegion " + fr + " (one film region is supported)");
            im.filmRegion = fr;
            markAll(d);
        } else if (pd.type == fv::externalWallTemperatureType()) {
            const std::string where = "region " + im.region + ": patch " + pd.name + ": " + pd.type + ": ";
            const io::Dictionary& d = pd.dict;
            const std::string km = d.getOrDefault<std::string>("kappaMethod", "fluidThermo");
            if (km != "solidThermo") io::refuse("T", where + "kappaMethod " + km + " (solidThermo is supported)");
            const std::string mode = d.get<std::string>("mode");
            if (mode != "coefficient") io::refuse("T", where + "mode " + mode + " (coefficient is supported)");
            if (d.getOrDefault<std::string>("qr", "none") != "none")
                io::refuse("T", where + "qr " + d.get<std::string>("qr") + " (none is supported)");
            im.TKind[ik] = Impl::tExternal;
            Impl::ExternalWall& w = im.extWall[ik];
            w.h = io::readPatchEntry(d, "h", 1, static_cast<std::size_t>(ctx.patches()[ik].size));
            w.Ta = fv::Function1<scalar>::New("Ta", d);
            if (d.found("thicknessLayers")) {
                const std::vector<double> t = d.get<std::vector<double>>("thicknessLayers");
                const std::vector<double> k = d.get<std::vector<double>>("kappaLayers");
                if (t.size() != k.size())
                    throw std::runtime_error(where + "thicknessLayers and kappaLayers differ in length");
                for (std::size_t j = 0; j < t.size(); ++j)
                    if (k[j] > 0) w.solidRes += t[j] / k[j];
            }
            w.emissivity = d.getOrDefault<double>("emissivity", 0.0);
            w.relaxation = d.getOrDefault<double>("relaxation", 1.0);
            markAll(d);
        } else if (pd.type == "fixedIncidentRadiation") {
            im.TKind[ik] = Impl::tIncident;
            markAll(pd.dict);  // kappa, alpha, alphaAni: unused with kappaMethod solidThermo
            const std::string km = pd.dict.getOrDefault<std::string>("kappaMethod", "fluidThermo");
            if (km != "solidThermo")
                io::refuse("T", "region " + im.region + ": patch " + pd.name + ": fixedIncidentRadiation kappaMethod " +
                                    km + " (solidThermo is supported)");
            im.qrIncident[ik] = io::readPatchEntry(pd.dict, "qrIncident", 1, static_cast<std::size_t>(ctx.patches()[ik].size));
            TfileGradient[ik] = pd.dict.found("gradient") && pd.dict.found("value");
        } else {
            io::refuse("T", "region " + im.region + ": patch " + pd.name + " of type " + pd.type +
                                " (fixedValue, zeroGradient, fixedIncidentRadiation, externalWallHeatFluxTemperature "
                                "and the coupled temperature conditions are supported)");
        }
    }
    im.T = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, im.Tdata));
    im.pdata = im.rc->readField("p", startTime);
    im.p = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, im.pdata));
    if (im.thermoModel) {
        // thermo has no qr (qrHSource is reactingOneDim's).
        im.qrKind.assign(static_cast<std::size_t>(np), 0);
        im.qr = std::make_unique<fv::volScalarField>(ctx, "qr", scalar(0), "calculated");
    } else {
        im.qrData = im.rc->readField("qr", startTime);
        im.qrKind.assign(static_cast<std::size_t>(np), 0);
        for (label i = 0; i < np; ++i) {
            const io::PatchFieldData& pd = im.qrData.patches[static_cast<std::size_t>(i)];
            if (pd.type == "empty" || pd.type == "zeroGradient" || ctx.coupledPatch(i)) continue;
            if (pd.type == "fixedValue" || pd.type == "calculated") {
                im.qrKind[static_cast<std::size_t>(i)] = 1;
                continue;
            }
            if (im.qrHSource || pd.type != "mappedField")
                io::refuse("qr", "region " + im.region + ": patch " + pd.name + " of type " + pd.type +
                                     " (the qr coupled from the gas is not supported yet)");
            // mappedField of the gas qr: only evaluated by updateqr (qrHSource),
            // so it keeps its file value.
            markAll(pd.dict);
            im.qrKind[static_cast<std::size_t>(i)] = 1;
        }
        {
            io::FieldData d = im.qrData;
            for (io::PatchFieldData& pd : d.patches)
                if (pd.type == "mappedField") pd.type = "calculated";
            im.qr = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, d));
        }
    }
    std::vector<char> Y0FromFile;
    if (!im.thermoModel) {
        for (const Solid& s : im.solids) {
            io::FieldData d;
            if (im.rc->hasField(s.name, startTime)) {
                d = im.rc->readField(s.name, startTime);
            } else {
                if (!im.rc->hasField("Ydefault", startTime))
                    throw std::runtime_error("region " + im.region + ": specie " + s.name + ": no field file " +
                                             startTime + "/" + s.name + " and no Ydefault");
                d = im.rc->readField("Ydefault", startTime);
                d.name = s.name;
            }
            im.Y.push_back(std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, d)));
            im.Ydata.push_back(std::move(d));
        }
        for (const Solid& s : im.solids) {
            const bool f = im.rc->hasField(s.name + "0", startTime);
            Y0FromFile.push_back(f);
            im.Y0data.push_back(im.rc->readField(f ? s.name + "0" : "Y0Default", startTime));
        }
    }
    // The energy h: fixedEnergy where T is fixed, gradientEnergy elsewhere.
    {
        std::vector<fv::PatchFieldSpec<scalar>> specs(static_cast<std::size_t>(np));
        for (label i = 0; i < np; ++i) {
            const std::size_t ik = static_cast<std::size_t>(i);
            if (im.T->patchField(i).isEmpty()) {
                specs[ik].type = "empty";
            } else if (ctx.coupledPatch(i)) {
                specs[ik].type = im.pm.patches[ik].type;  // processor
            } else if (im.TKind[ik] == Impl::tFixed) {
                specs[ik].type = "fixedValue";
                specs[ik].value = {scalar(0)};
            } else if (im.TKind[ik] == Impl::tCoupled || im.TKind[ik] == Impl::tExternal) {
                // mixedEnergy: refValue 0, valueFraction 0, refGrad the
                // initial snGrad (heBoundaryCorrection).
                specs[ik].type = "mixed";
                specs[ik].refValue = {scalar(0)};
                specs[ik].refGradient = {scalar(0)};
                specs[ik].valueFraction = {scalar(0)};
            } else {
                specs[ik].type = "fixedGradient";
                specs[ik].gradient = {scalar(0)};
            }
        }
        im.h = std::make_unique<fv::volScalarField>(ctx, "h", std::vector<scalar>(static_cast<std::size_t>(ctx.nCells()), 0),
                                                    specs);
    }
    im.refreshGeometry();
    const std::size_t n = static_cast<std::size_t>(ctx.nCells()), nbf = static_cast<std::size_t>(ctx.nBoundaryFaces());
    im.TC = toDouble(im.T->internalToHost());
    im.TB = toDouble(im.T->boundaryToHost());
    for (label i = 0; i < np; ++i) {
        const std::size_t ik = static_cast<std::size_t>(i);
        if (im.TKind[ik] != Impl::tIncident) continue;
        const Patch& pp = im.patch(i);
        const std::vector<double> fileValue = toDouble(im.Tdata.patchValues(ik, static_cast<std::size_t>(pp.size)));
        for (label k = 0; k < pp.size; ++k) {
            const label b = pp.start - im.ni() + k;
            im.TB[static_cast<std::size_t>(b)] = TfileGradient[ik] && !fileValue.empty()
                                                      ? fileValue[static_cast<std::size_t>(k)]
                                                      : im.TC[static_cast<std::size_t>(im.faceCell(b))];
        }
        if (TfileGradient[ik]) {
            const std::vector<double> g =
                io::readPatchEntry(im.Tdata.patches[ik].dict, "gradient", 1, static_cast<std::size_t>(pp.size));
            dynamic_cast<fv::MixedPatchField<scalar>&>(im.T->patchField(i)).refGrad().assign(toScalar(g));
        }
    }
    // A restart: OpenFOAM's mixed conditions read back their coefficients,
    // and the snGrad in the first step's explicit terms comes from them. The
    // file's value is older than its cells (T was evaluated before the energy
    // solve), so that solve takes the values these coefficients stand for; the
    // wall T itself (TB) stays the file's.
    {
        std::vector<scalar> tb = im.T->boundaryToHost();
        bool any = false;
        for (label i = 0; i < np; ++i) {
            const std::size_t ik = static_cast<std::size_t>(i);
            if (im.TKind[ik] != Impl::tCoupled && im.TKind[ik] != Impl::tExternal) continue;
            const io::Dictionary& d = im.Tdata.patches[ik].dict;
            if (!d.found("refValue") || !d.found("refGradient") || !d.found("valueFraction")) continue;
            const Patch& pp = im.patch(i);
            const auto entry = [&](const char* name) {
                return io::readPatchEntry(d, name, 1, static_cast<std::size_t>(pp.size));
            };
            const std::vector<double> rv = entry("refValue"), rg = entry("refGradient"), f = entry("valueFraction");
            for (label k = 0; k < pp.size; ++k) {
                const std::size_t kk = static_cast<std::size_t>(k);
                const label b = pp.start - im.ni() + k;
                const double Tc = im.TC[static_cast<std::size_t>(im.faceCell(b))];
                tb[static_cast<std::size_t>(b)] = static_cast<scalar>(
                    f[kk] * rv[kk] +
                    (1 - f[kk]) * (Tc + rg[kk] / im.deltaCoeffs[static_cast<std::size_t>(pp.start + k)]));
            }
            any = true;
        }
        if (any) im.TBrestart = std::move(tb);
    }
    im.YC.resize(im.solids.size());
    im.YB.resize(im.solids.size());
    for (std::size_t i = 0; i < im.solids.size(); ++i) {
        if (im.thermoModel) {  // the pure solid
            im.YC[i].assign(n, 1.0);
            im.YB[i].assign(nbf, 1.0);
            continue;
        }
        im.YC[i] = toDouble(im.Y[i]->internalToHost());
        im.YB[i] = toDouble(im.Y[i]->boundaryToHost());
    }
    if (!im.thermoModel) {
        // multiComponentMixture::correctMassFractions: the fractions read are
        // divided by their sum (fixedValue patches keep theirs).
        std::vector<double> sumC(n, 0.0), sumB(nbf, 0.0);
        for (const auto& y : im.YC)
            for (std::size_t c = 0; c < n; ++c) sumC[c] += y[c];
        for (const auto& y : im.YB)
            for (std::size_t b = 0; b < nbf; ++b) sumB[b] += y[b];
        for (std::size_t i = 0; i < im.solids.size(); ++i) {
            for (std::size_t c = 0; c < n; ++c) im.YC[i][c] /= sumC[c];
            for (label pi = 0; pi < np; ++pi) {
                if (im.Ydata[i].patches[static_cast<std::size_t>(pi)].type == "fixedValue") continue;
                const Patch& pp = im.patch(pi);
                for (label k = 0; k < pp.size; ++k) {
                    const std::size_t b = static_cast<std::size_t>(pp.start - im.ni() + k);
                    if (sumB[b] != 0) im.YB[i][b] /= sumB[b];
                }
            }
            im.pushY(i);
        }
    }
    im.pC = toDouble(im.p->internalToHost());
    im.pB = toDouble(im.p->boundaryToHost());
    im.qrC = toDouble(im.qr->internalToHost());
    im.qrB = toDouble(im.qr->boundaryToHost());
    // heThermo::init: h = HE(p, T) on cells and patches; the gradient
    // patches take the snGrad of these values.
    im.hC.assign(n, 0.0);
    im.hB.assign(nbf, 0.0);
    for (label c = 0; c < ctx.nCells(); ++c)
        im.hC[static_cast<std::size_t>(c)] = im.massMix(im.cellY(c)).hs(im.TC[static_cast<std::size_t>(c)]);
    for (label i = 0; i < np; ++i) {
        if (im.T->patchField(i).isEmpty()) continue;
        const Patch& pp = im.patch(i);
        std::vector<scalar> g(static_cast<std::size_t>(pp.size));
        for (label k = 0; k < pp.size; ++k) {
            const label b = pp.start - im.ni() + k;
            const std::size_t bk = static_cast<std::size_t>(b);
            im.hB[bk] = im.massMix(im.faceY(b)).hs(im.TB[bk]);
            g[static_cast<std::size_t>(k)] = static_cast<scalar>(
                (im.hB[bk] - im.hC[static_cast<std::size_t>(im.faceCell(b))]) *
                im.deltaCoeffs[static_cast<std::size_t>(pp.start + k)]);
        }
        if (im.TKind[static_cast<std::size_t>(i)] != Impl::tFixed && !ctx.coupledPatch(i))
            dynamic_cast<fv::MixedPatchField<scalar>&>(im.h->patchField(i)).refGrad().assign(g);
    }
    im.rhoTC.assign(n, 0.0);
    im.rhoTB.assign(nbf, 0.0);
    im.alphaC.assign(n, 0.0);
    im.alphaB.assign(nbf, 0.0);
    im.calculateThermo();
    im.rhoC = im.rhoTC;
    im.rhoB = im.rhoTB;
    im.Ys0.resize(im.solids.size());
    for (std::size_t i = 0; i < Y0FromFile.size(); ++i) {
        if (Y0FromFile[i]) {
            im.Ys0[i] = im.Y0data[i].internalValues(n);
        } else {
            im.Ys0[i].resize(n);
            for (std::size_t c = 0; c < n; ++c) im.Ys0[i][c] = im.rhoTC[c] * std::max(im.YC[i][c], 0.001) * im.V[c];
        }
    }
    im.RRs.assign(im.solids.size(), std::vector<double>(n, 0.0));
    im.deltaTChem.assign(n, im.deltaTChemIni);
    im.RRg.assign(im.gases.size(), std::vector<double>(n, 0.0));
    im.Qdot.assign(n, 0.0);
    im.reacting.assign(n, 1);
    im.phiGas.assign(static_cast<std::size_t>(im.nf()), 0.0);
    if (im.rc->hasField("phiGas", startTime)) {
        const std::vector<double> read =
            toDouble(makeSurfaceField(ctx, im.rc->readField("phiGas", startTime)).values().toHost());
        std::copy_n(read.begin(), std::min(read.size(), im.phiGas.size()), im.phiGas.begin());
    }
    im.initColumns();
    return py;
}


double Pyrolysis::maxDiff() const { return impl_->maxDi; }

double Pyrolysis::solidRegionDiffNo(double deltaT) const {
    const Impl& im = *impl_;
    if (im.thermoModel) return -1e300;
    // max over the region's own internal faces (not the processor faces),
    // then over the processors (returnReduce maxOp).
    double di = -1e300;
    if (im.nPolyInternal() > 0) {
        for (label f = 0; f < im.nPolyInternal(); ++f) {
            const std::size_t fk = static_cast<std::size_t>(f);
            const std::size_t o = static_cast<std::size_t>(im.owner[fk]),
                              n = static_cast<std::size_t>(im.neighbour[fk]);
            const double w = im.weights[fk];
            const double CpO = im.massMix(im.cellY(static_cast<label>(o))).Cp;
            const double CpN = im.massMix(im.cellY(static_cast<label>(n))).Cp;
            const double kO = CpO * im.alphaC[o], kN = CpN * im.alphaC[n];
            const double kf = w * (kO - kN) + kN;
            const double rcO = CpO * im.rhoC[o], rcN = CpN * im.rhoC[n];
            const double rcf = w * (rcO - rcN) + rcN;
            const double dc = im.deltaCoeffs[fk];
            di = std::max(di, dc * dc * kf / rcf);
        }
        di *= deltaT;
    }
    return parallel::active() ? static_cast<double>(parallel::max(static_cast<scalar>(di))) : di;
}

void Pyrolysis::setTime(double time) { impl_->timeValue = time; }

void Pyrolysis::evolve(double deltaT) {
    Impl& im = *impl_;
    std::ostream& log = im.out();
    if (im.thermoModel) {
        // thermo::evolveRegion: the energy alone, then the thermo.
        log << "\nEvolving energy in region: " << im.region << "\n";
        const std::vector<double> rho0 = im.rhoC, h0 = im.hC;
        for (label k = 0; k <= im.nNonOrthCorr; ++k) im.solveEnergy(deltaT, rho0, h0, im.V);
        im.calculateThermo();
        return;
    }
    log << "\nEvolving pyrolysis in region: " << im.region << "\n";
    // Old-time values of the step.
    const std::vector<double> rho0 = im.rhoC, h0 = im.hC;
    const std::vector<std::vector<double>> Y0 = im.YC;
    if (im.useOde)
        im.chemistrySolve(deltaT);
    else
        im.chemistryCalculate();
    const std::vector<double> V0 = im.V;
    im.solveContinuity(deltaT);
    // chemistryQdot = -sum_i Hf_i RRs_i
    std::fill(im.Qdot.begin(), im.Qdot.end(), 0.0);
    if (im.chemistry)
        for (std::size_t i = 0; i < im.solids.size(); ++i)
            for (std::size_t c = 0; c < im.Qdot.size(); ++c) im.Qdot[c] -= im.solids[i].Hf * im.RRs[i][c];
    if (im.qrHSource) im.updateqr();
    im.updatePhiGas();
    im.solveSpecies(deltaT, rho0, Y0, im.moved ? V0 : im.V);
    for (label k = 0; k <= im.nNonOrthCorr; ++k) im.solveEnergy(deltaT, rho0, h0, im.moved ? V0 : im.V);
    // calculateMassTransfer
    if (im.infoOutput) {
        double q = 0, g = 0, s = 0;
        for (label c = 0; c < im.nc(); ++c) {
            const std::size_t ck = static_cast<std::size_t>(c);
            q += im.V[ck] * im.Qdot[ck];
            double rg = 0, rs = 0;
            for (const auto& r : im.RRg) rg += r[ck];
            for (const auto& r : im.RRs) rs += r[ck];
            g += im.V[ck] * rg;
            s += im.V[ck] * rs;
        }
        // fvc::domainIntegrate: gSum(V f)
        const std::vector<double> sums = parallel::treeSum({q, g, s});
        im.totalHeatRR = sums[0];
        im.addedGasMass += sums[1] * deltaT;
        im.lostSolidMass += sums[2] * deltaT;
    }
    im.calculateThermo();
    // gMin/gMax (a processor without cells contributes nothing)
    double Tmin = 1e300, Tmax = -1e300;
    for (double t : im.TC) {
        Tmin = std::min(Tmin, t);
        Tmax = std::max(Tmax, t);
    }
    if (parallel::active()) {
        double mm[2] = {-Tmin, Tmax};
        std::vector<double> all = parallel::allGathervOf(std::vector<double>(mm, mm + 2));
        for (std::size_t r = 0; r < all.size() / 2; ++r) {
            mm[0] = std::max(mm[0], all[2 * r]);
            mm[1] = std::max(mm[1], all[2 * r + 1]);
        }
        Tmin = -mm[0];
        Tmax = mm[1];
    }
    log << "pyrolysis min/max(T) = " << fmt(Tmin, im.precision) << ", " << fmt(Tmax, im.precision) << "\n";
    if (im.infoOutput) {
        log << "\nPyrolysis in region: " << im.region << "\n"
            << "    Total gas mass produced  [kg] = " << fmt(im.addedGasMass, im.precision) << "\n"
            << "    Total solid mass lost    [kg] = " << fmt(im.lostSolidMass, im.precision) << "\n"
            << "    Total heat release rate [J/s] = " << fmt(im.totalHeatRR, im.precision) << "\n\n";
    }
}

void Pyrolysis::coupleGas(const fv::FvContext& gas, GasDataFn data) {
    Impl& im = *impl_;
    im.gasData = std::move(data);
    im.links.clear();
    const auto& gp = gas.patches();
    const auto& rp = im.ctx->patches();
    const auto& Cg = gas.mesh().hostGeometry().faceCentres;
    for (label pi : im.coupledPatches) {
        const std::string& name = im.pm.patches[static_cast<std::size_t>(pi)].name;
        Impl::Link l;
        for (std::size_t k = 0; k < rp.size(); ++k)
            if (rp[k].name == name) l.patch = static_cast<label>(k);
        const PatchMapping& mp = rp[static_cast<std::size_t>(l.patch)].mapping;
        const std::string where = "pyrolysis region " + im.region + ", patch " + name + ": ";
        if (mp.sampleMode != "nearestPatchFace")
            io::refuse("pyrolysis", where + "sampleMode " + mp.sampleMode + " (nearestPatchFace is supported)");
        for (std::size_t k = 0; k < gp.size(); ++k)
            if (gp[k].name == mp.samplePatch) l.gasPatch = static_cast<label>(k);
        if (l.gasPatch < 0) throw std::runtime_error(where + "samplePatch " + mp.samplePatch + " not found in the gas");
        const Patch& a = rp[static_cast<std::size_t>(l.patch)];
        const Patch& b = gp[static_cast<std::size_t>(l.gasPatch)];
        // mappedPatchBase::samplePoints: each side samples the other's
        // patch face nearest to its own face centre plus its offset (the
        // panel's thickness on the far side of a baffle panel extruded by
        // extrudeToRegionMesh, else zero up to round-off).
        const auto shifted = [&](const PatchMapping& m, std::vector<Vec3> c, const std::string& side) {
            if (m.offsetMode == "normal" && m.distance != 0)
                io::refuse("pyrolysis", where + side + " offsetMode normal (uniform or nonuniform offsets are supported)");
            if (m.offsetMode == "nonuniform" && m.offsets.size() != c.size())
                throw std::runtime_error(where + side + ": " + std::to_string(m.offsets.size()) + " offsets for " +
                                         std::to_string(c.size()) + " faces");
            for (std::size_t k = 0; k < c.size(); ++k)
                c[k] = c[k] + (m.offsetMode == "nonuniform" ? m.offsets[k] : m.offset);
            return c;
        };
        const auto nearest = [](const std::vector<Vec3>& from, const std::vector<Vec3>& to) {
            std::vector<label> m(from.size());
            for (std::size_t i = 0; i < from.size(); ++i) {
                double best = std::numeric_limits<double>::max();
                for (std::size_t j = 0; j < to.size(); ++j) {
                    const double d = magSqr(to[j] - from[i]);
                    if (d < best) {
                        best = d;
                        m[i] = static_cast<label>(j);
                    }
                }
            }
            return m;
        };
        std::vector<Vec3> ca(static_cast<std::size_t>(a.size)), cb(static_cast<std::size_t>(b.size));
        for (label k = 0; k < a.size; ++k) ca[static_cast<std::size_t>(k)] = im.Cf[static_cast<std::size_t>(a.start + k)];
        for (label k = 0; k < b.size; ++k) cb[static_cast<std::size_t>(k)] = Cg[static_cast<std::size_t>(b.start + k)];
        // Decomposed: the nearest face among every processor's faces of
        // the other patch (mappedPatchBase's parallel search).
        l.global = parallel::active();
        l.toGas = nearest(shifted(mp, ca, "region side"), Impl::gathered(cb, l.global));
        l.fromGas = nearest(shifted(b.mapping, cb, "gas side"), Impl::gathered(ca, l.global));
        im.gatherPhiGas(l);
        im.links.push_back(std::move(l));
    }
}

bool Pyrolysis::hasCoupledTemperature() const {
    for (int k : impl_->TKind)
        if (k == Impl::tCoupled) return true;
    return false;
}

std::vector<label> Pyrolysis::coupledGasPatches() const {
    std::vector<label> out;
    for (const Impl::Link& l : impl_->links)
        if (impl_->TKind[static_cast<std::size_t>(l.patch)] == Impl::tCoupled) out.push_back(l.gasPatch);
    return out;
}

Pyrolysis::GasPatchData Pyrolysis::regionSide(label gasPatch) const {
    const Impl& im = *impl_;
    const Impl::Link& l = im.linkOfGas(gasPatch);
    const Patch& pp = im.patch(l.patch);
    const label b0 = pp.start - im.ni();
    // The region patch's face-cell T and kappa*deltaCoeffs (of every
    // processor in a decomposed run: collective).
    std::vector<double> Tc(static_cast<std::size_t>(pp.size)), KDelta(static_cast<std::size_t>(pp.size));
    for (label k = 0; k < pp.size; ++k) {
        const label b = b0 + k;
        const double kappa = im.massMix(im.faceY(b)).Cp * im.alphaB[static_cast<std::size_t>(b)];
        Tc[static_cast<std::size_t>(k)] = im.TC[static_cast<std::size_t>(im.faceCell(b))];
        KDelta[static_cast<std::size_t>(k)] = kappa * im.deltaCoeffs[static_cast<std::size_t>(pp.start + k)];
    }
    Tc = Impl::gathered(Tc, l.global);
    KDelta = Impl::gathered(KDelta, l.global);
    GasPatchData out;
    out.Tc.resize(l.fromGas.size());
    out.KDelta.resize(l.fromGas.size());
    for (std::size_t j = 0; j < l.fromGas.size(); ++j) {
        const std::size_t k = static_cast<std::size_t>(l.fromGas[j]);
        out.Tc[j] = Tc[k];
        out.KDelta[j] = KDelta[k];
    }
    return out;
}

void Pyrolysis::coupleFilm(FilmDataFn data) { impl_->filmData = std::move(data); }
std::string Pyrolysis::filmRegionName() const { return impl_->filmRegion; }
const std::string& Pyrolysis::regionName() const { return impl_->region; }

std::vector<double> Pyrolysis::boundaryTemperature(label gasPatch) const {
    const Impl& im = *impl_;
    const Impl::Link& l = im.linkOfGas(gasPatch);
    const Patch& pp = im.patch(l.patch);
    const label b0 = pp.start - im.ni();
    std::vector<double> Tb(static_cast<std::size_t>(pp.size));
    for (label k = 0; k < pp.size; ++k) Tb[static_cast<std::size_t>(k)] = im.TB[static_cast<std::size_t>(b0 + k)];
    Tb = Impl::gathered(Tb, l.global);
    std::vector<double> out(l.fromGas.size());
    for (std::size_t j = 0; j < l.fromGas.size(); ++j) out[j] = Tb[static_cast<std::size_t>(l.fromGas[j])];
    return out;
}

std::vector<double> Pyrolysis::sampledFlux(label gasPatch, const std::string& name) const {
    const Impl::Link& l = impl_->linkOfGas(gasPatch);
    if (name != "phiGas")
        io::refuse("mappedFlowRate", "nbrPhi " + name + " of the pyrolysis region (phiGas is supported)");
    std::vector<double> out(l.fromGas.size());
    for (std::size_t j = 0; j < out.size(); ++j) out[j] = l.phiGas[static_cast<std::size_t>(l.fromGas[j])];
    return out;
}

std::vector<double> Pyrolysis::sampledEmissivity(label gasPatch) const {
    const Impl& im = *impl_;
    const Impl::Link& l = im.linkOfGas(gasPatch);
    const Patch& pp = im.patch(l.patch);
    const std::vector<double> e = im.emission(false);
    std::vector<double> ef(static_cast<std::size_t>(pp.size));
    for (label k = 0; k < pp.size; ++k)
        ef[static_cast<std::size_t>(k)] = e[static_cast<std::size_t>(im.faceCell(pp.start - im.ni() + k))];
    ef = Impl::gathered(ef, l.global);
    std::vector<double> out(l.fromGas.size());
    for (std::size_t j = 0; j < out.size(); ++j) out[j] = ef[static_cast<std::size_t>(l.fromGas[j])];
    return out;
}

void Pyrolysis::write(double time, long long timeIndex, double deltaT) {
    Impl& im = *impl_;
    const fv::FvContext& ctx = *im.ctx;
    std::vector<io::FieldData> data;
    data.push_back(toFieldData(*im.T, im.Tdata));
    data.push_back(toFieldData(*im.p, im.pdata));
    if (im.thermoModel) {
        std::vector<const io::FieldData*> ptrs;
        for (const auto& d : data) ptrs.push_back(&d);
        im.rc->writeTime(time, ptrs, timeIndex, deltaT);
        return;
    }
    data.push_back(toFieldData(*im.qr, im.qrData));
    for (std::size_t i = 0; i < im.solids.size(); ++i) data.push_back(toFieldData(*im.Y[i], im.Ydata[i]));
    for (std::size_t i = 0; i < im.solids.size(); ++i) {
        io::FieldData d = im.Y0data[i];
        d.name = im.solids[i].name + "0";
        d.internalUniform = false;
        d.internal = im.Ys0[i];
        data.push_back(std::move(d));
    }
    {
        fv::volScalarField r(ctx, "rho", scalar(0), "calculated");
        r.setInternal(toScalar(im.rhoC));
        setBoundary(r, im.rhoB);
        data.push_back(toFieldData(r, dimensions(1, -3, 0), "calculated"));
    }
    {
        fv::volScalarField q(ctx, "chemistryQdot", scalar(0), "calculated");
        q.setInternal(toScalar(im.Qdot));
        data.push_back(toFieldData(q, dimensions(1, -1, -3), "calculated"));
    }
    {
        fv::surfaceScalarField g(ctx, "phiGas", scalar(0));
        g.values().assign(toScalar(im.phiGas));
        data.push_back(toFieldData(g, dimensions(1, 0, -1)));
    }
    if (im.moved) {
        fv::surfaceScalarField mp(ctx, "meshPhi", scalar(0));
        mp.values().assign(toScalar(im.meshPhi));
        data.push_back(toFieldData(mp, dimensions(0, 3, -1)));
    }
    std::vector<const io::FieldData*> ptrs;
    for (const auto& d : data) ptrs.push_back(&d);
    im.rc->writeTime(time, ptrs, timeIndex, deltaT);
    if (im.moved) {
        const std::string tn = io::timeName(time, im.rc->control());
        io::writePoints(im.pm.points, im.rc->dataDir() + "/" + tn + "/" + im.region + "/polyMesh",
                        tn + "/" + im.region + "/polyMesh", im.rc->control().writeOptions());
    }
}

}  // namespace vela::solvers
