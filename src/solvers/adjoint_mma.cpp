// SPDX-License-Identifier: LicenseRef-VelaCFD
//
// updateMethod MMA (OpenFOAM v2412): the method of moving asymptotes. The
// subproblem of each cycle (variables x, y, z; multipliers lamda, ksi, Eta,
// mu, zeta, s) is solved by Newton steps on its perturbed KKT conditions,
// the perturbation eps shrinking tenfold whenever the residuals drop below
// 0.9 eps, down to 1e-7. Every operation keeps OpenFOAM's order of
// evaluation, so results agree to round-off.
#include "vela/solvers/adjoint_mma.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "vela/parallel/comm.hpp"

namespace vela::solvers {

namespace {

inline std::size_t sz(label i) { return static_cast<std::size_t>(i); }
inline scalar sqr(scalar x) { return x * x; }
inline scalar pow3(scalar x) { return x * x * x; }
constexpr scalar kSmall = sizeof(scalar) == 4 ? scalar(1e-6) : scalar(1e-15);
constexpr scalar kGreat = sizeof(scalar) == 4 ? scalar(1e6) : scalar(1e15);

}  // namespace

std::vector<scalar> luSolve(std::vector<scalar> a, std::vector<scalar> b) {
    const std::size_t m = b.size();
    std::vector<scalar> vv(m);
    std::vector<std::size_t> piv(m, 0);
    for (std::size_t i = 0; i < m; ++i) {
        scalar big = 0;
        for (std::size_t j = 0; j < m; ++j) big = std::max(big, std::abs(a[i * m + j]));
        if (big == 0) throw std::runtime_error("LUDecompose: singular matrix");
        vv[i] = scalar(1) / big;
    }
    for (std::size_t j = 0; j < m; ++j) {
        for (std::size_t i = 0; i < j; ++i) {
            scalar sum = a[i * m + j];
            for (std::size_t k = 0; k < i; ++k) sum -= a[i * m + k] * a[k * m + j];
            a[i * m + j] = sum;
        }
        std::size_t iMax = 0;
        scalar big = 0;
        for (std::size_t i = j; i < m; ++i) {
            scalar sum = a[i * m + j];
            for (std::size_t k = 0; k < j; ++k) sum -= a[i * m + k] * a[k * m + j];
            a[i * m + j] = sum;
            const scalar t = vv[i] * std::abs(sum);
            if (t >= big) {
                big = t;
                iMax = i;
            }
        }
        piv[j] = iMax;
        if (j != iMax) {
            for (std::size_t k = 0; k < m; ++k) std::swap(a[j * m + k], a[iMax * m + k]);
            vv[iMax] = vv[j];
        }
        if (a[j * m + j] == 0) a[j * m + j] = scalar(1e-15);
        if (j != m - 1) {
            const scalar r = scalar(1) / a[j * m + j];
            for (std::size_t i = j + 1; i < m; ++i) a[i * m + j] *= r;
        }
    }
    std::size_t ii = 0;
    for (std::size_t i = 0; i < m; ++i) {
        const std::size_t ip = piv[i];
        scalar sum = b[ip];
        b[ip] = b[i];
        if (ii != 0) {
            for (std::size_t j = ii - 1; j < i; ++j) sum -= a[i * m + j] * b[j];
        } else if (sum != 0) {
            ii = i + 1;
        }
        b[i] = sum;
    }
    for (std::size_t i = m; i-- > 0;) {
        scalar sum = b[i];
        for (std::size_t j = i + 1; j < m; ++j) sum -= a[i * m + j] * b[j];
        b[i] = sum / a[i * m + i];
    }
    return b;
}

void Mma::read(const io::Dictionary& c, const Inputs& start, std::size_t nConstraints, bool globalSum) {
    globalSum_ = globalSum;
    zInit_ = c.getOrDefault<scalar>("z", 1);
    alpha0_ = c.getOrDefault<scalar>("alpha0", 1);
    boundRho_ = c.getOrDefault<bool>("boundRho", false);
    correctDVs_ = c.getOrDefault<bool>("correct", true);
    zetaInit_ = c.getOrDefault<scalar>("zeta", 1);
    maxNewtonIters_ = c.getOrDefault<label>("maxIters", 6000);
    maxLineSearchIters_ = c.getOrDefault<label>("maxLineSearchIters", 10);
    initializeEverySubproblem_ = c.getOrDefault<bool>("initializeEverySubproblem", false);
    asymDecr_ = c.getOrDefault<scalar>("asymptoteDecrease", scalar(0.7));
    asymIncr_ = c.getOrDefault<scalar>("asymptoteIncrease", scalar(1.2));
    sInit_ = c.getOrDefault<scalar>("sInit", scalar(0.5));
    move_ = c.getOrDefault<scalar>("move", scalar(0.5));
    raa0_ = c.getOrDefault<scalar>("raa0", scalar(1e-5));
    maxInitRhoMult_ = c.getOrDefault<scalar>("maxInitRhoMult", scalar(0.1));
    (void)c.getOrDefault<scalar>("maxRhoMult", 10);
    variableRho_ = c.getOrDefault<bool>("variableRho", false);
    if (c.getOrDefault<bool>("dynamicRhoInitialisation", false))
        throw std::runtime_error("MMA: dynamicRhoInitialisation is not implemented yet");
    dynamicRhoMult_ = c.getOrDefault<scalar>("dynamicRhoMult", scalar(0.1));
    normalise_ = c.getOrDefault<bool>("normalise", false);
    continuousNormalisation_ = c.getOrDefault<bool>("continuousNormalisation", false);
    cw_ = c.getOrDefault<scalar>("constraintWeight", 1);
    lastNormalisationStep_ = c.getOrDefault<label>("lastNormalisationStep", 20);
    dValue_ = c.getOrDefault<scalar>("d", 1);
    if (c.findEntry("c")) c_ = std::shared_ptr<fv::Function1<scalar>>(fv::Function1<scalar>::New("c", c));
    cRead_ = c.findEntry("c") != nullptr;
    z_ = zInit_;
    zeta_ = zetaInit_;
    active_ = start.active;
    const std::size_t n = start.active->size();
    x0_.assign(n, 0);
    x00_.assign(n, 0);
    xNew_.assign(n, 0);
    a_.assign(n, 0);
    b_.assign(n, 0);
    ksi_.assign(n, 0);
    Eta_.assign(n, 0);
    deltaX_.assign(n, 0);
    deltaEta_.assign(n, 0);
    deltaKsi_.assign(n, 0);
    oldCValues_.assign(nConstraints, 0);
    // Asymptotes start on the bounds.
    lower_ = activeOf(*start.lowerBounds);
    upper_ = activeOf(*start.upperBounds);
    correction_.assign(start.x->size(), 0);
}

std::vector<scalar> Mma::activeOf(const Field& all) const {
    Field out(active_->size());
    for (std::size_t k = 0; k < out.size(); ++k) out[k] = all[sz((*active_)[k])];
    return out;
}

scalar Mma::gsum(scalar v) const { return globalSum_ ? parallel::sum(v) : v; }

scalar Mma::cOfTime() const { return c_ ? c_->value(time_) : scalar(100); }

std::vector<scalar> Mma::computeCorrection(const Inputs& in, std::ostream& log) {
    if (!correctDVs_) return correction_;
    active_ = in.active;
    time_ = in.time;
    x_ = activeOf(*in.x);
    xMin_ = activeOf(*in.lowerBounds);
    xMax_ = activeOf(*in.upperBounds);
    objectiveValue_ = in.objectiveValue;
    objDerivs_ = *in.objectiveDerivatives;
    cValues_ = *in.constraintValues;
    cDerivs_ = *in.constraintDerivatives;
    normalise();
    // The objective and constraint derivatives of the active variables.
    objDerivs_ = activeOf(objDerivs_);
    for (Field& d : cDerivs_) d = activeOf(d);
    initializeRho();
    updateBounds();
    initialize();
    if (!cRead_ && counter_ == 0) log << "Setting constant penalty factor\n";
    log << "Penalty multiplier (c):: " << cOfTime() << "\n";
    solveSubproblem(log);
    storeOldValues();
    ++counter_;
    return correction_;
}

void Mma::normalise() {
    if (!normalise_) return;
    if (!normSet_ || (continuousNormalisation_ && counter_ < lastNormalisationStep_)) {
        const Field act = activeOf(objDerivs_);
        scalar s = 0;
        for (scalar v : act) s += sqr(v);
        jNorm_ = std::sqrt(gsum(s));
        cNorm_.assign(cValues_.size(), 0);
        for (std::size_t i = 0; i < cDerivs_.size(); ++i) {
            const Field ca = activeOf(cDerivs_[i]);
            scalar t = 0;
            for (scalar v : ca) t += sqr(v);
            cNorm_[i] = std::sqrt(gsum(t));
        }
        normSet_ = true;
    }
    objectiveValue_ /= jNorm_ + kSmall;
    for (scalar& v : objDerivs_) v /= jNorm_ + kSmall;
    for (std::size_t i = 0; i < cValues_.size(); ++i) cValues_[i] *= cw_ / (cNorm_[i] + kSmall);
    for (std::size_t i = 0; i < cDerivs_.size(); ++i)
        for (scalar& v : cDerivs_[i]) v *= cw_ / (cNorm_[i] + kSmall);
}

void Mma::initializeRho() {
    rho_.assign(cValues_.size() + 1, raa0_);
    oldObjectiveValue_ = objectiveValue_;
    oldCValues_ = cValues_;
    if (!variableRho_) return;
    const std::size_t n = x_.size();
    const scalar nTotal = gsum(static_cast<scalar>(n));
    const auto rhoOf = [&](const Field& d) {
        scalar s = 0;
        for (std::size_t k = 0; k < n; ++k) s += std::abs(d[k]) * (xMax_[k] - xMin_[k]);
        return maxInitRhoMult_ / nTotal * gsum(s);
    };
    rho_[0] = rhoOf(objDerivs_);
    for (std::size_t i = 0; i < cDerivs_.size(); ++i) rho_[i + 1] = rhoOf(cDerivs_[i]);
    // (dynamicRhoInitialisation is refused on reading; its multiplier
    // dynamicRhoMult applies after it.)
    for (scalar& r : rho_) r *= dynamicRhoMult_;
    if (boundRho_)
        for (scalar& r : rho_) r = std::max(r, scalar(1e-6));
}

void Mma::updateBounds() {
    const std::size_t n = x_.size();
    if (counter_ > 1) {
        for (std::size_t i = 0; i < n; ++i) {
            const scalar gamma = (x_[i] - x0_[i]) * (x0_[i] - x00_[i]) < scalar(0) ? asymDecr_ : asymIncr_;
            lower_[i] = x_[i] - gamma * (x0_[i] - lower_[i]);
            upper_[i] = x_[i] + gamma * (upper_[i] - x0_[i]);
        }
        for (std::size_t i = 0; i < n; ++i) {
            const scalar span = xMax_[i] - xMin_[i];
            lower_[i] = std::min(lower_[i], x_[i] - scalar(0.01) * span);
            lower_[i] = std::max(lower_[i], x_[i] - scalar(10.0) * span);
            upper_[i] = std::max(upper_[i], x_[i] + scalar(0.01) * span);
            upper_[i] = std::min(upper_[i], x_[i] + scalar(10.0) * span);
        }
    } else {
        for (std::size_t i = 0; i < n; ++i) {
            const scalar span = xMax_[i] - xMin_[i];
            lower_[i] = x_[i] - sInit_ * span;
            upper_[i] = x_[i] + sInit_ * span;
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        const scalar span = xMax_[i] - xMin_[i];
        a_[i] = std::max(xMin_[i], lower_[i] + scalar(0.1) * (x_[i] - lower_[i]));
        a_[i] = std::max(a_[i], x_[i] - move_ * span);
        b_[i] = std::min(xMax_[i], upper_[i] - scalar(0.1) * (upper_[i] - x_[i]));
        b_[i] = std::min(b_[i], x_[i] + move_ * span);
    }
}

void Mma::initialize() {
    const std::size_t m = cValues_.size();
    if (!initialised_) {
        alpha_.assign(m, 0);
        d_.assign(m, dValue_);
        deltaLamda_.assign(m, 0);
        deltaY_.assign(m, 0);
        deltaS_.assign(m, 0);
        deltaMu_.assign(m, 0);
        initialised_ = true;
    }
    eps_ = 1;
    z_ = 1;
    zeta_ = 1;
    const std::size_t n = x_.size();
    for (std::size_t i = 0; i < n; ++i) {
        xNew_[i] = scalar(0.5) * (a_[i] + b_[i]);
        ksi_[i] = std::max(scalar(1), scalar(1.) / (xNew_[i] - a_[i]));
        Eta_[i] = std::max(scalar(1), scalar(1.) / (b_[i] - xNew_[i]));
    }
    y_.assign(m, 1);
    lamda_.assign(m, 1);
    s_.assign(m, 1);
    mu_.assign(m, std::max(scalar(1), scalar(0.5) * cOfTime()));
}

void Mma::storeOldValues() {
    if (counter_ > 0) x00_ = x0_;
    x0_ = x_;
}

// p, q: the coefficients of the approximation of a function with
// derivatives `derivs` around `x` (r: its rho).
std::vector<scalar> Mma::p(const Field& derivs, scalar r, const Field& x) const {
    Field res(x.size());
    for (std::size_t i = 0; i < x.size(); ++i)
        res[i] = sqr(upper_[i] - x[i]) * (scalar(1.001) * std::max(derivs[i], scalar(0)) +
                                          scalar(0.001) * std::max(-derivs[i], scalar(0)) + r / (xMax_[i] - xMin_[i]));
    return res;
}

std::vector<scalar> Mma::q(const Field& derivs, scalar r, const Field& x) const {
    Field res(x.size());
    for (std::size_t i = 0; i < x.size(); ++i)
        res[i] = sqr(x[i] - lower_[i]) * (scalar(0.001) * std::max(derivs[i], scalar(0)) +
                                          scalar(1.001) * std::max(-derivs[i], scalar(0)) + r / (xMax_[i] - xMin_[i]));
    return res;
}

std::vector<scalar> Mma::gConstr(const Field& vars) const {
    Field res(cValues_.size(), 0);
    for (std::size_t i = 0; i < res.size(); ++i) {
        const Field pI = p(cDerivs_[i], rho_[i + 1], x_);
        const Field qI = q(cDerivs_[i], rho_[i + 1], x_);
        scalar s = 0;
        for (std::size_t k = 0; k < vars.size(); ++k) s += pI[k] / (upper_[k] - vars[k]) + qI[k] / (vars[k] - lower_[k]);
        res[i] = gsum(s);
    }
    return res;
}

std::vector<scalar> Mma::bVec() const {
    Field g = gConstr(x_);
    for (std::size_t i = 0; i < g.size(); ++i) g[i] = -cValues_[i] + g[i];
    return g;
}

std::vector<scalar> Mma::pLamda() const {
    Field res = p(objDerivs_, rho_[0], x_);
    for (std::size_t c = 0; c < cDerivs_.size(); ++c) {
        const Field pc = p(cDerivs_[c], rho_[c + 1], x_);
        for (std::size_t k = 0; k < res.size(); ++k) res[k] += lamda_[c] * pc[k];
    }
    return res;
}

std::vector<scalar> Mma::qLamda() const {
    Field res = q(objDerivs_, rho_[0], x_);
    for (std::size_t c = 0; c < cDerivs_.size(); ++c) {
        const Field qc = q(cDerivs_[c], rho_[c + 1], x_);
        for (std::size_t k = 0; k < res.size(); ++k) res[k] += lamda_[c] * qc[k];
    }
    return res;
}

void Mma::computeNewtonDirection() {
    const std::size_t n = xNew_.size(), m = cValues_.size();
    std::fill(deltaLamda_.begin(), deltaLamda_.end(), 0);
    deltaZ_ = 0;
    std::fill(deltaX_.begin(), deltaX_.end(), 0);
    std::fill(deltaY_.begin(), deltaY_.end(), 0);
    std::fill(deltaS_.begin(), deltaS_.end(), 0);
    deltaZeta_ = 0;
    std::fill(deltaMu_.begin(), deltaMu_.end(), 0);
    std::fill(deltaEta_.begin(), deltaEta_.end(), 0);
    std::fill(deltaKsi_.begin(), deltaKsi_.end(), 0);

    const Field pL = pLamda(), qL = qLamda();
    Field DYInv(m), DLamdaY(m), DxInv(n);
    for (std::size_t i = 0; i < m; ++i) {
        DYInv[i] = scalar(1.) / (d_[i] + mu_[i] / y_[i]);
        DLamdaY[i] = s_[i] / lamda_[i] + DYInv[i];
    }
    for (std::size_t l = 0; l < n; ++l)
        DxInv[l] = scalar(1.) / (scalar(2) * pL[l] / pow3(upper_[l] - xNew_[l]) +
                                 scalar(2) * qL[l] / pow3(xNew_[l] - lower_[l]) + ksi_[l] / (xNew_[l] - a_[l]) +
                                 Eta_[l] / (b_[l] - xNew_[l]));
    std::vector<Field> G(m, Field(n));
    for (std::size_t i = 0; i < m; ++i) {
        const Field tp = p(cDerivs_[i], rho_[i + 1], x_);
        const Field tq = q(cDerivs_[i], rho_[i + 1], x_);
        for (std::size_t j = 0; j < n; ++j)
            G[i][j] = tp[j] / sqr(upper_[j] - xNew_[j]) - tq[j] / sqr(xNew_[j] - lower_[j]);
    }
    Field dXT(n);
    for (std::size_t l = 0; l < n; ++l)
        dXT[l] = pL[l] / sqr(upper_[l] - xNew_[l]) - qL[l] / sqr(xNew_[l] - lower_[l]) - eps_ / (xNew_[l] - a_[l]) +
                 eps_ / (b_[l] - xNew_[l]);
    const scalar c = cOfTime();
    Field dYT(m);
    for (std::size_t i = 0; i < m; ++i) dYT[i] = c + d_[i] * y_[i] - lamda_[i] - eps_ / y_[i];
    scalar la = 0;
    for (std::size_t i = 0; i < m; ++i) la += lamda_[i] * alpha_[i];
    const scalar dZT = alpha0_ - la - eps_ / z_;
    const Field gNew = gConstr(xNew_), bv = bVec();
    Field dLYT(m);
    for (std::size_t i = 0; i < m; ++i)
        dLYT[i] = gNew[i] - alpha_[i] * z_ - y_[i] - bv[i] + eps_ / lamda_[i] + DYInv[i] * dYT[i];

    std::vector<scalar> lhs(m * m, 0);
    const scalar zRatio = z_ / zeta_;
    Field rhs(m, 0);
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < m; ++j)
            for (std::size_t l = 0; l < n; ++l) lhs[i * m + j] += DxInv[l] * G[i][l] * G[j][l];
        for (std::size_t l = 0; l < n; ++l) rhs[i] -= DxInv[l] * G[i][l] * dXT[l];
    }
    if (globalSum_) {
        for (scalar& v : lhs) v = parallel::sum(v);
        for (scalar& v : rhs) v = parallel::sum(v);
    }
    for (std::size_t i = 0; i < m; ++i) rhs[i] += dLYT[i] + alpha_[i] * dZT * zRatio;
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < m; ++j) lhs[i * m + j] += alpha_[i] * alpha_[j] * zRatio;
        lhs[i * m + i] += DLamdaY[i];
    }
    deltaLamda_ = luSolve(lhs, rhs);
    scalar ad = 0;
    for (std::size_t i = 0; i < m; ++i) ad += alpha_[i] * deltaLamda_[i];
    deltaZ_ = (ad - dZT) * zRatio;
    for (std::size_t j = 0; j < n; ++j) {
        scalar t = 0;
        for (std::size_t i = 0; i < m; ++i) t += G[i][j] * deltaLamda_[i];
        deltaX_[j] = -DxInv[j] * (t + dXT[j]);
    }
    for (std::size_t i = 0; i < m; ++i) {
        deltaY_[i] = DYInv[i] * (deltaLamda_[i] - dYT[i]);
        deltaS_[i] = (-s_[i] * deltaLamda_[i] + eps_) / lamda_[i] - s_[i];
        deltaMu_[i] = (-mu_[i] * deltaY_[i] + eps_) / y_[i] - mu_[i];
    }
    deltaZeta_ = -zeta_ / z_ * deltaZ_ - zeta_ + eps_ / z_;
    for (std::size_t l = 0; l < n; ++l) {
        deltaEta_[l] = (Eta_[l] * deltaX_[l] + eps_) / (b_[l] - xNew_[l]) - Eta_[l];
        deltaKsi_[l] = (-ksi_[l] * deltaX_[l] + eps_) / (xNew_[l] - a_[l]) - ksi_[l];
    }
}

namespace {

void adjustStep(scalar& step, scalar value, scalar update) {
    if (scalar(0.99) * value + step * update < scalar(0)) step = scalar(-0.99) * value / update;
}

}  // namespace

scalar Mma::lineSearch() {
    const std::size_t n = xNew_.size(), m = cValues_.size();
    scalar step = 1;
    for (std::size_t i = 0; i < n; ++i) {
        if (xNew_[i] + step * deltaX_[i] - a_[i] - scalar(0.01) * (xNew_[i] - a_[i]) < scalar(0))
            step = scalar(-0.99) * (xNew_[i] - a_[i]) / deltaX_[i];
        if (-xNew_[i] - step * deltaX_[i] + b_[i] - scalar(0.01) * (b_[i] - xNew_[i]) < scalar(0))
            step = scalar(0.99) * (b_[i] - xNew_[i]) / deltaX_[i];
        adjustStep(step, ksi_[i], deltaKsi_[i]);
        adjustStep(step, Eta_[i], deltaEta_[i]);
    }
    for (std::size_t i = 0; i < m; ++i) {
        adjustStep(step, y_[i], deltaY_[i]);
        adjustStep(step, lamda_[i], deltaLamda_[i]);
        adjustStep(step, mu_[i], deltaMu_[i]);
        adjustStep(step, s_[i], deltaS_[i]);
    }
    adjustStep(step, z_, deltaZ_);
    adjustStep(step, zeta_, deltaZeta_);
    if (globalSum_) step = parallel::min(step);

    const auto norm = [&](const Field& r) {
        scalar s = 0;
        for (scalar v : r) s += v * v;
        return std::sqrt(gsum(s));
    };
    const scalar normResOld = norm(computeResiduals());
    scalar maxRes = kGreat;
    for (label i = 0; i < maxLineSearchIters_; ++i) {
        updateSolution(step);
        const Field resNew = computeResiduals();
        const scalar normResNew = norm(resNew);
        scalar mx = -std::numeric_limits<scalar>::max();
        for (scalar v : resNew) mx = std::max(mx, std::abs(v));
        maxRes = globalSum_ ? parallel::max(mx) : mx;
        if (normResNew < normResOld) break;
        updateSolution(-step);
        step *= scalar(0.5);
        if (i == maxLineSearchIters_ - 1) eps_ *= scalar(1.5);
    }
    return maxRes;
}

void Mma::updateSolution(scalar step) {
    for (std::size_t i = 0; i < xNew_.size(); ++i) xNew_[i] += step * deltaX_[i];
    for (std::size_t i = 0; i < y_.size(); ++i) y_[i] += step * deltaY_[i];
    z_ += step * deltaZ_;
    for (std::size_t i = 0; i < lamda_.size(); ++i) lamda_[i] += step * deltaLamda_[i];
    for (std::size_t i = 0; i < ksi_.size(); ++i) ksi_[i] += step * deltaKsi_[i];
    for (std::size_t i = 0; i < Eta_.size(); ++i) Eta_[i] += step * deltaEta_[i];
    for (std::size_t i = 0; i < mu_.size(); ++i) mu_[i] += step * deltaMu_[i];
    zeta_ += step * deltaZeta_;
    for (std::size_t i = 0; i < s_.size(); ++i) s_[i] += step * deltaS_[i];
}

std::vector<scalar> Mma::computeResiduals() const {
    const std::size_t n = xNew_.size(), m = cValues_.size();
    Field res(3 * n + 4 * m + 2, 0);
    std::size_t iRes = 0;
    const Field pL = pLamda(), qL = qLamda();
    for (std::size_t i = 0; i < n; ++i) {
        const scalar dPsidx = pL[i] / sqr(upper_[i] - xNew_[i]) - qL[i] / sqr(xNew_[i] - lower_[i]);
        res[iRes++] = dPsidx - ksi_[i] + Eta_[i];
    }
    const scalar c = cOfTime();
    for (std::size_t i = 0; i < m; ++i) res[iRes++] = c + d_[i] * y_[i] - lamda_[i] - mu_[i];
    scalar la = 0;
    for (std::size_t i = 0; i < m; ++i) la += lamda_[i] * alpha_[i];
    res[iRes++] = alpha0_ - zeta_ - la;
    const Field g = gConstr(xNew_), bv = bVec();
    for (std::size_t i = 0; i < m; ++i) res[iRes++] = (g[i] - bv[i]) - alpha_[i] * z_ - y_[i] + s_[i];
    for (std::size_t i = 0; i < n; ++i) res[iRes++] = ksi_[i] * (xNew_[i] - a_[i]) - eps_;
    for (std::size_t i = 0; i < n; ++i) res[iRes++] = Eta_[i] * (b_[i] - xNew_[i]) - eps_;
    for (std::size_t i = 0; i < m; ++i) res[iRes++] = mu_[i] * y_[i] - eps_;
    res[iRes++] = z_ * zeta_ - eps_;
    for (std::size_t i = 0; i < m; ++i) res[iRes++] = lamda_[i] * s_[i] - eps_;
    return res;
}

void Mma::solveSubproblem(std::ostream& log) {
    if (initializeEverySubproblem_) initialize();
    const auto maxAbs = [&](const Field& r) {
        scalar mx = -std::numeric_limits<scalar>::max();
        for (scalar v : r) mx = std::max(mx, std::abs(v));
        return globalSum_ ? parallel::max(mx) : mx;
    };
    scalar resMax = maxAbs(computeResiduals());
    label iter = 0;
    do {
        if (resMax < scalar(0.9) * eps_) eps_ *= scalar(0.1);
        computeNewtonDirection();
        resMax = lineSearch();
    } while (iter++ < maxNewtonIters_ && (eps_ > scalar(1.e-07) || resMax > scalar(0.9) * eps_));
    log << "Solved the MMA Newton problem in " << iter << " iterations \n\n";
    for (std::size_t k = 0; k < active_->size(); ++k) correction_[sz((*active_)[k])] = xNew_[k] - x_[k];
}

std::string Mma::writeData(bool etaSet, scalar eta, const std::function<std::string(const std::vector<scalar>&)>& list,
                           const std::function<std::string(scalar)>& num) const {
    const auto entry = [](const std::string& key) {
        std::string k = key;
        k.resize(std::max<std::size_t>(16, key.size() + 1), ' ');
        return k;
    };
    std::string s;
    s += entry("x0") + list(x0_) + ";\n";
    s += entry("x00") + list(x00_) + ";\n";
    s += entry("lower") + list(lower_) + ";\n";
    s += entry("upper") + list(upper_) + ";\n";
    s += entry("J0") + num(oldObjectiveValue_) + ";\n";
    s += entry("C0") + list(oldCValues_) + ";\n";
    if (etaSet) s += entry("eta") + num(eta) + ";\n";
    s += entry("counter") + std::to_string(counter_) + ";\n";
    s += entry("correction") + list(correction_) + ";\n";
    return s;
}

}  // namespace vela::solvers
