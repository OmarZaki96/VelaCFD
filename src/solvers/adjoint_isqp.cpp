// SPDX-License-Identifier: LicenseRef-VelaCFD
//
// OpenFOAM v2412's ISQP update method (see adjoint_isqp.hpp). Written from
// the published method: arithmetic is kept in OpenFOAM's order so that
// results agree to round-off.

#include "vela/solvers/adjoint_isqp.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <stdexcept>

#include "vela/parallel/comm.hpp"

namespace vela::solvers {

std::vector<scalar> denseInverse(std::vector<scalar> a, std::size_t m);

namespace {

using Field = std::vector<scalar>;

inline std::size_t sz(label i) { return static_cast<std::size_t>(i); }

// globalSum(a*b): the local sum of the products, then the sum over ranks.
scalar gsumProd(const Field& a, const Field& b) {
    scalar s = 0;
    for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return parallel::sum(s);
}

scalar gsumSqr(const Field& a) {
    scalar s = 0;
    for (scalar v : a) s += v * v;
    return parallel::sum(s);
}

}  // namespace

void Isqp::read(const io::Dictionary& c, std::size_t nVars, std::size_t nActive, std::size_t nConstraints, bool bounds,
                std::ostream& log) {
    // quasiNewton, LBFGS, SQPBase and ISQP coefficients.
    etaHessian_ = c.getOrDefault<scalar>("etaHessian", 1);
    (void)c.getOrDefault<label>("nSteepestDescent", 1);
    (void)c.getOrDefault<bool>("scaleFirstHessian", false);
    nPrevSteps_ = c.getOrDefault<label>("nPrevSteps", 10);
    useSDamping_ = c.getOrDefault<bool>("useSDamping", false);
    useYDamping_ = c.getOrDefault<bool>("useYDamping", false);
    (void)c.getOrDefault<scalar>("delta", scalar(0.1));
    includeBounds_ = bounds;
    includeExtraVars_ = c.getOrDefault<bool>("includeExtraVars", false);
    epsMin_ = c.getOrDefault<scalar>("epsMin", scalar(1e-7));
    maxNewtonIters_ = c.getOrDefault<label>("maxIters", 1000);
    maxLineSearchIters_ = c.getOrDefault<label>("maxLineSearchIters", 10);
    maxDxIters_ = c.getOrDefault<label>("maxDpIters", 1000);
    relTol_ = c.getOrDefault<scalar>("relTol", scalar(0.01));
    const std::string pc = c.getOrDefault<std::string>("preconditioner", "diag");
    if (pc == "diag")
        precon_ = Precon::diag;
    else if (pc == "invHessian")
        precon_ = Precon::invHessian;
    else if (pc == "ShermanMorrison")
        precon_ = Precon::ShermanMorrison;
    else
        throw std::runtime_error("ISQP: unknown preconditioner " + pc + " (diag, invHessian or ShermanMorrison)");
    cRed_ = c.getOrDefault<scalar>("targetConstraintReduction", 1);
    const bool disableDamping = c.getOrDefault<bool>("disableDamping", false);
    log << "Preconditioner type of the SQP subproblem is ::" << pc << "\n";
    if (!disableDamping) {
        useYDamping_ = true;
        useSDamping_ = false;
    }
    if (includeExtraVars_) {
        if (c.findEntry("c")) {
            log << "Reading constraint penalty function type from dict\n";
            c_ = std::shared_ptr<fv::Function1<scalar>>(fv::Function1<scalar>::New("c", c));
        } else {
            log << "Setting constant penalty factor\n";
        }
    }
    y_.assign(sz(nPrevSteps_), Field(nActive, 0));
    s_.assign(sz(nPrevSteps_), Field(nActive, 0));
    derivativesOld_.assign(nVars, 0);
    correctionOld_.assign(nVars, 0);
    correction_.assign(nVars, 0);
    constraintDerivativesOld_.assign(nConstraints, Field(nVars, 0));
    lamdas_.assign(nConstraints, 0);
    gs_.assign(nConstraints, 1);
    p_.assign(nActive, 0);
    deltaP_.assign(nActive, 0);
    deltaLamda_.assign(nConstraints, 0);
    deltaGs_.assign(nConstraints, 0);
    if (includeBounds_)
        for (Field* f : {&lTilda_, &ls_, &uTilda_, &us_, &deltaLTilda_, &deltaLs_, &deltaUTilda_, &deltaUs_})
            f->assign(nActive, 0);
    if (includeExtraVars_)
        for (Field* f : {&extraVars_, &z_, &deltaExtraVars_, &deltaZ_}) f->assign(nConstraints, 0);
}

scalar Isqp::cOfTime() const { return c_ ? c_->value(time_) : scalar(100); }

Isqp::Field Isqp::activeOf(const Field& all) const {
    const std::vector<label>& act = *in_->active;
    Field r(act.size());
    for (std::size_t k = 0; k < act.size(); ++k) r[k] = all[sz(act[k])];
    return r;
}

// ---- LBFGS ------------------------------------------------------------------------------

void Isqp::pivot(std::vector<Field>& list, const Field& f) const {
    if (counter_ > nPrevSteps_) {
        std::rotate(list.begin(), list.begin() + 1, list.end());
        list.back() = f;
    } else {
        list[sz(counter_ - 1)] = f;
    }
}

void Isqp::updateVectors(const Field& derivatives, const Field& derivativesOld) {
    const std::vector<label>& act = *in_->active;
    Field y(act.size()), s(act.size());
    for (std::size_t k = 0; k < act.size(); ++k) {
        y[k] = derivatives[sz(act[k])] - derivativesOld[sz(act[k])];
        s[k] = correctionOld_[sz(act[k])];
    }
    applyDamping(y, s);
    pivot(y_, y);
    pivot(s_, s);
}

void Isqp::applyDamping(Field& y, Field& s) {
    const scalar sy = gsumProd(s, y);
    if (useSDamping_) {
        const Field Hy = invHessianVectorProduct(y, counter_ - 1);
        const scalar yHy = gsumProd(y, Hy);
        scalar theta = 1;
        if (sy < scalar(0.2) * yHy) theta = scalar(0.8) * yHy / (yHy - sy);
        for (std::size_t k = 0; k < s.size(); ++k) s[k] = theta * s[k] + (1 - theta) * Hy[k];
    } else if (useYDamping_) {
        const Field Bs = hessianVectorProduct(s, counter_ - 1);
        const scalar sBs = gsumProd(s, Bs);
        scalar theta = 1;
        if (sy < scalar(0.2) * sBs) theta = scalar(0.8) * sBs / (sBs - sy);
        for (std::size_t k = 0; k < y.size(); ++k) y[k] = theta * y[k] + (1 - theta) * Bs[k];
    }
}

Isqp::Field Isqp::invHessianVectorProduct(const Field& v, label counter, const Field* diag) const {
    Field q = v;
    const std::size_t n = q.size();
    if (counter) {
        const label nSteps = std::min(counter, nPrevSteps_);
        const label nLast = nSteps - 1;
        Field a(sz(nSteps), 0), r(sz(nSteps), 0);
        for (label i = nLast; i > -1; --i) {
            const Field &yi = y_[sz(i)], &si = s_[sz(i)];
            r[sz(i)] = scalar(1.) / gsumProd(yi, si);
            a[sz(i)] = r[sz(i)] * gsumProd(si, q);
            for (std::size_t k = 0; k < n; ++k) q[k] -= a[sz(i)] * yi[k];
        }
        const Field &yl = y_[sz(nLast)], &sl = s_[sz(nLast)];
        const scalar gamma = gsumProd(yl, yl) / gsumProd(yl, sl);
        if (diag)
            for (std::size_t k = 0; k < n; ++k) q[k] /= (gamma + (*diag)[k]);
        else
            for (std::size_t k = 0; k < n; ++k) q[k] /= gamma;
        for (label i = 0; i < nSteps; ++i) {
            const Field &yi = y_[sz(i)], &si = s_[sz(i)];
            const scalar b = r[sz(i)] * gsumProd(yi, q);
            for (std::size_t k = 0; k < n; ++k) q[k] += si[k] * (a[sz(i)] - b);
        }
    } else if (diag) {
        for (std::size_t k = 0; k < n; ++k) q[k] /= (1 + (*diag)[k]);
    }
    return q;
}

// The inverse of LBFGS's 2nSteps x 2nSteps middle matrix (row major).
std::vector<scalar> Isqp::lbfgsInverseM(label nSteps, scalar delta) const {
    const std::size_t m = sz(2 * nSteps);
    std::vector<scalar> M(m * m, 0);
    const auto at = [&](label i, label j) -> scalar& { return M[sz(i) * m + sz(j)]; };
    for (label i = 0; i < nSteps; ++i) {
        at(nSteps + i, nSteps + i) = -gsumProd(s_[sz(i)], y_[sz(i)]);
        for (label j = 0; j < nSteps; ++j) at(i, j) = delta * gsumProd(s_[sz(i)], s_[sz(j)]);
    }
    for (label j = 0; j < nSteps; ++j)
        for (label i = j + 1; i < nSteps; ++i) {
            const scalar value = gsumProd(s_[sz(i)], y_[sz(j)]);
            at(i, j + nSteps) = value;
            at(j + nSteps, i) = value;
        }
    return denseInverse(M, m);
}

Isqp::Field Isqp::hessianVectorProduct(const Field& source, label counter) const {
    const std::size_t n = source.size();
    if (counter == 0) return source;
    Field q(n, 0);
    const label nSteps = std::min(counter, nPrevSteps_);
    const label nLast = nSteps - 1;
    const Field &yl = y_[sz(nLast)], &sl = s_[sz(nLast)];
    const scalar delta = gsumProd(yl, yl) / gsumProd(yl, sl);
    Field sk(sz(2 * nSteps), 0);
    for (label i = 0; i < nSteps; ++i) {
        sk[sz(i)] = delta * gsumProd(s_[sz(i)], source);
        sk[sz(i + nSteps)] = gsumProd(y_[sz(i)], source);
    }
    const std::vector<scalar> invM = lbfgsInverseM(nSteps, delta);
    const std::size_t m = sk.size();
    Field ims(m, 0);
    for (std::size_t i = 0; i < m; ++i) {
        scalar s = 0;
        for (std::size_t j = 0; j < m; ++j) s += invM[i * m + j] * sk[j];
        ims[i] = s;
    }
    for (std::size_t i = 0; i < n; ++i)
        for (label j = 0; j < nSteps; ++j)
            q[i] -= delta * s_[sz(j)][i] * ims[sz(j)] + y_[sz(j)][i] * ims[sz(j + nSteps)];
    for (std::size_t i = 0; i < n; ++i) q[i] += delta * source[i];
    return q;
}

Isqp::Field Isqp::hessianDiag() const {
    const std::size_t n = in_->active->size();
    Field diag(n, 1);
    if (counter_ != 0) {
        const label nSteps = std::min(counter_, nPrevSteps_);
        const label nLast = nSteps - 1;
        const Field &yl = y_[sz(nLast)], &sl = s_[sz(nLast)];
        const scalar delta = gsumProd(yl, yl) / gsumProd(yl, sl);
        for (scalar& d : diag) d *= delta;
        const std::vector<scalar> invM = lbfgsInverseM(nSteps, delta);
        const std::size_t m = sz(2 * nSteps);
        std::vector<Field> MR(m, Field(n, 0));
        for (std::size_t k = 0; k < n; ++k)
            for (std::size_t i = 0; i < m; ++i)
                for (label j = 0; j < nSteps; ++j)
                    MR[i][k] +=
                        invM[i * m + sz(j)] * delta * s_[sz(j)][k] + invM[i * m + sz(j + nSteps)] * y_[sz(j)][k];
        for (std::size_t k = 0; k < n; ++k)
            for (label j = 0; j < nSteps; ++j)
                diag[k] -= delta * s_[sz(j)][k] * MR[sz(j)][k] + y_[sz(j)][k] * MR[sz(j + nSteps)][k];
    }
    return diag;
}

// ---- ISQP -------------------------------------------------------------------------------

void Isqp::updateYS() {
    const std::size_t nv = in_->objectiveDerivatives->size();
    Field L = *in_->objectiveDerivatives, Lold = derivativesOld_;
    const auto& cd = *in_->constraintDerivatives;
    for (std::size_t c = 0; c < cd.size(); ++c)
        for (std::size_t k = 0; k < nv; ++k) {
            L[k] += lamdas_[c] * cd[c][k];
            Lold[k] += lamdas_[c] * constraintDerivativesOld_[c][k];
        }
    if (includeBounds_) {
        const std::vector<label>& act = *in_->active;
        for (std::size_t a = 0; a < act.size(); ++a) {
            const scalar contr = uTilda_[a] - lTilda_[a];
            L[sz(act[a])] += contr;
            Lold[sz(act[a])] += contr;
        }
    }
    updateVectors(L, Lold);
}

void Isqp::initialize() {
    std::fill(p_.begin(), p_.end(), scalar(0));
    if (includeBounds_)
        for (Field* f : {&lTilda_, &uTilda_, &ls_, &us_}) std::fill(f->begin(), f->end(), scalar(1));
    std::fill(lamdas_.begin(), lamdas_.end(), scalar(1));
    std::fill(gs_.begin(), gs_.end(), scalar(1));
    if (includeExtraVars_) {
        std::fill(extraVars_.begin(), extraVars_.end(), scalar(1));
        const scalar c = cOfTime();
        std::fill(z_.begin(), z_.end(), std::max(scalar(1), scalar(0.5) * c));
    }
    eps_ = 1;
}

void Isqp::zeroUpdates() {
    for (Field* f : {&deltaP_, &deltaLamda_, &deltaGs_, &deltaLTilda_, &deltaLs_, &deltaUTilda_, &deltaUs_,
                     &deltaExtraVars_, &deltaZ_})
        std::fill(f->begin(), f->end(), scalar(0));
}

Isqp::Field Isqp::resFL() const {
    Field g = objective_;
    const Field Hp = hessianVectorProduct(p_, counter_);
    for (std::size_t k = 0; k < g.size(); ++k) g[k] += Hp[k];
    for (std::size_t c = 0; c < cAct_.size(); ++c)
        for (std::size_t k = 0; k < g.size(); ++k) g[k] += lamdas_[c] * cAct_[c][k];
    if (includeBounds_)
        for (std::size_t k = 0; k < g.size(); ++k) g[k] += uTilda_[k] - lTilda_[k];
    return g;
}

Isqp::Field Isqp::resFGs() const {
    Field f(gs_.size());
    for (std::size_t c = 0; c < f.size(); ++c)
        f[c] = gs_[c] + cValues_[c] - std::max((1 - cRed_) * cValues_[c], scalar(0));
    for (std::size_t c = 0; c < f.size(); ++c) f[c] += gsumProd(cAct_[c], p_);
    if (includeExtraVars_)
        for (std::size_t c = 0; c < f.size(); ++c) f[c] -= extraVars_[c];
    return f;
}

Isqp::Field Isqp::resFlamda() const {
    Field f(lamdas_.size());
    for (std::size_t c = 0; c < f.size(); ++c) f[c] = lamdas_[c] * gs_[c] - eps_;
    return f;
}

Isqp::Field Isqp::resFls() const {
    Field f(p_.size());
    for (std::size_t k = 0; k < f.size(); ++k) f[k] = x_[k] + p_[k] - xMin_[k] - ls_[k];
    return f;
}

Isqp::Field Isqp::resFus() const {
    Field f(p_.size());
    for (std::size_t k = 0; k < f.size(); ++k) f[k] = xMax_[k] - x_[k] - p_[k] - us_[k];
    return f;
}

Isqp::Field Isqp::resFlTilda() const {
    Field f(p_.size());
    for (std::size_t k = 0; k < f.size(); ++k) f[k] = lTilda_[k] * ls_[k] - eps_;
    return f;
}

Isqp::Field Isqp::resFuTilda() const {
    Field f(p_.size());
    for (std::size_t k = 0; k < f.size(); ++k) f[k] = uTilda_[k] * us_[k] - eps_;
    return f;
}

Isqp::Field Isqp::resFExtraVars() const {
    const scalar c = cOfTime();
    Field f(lamdas_.size());
    for (std::size_t i = 0; i < f.size(); ++i) f[i] = c - lamdas_[i] - z_[i];
    return f;
}

Isqp::Field Isqp::resFz() const {
    Field f(z_.size());
    for (std::size_t i = 0; i < f.size(); ++i) f[i] = z_[i] * extraVars_[i] - eps_;
    return f;
}

Isqp::Field Isqp::computeResiduals() const {
    Field res = resFL();
    const auto append = [&](const Field& f) { res.insert(res.end(), f.begin(), f.end()); };
    append(resFGs());
    append(resFlamda());
    if (includeBounds_) {
        append(resFls());
        append(resFus());
        append(resFlTilda());
        append(resFuTilda());
    }
    if (includeExtraVars_) {
        append(resFExtraVars());
        append(resFz());
    }
    return res;
}

Isqp::Field Isqp::matrixVectorProduct(const Field& v) const {
    Field Ap = hessianVectorProduct(v, counter_);
    const std::size_t m = cAct_.size();
    Field g(m, 0);
    for (std::size_t c = 0; c < m; ++c) g[c] = gsumProd(cAct_[c], v);
    for (std::size_t c = 0; c < m; ++c) {
        scalar mult = gs_[c] / lamdas_[c];
        if (includeExtraVars_) mult += extraVars_[c] / z_[c];
        g[c] /= mult;
    }
    for (std::size_t k = 0; k < Ap.size(); ++k)
        for (std::size_t c = 0; c < m; ++c) Ap[k] += cAct_[c][k] * g[c];
    if (includeBounds_)
        for (std::size_t k = 0; k < Ap.size(); ++k) Ap[k] += (lTilda_[k] / ls_[k] + uTilda_[k] / us_[k]) * v[k];
    return Ap;
}

Isqp::Field Isqp::diagPreconditioner() const {
    Field pc = hessianDiag();
    for (std::size_t c = 0; c < cAct_.size(); ++c) {
        scalar mult = gs_[c] / lamdas_[c];
        if (includeExtraVars_) mult += extraVars_[c] / z_[c];
        for (std::size_t k = 0; k < pc.size(); ++k) pc[k] += cAct_[c][k] * cAct_[c][k] / mult;
    }
    if (includeBounds_)
        for (std::size_t k = 0; k < pc.size(); ++k) pc[k] += lTilda_[k] / ls_[k] + uTilda_[k] / us_[k];
    for (scalar& v : pc) v = scalar(1.) / v;
    return pc;
}

// ShermanMorrisonPrecon: OpenFOAM's recursive rank-one update loop leaves
// the result of its last pass, the update by the first constraint alone,
// over the (diagonally shifted) inverse Hessian.
Isqp::Field Isqp::shermanMorrisonPrecon(const Field& v) const {
    Field diag;
    if (includeBounds_) {
        diag.resize(v.size());
        for (std::size_t k = 0; k < v.size(); ++k) diag[k] = lTilda_[k] / ls_[k] + uTilda_[k] / us_[k];
    }
    const Field* d = includeBounds_ ? &diag : nullptr;
    Field Ap = invHessianVectorProduct(v, counter_, d);
    if (cAct_.empty()) return Ap;
    scalar mult = gs_[0] / lamdas_[0];
    if (includeExtraVars_) mult += extraVars_[0] / z_[0];
    const Field& r = cAct_[0];
    const Field Av = invHessianVectorProduct(r, counter_, d);
    const scalar yHs = gsumProd(r, Av) / mult;
    const scalar rAp = gsumProd(r, Ap);
    for (std::size_t k = 0; k < Ap.size(); ++k) Ap[k] -= Av[k] * rAp / (1 + yHs) / mult;
    return Ap;
}

Isqp::Field Isqp::preconVectorProduct(const Field& v, std::unique_ptr<Field>& precon) const {
    if (precon_ == Precon::diag) {
        if (!precon) precon = std::make_unique<Field>(diagPreconditioner());
        Field r(v.size());
        for (std::size_t k = 0; k < v.size(); ++k) r[k] = (*precon)[k] * v[k];
        return r;
    }
    if (precon_ == Precon::invHessian) return invHessianVectorProduct(v, counter_);
    return shermanMorrisonPrecon(v);
}

void Isqp::cgForDeltaP(const Field& FDx) {
    std::unique_ptr<Field> precon;
    const std::size_t n = FDx.size();
    Field r = FDx;
    {
        const Field A0 = matrixVectorProduct(deltaP_);
        for (std::size_t k = 0; k < n; ++k) r[k] -= A0[k];
    }
    Field z = preconVectorProduct(r, precon);
    Field p = z;
    scalar res = std::sqrt(gsumSqr(r));
    const scalar resInit = res;
    scalar rz = gsumProd(r, z);
    scalar rzOld = rz;
    label iter = 0;
    do {
        const Field Ap = matrixVectorProduct(p);
        const scalar a = rz / gsumProd(p, Ap);
        for (std::size_t k = 0; k < n; ++k) deltaP_[k] += a * p[k];
        for (std::size_t k = 0; k < n; ++k) r[k] -= a * Ap[k];
        res = std::sqrt(gsumSqr(r));
        z = preconVectorProduct(r, precon);
        rz = gsumProd(r, z);
        const scalar beta = rz / rzOld;
        for (std::size_t k = 0; k < n; ++k) p[k] = z[k] + beta * p[k];
        rzOld = rz;
    } while (iter++ < maxDxIters_ && res > relTol_ * resInit);
    if (debug_)
        *log_ << "CG, Solving for deltaP, Initial Residual " << resInit << ", Final Residual " << res
              << ", No Iterations " << iter << "\n";
}

void Isqp::solveDeltaPEqn() {
    const std::size_t n = p_.size(), m = cAct_.size();
    Field FDx = resFL();
    for (scalar& v : FDx) v = -v;
    if (includeBounds_) {
        const Field rus = resFus(), ruT = resFuTilda(), rls = resFls(), rlT = resFlTilda();
        for (std::size_t k = 0; k < n; ++k)
            FDx[k] += (uTilda_[k] * rus[k] + ruT[k]) / us_[k] - (lTilda_[k] * rls[k] + rlT[k]) / ls_[k];
    }
    const Field rl = resFlamda(), rg = resFGs();
    Field AMult(m), mult(m);
    for (std::size_t c = 0; c < m; ++c) {
        AMult[c] = rl[c] / lamdas_[c] - rg[c];
        mult[c] = gs_[c] / lamdas_[c];
    }
    if (includeExtraVars_) {
        const Field rx = resFExtraVars(), rz = resFz();
        for (std::size_t c = 0; c < m; ++c) {
            mult[c] += extraVars_[c] / z_[c];
            AMult[c] -= (extraVars_[c] * rx[c] + rz[c]) / z_[c];
        }
    }
    for (std::size_t c = 0; c < m; ++c) AMult[c] /= mult[c];
    for (std::size_t k = 0; k < n; ++k)
        for (std::size_t c = 0; c < m; ++c) FDx[k] += cAct_[c][k] * AMult[c];
    cgForDeltaP(FDx);
}

void Isqp::computeNewtonDirection() {
    solveDeltaPEqn();
    const std::size_t m = cAct_.size(), n = p_.size();
    for (std::size_t c = 0; c < m; ++c) deltaLamda_[c] = gsumProd(cAct_[c], deltaP_);
    Field mult(m);
    for (std::size_t c = 0; c < m; ++c) mult[c] = gs_[c] / lamdas_[c];
    if (includeExtraVars_) {
        const Field rz = resFz(), rx = resFExtraVars();
        for (std::size_t c = 0; c < m; ++c) {
            mult[c] += extraVars_[c] / z_[c];
            deltaLamda_[c] += (rz[c] + extraVars_[c] * rx[c]) / z_[c];
        }
    }
    const Field rg = resFGs(), rl = resFlamda();
    for (std::size_t c = 0; c < m; ++c) deltaLamda_[c] += rg[c] - rl[c] / lamdas_[c];
    for (std::size_t c = 0; c < m; ++c) deltaLamda_[c] /= mult[c];
    for (std::size_t c = 0; c < m; ++c) deltaGs_[c] = -(gs_[c] * deltaLamda_[c] + rl[c]) / lamdas_[c];
    if (includeBounds_) {
        const Field rls = resFls(), rus = resFus(), rlT = resFlTilda(), ruT = resFuTilda();
        for (std::size_t k = 0; k < n; ++k) {
            deltaLs_[k] = deltaP_[k] + rls[k];
            deltaUs_[k] = -deltaP_[k] + rus[k];
            deltaLTilda_[k] = -(lTilda_[k] * deltaLs_[k] + rlT[k]) / ls_[k];
            deltaUTilda_[k] = -(uTilda_[k] * deltaUs_[k] + ruT[k]) / us_[k];
        }
    }
    if (includeExtraVars_) {
        const Field rx = resFExtraVars(), rz = resFz();
        for (std::size_t c = 0; c < m; ++c) {
            deltaZ_[c] = -deltaLamda_[c] + rx[c];
            deltaExtraVars_[c] = -(extraVars_[c] * deltaZ_[c] + rz[c]) / z_[c];
        }
    }
}

void Isqp::updateSolution(scalar step) {
    const auto add = [step](Field& f, const Field& d) {
        for (std::size_t k = 0; k < f.size(); ++k) f[k] += step * d[k];
    };
    add(p_, deltaP_);
    add(lamdas_, deltaLamda_);
    add(gs_, deltaGs_);
    if (includeBounds_) {
        add(lTilda_, deltaLTilda_);
        add(ls_, deltaLs_);
        add(uTilda_, deltaUTilda_);
        add(us_, deltaUs_);
    }
    if (includeExtraVars_) {
        add(extraVars_, deltaExtraVars_);
        add(z_, deltaZ_);
    }
}

scalar Isqp::lineSearch() {
    scalar step = 1;
    const auto adjust = [&](scalar value, scalar update) {
        if (scalar(0.99) * value + step * update < scalar(0)) step = -scalar(0.99) * value / update;
    };
    if (includeBounds_)
        for (std::size_t i = 0; i < p_.size(); ++i) {
            adjust(ls_[i], deltaLs_[i]);
            adjust(us_[i], deltaUs_[i]);
            adjust(lTilda_[i], deltaLTilda_[i]);
            adjust(uTilda_[i], deltaUTilda_[i]);
        }
    for (std::size_t i = 0; i < lamdas_.size(); ++i) {
        adjust(lamdas_[i], deltaLamda_[i]);
        adjust(gs_[i], deltaGs_[i]);
        if (includeExtraVars_) {
            adjust(extraVars_[i], deltaExtraVars_[i]);
            adjust(z_[i], deltaZ_[i]);
        }
    }
    step = parallel::min(step);
    step = std::min(scalar(1), step);
    if (debug_) *log_ << "Step before line search is " << step << "\n";
    const scalar normResOld = std::sqrt(gsumSqr(computeResiduals()));
    scalar maxRes = std::numeric_limits<scalar>::max();
    for (label i = 0; i < maxLineSearchIters_; ++i) {
        updateSolution(step);
        const Field resNew = computeResiduals();
        const scalar normResNew = std::sqrt(gsumSqr(resNew));
        scalar mx = 0;
        for (scalar v : resNew) mx = std::max(mx, std::abs(v));
        maxRes = parallel::max(mx);
        if (normResNew < normResOld) {
            if (debug_)
                *log_ << "Initial residual = " << normResOld << ", Final residual = " << normResNew
                      << ", No of LineSearch Iterations = " << i + 1 << "\n";
            break;
        }
        if (i != maxLineSearchIters_ - 1) {
            updateSolution(-step);
            step *= scalar(0.5);
        } else {
            *log_ << "\tLine search did not converge. Procceding with the last compute step\n";
        }
    }
    return maxRes;
}

void Isqp::solveSubproblem(std::ostream& log) {
    // VELA_ISQP_DEBUG: the iteration lines of OpenFOAM's DebugSwitches { ISQP 2; }.
    log_ = &log;
    debug_ = std::getenv("VELA_ISQP_DEBUG") != nullptr;
    zeroUpdates();
    if (includeBounds_ || !cValues_.empty()) {
        scalar resMax = 0;
        for (scalar v : computeResiduals()) resMax = std::max(resMax, std::abs(v));
        resMax = parallel::max(resMax);
        label iter = 0;
        do {
            if (debug_) *log_ << "Newton iter " << iter << "\n\n";
            if (resMax < scalar(0.9) * eps_) eps_ *= scalar(0.1);
            computeNewtonDirection();
            resMax = lineSearch();
        } while (iter++ < maxNewtonIters_ && (eps_ > epsMin_ || resMax > scalar(0.9) * eps_));
        log << "Finished solving the QP subproblem\n\n";
        if (iter == maxNewtonIters_)
            log << "--> FOAM Warning : \n    Iterative solution of the QP problem did not converge\n";
    } else {
        computeNewtonDirection();
        lineSearch();
    }
    log_ = nullptr;
}

std::vector<scalar> Isqp::computeCorrection(const Inputs& in, scalar eta, std::ostream& log) {
    in_ = &in;
    time_ = in.time;
    objective_ = activeOf(*in.objectiveDerivatives);
    cAct_.clear();
    for (const Field& c : *in.constraintDerivatives) cAct_.push_back(activeOf(c));
    cValues_ = *in.constraintValues;
    x_ = activeOf(*in.x);
    if (includeBounds_) {
        xMin_ = activeOf(*in.lowerBounds);
        xMax_ = activeOf(*in.upperBounds);
    }
    if (counter_) updateYS();
    initialize();
    solveSubproblem(log);
    // correction_.rmap(p_, active), times eta (first cycle) or etaHessian.
    const std::vector<label>& act = *in.active;
    for (std::size_t k = 0; k < act.size(); ++k) correction_[sz(act[k])] = p_[k];
    const scalar mult = counter_ == 0 ? eta : etaHessian_;
    for (scalar& c : correction_) c *= mult;
    // storeOldFields.
    derivativesOld_ = *in.objectiveDerivatives;
    constraintDerivativesOld_ = *in.constraintDerivatives;
    correctionOld_ = correction_;
    ++counter_;
    in_ = nullptr;
    return correction_;
}

std::string Isqp::writeData(bool etaSet, scalar eta, const std::function<std::string(const std::vector<scalar>&)>& list,
                            const std::function<std::string(scalar)>& num) const {
    const auto entry = [](const std::string& key) {
        std::string k = key;
        k.resize(std::max<std::size_t>(16, key.size() + 1), ' ');
        return k;
    };
    std::string s;
    if (includeBounds_) {
        s += entry("uTilda") + list(uTilda_) + ";\n";
        s += entry("lTilda") + list(lTilda_) + ";\n";
    }
    for (std::size_t i = 0; i < y_.size(); ++i) {
        s += entry("y" + std::to_string(i)) + list(y_[i]) + ";\n";
        s += entry("s" + std::to_string(i)) + list(s_[i]) + ";\n";
    }
    s += entry("derivativesOld") + list(derivativesOld_) + ";\n";
    s += entry("correctionOld") + list(correctionOld_) + ";\n";
    if (etaSet) s += entry("eta") + num(eta) + ";\n";
    s += entry("counter") + std::to_string(counter_) + ";\n";
    s += entry("correction") + list(correction_) + ";\n";
    for (std::size_t c = 0; c < constraintDerivativesOld_.size(); ++c)
        s += entry("constraintDerivativesOld" + std::to_string(c)) + list(constraintDerivativesOld_[c]) + ";\n";
    s += entry("lamdas") + list(lamdas_) + ";\n";
    return s;
}

}  // namespace vela::solvers
