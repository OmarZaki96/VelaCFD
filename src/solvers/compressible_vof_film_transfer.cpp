// VelaCFD - GPU-accelerated CFD solver
// Copyright (c) 2026 Omar Zaki. Licensed under the PolyForm Noncommercial
// License 1.0.0; see LICENSE for details.

// OpenFOAM 13's VoFFilmTransfer fvModel for a compressibleVoF region of a
// foamMultiRun case: the liquid phase leaves the VoF region for the film
// where it is thin (an implicit loss at transferRate = coeff/deltaT in the
// film patch's cells) and comes back at the film's rates (explicit). The
// terms it adds to the alpha, continuity, p_rgh, energy and momentum
// equations follow OpenFOAM 13's fvMatrix arithmetic (eqn += E gives the
// source -V E, eqn -= fvm::Sp(c, psi) the diagonal -V c; Su() = -source/V,
// Sp() = diag/V, (M & psi) = (-diag psi + source)/(-V)), so that results
// agree to round-off.

#include <cmath>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/solvers/compressible_inter.hpp"

namespace vela::solvers {

void CompressibleInterSolver::readFilmTransfer(const std::vector<std::pair<std::string, std::string>>& models) {
    if (models.empty()) return;
    if (models.size() > 1) io::refuse("VoFFilmTransfer", "more than one VoFFilmTransfer fvModel is not supported");
    if (case_.region().empty())
        io::refuse("VoFFilmTransfer", "VoFFilmTransfer outside a compressibleVoF region of a foamMultiRun case");
    if (fdym_ || dym_ || isoAdv_) io::refuse("VoFFilmTransfer", "VoFFilmTransfer on a moving mesh is not supported");
    if (cavitation_.model >= 0) io::refuse("VoFFilmTransfer", "VoFFilmTransfer together with VoFCavitation");
    const auto& [name, file] = models.front();
    static thread_local io::Dictionary fd;  // kept alive for the unread-keyword scan
    fd = io::readDictionary(file, case_.parseOptions());
    io::notices().watch(fd, file, {});
    const io::Dictionary& d = fd.subDict(name);
    d.findEntry("type");
    d.findEntry("libs");
    FilmTransferVoF& t = filmTransfer_;
    t.patchName = d.get<std::string>("filmPatch");
    const std::string phase = d.get<std::string>("phase");
    if (phase != phase1_ && phase != phase2_)
        io::refuse("VoFFilmTransfer", file + ": " + name + ": phase " + phase + " is not a phase of the mixture");
    t.phase = phase == phase1_ ? 1 : 2;
    t.deltaFactorToFilm = d.getOrDefault<double>("deltaFactorToFilm", 0.5);
    t.alphaToFilm = d.getOrDefault<double>("alphaToFilm", 0.1);
    t.coeff = d.getOrDefault<double>("transferRateCoeff", 0.1);
    const auto& patches = ctx_->patches();
    for (std::size_t i = 0; i < patches.size(); ++i)
        if (patches[i].name == t.patchName) t.patch = static_cast<label>(i);
    if (t.patch < 0) throw std::runtime_error(file + ": " + name + ": filmPatch " + t.patchName + " not found");
    const auto nc = static_cast<std::size_t>(ctx_->nCells());
    t.rate.assign(std::vector<scalar>(nc, scalar(0)));
    t.E.assign(std::vector<scalar>(nc, scalar(0)));
    t.Eh.assign(std::vector<scalar>(nc, scalar(0)));
    t.EU.assign(std::vector<Vec3>(nc, Vec3{}));
    t.active = true;
}

void CompressibleInterSolver::mapFilmTransferPatch() const {
    FilmTransferVoF& t = filmTransfer_;
    if (t.mapped) return;
    const Patch& fp = ctx_->patches()[static_cast<std::size_t>(t.patch)];
    // PolyMesh owner of FvMesh faces (decomposed runs put the coupled faces
    // before the boundary in FvMesh numbering).
    const std::vector<label>& owner = polyMeshRef().owner;
    const std::vector<label>& pf = ctx_->mesh().polyFaces();
    const MeshGeometry& g = ctx_->mesh().hostGeometry();
    std::vector<label> cells(static_cast<std::size_t>(fp.size));
    std::vector<scalar> V(cells.size()), dc(cells.size());
    std::vector<label> last(static_cast<std::size_t>(ctx_->nCells()), -1);
    for (label k = 0; k < fp.size; ++k) {
        const auto f = static_cast<std::size_t>(fp.start + k);
        const label o = owner[static_cast<std::size_t>(pf[f])];
        const auto c = static_cast<std::size_t>(o);
        const auto j = static_cast<std::size_t>(k);
        cells[j] = o;
        V[j] = g.cellVolumes[c];
        dc[j] = scalar(1) / std::sqrt(magSqr(g.faceCentres[f] - g.cellCentres[c]));
        last[c] = k;
    }
    std::vector<label> lc, lf;
    for (label k = 0; k < fp.size; ++k) {
        const auto c = static_cast<std::size_t>(cells[static_cast<std::size_t>(k)]);
        if (last[c] == k) {
            lc.push_back(cells[static_cast<std::size_t>(k)]);
            lf.push_back(k);
        }
    }
    t.lastCells.assign(lc);
    t.lastFaces.assign(lf);
    t.cells.assign(cells);
    t.cellV.assign(V);
    t.deltaCoeffs.assign(dc);
    t.mapped = true;
}

void CompressibleInterSolver::correctFilmTransfer(const std::vector<scalar>& filmDelta) {
    // VoFFilmTransfer::correct: transferRate = coeff/deltaT in the film
    // patch's cells where alpha_b > 0, the film's delta (its boundary
    // value, mapped) < 2 deltaFactorToFilm/deltaCoeffs and alpha_b <
    // alphaToFilm. (Every marked cell gets the same rate, so faces sharing
    // a cell write the same value.)
    FilmTransferVoF& t = filmTransfer_;
    const Patch& fp = ctx_->patches()[static_cast<std::size_t>(t.patch)];
    if (static_cast<label>(filmDelta.size()) != fp.size)
        throw std::logic_error("correctFilmTransfer: wrong film patch size");
    mapFilmTransferPatch();
    const fv::volScalarField& alpha = t.phase == 1 ? *alpha1_ : *alpha2_;
    const scalar* ab = alpha.boundary().data() + (fp.start - ctx_->nInternalFaces());
    Array<scalar> delta;
    delta.assign(filmDelta);
    const scalar* dl = delta.data();
    const scalar* dc = t.deltaCoeffs.data();
    const label* cells = t.cells.data();
    const double f2 = 2 * t.deltaFactorToFilm, aTo = t.alphaToFilm;
    const scalar r = static_cast<scalar>(t.coeff / time_->deltaT());
    scalar* rate = t.rate.data();
    parallel_for(ctx_->nCells(), VELA_LAMBDA(label c) { rate[c] = 0; });
    parallel_for(
        fp.size, VELA_LAMBDA(label k) {
            const scalar a = ab[k];
            if (a > 0 && double(dl[k]) < f2 / double(dc[k]) && double(a) < aTo) rate[cells[k]] = r;
        });
}

std::vector<scalar> CompressibleInterSolver::filmTransferDeltaCoeffs() const {
    // fvPatch::deltaCoeffs of the film patch: 1/|Cf - C|.
    mapFilmTransferPatch();
    return filmTransfer_.deltaCoeffs.toHost();
}

std::vector<scalar> CompressibleInterSolver::filmTransferAlphaBoundary() const {
    const Patch& fp = ctx_->patches()[static_cast<std::size_t>(filmTransfer_.patch)];
    const fv::volScalarField& alpha = filmTransfer_.phase == 1 ? *alpha1_ : *alpha2_;
    const scalar* ab = alpha.boundary().data() + (fp.start - ctx_->nInternalFaces());
    Array<scalar> out(fp.size);
    scalar* o = out.data();
    parallel_for(fp.size, VELA_LAMBDA(label k) { o[k] = ab[k]; });
    return out.toHost();
}

void CompressibleInterSolver::setFilmTransferRates(const std::vector<scalar>& mass, const std::vector<scalar>& energy,
                                                   const std::vector<Vec3>& momentum) {
    // filmVoFTransferRate: the film's face rates in the film patch's
    // cells, over the cells' volumes.
    FilmTransferVoF& t = filmTransfer_;
    const Patch& fp = ctx_->patches()[static_cast<std::size_t>(t.patch)];
    if (static_cast<label>(mass.size()) != fp.size || static_cast<label>(energy.size()) != fp.size ||
        static_cast<label>(momentum.size()) != fp.size)
        throw std::logic_error("setFilmTransferRates: wrong film patch size");
    mapFilmTransferPatch();
    Array<scalar> m, en;
    Array<Vec3> mo;
    m.assign(mass);
    en.assign(energy);
    mo.assign(momentum);
    const scalar* pm = m.data();
    const scalar* pe = en.data();
    const Vec3* pu = mo.data();
    const scalar* V = t.cellV.data();
    const label* lc = t.lastCells.data();
    const label* lf = t.lastFaces.data();
    scalar* E = t.E.data();
    scalar* Eh = t.Eh.data();
    Vec3* EU = t.EU.data();
    parallel_for(
        ctx_->nCells(), VELA_LAMBDA(label c) {
            E[c] = 0;
            Eh[c] = 0;
            EU[c] = Vec3{};
        });
    parallel_for(
        static_cast<label>(t.lastCells.size()), VELA_LAMBDA(label j) {
            const label c = lc[j];
            const label k = lf[j];
            E[c] = pm[k] / V[k];
            Eh[c] = pe[k] / V[k];
            EU[c] = pu[k] / V[k];
        });
}

void CompressibleInterSolver::filmTransferRates(std::vector<scalar>& mass, std::vector<scalar>& energy,
                                                std::vector<Vec3>& momentum) const {
    // VoFFilmTransfer::TransferRate per film patch face: alpha transferRate
    // V f, f = rho, rho he of the phase and rho U.
    const FilmTransferVoF& t = filmTransfer_;
    const Patch& fp = ctx_->patches()[static_cast<std::size_t>(t.patch)];
    mapFilmTransferPatch();
    const thermo::FluidThermo& th = t.phase == 1 ? *thermo1_ : *thermo2_;
    const scalar* a = (t.phase == 1 ? alpha1_ : alpha2_)->internal().data();
    const scalar* r = th.rhoField()->internal().data();
    const scalar* e = th.he().internal().data();
    const Vec3* U = U_->internal().data();
    const scalar* rate = t.rate.data();
    const scalar* V = t.cellV.data();
    const label* cells = t.cells.data();
    Array<scalar> m(fp.size), en(fp.size);
    Array<Vec3> mo(fp.size);
    scalar* pm = m.data();
    scalar* pe = en.data();
    Vec3* pu = mo.data();
    parallel_for(
        fp.size, VELA_LAMBDA(label k) {
            const label c = cells[k];
            const scalar w = (a[c] * rate[c]) * V[k];
            pm[k] = w * r[c];
            pe[k] = w * (r[c] * e[c]);
            pu[k] = (r[c] * U[c]) * w;
        });
    mass = m.toHost();
    energy = en.toHost();
    momentum = mo.toHost();
}

void CompressibleInterSolver::filmTransferAlphaSuSp(Array<scalar>& Su, Array<scalar>& Sp) const {
    // alphaSuSp: sourceProxy(alpha_i, rho_i, alpha_i) = E - fvm::Sp(rho_i
    // rate, alpha_i); phase 1: Su += alpha2/rho1 Su(), Sp += alpha2/rho1
    // Sp(); phase 2: Su -= alpha1/rho2 (Su() + Sp()), Sp += alpha1/rho2 Sp().
    // Su and Sp are sized by the caller (which holds their data pointers).
    const label nc = ctx_->nCells();
    const fv::FvView v = ctx_->view();
    const bool one = filmTransfer_.phase == 1;
    const scalar* E = filmTransfer_.E.data();
    const scalar* tr = filmTransfer_.rate.data();
    const scalar* a1 = alpha1_->internal().data();
    const scalar* a2 = alpha2_->internal().data();
    const scalar* r = (one ? thermo1_ : thermo2_)->rhoField()->internal().data();
    scalar* su = Su.data();
    scalar* sp = Sp.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            const scalar mSu = (V * E[c]) / V;
            const scalar mSp = (-(V * (r[c] * tr[c]))) / V;
            if (one) {
                const scalar f = a2[c] / r[c];
                su[c] = f * mSu;
                sp[c] = f * mSp;
            } else {
                const scalar f = a1[c] / r[c];
                su[c] = -(f * (mSu + mSp));
                sp[c] = f * mSp;
            }
        });
}

void CompressibleInterSolver::filmTransferContinuity(Array<scalar>& S1, Array<scalar>& S2) const {
    // fvModels().source(alpha_i, rho_i) & rho_i = E - alpha_i rate rho_i
    // (fvm::Sp(alpha rate, rho)) for the transfer phase, 0 for the other.
    const label nc = ctx_->nCells();
    S1 = Array<scalar>(nc);
    S2 = Array<scalar>(nc);
    const fv::FvView v = ctx_->view();
    const bool one = filmTransfer_.phase == 1;
    const scalar* E = filmTransfer_.E.data();
    const scalar* tr = filmTransfer_.rate.data();
    const scalar* a = (one ? alpha1_ : alpha2_)->internal().data();
    const scalar* r = (one ? thermo1_ : thermo2_)->rhoField()->internal().data();
    scalar* o = (one ? S1 : S2).data();
    scalar* z = (one ? S2 : S1).data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            const scalar dg = -(V * (a[c] * tr[c]));
            const scalar src = -(V * E[c]);
            o[c] = ((-(dg * r[c])) + src) / (-V);
            z[c] = 0;
        });
}

void CompressibleInterSolver::filmTransferPressureSource(Array<scalar>& diag, Array<scalar>& source) const {
    // sourceProxy(alpha_i, rho_i, p_rgh)/rho_i: E - alpha rho rate, explicit.
    const label nc = ctx_->nCells();
    diag = Array<scalar>(nc);
    source = Array<scalar>(nc);
    const fv::FvView v = ctx_->view();
    const bool one = filmTransfer_.phase == 1;
    const scalar* E = filmTransfer_.E.data();
    const scalar* tr = filmTransfer_.rate.data();
    const scalar* a = (one ? alpha1_ : alpha2_)->internal().data();
    const scalar* r = (one ? thermo1_ : thermo2_)->rhoField()->internal().data();
    scalar* d = diag.data();
    scalar* s = source.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            const scalar src = -(V * E[c]) + V * ((a[c] * r[c]) * tr[c]);
            d[c] = 0;
            s[c] = src / r[c];
        });
}

void CompressibleInterSolver::filmTransferEnergy(Array<scalar>& A, Array<scalar>& rhs) const {
    // e_iSource = fvModels().source(alpha_i, rho_i, e_i) of the transfer
    // phase: E_h - fvm::Sp(alpha rho rate, e). A() = diag/V and
    // (e_iSource & e_i).
    const label nc = ctx_->nCells();
    A = Array<scalar>(nc);
    rhs = Array<scalar>(nc);
    const fv::FvView v = ctx_->view();
    const bool one = filmTransfer_.phase == 1;
    const scalar* Eh = filmTransfer_.Eh.data();
    const scalar* tr = filmTransfer_.rate.data();
    const scalar* a = (one ? alpha1_ : alpha2_)->internal().data();
    const thermo::FluidThermo& th = one ? *thermo1_ : *thermo2_;
    const scalar* r = th.rhoField()->internal().data();
    const scalar* e = th.he().internal().data();
    scalar* oa = A.data();
    scalar* om = rhs.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            const scalar dg = -(V * ((a[c] * r[c]) * tr[c]));
            const scalar src = -(V * Eh[c]);
            oa[c] = dg / V;
            om[c] = ((-(dg * e[c])) + src) / (-V);
        });
}

void CompressibleInterSolver::filmTransferWork(Array<scalar>& w) const {
    // U & (fvModels().source(rho, U) & U): E_U - fvm::Sp(alpha rho rate, U)
    // with the mixture density.
    const label nc = ctx_->nCells();
    w = Array<scalar>(nc);
    const fv::FvView v = ctx_->view();
    const scalar* tr = filmTransfer_.rate.data();
    const Vec3* EU = filmTransfer_.EU.data();
    const scalar* a = (filmTransfer_.phase == 1 ? alpha1_ : alpha2_)->internal().data();
    const scalar* r = rho_->internal().data();
    const Vec3* U = U_->internal().data();
    scalar* o = w.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            const scalar dg = -(V * ((a[c] * r[c]) * tr[c]));
            const Vec3 src = Vec3{} - V * EU[c];
            const Vec3 m = ((Vec3{} - dg * U[c]) + src) / (-V);
            o[c] = dot(U[c], m);
        });
}

void CompressibleInterSolver::addMomentumTerms(fv::fvVectorMatrix& UEqn) {
    // UEqn == fvModels().source(rho, U): the diagonal + V alpha rho rate,
    // the source + V E_U.
    if (!filmTransfer_.active) return;
    const label nc = ctx_->nCells();
    const fv::FvView v = ctx_->view();
    const scalar* tr = filmTransfer_.rate.data();
    const Vec3* EU = filmTransfer_.EU.data();
    const scalar* a = (filmTransfer_.phase == 1 ? alpha1_ : alpha2_)->internal().data();
    const scalar* r = rho_->internal().data();
    scalar* D = UEqn.ldu().diag().data();
    Vec3* S = UEqn.source().data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            const scalar V = v.m.V[c];
            D[c] = D[c] - (-(V * ((a[c] * r[c]) * tr[c])));
            S[c] = S[c] - (Vec3{} - V * EU[c]);
        });
}

}  // namespace vela::solvers
