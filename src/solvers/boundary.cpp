// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// boundaryFoam (OpenFOAM v1912): 1D fully developed wall-bounded flow.
#include "vela/solvers/boundary.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <ostream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::solvers {

namespace {

// flowMask & s = d (d . s) per cell, OpenFOAM's tensor & vector order with
// the mask sqr(d).
VELA_HD inline Vec3 masked(const Vec3& d, const Vec3& s) {
    const scalar xx = d.x * d.x, xy = d.x * d.y, xz = d.x * d.z;
    const scalar yy = d.y * d.y, yz = d.y * d.z, zz = d.z * d.z;
    return Vec3{xx * s.x + xy * s.y + xz * s.z, xy * s.x + yy * s.y + yz * s.z, xz * s.x + yz * s.y + zz * s.z};
}

void maskSource(label n, Vec3 d, Vec3* s) {
    parallel_for(n, VELA_LAMBDA(label c) { s[c] = masked(d, s[c]); });
}

void fillVector(label n, Vec3 v, Vec3* a) {
    parallel_for(n, VELA_LAMBDA(label c) { a[c] = v; });
}

void addVector(label n, Vec3 v, Vec3* a) {
    parallel_for(n, VELA_LAMBDA(label c) { a[c] = a[c] + v; });
}

// Wall distance along the normal n from the wall face centre p, per cell.
void wallDistance(const fv::FvView v, label n, Vec3 nw, Vec3 p, scalar* y) {
    parallel_for(n, VELA_LAMBDA(label c) { y[c] = dot(nw, v.m.C[c] - p); });
}

void faceGeometry(const fv::FvView v, label f, Vec3* out) {
    parallel_for(
        1, VELA_LAMBDA(label) {
            out[0] = v.m.Sf[f];
            out[1] = v.m.Cf[f];
        });
}

label faceOwner(const fv::FvView v, label f) {
    Array<label> o(1);
    label* op = o.data();
    parallel_for(1, VELA_LAMBDA(label) { op[0] = v.m.owner[f]; });
    return o.toHost()[0];
}

// A free function: nvcc refuses extended lambdas inside constructors.
void zeroFlux(label n, scalar* ph) {
    parallel_for(n, VELA_LAMBDA(label f) { ph[f] = 0; });
}

}  // namespace

BoundarySolver::BoundarySolver(const std::string& caseDir, std::ostream& log)
    : IncompressibleSolver(caseDir, log, "PISO", [] {
          Setup s;
          s.readP = false;
          s.writePhi = false;
          return s;
      }()) {
    if (parallel::nRanks() > 1) io::refuse("parallel", "boundaryFoam in a decomposed run is not implemented");
    // phi is zero (boundaryFoam's face flux is never set).
    zeroFlux(ctx_->nFaces(), phi_->values().data());
    const io::Dictionary& tp = transportProps_->dict;
    const io::Entry* ub = tp.findEntry("Ubar");
    if (!ub) throw std::runtime_error("transportProperties: no entry Ubar");
    Ubar_ = fv::options_detail::readDimensionedVector(tp, "Ubar");
    const scalar m = mag(Ubar_);
    if (!(m > 0)) throw std::runtime_error("transportProperties: Ubar must not be zero");
    flowDirection_ = Ubar_ / m;

    // interrogateWallPatches.H: the first face of the first wall patch; at
    // most two wall faces, parallel.
    const auto& patches = ctx_->patches();
    label nWallFaces = 0;
    std::vector<Vec3> geom;
    Array<Vec3> g(2);
    for (label pi = 0; pi < static_cast<label>(patches.size()); ++pi) {
        if (patches[pi].type != "wall") continue;
        for (label i = 0; i < patches[pi].size; ++i) {
            faceGeometry(ctx_->view(), patches[pi].start + i, g.data());
            const std::vector<Vec3> sg = g.toHost();
            const Vec3 nw = -(sg[0] / mag(sg[0]));
            ++nWallFaces;
            if (nWallFaces == 1) {
                wallNormal_ = nw;
                wallFace_ = i;
                wallPatch_ = pi;
                geom = sg;
            } else if (nWallFaces == 2) {
                const scalar c = std::abs(dot(wallNormal_, nw));
                if (c > 1.01 || c < 0.99)
                    throw std::runtime_error("boundaryFoam: wall faces are not parallel for patches " +
                                             patches[wallPatch_].name + " and " + patches[pi].name);
            } else {
                throw std::runtime_error("boundaryFoam: more than two wall faces (the mesh must be 1D)");
            }
        }
    }
    if (nWallFaces == 0) throw std::runtime_error("boundaryFoam: the mesh has no wall patch");
    log_ << "Generating wall data for patch: " << patches[wallPatch_].name << "\n";
    {
        Array<scalar> y(ctx_->nCells());
        wallDistance(ctx_->view(), ctx_->nCells(), wallNormal_, geom[1], y.data());
        y_ = y.toHost();
    }
    const label cellId = faceOwner(ctx_->view(), patches[wallPatch_].start + wallFace_);
    log_ << "    Height to first cell centre y0 = " << num(y_[static_cast<std::size_t>(cellId)]) << "\n";
    nuInstance_ = startTimeName_;
    const std::string fmt = case_.control().dict.getOrDefault<std::string>("graphFormat", "raw");
    if (fmt != "raw") io::refuse("graphFormat", "boundaryFoam graphs in format " + fmt + " (only raw is implemented)");
    // R and the graphs need the linear eddy-viscosity stress.
    if (turbulence_->findField("k") == nullptr || turbulence_->findField("nut") == nullptr)
        io::refuse("momentumTransport", "boundaryFoam needs a model with k and nut (its R and graphs)");
    reportNotices(false);
}

fv::VolField<SymmTensor> BoundarySolver::reynoldsStress() const {
    const auto gU = fv::fvc::grad(*U_, schemes_.grad("grad(" + U_->name() + ")"));
    const fv::volScalarField& k = *turbulence_->findField("k");
    const fv::volScalarField& nut = *turbulence_->findField("nut");
    fv::VolField<SymmTensor> R(*ctx_, "R", SymmTensor{}, "calculated");
    const auto build = [](const std::vector<Tensor>& G, const std::vector<scalar>& kk, const std::vector<scalar>& nt) {
        std::vector<SymmTensor> r(G.size());
        for (std::size_t i = 0; i < G.size(); ++i) {
            const Tensor& t = G[i];
            // ((2/3) I) k - nut dev(twoSymm(G)).
            const scalar tr = (scalar(1) / 3) * (scalar(2) * t.xx + scalar(2) * t.yy + scalar(2) * t.zz);
            const SymmTensor d{scalar(2) * t.xx - tr, t.xy + t.yx, t.xz + t.zx,
                               scalar(2) * t.yy - tr, t.yz + t.zy, scalar(2) * t.zz - tr};
            const scalar iso = (scalar(2) / 3) * kk[i];
            r[i] = SymmTensor{iso - nt[i] * d.xx, -nt[i] * d.xy, -nt[i] * d.xz,
                              iso - nt[i] * d.yy, -nt[i] * d.yz, iso - nt[i] * d.zz};
        }
        return r;
    };
    R.internal().assign(build(gU.internalToHost(), k.internalToHost(), nut.internalToHost()));
    R.boundary().assign(build(gU.boundaryToHost(), k.boundaryToHost(), nut.boundaryToHost()));
    return R;
}

void BoundarySolver::extraWriteData(std::vector<io::FieldData>& data) const {
    // R = turbulence->R(), with k's patch types.
    const auto R = reynoldsStress();
    io::FieldData d = toFieldData(R, dimensions(0, 2, -2));
    const fv::volScalarField& k = *turbulence_->findField("k");
    for (std::size_t i = 0; i < d.patches.size(); ++i) {
        const std::string& t = k.patchField(static_cast<label>(i)).type();
        if (d.patches[i].type == "calculated") d.patches[i].type = t;
    }
    data.push_back(std::move(d));
}

void BoundarySolver::writeGraphs() const {
    const int prec = case_.control().writePrecision;
    const auto write = [&](const std::string& instance, const std::string& name, const std::vector<scalar>& v) {
        const std::string dir = case_.dataDir() + "/graphs/" + instance;
        std::filesystem::create_directories(dir);
        std::ofstream os(dir + "/" + name + ".xy");
        os << std::setprecision(prec);
        for (std::size_t i = 0; i < y_.size(); ++i)
            os << std::setw(10) << y_[i] << ' ' << std::setw(10) << v[i] << '\n';
        if (!os) throw std::runtime_error("cannot write " + dir + "/" + name + ".xy");
    };
    const std::string t = time_->timeName();
    const Vec3 fd = flowDirection_, nw = wallNormal_;
    const std::vector<Vec3> U = U_->internalToHost();
    const std::size_t n = U.size();
    std::vector<scalar> v(n);
    for (std::size_t i = 0; i < n; ++i) v[i] = dot(fd, U[i]);
    write(t, "Uf", v);
    // turbulence->nu(): its instance is the start time (a constant field).
    const fv::volScalarField* nuF = turbulence_->nuField();
    if (nuF) {
        write(nuInstance_, "nu", nuF->internalToHost());
    } else {
        write(nuInstance_, "nu", std::vector<scalar>(n, turbulence_->nu()));
    }
    write(t, "k", turbulence_->findField("k")->internalToHost());
    if (const fv::volScalarField* e = turbulence_->findField("epsilon")) {
        write(t, "epsilon", e->internalToHost());
    } else {
        io::refuse("momentumTransport", "boundaryFoam graphs need a model with epsilon");
    }
    const std::vector<SymmTensor> R = reynoldsStress().internalToHost();
    const auto dotR = [&](const Vec3& a, const SymmTensor& r, const Vec3& b) {
        const Vec3 rb{r.xx * b.x + r.xy * b.y + r.xz * b.z, r.xy * b.x + r.yy * b.y + r.yz * b.z,
                      r.xz * b.x + r.yz * b.y + r.zz * b.z};
        return dot(a, rb);
    };
    for (std::size_t i = 0; i < n; ++i) v[i] = dotR(fd, R[i], fd);
    write(t, "Rff", v);
    for (std::size_t i = 0; i < n; ++i) v[i] = dotR(nw, R[i], nw);
    write(t, "Rww", v);
    for (std::size_t i = 0; i < n; ++i) v[i] = dotR(fd, R[i], nw);
    write(t, "Rfw", v);
    for (std::size_t i = 0; i < n; ++i) v[i] = std::sqrt(std::abs(R[i].xx));
    write(t, "u", v);
    for (std::size_t i = 0; i < n; ++i) v[i] = std::sqrt(std::abs(R[i].yy));
    write(t, "v", v);
    for (std::size_t i = 0; i < n; ++i) v[i] = std::sqrt(std::abs(R[i].zz));
    write(t, "w", v);
    for (std::size_t i = 0; i < n; ++i) v[i] = R[i].xy;
    write(t, "uv", v);
    const std::vector<Tensor> G = fv::fvc::grad(*U_, schemes_.grad("grad(" + U_->name() + ")")).internalToHost();
    for (std::size_t i = 0; i < n; ++i) {
        const Tensor& g = G[i];
        v[i] = std::sqrt(g.xx * g.xx + g.xy * g.xy + g.xz * g.xz + g.yx * g.yx + g.yy * g.yy + g.yz * g.yz +
                         g.zx * g.zx + g.zy * g.zy + g.zz * g.zz);
    }
    write(t, "gammaDot", v);
}

void BoundarySolver::iterate() {
    clearSolverRecords();
    fv::volVectorField& U = *U_;
    const label nc = ctx_->nCells();
    // divR = divDevReff(U) with its source projected on the flow direction.
    fv::fvVectorMatrix M = turbulence_->divDevReff(U);
    maskSource(nc, flowDirection_, M.source().data());
    // divR == gradP + fvOptions(U)
    {
        Array<Vec3> gp(nc);
        fillVector(nc, gradP_, gp.data());
        M.addSource(gp, 1);
    }
    fvOptions_->addSup(M);
    const double r = fv::relaxFactor(case_.fvSolution(), "equations", U.name(), false);
    if (r > 0) M.relax(static_cast<scalar>(r));
    fvOptions_->constrain(M);
    logSolve(M.solve(linearSolver(U.name())));
    fvOptions_->correct(U);

    // Correct the driving force for a constant volume flow rate.
    const fv::FvView v = ctx_->view();
    const Vec3* u = U.internal().data();
    const Array<scalar> A = M.A();
    const scalar* a = A.data();
    const scalar sumV = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return v.m.V[c]; });
    const Vec3 sumUV = parallel_sum<Vec3>(nc, VELA_LAMBDA(label c) { return v.m.V[c] * u[c]; });
    const scalar sumRAV = parallel_sum<scalar>(nc, VELA_LAMBDA(label c) { return v.m.V[c] * (scalar(1) / a[c]); });
    const Vec3 UbarStar = masked(flowDirection_, sumUV / sumV);
    const Vec3 dU = Ubar_ - UbarStar;
    addVector(nc, dU, U.internal().data());
    // U += dU also shifts the coupled patch values (fixed values ignore it).
    U.correctBoundaryConditions();
    gradP_ = gradP_ + dU / (sumRAV / sumV);

    turbulence_->correctViscosity();
    if (!turbulence_->frozen()) turbulence_->correct(false);
    log_ << "Uncorrected Ubar = " << num(dot(flowDirection_, UbarStar))
         << ", pressure gradient = " << num(dot(flowDirection_, gradP_)) << "\n";
    evaluateNearWall();
    profileMark("boundary");
}

// evaluateNearWall.H: wall units at the near-wall cell of the first wall
// face (the tutorial boundaryWallFunctionsProfile reads y+ and u+ from
// this line).
void BoundarySolver::evaluateNearWall() const {
    const auto& pt = ctx_->patches()[static_cast<std::size_t>(wallPatch_)];
    const std::size_t b = static_cast<std::size_t>(pt.start - ctx_->view().m.nInternalFaces + wallFace_);
    const label cellId = faceOwner(ctx_->view(), pt.start + wallFace_);
    const std::size_t c = static_cast<std::size_t>(cellId);
    const fv::volScalarField* nuF = turbulence_->nuField();
    const scalar nu = nuF ? nuF->boundaryToHost()[b] : turbulence_->nu();
    const scalar nut = turbulence_->findField("nut")->boundaryToHost()[b];
    // devReff = -nuEff dev(twoSymm(grad U)) on the wall face.
    const Tensor g = fv::fvc::grad(*U_, schemes_.grad("grad(" + U_->name() + ")")).boundaryToHost()[b];
    const scalar nuEff = nu + nut;
    const scalar tr = (scalar(2) * g.xx + scalar(2) * g.yy + scalar(2) * g.zz) / 3;
    const SymmTensor R{-nuEff * (scalar(2) * g.xx - tr), -nuEff * (g.xy + g.yx), -nuEff * (g.xz + g.zx),
                       -nuEff * (scalar(2) * g.yy - tr), -nuEff * (g.yz + g.zy), -nuEff * (scalar(2) * g.zz - tr)};
    const fv::volScalarField* epsF = turbulence_->findField("epsilon");
    const scalar epsilon = epsF ? epsF->internalToHost()[c] : scalar(0);
    const scalar k = turbulence_->findField("k")->internalToHost()[c];
    const Vec3 magUpV = U_->internalToHost()[c] - U_->boundaryToHost()[b];
    const scalar magUp = mag(magUpV);
    const Vec3 nw = wallNormal_;
    const Vec3 Rn{R.xx * nw.x + R.xy * nw.y + R.xz * nw.z, R.xy * nw.x + R.yy * nw.y + R.yz * nw.z,
                  R.xz * nw.x + R.yz * nw.y + R.zz * nw.z};
    const scalar tauw = dot(flowDirection_, Rn);
    const scalar uTau = std::sqrt(std::abs(tauw));
    constexpr scalar rootVSmall = scalar(1e-150);
    const scalar y = y_[c];
    const scalar u2 = uTau * uTau;
    log_ << "Rey = " << num(magUp * y / nu) << ", uTau = " << num(uTau) << ", nut+ = " << num(nut / nu)
         << ", y+ = " << num(uTau * y / (nu + rootVSmall)) << ", u+ = " << num(magUp / (uTau + rootVSmall))
         << ", k+ = " << num(k / (u2 + rootVSmall)) << ", epsilon+ = " << num(epsilon * nu / (u2 * u2 + rootVSmall))
         << "\n";
}

int BoundarySolver::run() {
    log_ << "\nStarting time loop\n\n";
    startFunctionObjects();
    while (time_->running()) {
        time_->increment();
        ctx_->registry().setTime(time_->value());
        ctx_->registry().setTimeStep(time_->deltaT(), time_->deltaT0(), time_->timeIndex(), time_->timeName());
        log_ << "Time = " << time_->timeName() << "\n\n";
        mem::orderFreeBlocks();
        iterate();
        ++nIterations_;
        if (time_->writeTime()) {
            writeFields();
            writeGraphs();
        }
        logExecutionTime();
        executeFunctionObjects();
        if (stopRequested_) {
            if (!time_->writeTime()) {
                time_->forceWrite();
                writeFields();
            }
            break;
        }
        if (nIterations_ == 1) reportNotices(true);
    }
    endFunctionObjects();
    reportNotices(true);
    logTimingSummary();
    io::notices().printSummary(log_);
    log_ << "End\n\n" << std::flush;
    return 0;
}

}  // namespace vela::solvers
