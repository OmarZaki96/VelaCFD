// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// forces and forceCoeffs: pressure and viscous forces and moments on a set
// of patches, integrated on the device in one reduction.
#include <algorithm>
#include <tuple>
#include <cmath>
#include <cstdio>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <vector>

#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/body_motion.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::functionObjects {

namespace {

// binData with one bin is the plain total; read its keys.
void markBinData(const io::Dictionary& bd) {
    for (const io::Entry* e : bd.entries()) e->markUsed();
}

std::string vec(const Host& h, const Vec3& v) { return "(" + h.num(v.x) + " " + h.num(v.y) + " " + h.num(v.z) + ")"; }

Vec3 normalised(Vec3 v, const std::string& what) {
    const scalar m = mag(v);
    if (m <= 0) throw std::runtime_error(what + " must not be zero");
    return v / m;
}

// Sums over the selected boundary faces (free functions: nvcc does not allow
// device lambdas in member functions with restricted access). The 12 per-face
// contributions (pressure and viscous force and moment) go to a work array,
// component-major, and are reduced one scalar at a time: the device
// reduction holds at most 16 bytes per value.
void integrateForces(const fv::FvView v, const Array<label>& faces, const scalar* pb, const scalar* nuEffb,
                     const Tensor* gradUb, scalar rho, scalar pRef, Vec3 CofR, scalar* work, scalar* out) {
    const label* fl = faces.data();
    const label nInt = v.m.nInternalFaces;
    const label n = faces.size();
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = fl[i];
            const label b = f - nInt;
            const Vec3 Sf = v.m.Sf[f];
            // Pressure force rho*(p - pRef/rho)*Sf, pRef in dynamic units.
            const Vec3 fP = (rho * pb[b] - pRef) * Sf;
            // Sf & devRhoReff, devRhoReff = -rho nuEff dev(twoSymm(grad(U))).
            const Tensor G = gradUb[b];
            Tensor T = G + transpose(G);
            const scalar t3 = tr(T) / scalar(3);
            T.xx -= t3;
            T.yy -= t3;
            T.zz -= t3;
            const Vec3 fV = dot(Sf, T) * (-rho * nuEffb[b]);
            const Vec3 r = v.m.Cf[f] - CofR;
            const Vec3 mP = cross(r, fP);
            const Vec3 mV = cross(r, fV);
            const Vec3 c[4] = {fP, fV, mP, mV};
            for (int k = 0; k < 4; ++k) {
                work[(3 * k) * n + i] = c[k].x;
                work[(3 * k + 1) * n + i] = c[k].y;
                work[(3 * k + 2) * n + i] = c[k].z;
            }
        });
    for (int k = 0; k < 12; ++k) {
        const scalar* w = work + k * n;
        parallel_sum_to<scalar>(n, VELA_LAMBDA(label i) { return w[i]; }, out + k);
    }
}

// directForceDensity: normal force Sf/|Sf| (Sf & fD), tangential |Sf| fD -
// normal (stored as the pressure and viscous parts).
void integrateForceDensity(const fv::FvView v, const Array<label>& faces, const Vec3* fDb, Vec3 CofR, scalar* work,
                           scalar* out) {
    const label* fl = faces.data();
    const label nInt = v.m.nInternalFaces;
    const label n = faces.size();
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label f = fl[i];
            const Vec3 Sf = v.m.Sf[f];
            const Vec3 fd = fDb[f - nInt];
            const scalar sA = mag(Sf);
            const Vec3 fN = Vec3{Sf.x / sA, Sf.y / sA, Sf.z / sA} * dot(Sf, fd);
            const Vec3 fT = sA * fd - fN;
            const Vec3 r = v.m.Cf[f] - CofR;
            const Vec3 c[4] = {fN, fT, cross(r, fN), cross(r, fT)};
            for (int k = 0; k < 4; ++k) {
                work[(3 * k) * n + i] = c[k].x;
                work[(3 * k + 1) * n + i] = c[k].y;
                work[(3 * k + 2) * n + i] = c[k].z;
            }
        });
    for (int k = 0; k < 12; ++k) {
        const scalar* w = work + k * n;
        parallel_sum_to<scalar>(n, VELA_LAMBDA(label i) { return w[i]; }, out + k);
    }
}

// rho nuEff on the boundary faces.
void densityTimesViscosity(const fv::volScalarField& rho, const fv::volScalarField& nuEff, scalar* out) {
    const scalar* rb = rho.boundary().data();
    const scalar* nb = nuEff.boundary().data();
    parallel_for(rho.boundary().size(), VELA_LAMBDA(label b) { out[b] = rb[b] * nb[b]; });
}

// rhoInf nuEff on the boundary faces (a free function: nvcc refuses
// device lambdas in private member functions).
void uniformDensityTimesViscosity(scalar rho, const fv::volScalarField& nuEff, scalar* out) {
    const scalar* nb = nuEff.boundary().data();
    parallel_for(nuEff.boundary().size(), VELA_LAMBDA(label b) { out[b] = rho * nb[b]; });
}

// rho (nut + mu/rho) on the boundary faces (OpenFOAM's rho*nuEff of
// devRhoReff, compressible nu = mu/rho); empty-patch faces hold rho = 0.
void dynamicEffectiveViscosity(const fv::volScalarField& rho, const fv::volScalarField& mu,
                               const fv::volScalarField* nut, scalar* out) {
    const scalar* rb = rho.boundary().data();
    const scalar* mb = mu.boundary().data();
    const scalar* nb = nut ? nut->boundary().data() : nullptr;
    parallel_for(
        rho.boundary().size(), VELA_LAMBDA(label b) {
            const scalar r = rb[b];
            out[b] = r > 0 ? r * ((nb ? nb[b] : scalar(0)) + mb[b] / r) : scalar(0);
        });
}

}  // namespace

// ============================================================== PatchForces

PatchForces::PatchForces(Host& host, const std::vector<label>& patches, const std::string& rhoName, scalar rhoInf,
                         const fv::volScalarField* rho)
    : host_(host), rhoName_(rhoName), rhoInf_(rhoInf), rho_(rho) {
    std::vector<label> faces;
    const auto& pl = host.context().patches();
    for (label i : patches) {
        for (label k = 0; k < pl[i].size; ++k) faces.push_back(pl[i].start + k);
    }
    faces_.assign(faces);
    sums_.resize(12);
    work_.resize(12 * faces_.size());
    if (host.compressible()) {
        // v1912 forces in a compressible solver: p in Pa and the
        // turbulence model's devRhoReff, whatever rho names.
        if (!(host.rho() && host.mu())) throw std::runtime_error("patch forces: no density or viscosity field");
        visc_.resize(host.context().nBoundaryFaces());
    } else if (rhoName_ != "rhoInf") {
        if (!rho_) throw std::runtime_error("rho " + rhoName_ + ": the solver has no density field");
        visc_.resize(host.context().nBoundaryFaces());
    }
}

PatchForces::~PatchForces() = default;

void PatchForces::compute(const Vec3& CofR, Vec3& force, Vec3& moment) {
    const fv::volVectorField& U = host_.U();
    const fv::volScalarField* pp = host_.findScalarField("p");
    if (!pp) throw std::runtime_error("patch forces: no pressure field p");
    const fv::volScalarField& p = *pp;
    const fv::volScalarField& nuEff = host_.turbulence().nuEff();
    const auto gradU = fv::fvc::grad(U, host_.schemes().grad("grad(" + U.name() + ")"));
    const scalar* visc = nuEff.boundary().data();
    scalar rho = rhoInf_;
    if (host_.compressible()) {
        dynamicEffectiveViscosity(*host_.rho(), *host_.mu(), host_.findScalarField("nut"), visc_.data());
        visc = visc_.data();
        rho = 1;
    } else if (rhoName_ != "rhoInf") {
        // rho nuEff on the boundary faces (OpenFOAM's rho*devReff).
        densityTimesViscosity(*rho_, nuEff, visc_.data());
        visc = visc_.data();
        rho = 1;
    }
    std::vector<scalar> s(12, scalar(0));
    if (faces_.size() > 0) {
        integrateForces(host_.context().view(), faces_, p.boundary().data(), visc, gradU.boundary().data(), rho, 0,
                        CofR, work_.data(), sums_.data());
        s = sums_.toHost();
    }
    parallel::sum(s.data(), 12);
    force = Vec3{s[0] + s[3], s[1] + s[4], s[2] + s[5]};
    moment = Vec3{s[6] + s[9], s[7] + s[10], s[8] + s[11]};
}

// ============================================================== Forces

Forces::Forces(Host& host, std::string name, const io::Dictionary& dict, bool coeffs, bool rigidBody)
    : FunctionObject(host, std::move(name), dict), coeffs_(coeffs), rigidBody_(rigidBody) {
    of13_ = !coeffs_ && (rigidBody_ || io::foundationDialect());
    if (rigidBody_) {
        if (!io::foundationDialect())
            io::refuse("functionObjects", "functions/" + name_ + ": rigidBodyForces outside OpenFOAM Foundation cases");
        body_ = dict.get<std::string>("body");
    }
    patches_ = selectPatches(dict.get<std::vector<std::string>>("patches"));
    direct_ = dict.getOrDefault<bool>("directForceDensity", false);
    if (direct_ && coeffs_) {
        io::refuse("forcesDirectForceDensity",
                   "functions/" + name_ + ": directForceDensity in forceCoeffs is not supported yet");
    }
    if (direct_) {
        // v1912 reads only fD then (default fD): p, U, rho, rhoInf and pRef
        // are not read, and neither is the fDName of the dsmcFoam tutorial.
        // They are marked read; a missing fD is reported as defaulted.
        if (dict.found("fD")) {
            fDName_ = dict.get<std::string>("fD");
        } else {
            io::notices().defaulted(dict.sourceName(), "functions/" + name_ + "/fD", "fD");
        }
        for (const char* key : {"p", "U", "rho", "rhoInf", "pRef", "fDName"}) {
            if (const io::Entry* e = dict.findEntry(key)) e->markUsed();
        }
    }
    pName_ = direct_ ? "p" : dict.getOrDefault<std::string>("p", "p");
    UName_ = direct_ ? "U" : dict.getOrDefault<std::string>("U", "U");
    rhoName_ = direct_ ? "rho" : dict.getOrDefault<std::string>("rho", "rho");
    if (direct_) {
    } else if (host.compressible()) {
        // OpenFOAM v1912 forces: the pressure is in Pa (no density
        // scaling), the viscous stress is the compressible turbulence
        // model's devRhoReff; rho/rhoInf only enter forceCoeffs'
        // dynamic pressure, which always takes rhoInf.
        if (!(host.rho() && host.mu()))
            io::refuse("functionObjects", type() + " in this compressible solver: no density or viscosity field");
        rhoField_ = true;
        if (coeffs_ || rhoName_ == "rhoInf") {
            rhoInf_ = dict.get<scalar>("rhoInf");
        } else if (const io::Entry* e = dict.findEntry("rhoInf")) {
            e->markUsed();  // v1912 reads rhoInf only with rho rhoInf
        }
    } else if (host.mixtureForceDensity()) {
        // OpenFOAM v1912 forces in interFoam: p is in Pa (rho(p) = 1), the
        // viscous stress is rho()*devReff of the incompressible mixture
        // turbulence model, rho() being the field rho or uniform rhoInf.
        mixture_ = true;
        if (rhoName_ != "rho" && rhoName_ != "rhoInf")
            throw std::runtime_error("function object " + name_ + ": rho " + rhoName_ +
                                     ": interFoam has no such density field (rho or rhoInf)");
        if (coeffs_ || rhoName_ == "rhoInf") {
            rhoInf_ = dict.get<scalar>("rhoInf");
        } else if (const io::Entry* e = dict.findEntry("rhoInf")) {
            e->markUsed();  // v1912 reads rhoInf only with rho rhoInf (DTCHull sets it anyway)
        }
    } else {
        if (rhoName_ != "rhoInf") {
            throw std::runtime_error("function object " + name_ + ": rho " + rhoName_ +
                                     ": the incompressible solvers have no density field; set \"rho rhoInf;\" and "
                                     "rhoInf");
        }
        rhoInf_ = dict.get<scalar>("rhoInf");
    }
    if (!direct_) pRef_ = dict.getOrDefault<scalar>("pRef", 0);
    if (rigidBody_) {
        // The centre of rotation is the body's origin at each write.
    } else if (dict.found("CofR")) {
        CofR_ = dict.get<Vec3>("CofR");
    } else if (dict.found("origin")) {
        CofR_ = dict.get<Vec3>("origin");
    } else if (const io::Dictionary* cs = dict.findDict("coordinateSystem")) {
        CofR_ = cs->get<Vec3>("origin");
    } else if (coeffs_) {
        throw std::runtime_error("function object " + name_ + ": CofR (centre of rotation) is required");
    }
    // Options that change what is integrated stop the run rather than give
    // different numbers.
    porosity_ = dict.getOrDefault<bool>("porosity", false);
    if (porosity_ && direct_) {
        // v1912 adds no porous force with directForceDensity.
        porosity_ = false;
    }
    if (const io::Dictionary* bd = dict.findDict("binData")) {
        nBin_ = bd->get<label>("nBin");
        if (nBin_ < 0) throw std::runtime_error(bd->path() + "/nBin: must be zero or greater");
        if (nBin_ == 0) nBin_ = 1;
        if (nBin_ > 1) {
            binMinSet_ = bd->readIfPresent("min", binMin_);
            binMaxSet_ = bd->readIfPresent("max", binMax_);
            binCumulative_ = bd->get<bool>("cumulative");
            binDir_ = normalised(bd->get<Vec3>("direction"), bd->path() + "/direction");
        } else {
            markBinData(*bd);  // one bin: the keys are not read by v1912
        }
    }
    writeFields_ = dict.getOrDefault<bool>("writeFields", false);
    if (writeFields_ && parallel::nRanks() > 1) {
        io::refuse("functionObjects", "functions/" + name_ + ": writeFields in decomposed runs");
    }
    createFields();
    for (auto& v : force_) v.assign(static_cast<std::size_t>(nBin_), Vec3{});
    for (auto& v : moment_) v.assign(static_cast<std::size_t>(nBin_), Vec3{});

    if (coeffs_) {
        magUInf_ = dict.get<scalar>("magUInf");
        lRef_ = dict.get<scalar>("lRef");
        Aref_ = dict.get<scalar>("Aref");
        if (magUInf_ <= 0 || lRef_ <= 0 || Aref_ <= 0) {
            throw std::runtime_error("function object " + name_ + ": magUInf, lRef and Aref must be positive");
        }
        // Axes: roll = drag, yaw = lift, pitch = side = lift x drag.
        dragDir_ = normalised(dict.get<Vec3>("dragDir"), name_ + "/dragDir");
        liftDir_ = normalised(dict.get<Vec3>("liftDir"), name_ + "/liftDir");
        // OpenFOAM v1912 reads pitchAxis but uses liftDir x dragDir.
        dict.findEntry("pitchAxis");
        sideDir_ = cross(liftDir_, dragDir_);
    }

    setFaces();

    if (of13_) {
        // OpenFOAM 13 forcesBase::read.
        host.log() << type() << " " << name_ << ":\n"
                   << (porosity_ ? "    Including porosity effects\n" : "    Not including porosity effects\n");
        return;
    }
    host.log() << type() << " " << name_ << ":\n";
    if (direct_) {
        if (dict.found("fD")) host.log() << "    fD: " << fDName_ << "\n";
    } else {
        host.log() << "    rho: " << rhoName_ << "\n";
        if ((!rhoField_ && !mixture_) || rhoName_ == "rhoInf")
            host.log() << "    Freestream density (rhoInf) set to " << host.num(rhoInf_) << "\n";
        if (pRef_ != 0) host.log() << "    Reference pressure (pRef) set to " << host.num(pRef_) << "\n";
    }
    host.log() << (porosity_ ? "    Including porosity effects\n" : "    Not including porosity effects\n");
    if (dict.found("binData")) {
        host.log() << "    Activated data bins\n";
        if (nBin_ > 1) {
            host.log() << "    Employing " << nBin_ << " bins\n";
            if (binMinSet_) host.log() << "    - min         : " << host.num(binMin_) << "\n";
            if (binMaxSet_) host.log() << "    - max         : " << host.num(binMax_) << "\n";
            host.log() << "    - cumuluative : " << (binCumulative_ ? 1 : 0) << "\n";
            host.log() << "    - direction   : " << vec(host, binDir_) << "\n";
        }
    }
    if (writeFields_) host.log() << "    Fields will be written\n";
    host.log() << "\n";
}

void Forces::setFaces() {
    std::vector<label> faces;
    const auto& pl = host_.context().patches();
    for (label i : patches_) {
        for (label k = 0; k < pl[i].size; ++k) faces.push_back(pl[i].start + k);
    }
    faces_.assign(faces);
    sums_.resize(12);
    work_.resize(12 * faces_.size());
    if (rhoField_ || mixture_) muEffB_.resize(host_.context().nBoundaryFaces());
}

void Forces::releaseMesh() {
    faces_ = Array<label>();
    sums_ = Array<scalar>();
    work_ = Array<scalar>();
    muEffB_ = Array<scalar>();
}

void Forces::attachMesh() {
    setFaces();
    createFields();
}

// writeFields: <name>:force and <name>:moment are registered like OpenFOAM's
// forces::createFields, so later function objects (probes, patchProbes,
// surfaces) can sample them. Made again after a topology change.
void Forces::createFields() {
    if (!writeFields_) return;
    forceField_ = std::make_unique<fv::volVectorField>(host_.context(), name_ + ":force", Vec3{}, "calculated");
    momentField_ = std::make_unique<fv::volVectorField>(host_.context(), name_ + ":moment", Vec3{}, "calculated");
    forceDims_ = solvers::dimensions(1, 1, -2);
    momentDims_ = solvers::dimensions(1, 2, -2);
    publish(*forceField_, &forceDims_);
    publish(*momentField_, &momentDims_);
}

void Forces::calculate() {
    if (direct_) {
        const fv::volVectorField* fD = vectorField(fDName_);
        if (!fD) throw std::runtime_error("function object " + name_ + ": no force density field " + fDName_);
        std::vector<scalar> s(12, scalar(0));
        if (faces_.size() > 0) {
            integrateForceDensity(host_.context().view(), faces_, fD->boundary().data(), CofR_, work_.data(),
                                  sums_.data());
            s = sums_.toHost();
        }
        parallel::sum(s.data(), 12);
        forceP_ = {s[0], s[1], s[2]};
        forceV_ = {s[3], s[4], s[5]};
        momentP_ = {s[6], s[7], s[8]};
        momentV_ = {s[9], s[10], s[11]};
        distribute();
        return;
    }
    const fv::volVectorField& U = host_.U();
    if (UName_ != U.name()) throw std::runtime_error("function object " + name_ + ": no velocity field " + UName_);
    const fv::volScalarField* p = host_.findScalarField(pName_);
    if (!p) throw std::runtime_error("function object " + name_ + ": no pressure field " + pName_);
    const fv::volScalarField& nuEff = host_.turbulence().nuEff();
    const auto gradU = fv::fvc::grad(U, host_.schemes().grad("grad(" + U.name() + ")"));
    // Incompressible: rho = rhoInf scales the kinematic p and nuEff.
    // Compressible: rho = 1 with p in Pa and rho*nuEff = rho (nut + mu/rho).
    const scalar* visc = nuEff.boundary().data();
    scalar rho = rhoInf_;
    if (rhoField_) {
        dynamicEffectiveViscosity(*host_.rho(), *host_.mu(), host_.findScalarField("nut"), muEffB_.data());
        visc = muEffB_.data();
        rho = 1;
    } else if (mixture_) {
        if (rhoName_ == "rhoInf") {
            uniformDensityTimesViscosity(rhoInf_, nuEff, muEffB_.data());
        } else {
            densityTimesViscosity(*host_.mixtureForceDensity(), nuEff, muEffB_.data());
        }
        visc = muEffB_.data();
        rho = 1;
    }
    std::vector<scalar> s(12, scalar(0));
    if (faces_.size() > 0) {
        integrateForces(host_.context().view(), faces_, p->boundary().data(), visc, gradU.boundary().data(), rho, pRef_,
                        CofR_, work_.data(), sums_.data());
        s = sums_.toHost();
    }
    parallel::sum(s.data(), 12);  // whole patches in decomposed runs
    forceP_ = {s[0], s[1], s[2]};
    forceV_ = {s[3], s[4], s[5]};
    momentP_ = {s[6], s[7], s[8]};
    momentV_ = {s[9], s[10], s[11]};
    distribute();
    if (porosity_) addPorosity();
}

// Bins and fields of the patch contributions (v1912 applyBins and
// addToFields): with one bin and no fields the device totals are used;
// otherwise the per-face contributions are copied back and added face by
// face in patch order.
void Forces::distribute() {
    std::vector<Vec3> zero(static_cast<std::size_t>(nBin_), Vec3{});
    for (int k = 0; k < 3; ++k) {
        force_[k] = zero;
        moment_[k] = zero;
    }
    const auto& geo = host_.context().mesh().hostGeometry();
    if (writeFields_) {
        fieldForceCells_.assign(geo.cellCentres.size(), Vec3{});
        fieldMomentCells_.assign(geo.cellCentres.size(), Vec3{});
        fieldForceFaces_.assign(static_cast<std::size_t>(host_.context().nBoundaryFaces()), Vec3{});
        fieldMomentFaces_ = fieldForceFaces_;
    }
    if (porosity_ && !binsReady_) {
        // The bin extents include the porous cells (v1912 initialiseBins).
        std::vector<Vec3> centres;
        for (const fv::FvOption* m : host_.porosityModels()) {
            std::vector<label> cells;
            if (!m->porosityZoneCells(cells)) continue;
            for (label c : cells) centres.push_back(geo.cellCentres[static_cast<std::size_t>(c)]);
        }
        initialiseBins(centres);
    } else if (!binsReady_) {
        initialiseBins({});
    }
    if (nBin_ == 1 && !writeFields_) {
        force_[0][0] = forceP_;
        force_[1][0] = forceV_;
        moment_[0][0] = momentP_;
        moment_[1][0] = momentV_;
        return;
    }
    const std::size_t n = static_cast<std::size_t>(faces_.size());
    std::vector<scalar> w = n ? work_.toHost() : std::vector<scalar>{};
    const std::vector<label> faces = n ? faces_.toHost() : std::vector<label>{};
    const label nInt = host_.context().nInternalFaces();
    auto at = [&](int k, std::size_t i) {
        return Vec3{w[static_cast<std::size_t>(3 * k) * n + i], w[static_cast<std::size_t>(3 * k + 1) * n + i],
                    w[static_cast<std::size_t>(3 * k + 2) * n + i]};
    };
    for (std::size_t i = 0; i < n; ++i) {
        const auto f = static_cast<std::size_t>(faces[i]);
        const Vec3 fN = at(0, i), fT = at(1, i);
        if (writeFields_) {
            const std::size_t b = f - static_cast<std::size_t>(nInt);
            fieldForceFaces_[b] += fN + fT;  // + the porous part, zero on faces
            fieldMomentFaces_[b] = cross(geo.faceCentres[f] - CofR_, fieldForceFaces_[b]);
        }
        if (nBin_ > 1) {
            const auto b = static_cast<std::size_t>(bin(geo.faceCentres[f]));
            force_[0][b] += fN;
            force_[1][b] += fT;
            moment_[0][b] += at(2, i);
            moment_[1][b] += at(3, i);
        }
    }
    if (nBin_ == 1) {
        force_[0][0] = forceP_;
        force_[1][0] = forceV_;
        moment_[0][0] = momentP_;
        moment_[1][0] = momentV_;
    } else if (parallel::nRanks() > 1) {
        for (int k = 0; k < 2; ++k) {
            parallel::sum(&force_[k][0].x, static_cast<int>(3 * nBin_));
            parallel::sum(&moment_[k][0].x, static_cast<int>(3 * nBin_));
        }
    }
}

void Forces::initialiseBins(const std::vector<Vec3>& porousCentres) {
    binsReady_ = true;
    if (nBin_ <= 1) return;
    const auto& geo = host_.context().mesh().hostGeometry();
    const std::vector<label> faces = faces_.size() ? faces_.toHost() : std::vector<label>{};
    scalar gMin = std::numeric_limits<scalar>::max(), gMax = -std::numeric_limits<scalar>::max();
    for (label f : faces) {
        const scalar d = dot(geo.faceCentres[static_cast<std::size_t>(f)], binDir_);
        gMin = std::min(gMin, d);
        gMax = std::max(gMax, d);
    }
    for (const Vec3& c : porousCentres) {
        const scalar d = dot(c, binDir_);
        gMin = std::min(gMin, d);
        gMax = std::max(gMax, d);
    }
    gMin = parallel::min(gMin);
    gMax = parallel::max(gMax);
    // Slightly beyond the last face, as v1912.
    gMax = scalar(1.0001) * (gMax - gMin) + gMin;
    if (!binMinSet_) binMin_ = gMin;
    if (!binMaxSet_) binMax_ = gMax;
    binDx_ = (binMax_ - binMin_) / static_cast<scalar>(nBin_);
}

label Forces::bin(const Vec3& d) const {
    const scalar dd = dot(d, binDir_) - binMin_;
    const scalar b = std::max(std::floor(dd / binDx_), scalar(0));
    return std::min(static_cast<label>(b), nBin_ - 1);
}

// v1912 forces' porosity: each porosity model's force on the fluid in its
// cells, with rho and mu as forces::rho() and forces::mu() give them.
void Forces::addPorosity() {
    const std::vector<const fv::FvOption*> models = host_.porosityModels();
    const auto& geo = host_.context().mesh().hostGeometry();
    const std::size_t nCells = geo.cellCentres.size();
    const std::vector<Vec3> U = host_.U().internalToHost();
    std::vector<scalar> rho, mu;
    if (rhoField_) {
        rho = host_.rho()->internalToHost();
        mu = host_.mu()->internalToHost();
    } else {
        rho.assign(nCells, rhoInf_);
        if (host_.nuIsField()) {
            const fv::volScalarField* nu = host_.findScalarField("nu");
            if (!nu) throw std::runtime_error("function object " + name_ + ": no laminar viscosity field nu");
            mu = nu->internalToHost();
            for (std::size_t c = 0; c < nCells; ++c) mu[c] = rho[c] * mu[c];
        } else {
            mu.assign(nCells, rhoInf_ * host_.nu());
        }
    }
    bool any = false;
    for (const fv::FvOption* m : models) {
        std::vector<label> cells;
        std::vector<Vec3> f;
        if (!m->porosityForce(U, rho, mu, geo.cellVolumes, cells, f)) continue;
        any = true;
        Vec3 fSum{}, mSum{};
        for (std::size_t i = 0; i < cells.size(); ++i) {
            const auto c = static_cast<std::size_t>(cells[i]);
            const Vec3 Md = geo.cellCentres[c] - CofR_;
            if (writeFields_) {
                fieldForceCells_[c] += f[i];
                fieldMomentCells_[c] = cross(Md, fieldForceCells_[c]);
            }
            if (nBin_ == 1) {
                fSum += f[i];
                mSum += cross(Md, f[i]);
            } else {
                const auto b = static_cast<std::size_t>(bin(geo.cellCentres[c]));
                force_[2][b] += f[i];
                moment_[2][b] += cross(Md, f[i]);
            }
        }
        if (nBin_ == 1) {
            force_[2][0] += fSum;
            moment_[2][0] += mSum;
        }
    }
    if (!any && !warnedNoPorosity_) {
        host_.log() << "--> FOAM Warning : Porosity effects requested, but no porosity models found in the database\n";
        warnedNoPorosity_ = true;
    }
    if (parallel::nRanks() > 1) {
        parallel::sum(&force_[2][0].x, static_cast<int>(3 * nBin_));
        parallel::sum(&moment_[2][0].x, static_cast<int>(3 * nBin_));
    }
}

// OpenFOAM v1912 writes the force and coefficient tables (and the log
// summary) every time the function object executes; the write control only
// affects field output, which these function objects do not have.
void Forces::execute() {
    if (of13_) return;  // OpenFOAM 13: all in write()
    calculate();
    if (forceField_ && !fieldForceCells_.empty()) {
        forceField_->setInternal(fieldForceCells_);
        forceField_->boundary().assign(fieldForceFaces_);
        momentField_->setInternal(fieldMomentCells_);
        momentField_->boundary().assign(fieldMomentFaces_);
    }
    if (coeffs_) {
        writeCoefficients();
    } else {
        writeForces();
    }
}

namespace {

Vec3 sumOf(const std::vector<Vec3>& v) {
    Vec3 s{};
    for (const Vec3& x : v) s += x;
    return s;
}

}  // namespace

void Forces::writeForces() {
    std::ostream& log = host_.log();
    // v1912 sums the bins of each part, then adds the parts.
    const Vec3 fp = sumOf(force_[0]), fv = sumOf(force_[1]), fo = sumOf(force_[2]);
    const Vec3 mp = sumOf(moment_[0]), mv = sumOf(moment_[1]), mo = sumOf(moment_[2]);
    const Vec3 F = fp + fv + fo, M = mp + mv + mo;
    // v1912 results (runTimeControl average conditions read them).
    const auto put = [&](const char* n, const Vec3& v) {
        namedResults_[n] = {static_cast<double>(v.x), static_cast<double>(v.y), static_cast<double>(v.z)};
    };
    put("normalForce", fp);
    put("tangentialForce", fv);
    put("porousForce", fo);
    put("normalMoment", mp);
    put("tangentialMoment", mv);
    put("porousMoment", mo);
    if (log_) {
        log << "forces " << name_ << " write:\n"
            << "    Sum of forces\n"
            << "        Total    : " << vec(host_, F) << "\n"
            << "        Pressure : " << vec(host_, fp) << "\n"
            << "        Viscous  : " << vec(host_, fv) << "\n";
        if (porosity_) log << "        Porous   : " << vec(host_, fo) << "\n";
        log << "    Sum of moments\n"
            << "        Total    : " << vec(host_, M) << "\n"
            << "        Pressure : " << vec(host_, mp) << "\n"
            << "        Viscous  : " << vec(host_, mv) << "\n";
        if (porosity_) log << "        Porous   : " << vec(host_, mo) << "\n";
        log << "\n\n";
    }
    const char* names[2] = {"force", "moment"};
    const Vec3 vals[2][4] = {{F, fp, fv, fo}, {M, mp, mv, mo}};
    for (int k = 0; k < 2; ++k) {
        DatFile& f = file(names[k]);
        if (!headerWritten_[k]) {
            f.header(k == 0 ? "Force" : "Moment");
            f.headerValue("CofR", f.fmt(CofR_));
            f.os() << "#\n";
            f.os()
                << "# " << std::string("Time") + std::string(static_cast<std::size_t>(f.width() - 6), ' ')
                << "\t(total_x total_y total_z)\t(pressure_x pressure_y pressure_z)\t(viscous_x viscous_y viscous_z)";
            if (porosity_) f.os() << "\t(porous_x porous_y porous_z)";
            f.os() << "\n";
            headerWritten_[k] = true;
        }
        f.time(host_.timeName());
        f << vals[k][0] << vals[k][1] << vals[k][2];
        if (porosity_) f << vals[k][3];
        f.endRow();
    }
    writeBins();
}

// The bin table header of v1912 (forces' and forceCoeffs' bin files).
namespace {

void binHeader(DatFile& f, const std::string& title, label nBin, scalar start, const scalar* end, scalar delta,
               const Vec3& dir) {
    f.header(title);
    f.headerValue("bins", std::to_string(nBin));
    f.headerValue("start", f.fmt(start));
    if (end) f.headerValue("end", f.fmt(*end));
    f.headerValue("delta", f.fmt(delta));
    f.headerValue("direction", f.fmt(dir));
    const char* axes[3] = {"x co-ords  :", "y co-ords  :", "z co-ords  :"};
    for (int k = 0; k < 3; ++k) {
        std::string a = axes[k];
        a.resize(static_cast<std::size_t>(std::max(f.width() - 2, static_cast<int>(a.size()))), ' ');
        f.os() << "# " << a;
        for (label i = 0; i < nBin; ++i) {
            const Vec3 p = (start + static_cast<scalar>(i + 1) * delta) * dir;
            f.os() << "\t" << f.fmt(k == 0 ? p.x : k == 1 ? p.y : p.z);
        }
        f.os() << "\n";
    }
    f.os() << "#\n";
}

}  // namespace

void Forces::writeBins() {
    if (nBin_ <= 1) return;
    const char* names[2] = {"forceBin", "momentBin"};
    for (int k = 0; k < 2; ++k) {
        DatFile& f = file(names[k]);
        const std::vector<Vec3>* fm = k == 0 ? force_ : moment_;
        std::vector<Vec3> c[3] = {fm[0], fm[1], fm[2]};
        if (binCumulative_) {
            for (std::size_t i = 1; i < c[0].size(); ++i)
                for (auto& x : c) x[i] += x[i - 1];
        }
        if (!binHeaders_[k]) {
            binHeader(f, k == 0 ? "Force bins" : "Moment bins", nBin_, binMin_, &binMax_, binDx_, binDir_);
            std::vector<std::string> cols;
            for (label j = 0; j < nBin_; ++j) {
                const std::string jn = std::to_string(j) + ":";
                cols.push_back(jn + "(total_x total_y total_z)");
                cols.push_back(jn + "(pressure_x pressure_y pressure_z)");
                cols.push_back(jn + "(viscous_x viscous_y viscous_z)");
                if (porosity_) cols.push_back(jn + "(porous_x porous_y porous_z)");
            }
            f.columnsUnpadded(cols);
            binHeaders_[k] = true;
        }
        f.time(host_.timeName());
        for (label i = 0; i < nBin_; ++i) {
            const auto b = static_cast<std::size_t>(i);
            f << c[0][b] + c[1][b] + c[2][b] << c[0][b] << c[1][b];
            if (porosity_) f << c[2][b];
        }
        f.endRow();
    }
}

void Forces::writeCoefficients() {
    const scalar pDyn = scalar(0.5) * rhoInf_ * magUInf_ * magUInf_;
    // As v1912 in double precision (SMALL = 1e-15 avoids a division by zero
    // in 2-D cases; a single-precision build keeps that value, a no-op there).
    const scalar small = static_cast<scalar>(1e-15);
    const scalar mScale = scalar(1) / (Aref_ * pDyn * lRef_ + small);
    const scalar fScale = scalar(1) / (Aref_ * pDyn + small);
    const Vec3 axes[3] = {dragDir_, sideDir_, liftDir_};
    // coeff[q][part][bin], q = Cd, Cs, Cl, CmRoll, CmPitch, CmYaw; part =
    // pressure, viscous, porous.
    std::vector<scalar> coeff[6][3];
    scalar tot[6] = {0, 0, 0, 0, 0, 0};
    for (int part = 0; part < 3; ++part) {
        for (int q = 0; q < 6; ++q) coeff[q][part].assign(static_cast<std::size_t>(nBin_), scalar(0));
        for (label b = 0; b < nBin_; ++b) {
            const auto i = static_cast<std::size_t>(b);
            for (int a = 0; a < 3; ++a) {
                coeff[a][part][i] = fScale * dot(force_[part][i], axes[a]);
                coeff[3 + a][part][i] = mScale * dot(moment_[part][i], axes[a]);
            }
        }
        for (int q = 0; q < 6; ++q) {
            scalar s = 0;
            for (scalar x : coeff[q][part]) s += x;
            tot[q] += s;
        }
    }
    const scalar Cd = tot[0], Cs = tot[1], Cl = tot[2];
    const scalar CmRoll = tot[3], CmPitch = tot[4], CmYaw = tot[5];
    const scalar frontRear[6] = {scalar(0.5) * Cd + CmRoll, scalar(0.5) * Cd - CmRoll,  scalar(0.5) * Cs + CmYaw,
                                 scalar(0.5) * Cs - CmYaw,  scalar(0.5) * Cl + CmPitch, scalar(0.5) * Cl - CmPitch};
    static const char* names[6] = {"Cd", "Cs", "Cl", "CmRoll", "CmPitch", "CmYaw"};
    static const char* frNames[6] = {"Cd(f)", "Cd(r)", "Cs(f)", "Cs(r)", "Cl(f)", "Cl(r)"};
    for (int i = 0; i < 6; ++i) {
        namedResults_[names[i]] = {static_cast<double>(tot[i])};
        namedResults_[frNames[i]] = {static_cast<double>(frontRear[i])};
    }

    if (log_) {
        std::ostream& log = host_.log();
        log << "forceCoeffs " << name_ << " execute:\n    Coefficients\n";
        for (int i = 0; i < 6; ++i) {
            scalar part[3];
            for (int k = 0; k < 3; ++k) {
                part[k] = 0;
                for (scalar x : coeff[i][k]) part[k] += x;
            }
            log << "        " << names[i] << "       : " << host_.num(part[0] + part[1] + part[2])
                << "\t(pressure: " << host_.num(part[0]) << "\tviscous: " << host_.num(part[1]);
            if (porosity_) log << "\tporous: " << host_.num(part[2]);
            log << ")\n";
        }
        for (int i = 0; i < 6; ++i) {
            std::string n = frNames[i];
            n.resize(9, ' ');
            log << "        " << n << ": " << host_.num(frontRear[i]) << "\n";
        }
    }

    DatFile& f = file("coefficient");
    if (!headerWritten_[0]) {
        f.header("Force coefficients");
        f.headerValue("dragDir", f.fmt(dragDir_));
        f.headerValue("sideDir", f.fmt(sideDir_));
        f.headerValue("liftDir", f.fmt(liftDir_));
        f.headerValue("rollAxis", f.fmt(dragDir_));
        f.headerValue("pitchAxis", f.fmt(sideDir_));
        f.headerValue("yawAxis", f.fmt(liftDir_));
        f.headerValue("magUInf", f.fmt(magUInf_));
        f.headerValue("lRef", f.fmt(lRef_));
        f.headerValue("Aref", f.fmt(Aref_));
        f.headerValue("CofR", f.fmt(CofR_));
        f.os() << "#\n";
        std::vector<std::string> cols(names, names + 6);
        cols.insert(cols.end(), frNames, frNames + 6);
        f.columns(cols);
        headerWritten_[0] = true;
    }
    f.time(host_.timeName());
    for (scalar x : tot) f << x;
    for (scalar x : frontRear) f << x;
    f.endRow();

    if (nBin_ > 1) {
        static const char* binFiles[6] = {"CdBin", "CsBin", "ClBin", "CmRollBin", "CmPitchBin", "CmYawBin"};
        static const char* binTitles[6] = {"Drag coefficient bins",   "Side coefficient bins",
                                           "Lift coefficient bins",   "Roll moment coefficient bins",
                                           "Moment coefficient bins", "Yaw moment coefficient bins"};
        for (int q = 0; q < 6; ++q) {
            if (binCumulative_) {
                for (auto& part : coeff[q])
                    for (std::size_t i = 1; i < part.size(); ++i) part[i] += part[i - 1];
            }
            DatFile& bf = file(binFiles[q]);
            if (!coeffBinHeaders_[q]) {
                binHeader(bf, binTitles[q], nBin_, binMin_, nullptr, binDx_, binDir_);
                std::vector<std::string> cols;
                for (label j = 0; j < nBin_; ++j) {
                    const std::string jn = std::to_string(j) + ":";
                    cols.push_back(jn + "total");
                    cols.push_back(jn + "pressure");
                    cols.push_back(jn + "viscous");
                    if (porosity_) cols.push_back(jn + "porous");
                }
                bf.columns(cols);
                coeffBinHeaders_[q] = true;
            }
            bf.time(host_.timeName());
            for (std::size_t i = 0; i < static_cast<std::size_t>(nBin_); ++i) {
                bf << coeff[q][0][i] + coeff[q][1][i] + coeff[q][2][i] << coeff[q][0][i] << coeff[q][1][i];
                if (porosity_) bf << coeff[q][2][i];
            }
            bf.endRow();
        }
    }
}

io::FieldData Forces::vectorFieldData(const std::string& name, const std::vector<Vec3>& cells,
                                      const std::vector<Vec3>& faces, const io::DimensionSet& dims) const {
    const PolyMesh& pm = host_.polyMesh();
    const auto& pl = host_.context().patches();
    const label nInt = host_.context().nInternalFaces();
    io::FieldData fd;
    fd.name = name;
    fd.className = "volVectorField";
    fd.nComponents = 3;
    fd.dimensions = dims;
    fd.internalUniform = false;
    for (const Vec3& c : cells) {
        fd.internal.push_back(static_cast<double>(c.x));
        fd.internal.push_back(static_cast<double>(c.y));
        fd.internal.push_back(static_cast<double>(c.z));
    }
    for (std::size_t p = 0; p < pm.patches.size(); ++p) {
        io::PatchFieldData pd;
        pd.name = pm.patches[p].name;
        pd.type = fv::isConstraintPatchType(pm.patches[p].type) ? pm.patches[p].type : "calculated";
        pd.hasValue = !(pd.type == "empty" || pd.type == "symmetryPlane" || pd.type == "symmetry" ||
                        pd.type == "wedge" || pd.type == "cyclic");
        pd.valueUniform = false;
        if (pd.hasValue) {
            for (label f = 0; f < pl[p].size; ++f) {
                const Vec3& v = faces[static_cast<std::size_t>(pl[p].start + f - nInt)];
                pd.value.push_back(static_cast<double>(v.x));
                pd.value.push_back(static_cast<double>(v.y));
                pd.value.push_back(static_cast<double>(v.z));
            }
        }
        fd.patches.push_back(std::move(pd));
    }
    return fd;
}

// writeFields: forces writes <name>:force and <name>:moment, forceCoeffs
// (whose write replaces forces') <name>:forceCoeff and <name>:momentCoeff,
// the force and moment over Aref pDyn and Aref lRef pDyn.
Vec3 Forces::currentCofR() const {
    if (!rigidBody_) return CofR_;
    const solvers::BodyMotion* b = host_.bodyMotion();
    Vec3 o{};
    if (!b || !b->bodyOrigin(body_, o)) {
        throw std::runtime_error("function object " + name_ + " (rigidBodyForces): body " + body_ +
                                 " is not a body of the mesh's rigidBodyMotion");
    }
    return o;
}

// OpenFOAM 13 forcesBase::writeForces: the log's sums (porous always), and
// one row per write, time [CofR] ((pressure viscous) (pressure viscous)).
void Forces::writeForces13() {
    std::ostream& log = host_.log();
    const Vec3 fp = sumOf(force_[0]), fv = sumOf(force_[1]), fo = sumOf(force_[2]);
    const Vec3 mp = sumOf(moment_[0]), mv = sumOf(moment_[1]), mo = sumOf(moment_[2]);
    if (log_) {
        log << type() << " " << name_ << " write:\n"
            << "    sum of forces:\n"
            << "        pressure : " << vec(host_, fp) << "\n"
            << "        viscous  : " << vec(host_, fv) << "\n"
            << "        porous   : " << vec(host_, fo) << "\n"
            << "    sum of moments:\n"
            << "        pressure : " << vec(host_, mp) << "\n"
            << "        viscous  : " << vec(host_, mv) << "\n"
            << "        porous   : " << vec(host_, mo) << "\n\n";
    }
    DatFile& f = file(type());
    if (!headerWritten_[0]) {
        f.header("Forces");
        if (!rigidBody_) f.headerValue("CofR", f.fmt(CofR_));
        std::string t = "Time";
        t.resize(static_cast<std::size_t>(std::max(f.width() - 2, 4)), ' ');
        const char* parts = porosity_ ? "(pressure viscous porous)" : "(pressure viscous)";
        f.os() << "# " << t << (rigidBody_ ? "CofR\t" : "") << "forces" << parts << "\tmoments" << parts << "\n";
        headerWritten_[0] = true;
    }
    std::string tn = host_.timeName();
    tn.resize(std::max<std::size_t>(tn.size(), static_cast<std::size_t>(f.width())), ' ');
    f.os() << tn;
    if (rigidBody_) f.os() << f.fmt(CofR_);
    f.os() << "\t((" << f.fmt(fp).substr(1, f.fmt(fp).size() - 2) << ") (" << f.fmt(fv).substr(1, f.fmt(fv).size() - 2);
    if (porosity_) f.os() << ") (" << f.fmt(fo).substr(1, f.fmt(fo).size() - 2);
    f.os() << ")) ((" << f.fmt(mp).substr(1, f.fmt(mp).size() - 2) << ") ("
           << f.fmt(mv).substr(1, f.fmt(mv).size() - 2);
    if (porosity_) f.os() << ") (" << f.fmt(mo).substr(1, f.fmt(mo).size() - 2);
    f.os() << "))\n";
    f.os().flush();
}

void Forces::write() {
    if (of13_) {
        CofR_ = currentCofR();
        calculate();
        writeForces13();
    }
    if (!writeFields_ || fieldForceCells_.empty()) return;
    if (!coeffs_) {
        writeField(
            vectorFieldData(name_ + ":force", fieldForceCells_, fieldForceFaces_, solvers::dimensions(1, 1, -2)));
        writeField(
            vectorFieldData(name_ + ":moment", fieldMomentCells_, fieldMomentFaces_, solvers::dimensions(1, 2, -2)));
        return;
    }
    const scalar pDyn = scalar(0.5) * rhoInf_ * magUInf_ * magUInf_;
    const scalar f0 = Aref_ * pDyn, m0 = Aref_ * lRef_ * pDyn;
    auto scaled = [](std::vector<Vec3> v, scalar d) {
        for (Vec3& x : v) x = x / d;
        return v;
    };
    writeField(vectorFieldData(name_ + ":forceCoeff", scaled(fieldForceCells_, f0), scaled(fieldForceFaces_, f0),
                               solvers::dimensions(0, 0, 0)));
    writeField(vectorFieldData(name_ + ":momentCoeff", scaled(fieldMomentCells_, m0), scaled(fieldMomentFaces_, m0),
                               solvers::dimensions(0, 0, 0)));
}

// ------------------------------------------------------ sixDoFRigidBodyState
namespace {
// quaternion(R) then eulerAngles(XYZ), as OpenFOAM's quaternion class
// (R row-major: R[3*i + j]).
std::array<double, 3> eulerAnglesXYZ(const std::array<double, 9>& R) {
    const double xx = R[0], xy = R[1], xz = R[2], yx = R[3], yy = R[4], yz = R[5], zx = R[6], zy = R[7], zz = R[8];
    double w, x, y, z;
    const double trace = xx + yy + zz;
    if (trace > 0) {
        const double s = 0.5 / std::sqrt(trace + 1.0);
        w = 0.25 / s;
        x = (zy - yz) * s;
        y = (xz - zx) * s;
        z = (yx - xy) * s;
    } else if (xx > yy && xx > zz) {
        const double s = 2.0 * std::sqrt(1.0 + xx - yy - zz);
        w = (zy - yz) / s;
        x = 0.25 * s;
        y = (xy + yx) / s;
        z = (xz + zx) / s;
    } else if (yy > zz) {
        const double s = 2.0 * std::sqrt(1.0 + yy - xx - zz);
        w = (xz - zx) / s;
        x = (xy + yx) / s;
        y = 0.25 * s;
        z = (yz + zy) / s;
    } else {
        const double s = 2.0 * std::sqrt(1.0 + zz - xx - yy);
        w = (yx - xy) / s;
        x = (xz + zx) / s;
        y = (yz + zy) / s;
        z = 0.25 * s;
    }
    const double w2 = w * w, x2 = x * x, y2 = y * y, z2 = z * z;
    return {std::atan2(2 * (w * x - y * z), w2 - x2 - y2 + z2), std::asin(2 * (x * z + w * y)),
                     std::atan2(2 * (w * z - x * y), w2 + x2 - y2 - z2)};
}
}  // namespace

SixDoFRigidBodyState::SixDoFRigidBodyState(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string f = dict.getOrDefault<std::string>("angleFormat", "radians");
    if (f != "radians" && f != "degrees") {
        throw std::runtime_error(dict.path() + "/angleFormat: " + f + " (radians or degrees)");
    }
    degrees_ = f == "degrees";
    file_ = &file("sixDoFRigidBodyState");  // OpenFOAM names the file by the type
    header();
}

void SixDoFRigidBodyState::header() {
    file_->header("Motion State");
    file_->headerValue("Angle Units", degrees_ ? "degrees" : "radians");
    file_->columnsUnpadded({"centreOfRotation", "centreOfMass", "rotation", "velocity", "omega"});
}

void SixDoFRigidBodyState::write() {
    const solvers::BodyMotion* b = host_.bodyMotion();
    solvers::BodyMotion::SixDoFState st;
    if (!b || !b->sixDoFState(st)) {
        throw std::runtime_error("function object " + name_ +
                                 " (sixDoFRigidBodyState): the mesh motion is not sixDoFRigidBodyMotion");
    }
    const std::array<double, 3> e = eulerAnglesXYZ(st.orientation);
    double ang[3] = {e[0], e[1], e[2]};
    double om[3] = {st.omega[0], st.omega[1], st.omega[2]};
    if (degrees_) {
        const double pi = 3.14159265358979323846;
        for (int i = 0; i < 3; ++i) {
            ang[i] = ang[i] * 180.0 / pi;
            om[i] = om[i] * 180.0 / pi;
        }
    }
    const auto v3 = [](const std::array<double, 3>& a) { return Vec3{scalar(a[0]), scalar(a[1]), scalar(a[2])}; };
    DatFile& f = *file_;
    f.time(host_.timeName());
    f << v3(st.centreOfRotation) << v3(st.centreOfMass) << Vec3{scalar(ang[0]), scalar(ang[1]), scalar(ang[2])}
      << v3(st.velocity) << Vec3{scalar(om[0]), scalar(om[1]), scalar(om[2])};
    f.endRow();
}

// ----------------------------------------------------------- rigidBodyState
// OpenFOAM 13's rigidBodyState: one file per moving body of the
// rigidBodyMotion mover, postProcessing/<name>/<startTime>/<body>.dat, with
// the body frame's origin, its orientation as XYZ Euler angles of
// X0(body).E(), and the velocity and angular velocity of the origin, the
// angles and angular velocity in angleUnits / angularVelocityUnits
// ([rad] and [rad/s] by default; [deg] and [deg/s] too).
namespace {
// unitConversion of the dictionary entry: the factor from radians and the
// form OpenFOAM writes it in.
std::pair<double, std::string> angleUnits(const io::Dictionary& dict, const std::string& key, bool perSecond) {
    std::string u = perSecond ? "rad/s" : "rad";
    const io::Entry* e = dict.findEntry(key);
    if (e) {
        u.clear();
        for (const auto& t : e->stream()) {
            const std::string w = t.toString();
            if (w != "[" && w != "]") u += w;
        }
        u.erase(std::remove(u.begin(), u.end(), ' '), u.end());
        if (!u.empty() && u.front() == '[') u.erase(0, 1);
        if (!u.empty() && u.back() == ']') u.pop_back();
    }
    const double pi = 3.14159265358979323846;
    const std::string base = perSecond ? (u.size() > 2 && u.compare(u.size() - 2, 2, "/s") == 0 ? u.substr(0, u.size() - 2) : "")
                                       : u;
    if ((perSecond && base.empty()) || (base != "rad" && base != "deg")) {
        throw std::runtime_error(dict.path() + "/" + key + ": [" + u + "] (" +
                                 (perSecond ? "[rad/s] or [deg/s]" : "[rad] or [deg]") + " supported)");
    }
    // OpenFOAM writes a unit read from the dictionary token by token
    // ("[deg / s]") and its default as constructed ("[rad/s]").
    return {base == "deg" ? 180.0 / pi : 1.0, "[" + base + (perSecond ? (e ? " / s" : "/s") : "") + "]"};
}
}  // namespace

RigidBodyState::RigidBodyState(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    if (!io::foundationDialect()) {
        io::refuse("functionObjects", "functions/" + name_ + ": rigidBodyState outside OpenFOAM Foundation cases");
    }
    std::tie(angleFactor_, angleName_) = angleUnits(dict, "angleUnits", false);
    std::tie(omegaFactor_, omegaName_) = angleUnits(dict, "angularVelocityUnits", true);
}

void RigidBodyState::write() {
    const solvers::BodyMotion* b = host_.bodyMotion();
    std::vector<solvers::BodyMotion::BodyState> bodies;
    if (!b || !b->bodyStates(bodies)) {
        throw std::runtime_error("function object " + name_ + " (rigidBodyState): the mesh motion is not rigidBodyMotion");
    }
    const auto v3 = [](const std::array<double, 3>& a, double s) {
        return Vec3{scalar(a[0] * s), scalar(a[1] * s), scalar(a[2] * s)};
    };
    for (const auto& st : bodies) {
        DatFile& f = file(st.name);
        if (headerDone_.insert(st.name).second) {
            f.header("Motion State");
            f.headerValue("Angle Units", angleName_);
            f.headerValue("Angular Velocity Units", omegaName_);
            f.columnsUnpadded({"Centre of rotation", "Orientation", "Linear velocity", "Angular velocity"});
        }
        f.time(host_.timeName());
        f << v3(st.origin, 1) << v3(eulerAnglesXYZ(st.E), angleFactor_) << v3(st.velocity, 1)
          << v3(st.omega, omegaFactor_);
        f.endRow();
    }
}

}  // namespace vela::functionObjects
