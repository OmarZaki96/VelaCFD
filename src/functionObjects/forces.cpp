// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// forces and forceCoeffs: pressure and viscous forces and moments on a set
// of patches, integrated on the device in one reduction.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <tuple>
#include <vector>

#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/body_motion.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/solvers/laplacian_motion.hpp"

namespace vela::functionObjects {

namespace {

Vec3 sumOf(const std::vector<Vec3>& v) {
    Vec3 s{};
    for (const Vec3& x : v) s += x;
    return s;
}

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

Forces::Forces(Host& host, std::string name, const io::Dictionary& dict, bool coeffs, bool rigidBody,
               const std::string& logType)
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
    v2412_ = io::v2412Dialect();
    // v2412 names its fields with functionObject::scopedName, which adds
    // "<name>:" only with useNamePrefix (default false); v1912 always does.
    fieldPrefix_ = name_ + ":";
    if (v2412_ && !dict.getOrDefault<bool>("useNamePrefix", false)) fieldPrefix_.clear();
    if (logType == "propellerInfo") {
        // propellerInfo sets its own (cylindrical) system about `origin`:
        // moments are taken about it, forces stay global.
        CofR_ = dict.get<Vec3>("origin");
    } else if (v2412_) {
        readCoordinateSystem2412(dict);
    } else if (rigidBody_) {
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
    if (v2412_ && dict.found("binData")) {
        io::notices().ignored(dict, "binData", "OpenFOAM v2412 forces have no bins (see binField)");
    } else if (const io::Dictionary* bd = dict.findDict("binData")) {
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
        // OpenFOAM v1912 reads pitchAxis but uses liftDir x dragDir;
        // OpenFOAM 13/14 use the entry (required).
        if (io::foundationDialect()) {
            pitchAxis13_ = normalised(dict.get<Vec3>("pitchAxis"), name_ + "/pitchAxis");
        } else {
            dict.findEntry("pitchAxis");
        }
        sideDir_ = cross(liftDir_, dragDir_);
        if (v2412_) {
            // The coordinate system's axes: e1 drag, e2 side, e3 lift.
            dragDir_ = axes_[0];
            sideDir_ = axes_[1];
            liftDir_ = axes_[2];
            static const char* sorted[12] = {"Cd",      "Cd(f)",  "Cd(r)", "Cl", "Cl(f)", "Cl(r)",
                                             "CmPitch", "CmRoll", "CmYaw", "Cs", "Cs(f)", "Cs(r)"};
            if (!dict.found("coefficients")) {
                for (bool& a : coeffActive_) a = true;
            } else {
                for (const std::string& c : dict.get<std::vector<std::string>>("coefficients")) {
                    const auto it =
                        std::find_if(std::begin(sorted), std::end(sorted), [&](const char* n) { return c == n; });
                    if (it == std::end(sorted)) {
                        throw std::runtime_error(dict.path() + "/coefficients: unknown coefficient type " + c);
                    }
                    coeffActive_[it - std::begin(sorted)] = true;
                }
            }
        }
    }

    setFaces();

    if (of13_) {
        // OpenFOAM 13 forcesBase::read.
        host.log() << type() << " " << name_ << ":\n"
                   << (porosity_ ? "    Including porosity effects\n" : "    Not including porosity effects\n");
        return;
    }
    host.log() << (logType.empty() ? type() : logType) << " " << name_ << ":\n";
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
    if (v2412_ && coeffs_) {
        host.log() << "    magUInf: " << host.num(magUInf_) << "\n    lRef   : " << host.num(lRef_)
                   << "\n    Aref   : " << host.num(Aref_) << "\n    rhoInf : " << host.num(rhoInf_) << "\n";
        static const char* desc[12] = {"Drag force",       "Drag force front", "Drag force rear",  "Lift force",
                                       "Lift force front", "Lift force rear",  "Pitch moment",     "Roll moment",
                                       "Yaw moment",       "Side force",       "Side force front", "Side force rear"};
        static const char* names[12] = {"Cd",      "Cd(f)",  "Cd(r)", "Cl", "Cl(f)", "Cl(r)",
                                        "CmPitch", "CmRoll", "CmYaw", "Cs", "Cs(f)", "Cs(r)"};
        host.log() << (dict.found("coefficients") ? "    Selecting coefficients:\n"
                                                  : "    Selecting all coefficients\n");
        // v2412 lists the selection in the order given (all: sorted).
        if (dict.found("coefficients")) {
            for (const std::string& c : dict.get<std::vector<std::string>>("coefficients"))
                for (int i = 0; i < 12; ++i)
                    if (c == names[i]) host.log() << "    - " << desc[i] << ": " << names[i] << "\n";
        } else {
            for (int i = 0; i < 12; ++i) host.log() << "    - " << desc[i] << ": " << names[i] << "\n";
        }
        host.log() << "\n";
    }
    host.log() << "\n";
}

// OpenFOAM v2412 forces::setCoordinateSystem: a coordinateSystem
// dictionary; else CofR with the axes e3 = liftDir and e1 = dragDir
// (forceCoeffs) or z and x (forces); else a cartesian system read from the
// function object's own entries. The axes are coordinateRotations::axes:
// the first given axis normalised, the second less its part along the
// first, normalised, the third their cross product in order.
void Forces::readCoordinateSystem2412(const io::Dictionary& dict) {
    const auto axesRotation = [&](const Vec3& a1, const Vec3& a2, int order, const std::string& where) {
        const scalar m1 = mag(a1);
        if (m1 < scalar(1e-150)) throw std::runtime_error(where + ": dominant coordinate axis cannot have zero length");
        const Vec3 ax1 = a1 / m1;
        Vec3 ax2 = a2;
        ax2 -= dot(ax2, ax1) * ax1;
        const scalar m2 = mag(ax2);
        if (m2 < scalar(1e-15)) throw std::runtime_error(where + ": the two axes are co-linear");
        ax2 /= m2;
        const Vec3 ax3 = cross(ax1, ax2);
        if (order == 0) {  // E1_E2
            axes_[0] = ax1;
            axes_[1] = ax2;
            axes_[2] = ax3;
        } else if (order == 1) {  // E2_E3
            axes_[0] = ax3;
            axes_[1] = ax1;
            axes_[2] = ax2;
        } else {  // E3_E1
            axes_[0] = ax2;
            axes_[1] = ax3;
            axes_[2] = ax1;
        }
    };
    const auto readRotation = [&](const io::Dictionary& cs) {
        const io::Dictionary* rd = cs.findDict("rotation");
        if (!rd) rd = cs.findDict("coordinateRotation");
        if (!rd) rd = &cs;
        const std::string type = rd->getOrDefault<std::string>("type", "axes");
        if (type == "none") return;
        if (type != "axes" && type != "axesRotation") {
            io::refuse("coordinateSystem", rd->path() + ": rotation type " + type + " (axes or none are supported)");
        }
        if (rd->found("e1") && rd->found("e2")) {
            axesRotation(rd->get<Vec3>("e1"), rd->get<Vec3>("e2"), 0, rd->path());
        } else if (rd->found("e2") && rd->found("e3")) {
            axesRotation(rd->get<Vec3>("e2"), rd->get<Vec3>("e3"), 1, rd->path());
        } else if (rd->found("e3") && rd->found("e1")) {
            axesRotation(rd->get<Vec3>("e3"), rd->get<Vec3>("e1"), 2, rd->path());
        } else if (rd->found("axis") && rd->found("direction")) {
            axesRotation(rd->get<Vec3>("axis"), rd->get<Vec3>("direction"), 2, rd->path());
        } else if (rd != &cs) {
            throw std::runtime_error(rd->path() + ": two of e1, e2, e3 (or axis and direction) are needed");
        }
    };
    if (const io::Dictionary* cs = dict.findDict("coordinateSystem")) {
        const std::string type = cs->getOrDefault<std::string>("type", "cartesian");
        if (type != "cartesian" && type != "coordinateSystem") {
            io::refuse("coordinateSystem",
                       cs->path() + ": coordinate system type " + type + " (cartesian is supported)");
        }
        CofR_ = cs->found("origin") ? cs->get<Vec3>("origin") : Vec3{};
        readRotation(*cs);
    } else if (dict.found("CofR")) {
        CofR_ = dict.get<Vec3>("CofR");
        const Vec3 e3 = coeffs_ ? dict.get<Vec3>("liftDir") : Vec3{0, 0, 1};
        const Vec3 e1 = coeffs_ ? dict.get<Vec3>("dragDir") : Vec3{1, 0, 0};
        axesRotation(e3, e1, 2, dict.path());
    } else {
        CofR_ = dict.found("origin") ? dict.get<Vec3>("origin") : Vec3{};
        readRotation(dict);
    }
}

// coordinateSystem::localVector of a cartesian system: R^T & v.
Vec3 Forces::local(const Vec3& v) const {
    return Vec3{axes_[0].x * v.x + axes_[0].y * v.y + axes_[0].z * v.z,
                axes_[1].x * v.x + axes_[1].y * v.y + axes_[1].z * v.z,
                axes_[2].x * v.x + axes_[2].y * v.y + axes_[2].z * v.z};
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
    forceField_ = std::make_unique<fv::volVectorField>(host_.context(), fieldPrefix_ + "force", Vec3{}, "calculated");
    momentField_ = std::make_unique<fv::volVectorField>(host_.context(), fieldPrefix_ + "moment", Vec3{}, "calculated");
    forceDims_ = solvers::dimensions(1, 1, -2);
    momentDims_ = solvers::dimensions(1, 2, -2);
    publish(*forceField_, &forceDims_);
    publish(*momentField_, &momentDims_);
    if (coeffs_) {
        // forceCoeffs also registers the coefficient fields (v2412 binField
        // bins forceCoeff).
        forceCoeffField_ =
            std::make_unique<fv::volVectorField>(host_.context(), fieldPrefix_ + "forceCoeff", Vec3{}, "calculated");
        momentCoeffField_ =
            std::make_unique<fv::volVectorField>(host_.context(), fieldPrefix_ + "momentCoeff", Vec3{}, "calculated");
        publish(*forceCoeffField_, &coeffDims_);
        publish(*momentCoeffField_, &coeffDims_);
    }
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
    // The host geometry only where it is read (a moving mesh copies it
    // back from the device after every move).
    if (writeFields_) {
        fieldForceCells_.assign(static_cast<std::size_t>(host_.context().mesh().nCells()), Vec3{});
        fieldMomentCells_.assign(static_cast<std::size_t>(host_.context().mesh().nCells()), Vec3{});
        fieldForceFaces_.assign(static_cast<std::size_t>(host_.context().nBoundaryFaces()), Vec3{});
        fieldMomentFaces_ = fieldForceFaces_;
    }
    if (porosity_ && !binsReady_) {
        // The bin extents include the porous cells (v1912 initialiseBins).
        std::vector<Vec3> centres;
        const auto& geo = host_.context().mesh().hostGeometry();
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
    const auto& geo = host_.context().mesh().hostGeometry();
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
        if (forceCoeffField_) {
            const scalar pDyn = scalar(0.5) * rhoInf_ * magUInf_ * magUInf_;
            const scalar f0 = Aref_ * pDyn, m0 = Aref_ * lRef_ * pDyn;
            auto scaled = [](std::vector<Vec3> v, scalar d) {
                for (Vec3& x : v) x = x / d;
                return v;
            };
            forceCoeffField_->setInternal(scaled(fieldForceCells_, f0));
            forceCoeffField_->boundary().assign(scaled(fieldForceFaces_, f0));
            momentCoeffField_->setInternal(scaled(fieldMomentCells_, m0));
            momentCoeffField_->boundary().assign(scaled(fieldMomentFaces_, m0));
        }
    }
    if (v2412_) {
        logForces2412();
        return;
    }
    if (coeffs_) {
        writeCoefficients();
    } else {
        writeForces();
    }
}

// The coefficients in v2412's sorted order, each (pressure, viscous,
// internal) from the local force and moment sums (forceCoeffs::coeffDesc).
void Forces::coefficients2412(Vec3 out[12]) const {
    const scalar pDyn = scalar(0.5) * rhoInf_ * (magUInf_ * magUInf_);
    const scalar small = static_cast<scalar>(1e-15);
    const scalar fScale = scalar(1) / (Aref_ * pDyn + small);
    const scalar mScale = scalar(1) / (Aref_ * pDyn * lRef_ + small);
    const Vec3 Fp = fScale * local(sumOf(force_[0])), Fv = fScale * local(sumOf(force_[1])),
               Fi = fScale * local(sumOf(force_[2]));
    const Vec3 Mp = mScale * local(sumOf(moment_[0])), Mv = mScale * local(sumOf(moment_[1])),
               Mi = mScale * local(sumOf(moment_[2]));
    const auto cmp = [](const Vec3& v, int c) { return c == 0 ? v.x : c == 1 ? v.y : v.z; };
    const auto f = [&](int c) { return Vec3(cmp(Fp, c), cmp(Fv, c), cmp(Fi, c)); };
    const auto m = [&](int c) { return Vec3(cmp(Mp, c), cmp(Mv, c), cmp(Mi, c)); };
    const scalar h = scalar(0.5);
    out[0] = f(0);              // Cd
    out[1] = h * f(0) + m(0);   // Cd(f)
    out[2] = h * f(0) - m(0);   // Cd(r)
    out[3] = f(2);              // Cl
    out[4] = h * f(2) + m(1);   // Cl(f)
    out[5] = h * f(2) - m(1);   // Cl(r)
    out[6] = m(1);              // CmPitch
    out[7] = m(0);              // CmRoll
    out[8] = m(2);              // CmYaw
    out[9] = f(1);              // Cs
    out[10] = h * f(1) + m(2);  // Cs(f)
    out[11] = h * f(1) - m(2);  // Cs(r)
}

// v2412 execute: the log and the results; the files are written by write().
void Forces::logForces2412() {
    std::ostream& log = host_.log();
    if (coeffs_) {
        static const char* names[12] = {"Cd",      "Cd(f)",  "Cd(r)", "Cl", "Cl(f)", "Cl(r)",
                                        "CmPitch", "CmRoll", "CmYaw", "Cs", "Cs(f)", "Cs(r)"};
        Vec3 c[12];
        coefficients2412(c);
        if (log_) log << "forceCoeffs " << name_ << " write:\n    Coefficient\tTotal\tPressure\tViscous\tInternal\n";
        for (int i = 0; i < 12; ++i) {
            const scalar tot = c[i].x + c[i].y + c[i].z;
            if (log_ && coeffActive_[i]) {
                log << "    " << names[i] << ":\t" << host_.num(tot) << "\t" << host_.num(c[i].x) << "\t"
                    << host_.num(c[i].y) << "\t" << host_.num(c[i].z) << "\n";
            }
            const std::string n = names[i];
            namedResults_[n] = {static_cast<double>(tot)};
            namedResults_[n + "Pressure"] = {static_cast<double>(c[i].x)};
            namedResults_[n + "Viscous"] = {static_cast<double>(c[i].y)};
            namedResults_[n + "Internal"] = {static_cast<double>(c[i].z)};
        }
        if (log_) log << "\n";
        return;
    }
    const Vec3 fp = local(sumOf(force_[0])), fv = local(sumOf(force_[1])), fi = local(sumOf(force_[2]));
    const Vec3 mp = local(sumOf(moment_[0])), mv = local(sumOf(moment_[1])), mi = local(sumOf(moment_[2]));
    const auto put = [&](const char* n, const Vec3& v) {
        namedResults_[n] = {static_cast<double>(v.x), static_cast<double>(v.y), static_cast<double>(v.z)};
    };
    put("pressureForce", fp);
    put("viscousForce", fv);
    put("internalForce", fi);
    put("pressureMoment", mp);
    put("viscousMoment", mv);
    put("internalMoment", mi);
    if (!log_) return;
    log << "forces " << name_ << " write:\n";
    const auto block = [&](const char* what, const Vec3& p, const Vec3& v, const Vec3& i) {
        log << "    Sum of " << what << "\n        Total    : " << vec(host_, p + v + i)
            << "\n        Pressure : " << vec(host_, p) << "\n        Viscous  : " << vec(host_, v) << "\n";
        if (porosity_) log << "        Porous   : " << vec(host_, i) << "\n";
    };
    block("forces", fp, fv, fi);
    block("moments", mp, mv, mi);
}

// v2412 write: force.dat and moment.dat (local components, each value
// written " x y z") or coefficient.dat (the selected coefficients' totals).
void Forces::writeForces2412() {
    if (log_)
        host_.log() << (coeffs_ ? "    writing force and moment coefficient files.\n"
                                : "    writing force and moment files.\n");
    if (coeffs_) {
        static const char* names[12] = {"Cd",      "Cd(f)",  "Cd(r)", "Cl", "Cl(f)", "Cl(r)",
                                        "CmPitch", "CmRoll", "CmYaw", "Cs", "Cs(f)", "Cs(r)"};
        DatFile& f = file("coefficient");
        if (!headerWritten_[0]) {
            f.header("Force and moment coefficients");
            f.headerValue("dragDir", f.fmt(axes_[0]));
            f.headerValue("sideDir", f.fmt(axes_[1]));
            f.headerValue("liftDir", f.fmt(axes_[2]));
            f.headerValue("rollAxis", f.fmt(axes_[0]));
            f.headerValue("pitchAxis", f.fmt(axes_[1]));
            f.headerValue("yawAxis", f.fmt(axes_[2]));
            f.headerValue("magUInf", f.fmt(magUInf_));
            f.headerValue("lRef", f.fmt(lRef_));
            f.headerValue("Aref", f.fmt(Aref_));
            f.headerValue("CofR", f.fmt(CofR_));
            f.os() << "#\n";
            std::vector<std::string> cols;
            for (int i = 0; i < 12; ++i)
                if (coeffActive_[i]) cols.push_back(names[i]);
            f.columns(cols);
            headerWritten_[0] = true;
        }
        Vec3 c[12];
        coefficients2412(c);
        f.time(host_.timeName());
        for (int i = 0; i < 12; ++i)
            if (coeffActive_[i]) f << c[i].x + c[i].y + c[i].z;
        f.endRow();
        if (log_) host_.log() << "\n";
        return;
    }
    const char* names[2] = {"force", "moment"};
    for (int k = 0; k < 2; ++k) {
        const std::vector<Vec3>* fm = k == 0 ? force_ : moment_;
        const Vec3 p = local(sumOf(fm[0])), v = local(sumOf(fm[1])), i = local(sumOf(fm[2]));
        DatFile& f = file(names[k]);
        if (!headerWritten_[k]) {
            f.header(k == 0 ? "Force" : "Moment");
            f.headerValue("CofR", f.fmt(CofR_));
            f.os() << "#\n";
            f.os() << "# " << std::string("Time") + std::string(static_cast<std::size_t>(f.width() - 6), ' ')
                   << "\ttotal_x total_y total_z\tpressure_x pressure_y pressure_z\tviscous_x viscous_y viscous_z";
            if (porosity_) f.os() << "\tporous_x porous_y porous_z";
            f.os() << "\n";
            headerWritten_[k] = true;
        }
        f.time(host_.timeName());
        const auto put = [&](const Vec3& x) { f.os() << ' ' << f.fmt(x.x) << ' ' << f.fmt(x.y) << ' ' << f.fmt(x.z); };
        put(p + v + i);
        put(p);
        put(v);
        if (porosity_) put(i);
        f.endRow();
    }
}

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
    if (io::foundationDialect()) {
        writeForcesFoundation(fp, fv, fo, mp, mv, mo);
        return;
    }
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

// OpenFOAM 13/14 forcesBase::writeForces: one file named by the type
// (forces.dat), "forces(pressure viscous)" and "moments(...)" columns,
// porous parts only with porosity, and its log.
void Forces::writeForcesFoundation(const Vec3& fp, const Vec3& fv, const Vec3& fo, const Vec3& mp, const Vec3& mv,
                                   const Vec3& mo) {
    if (log_) {
        host_.log() << "forces " << name_ << " write:\n"
                    << "    sum of forces:\n"
                    << "        pressure : " << vec(host_, fp) << "\n"
                    << "        viscous  : " << vec(host_, fv) << "\n"
                    << "        porous   : " << vec(host_, fo) << "\n"
                    << "    sum of moments:\n"
                    << "        pressure : " << vec(host_, mp) << "\n"
                    << "        viscous  : " << vec(host_, mv) << "\n"
                    << "        porous   : " << vec(host_, mo) << "\n";
    }
    DatFile& f = file("forces");
    const std::string parts = porosity_ ? "(pressure viscous porous)" : "(pressure viscous)";
    if (!headerWritten_[0]) {
        f.header("Forces");
        f.headerValue("CofR", f.fmt(CofR_));
        std::string t = "Time";
        t.resize(static_cast<std::size_t>(std::max(f.width() - 2, 4)), ' ');
        f.os() << "# " << t << "forces" << parts << "\tmoments" << parts << "\n";
        headerWritten_[0] = true;
    }
    f.time(host_.timeName());
    f.os() << "\t(" << f.fmt(fp) << " " << f.fmt(fv);
    if (porosity_) f.os() << " " << f.fmt(fo);
    f.os() << ") (" << f.fmt(mp) << " " << f.fmt(mv);
    if (porosity_) f.os() << " " << f.fmt(mo);
    f.os() << ")";
    f.endRow();
    if (nBin_ <= 1) return;
    // forcesBase::writeBins: forces_bins.dat, each bin ((p v) (p v)).
    std::vector<Vec3> c[2][3] = {{force_[0], force_[1], force_[2]}, {moment_[0], moment_[1], moment_[2]}};
    if (binCumulative_) {
        for (auto& fm : c)
            for (auto& x : fm)
                for (std::size_t i = 1; i < x.size(); ++i) x[i] += x[i - 1];
    }
    DatFile& b = file("forces_bins");
    if (!binHeaders_[0]) {
        b.header("Force bins");
        b.headerValue("bins", std::to_string(nBin_));
        b.headerValue("start", b.fmt(binMin_));
        b.headerValue("delta", b.fmt(binDx_));
        b.headerValue("direction", b.fmt(binDir_));
        const char* axes[3] = {"x co-ords  :", "y co-ords  :", "z co-ords  :"};
        for (int k = 0; k < 3; ++k) {
            std::string a = axes[k];
            a.resize(static_cast<std::size_t>(std::max(b.width() - 2, static_cast<int>(a.size()))), ' ');
            b.os() << "# " << a;
            for (label i = 0; i < nBin_; ++i) {
                const Vec3 p = (binMin_ + static_cast<scalar>(i + 1) * binDx_) * binDir_;
                b.os() << "\t" << b.fmt(k == 0 ? p.x : k == 1 ? p.y : p.z);
            }
            b.os() << "\n";
        }
        std::string t = "Time";
        t.resize(static_cast<std::size_t>(std::max(b.width() - 2, 4)), ' ');
        b.os() << "# " << t;
        for (label j = 0; j < nBin_; ++j) {
            const std::string jn = "(" + std::to_string(j) + ")";
            b.os() << "\tforces" << jn << parts << "\tmoments" << jn << parts;
        }
        b.os() << "\n";
        binHeaders_[0] = true;
    }
    b.time(host_.timeName());
    for (std::size_t i = 0; i < static_cast<std::size_t>(nBin_); ++i) {
        for (int k = 0; k < 2; ++k) {
            b.os() << (k == 0 ? "\t(" : ") (") << b.fmt(c[k][0][i]) << " " << b.fmt(c[k][1][i]);
            if (porosity_) b.os() << " " << b.fmt(c[k][2][i]);
        }
        b.os() << ")";
    }
    b.endRow();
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

// OpenFOAM 13/14 forceCoeffs::write: Cm (about pitchAxis), Cd, Cl and the
// front and rear lift in forceCoeffs.dat, no SMALL in the scales, and the
// bins in forceCoeffs_bins.dat.
void Forces::writeCoefficientsFoundation() {
    const scalar pDyn = scalar(0.5) * rhoInf_ * magUInf_ * magUInf_;
    const auto n = static_cast<std::size_t>(nBin_);
    std::vector<scalar> cl(n), cd(n), cm(n);
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3 F = force_[0][i] + force_[1][i] + force_[2][i];
        const Vec3 M = moment_[0][i] + moment_[1][i] + moment_[2][i];
        cl[i] = dot(F, liftDir_) / (Aref_ * pDyn);
        cd[i] = dot(F, dragDir_) / (Aref_ * pDyn);
        cm[i] = dot(M, pitchAxis13_) / ((Aref_ * lRef_) * pDyn);
    }
    scalar Cl = 0, Cd = 0, Cm = 0;
    for (std::size_t i = 0; i < n; ++i) {
        Cl += cl[i];
        Cd += cd[i];
        Cm += cm[i];
    }
    const scalar Clf = Cl / scalar(2) + Cm, Clr = Cl / scalar(2) - Cm;
    namedResults_["Cm"] = {static_cast<double>(Cm)};
    namedResults_["Cd"] = {static_cast<double>(Cd)};
    namedResults_["Cl"] = {static_cast<double>(Cl)};
    namedResults_["Cl(f)"] = {static_cast<double>(Clf)};
    namedResults_["Cl(r)"] = {static_cast<double>(Clr)};
    DatFile& f = file("forceCoeffs");
    if (!headerWritten_[0]) {
        f.header("Force coefficients");
        f.headerValue("liftDir", f.fmt(liftDir_));
        f.headerValue("dragDir", f.fmt(dragDir_));
        f.headerValue("pitchAxis", f.fmt(pitchAxis13_));
        f.headerValue("magUInf", f.fmt(magUInf_));
        f.headerValue("lRef", f.fmt(lRef_));
        f.headerValue("Aref", f.fmt(Aref_));
        f.headerValue("CofR", f.fmt(CofR_));
        f.columns({"Cm", "Cd", "Cl", "Cl(f)", "Cl(r)"});
        headerWritten_[0] = true;
    }
    f.time(host_.timeName());
    f << Cm << Cd << Cl << Clf << Clr;
    f.endRow();
    if (log_) {
        host_.log() << "forceCoeffs " << name_ << " write:\n"
                    << "    Cm    = " << host_.num(Cm) << "\n"
                    << "    Cd    = " << host_.num(Cd) << "\n"
                    << "    Cl    = " << host_.num(Cl) << "\n"
                    << "    Cl(f) = " << host_.num(Clf) << "\n"
                    << "    Cl(r) = " << host_.num(Clr) << "\n";
    }
    if (nBin_ <= 1) return;
    if (binCumulative_) {
        for (std::size_t i = 1; i < n; ++i) {
            cl[i] += cl[i - 1];
            cd[i] += cd[i - 1];
            cm[i] += cm[i - 1];
        }
    }
    DatFile& b = file("forceCoeffs_bins");
    if (!binHeaders_[0]) {
        b.header("Force coefficient bins");
        b.headerValue("bins", std::to_string(nBin_));
        b.headerValue("start", b.fmt(binMin_));
        b.headerValue("delta", b.fmt(binDx_));
        b.headerValue("direction", b.fmt(binDir_));
        const char* axes[3] = {"x co-ords  :", "y co-ords  :", "z co-ords  :"};
        for (int k = 0; k < 3; ++k) {
            std::string a = axes[k];
            a.resize(static_cast<std::size_t>(std::max(b.width() - 2, static_cast<int>(a.size()))), ' ');
            b.os() << "# " << a;
            for (label i = 0; i < nBin_; ++i) {
                const Vec3 p = (binMin_ + static_cast<scalar>(i + 1) * binDx_) * binDir_;
                b.os() << "\t" << b.fmt(k == 0 ? p.x : k == 1 ? p.y : p.z);
            }
            b.os() << "\n";
        }
        std::vector<std::string> cols;
        for (label j = 0; j < nBin_; ++j) {
            const std::string jn = "(" + std::to_string(j) + ")";
            cols.push_back("Cm" + jn);
            cols.push_back("Cd" + jn);
            cols.push_back("Cl" + jn);
        }
        b.columns(cols);
        binHeaders_[0] = true;
    }
    b.time(host_.timeName());
    for (std::size_t i = 0; i < n; ++i) b << cm[i] << cd[i] << cl[i];
    b.endRow();
}

void Forces::writeCoefficients() {
    if (io::foundationDialect()) {
        writeCoefficientsFoundation();
        return;
    }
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
// (whose write replaces forces') <name>:forceCoeff and <name>:momentCoeff
// (v2412: no "<name>:" unless useNamePrefix),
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
    // Plain forces: forcesBase::writeForces and its bins file (the CofR
    // column is rigidBodyForces' own).
    if (!rigidBody_) {
        writeForcesFoundation(fp, fv, fo, mp, mv, mo);
        return;
    }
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
    if (v2412_) {
        writeForces2412();
        if (log_ && !coeffs_) host_.log() << "\n";
    }
    if (of13_) {
        CofR_ = currentCofR();
        calculate();
        writeForces13();
    }
    if (!writeFields_ || fieldForceCells_.empty()) return;
    if (!coeffs_) {
        writeField(
            vectorFieldData(fieldPrefix_ + "force", fieldForceCells_, fieldForceFaces_, solvers::dimensions(1, 1, -2)));
        writeField(vectorFieldData(fieldPrefix_ + "moment", fieldMomentCells_, fieldMomentFaces_,
                                   solvers::dimensions(1, 2, -2)));
        return;
    }
    const scalar pDyn = scalar(0.5) * rhoInf_ * magUInf_ * magUInf_;
    const scalar f0 = Aref_ * pDyn, m0 = Aref_ * lRef_ * pDyn;
    auto scaled = [](std::vector<Vec3> v, scalar d) {
        for (Vec3& x : v) x = x / d;
        return v;
    };
    writeField(vectorFieldData(fieldPrefix_ + "forceCoeff", scaled(fieldForceCells_, f0), scaled(fieldForceFaces_, f0),
                               solvers::dimensions(0, 0, 0)));
    writeField(vectorFieldData(fieldPrefix_ + "momentCoeff", scaled(fieldMomentCells_, m0),
                               scaled(fieldMomentFaces_, m0), solvers::dimensions(0, 0, 0)));
}

// ------------------------------------------------------ multiValveEngineState
MultiValveEngineState13::MultiValveEngineState13(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {}

void MultiValveEngineState13::write() {
    const solvers::LaplacianMotion* m = host_.laplacianMotion();
    solvers::MultiValveEngineState st;
    if (!m || !m->engineState(host_.time(), host_.deltaT(), st)) {
        throw std::runtime_error("function object " + name_ +
                                 " (multiValveEngineState): the mesh mover is not multiValveEngine");
    }
    DatFile& f = file("multiValveEngineState");  // named by the type, as OpenFOAM
    if (!headerWritten_) {
        f.header("Engine Motion State");
        std::vector<std::string> cols{"piston from TDC", "piston speed", "piston displacement", "piston clearance"};
        for (const auto& v : st.valves) {
            cols.push_back(v.name + " lift");
            cols.push_back(v.name + " speed");
            cols.push_back(v.name + " displacement");
        }
        f.columns(cols);
        headerWritten_ = true;
    }
    if (log_) {
        std::ostream& os = host_.log();
        os << "Piston: \n    position from TDC: " << host_.num(st.position) << " m\n    speed = " << host_.num(st.speed)
           << " m/s\n    displacement: " << host_.num(st.displacement)
           << " m\n    clearance: " << host_.num(st.clearance) << " m\n";
        for (const auto& v : st.valves) {
            os << "Valve " << v.name << "\n    lift: " << host_.num(v.lift) << " m "
               << (v.lift != 0 ? "(open)" : "(closed)") << "\n    speed: " << host_.num(v.speed)
               << " m/s\n    displacement: " << host_.num(v.displacement) << " m\n";
        }
        os << "\n";
    }
    f.time(host_.timeName());
    f << st.position << st.speed << st.displacement << st.clearance;
    for (const auto& v : st.valves) f << v.lift << v.speed << v.displacement;
    f.endRow();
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
