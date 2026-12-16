// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// forces and forceCoeffs: pressure and viscous forces and moments on a set
// of patches, integrated on the device in one reduction.
#include <cmath>
#include <cstdio>
#include <ostream>
#include <stdexcept>

#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/body_motion.hpp"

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

Forces::Forces(Host& host, std::string name, const io::Dictionary& dict, bool coeffs)
    : FunctionObject(host, std::move(name), dict), coeffs_(coeffs) {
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
    if (dict.found("CofR")) {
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
    if (dict.getOrDefault<bool>("porosity", false)) {
        io::refuse("forcesPorosity", "functions/" + name_ + ": porosity forces are not supported yet");
    }
    if (const io::Dictionary* bd = dict.findDict("binData")) {
        if (bd->getOrDefault<label>("nBin", 1) > 1) {
            io::refuse("forcesBins", "functions/" + name_ + ": force bins (binData) are not supported yet");
        }
        markBinData(*bd);
    }
    if (dict.getOrDefault<bool>("writeFields", false)) {
        io::notices().ignored(dict, "writeFields", "force and moment fields are not written");
    }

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

    host.log() << type() << " " << name_ << ":\n";
    if (direct_) {
        if (dict.found("fD")) host.log() << "    fD: " << fDName_ << "\n";
    } else {
        host.log() << "    rho: " << rhoName_ << "\n";
        if ((!rhoField_ && !mixture_) || rhoName_ == "rhoInf")
            host.log() << "    Freestream density (rhoInf) set to " << host.num(rhoInf_) << "\n";
        if (pRef_ != 0) host.log() << "    Reference pressure (pRef) set to " << host.num(pRef_) << "\n";
    }
    host.log() << "    Not including porosity effects\n\n";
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

void Forces::attachMesh() { setFaces(); }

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
}

// OpenFOAM v1912 writes the force and coefficient tables (and the log
// summary) every time the function object executes; the write control only
// affects field output, which these function objects do not have.
void Forces::execute() {
    calculate();
    if (coeffs_) {
        writeCoefficients();
    } else {
        writeForces();
    }
}

void Forces::writeForces() {
    std::ostream& log = host_.log();
    const Vec3 F = forceP_ + forceV_, M = momentP_ + momentV_;
    if (log_) {
        log << "forces " << name_ << " write:\n"
            << "    Sum of forces\n"
            << "        Total    : " << vec(host_, F) << "\n"
            << "        Pressure : " << vec(host_, forceP_) << "\n"
            << "        Viscous  : " << vec(host_, forceV_) << "\n"
            << "    Sum of moments\n"
            << "        Total    : " << vec(host_, M) << "\n"
            << "        Pressure : " << vec(host_, momentP_) << "\n"
            << "        Viscous  : " << vec(host_, momentV_) << "\n\n\n";
    }
    const char* names[2] = {"force", "moment"};
    const Vec3* vals[2][3] = {{&F, &forceP_, &forceV_}, {&M, &momentP_, &momentV_}};
    for (int k = 0; k < 2; ++k) {
        DatFile& f = file(names[k]);
        if (!headerWritten_[k]) {
            f.header(k == 0 ? "Force" : "Moment");
            f.headerValue("CofR", f.fmt(CofR_));
            f.os() << "#\n";
            f.os()
                << "# " << std::string("Time") + std::string(static_cast<std::size_t>(f.width() - 6), ' ')
                << "\t(total_x total_y total_z)\t(pressure_x pressure_y pressure_z)\t(viscous_x viscous_y viscous_z)\n";
            headerWritten_[k] = true;
        }
        f.time(host_.timeName());
        f << *vals[k][0] << *vals[k][1] << *vals[k][2];
        f.endRow();
    }
}

void Forces::writeCoefficients() {
    const scalar pDyn = scalar(0.5) * rhoInf_ * magUInf_ * magUInf_;
    const scalar fScale = scalar(1) / (pDyn * Aref_);
    const scalar mScale = fScale / lRef_;
    const Vec3 axes[3] = {dragDir_, sideDir_, liftDir_};
    // [total, pressure, viscous] for Cd, Cs, Cl, CmRoll, CmPitch, CmYaw.
    scalar c[6][3];
    for (int i = 0; i < 3; ++i) {
        c[i][1] = dot(forceP_, axes[i]) * fScale;
        c[i][2] = dot(forceV_, axes[i]) * fScale;
        c[3 + i][1] = dot(momentP_, axes[i]) * mScale;
        c[3 + i][2] = dot(momentV_, axes[i]) * mScale;
    }
    for (auto& r : c) r[0] = r[1] + r[2];
    const scalar Cd = c[0][0], Cs = c[1][0], Cl = c[2][0];
    const scalar CmRoll = c[3][0], CmPitch = c[4][0], CmYaw = c[5][0];
    const scalar frontRear[6] = {Cd / 2 + CmRoll, Cd / 2 - CmRoll,  Cs / 2 + CmYaw,
                                 Cs / 2 - CmYaw,  Cl / 2 + CmPitch, Cl / 2 - CmPitch};
    static const char* names[6] = {"Cd", "Cs", "Cl", "CmRoll", "CmPitch", "CmYaw"};
    static const char* frNames[6] = {"Cd(f)", "Cd(r)", "Cs(f)", "Cs(r)", "Cl(f)", "Cl(r)"};

    if (log_) {
        std::ostream& log = host_.log();
        log << "forceCoeffs " << name_ << " execute:\n    Coefficients\n";
        for (int i = 0; i < 6; ++i) {
            log << "        " << names[i] << "       : " << host_.num(c[i][0]) << "\t(pressure: " << host_.num(c[i][1])
                << "\tviscous: " << host_.num(c[i][2]) << ")\n";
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
    for (const auto& r : c) f << r[0];
    for (scalar x : frontRear) f << x;
    f.endRow();
}

// ------------------------------------------------------ sixDoFRigidBodyState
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
    // quaternion(Q) then eulerAngles(XYZ), as OpenFOAM's quaternion class.
    const auto& R = st.orientation;  // row-major: R[3*i + j]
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
    double ang[3] = {std::atan2(2 * (w * x - y * z), w2 - x2 - y2 + z2), std::asin(2 * (x * z + w * y)),
                     std::atan2(2 * (w * z - x * y), w2 + x2 - y2 - z2)};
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

}  // namespace vela::functionObjects
