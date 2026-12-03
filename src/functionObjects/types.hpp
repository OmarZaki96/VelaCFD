// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Function object types implemented in src/functionObjects (internal
// header; the public interface is vela/functionObjects/function_object.hpp).

#include "vela/functionObjects/function_object.hpp"

namespace vela::functionObjects {

// forces / forceCoeffs (OpenFOAM forces and forceCoeffs, incompressible):
//   pressure force  sum (rhoInf p - pRef) Sf
//   viscous force   sum Sf & (-rhoInf nuEff dev(twoSymm(grad(U))))
//   moments         sum (Cf - CofR) x f
// forces writes force.dat and moment.dat, forceCoeffs coefficient.dat, every
// time they execute (as OpenFOAM v1912), with Cd, Cs, Cl along dragDir, liftDir x dragDir and liftDir,
// CmRoll, CmPitch, CmYaw about the same axes, and the front/rear split
// C(f) = C/2 + Cm, C(r) = C/2 - Cm.
class Forces : public FunctionObject {
public:
    Forces(Host& host, std::string name, const io::Dictionary& dict, bool coeffs);
    std::string type() const override { return coeffs_ ? "forceCoeffs" : "forces"; }
    void execute() override;

    Vec3 pressureForce() const { return forceP_; }
    Vec3 viscousForce() const { return forceV_; }
    Vec3 pressureMoment() const { return momentP_; }
    Vec3 viscousMoment() const { return momentV_; }

private:
    void calculate();
    void writeForces();
    void writeCoefficients();

    bool coeffs_;
    std::vector<label> patches_;
    std::string pName_, UName_;
    scalar rhoInf_ = 1, pRef_ = 0;
    Vec3 CofR_{};
    scalar magUInf_ = 1, lRef_ = 1, Aref_ = 1;
    Vec3 dragDir_{}, liftDir_{}, sideDir_{};
    Array<label> faces_;
    Array<scalar> sums_;  // device: force and moment sums, pressure then viscous
    Array<scalar> work_;  // device: per-face contributions, 12 per face
    Vec3 forceP_{}, forceV_{}, momentP_{}, momentV_{};
    bool headerWritten_[2] = {false, false};
};

// scalarTransport: a passive scalar s (field name `field`, default "s")
// carried by the flux, ddt(s) + div(phi, s) - laplacian(D, s) = 0, with a
// constant D or D = alphaD nu + alphaDt nut. Solved after each time step,
// nCorr times, with fvSolution/solvers/<field> and the case schemes.
class ScalarTransport : public FunctionObject {
public:
    ScalarTransport(Host& host, std::string name, const io::Dictionary& dict);
    std::string type() const override { return "scalarTransport"; }
    void execute() override;
    std::vector<io::FieldData> writeData() const override;
    const fv::volScalarField& field() const { return *s_; }

private:
    std::string fieldName_, phiName_, schemesField_;
    io::FieldData data_;
    std::unique_ptr<fv::volScalarField> s_;
    bool constantD_ = false;
    scalar D_ = 0, alphaD_ = 1, alphaDt_ = 1;
    label nCorr_ = 0;
};

// solverInfo (OpenFOAM v1912 solverInfo.dat: solver name, initial and final
// residuals, iterations and convergence of the first solve of each field in
// the time step) and residuals (residuals.dat with the initial residual of
// each field component, the OpenFOAM.org layout).
class SolverInfo : public FunctionObject {
public:
    SolverInfo(Host& host, std::string name, const io::Dictionary& dict, bool residualsOnly);
    std::string type() const override { return residualsOnly_ ? "residuals" : "solverInfo"; }
    void execute() override;
    void write() override;

private:
    bool residualsOnly_;
    std::vector<std::string> fields_;
    bool headerWritten_ = false;
    std::vector<std::string> columnFields_;  // fields in the header
};

// yPlus (wall patches): from the nut wall function where there is one
// (nutkWallFunction: Cmu^0.25 y sqrt(k)/nu; nutUBlendedWallFunction:
// y u_tau/nu), else y sqrt(nuEff |snGrad(U)|)/nu, with y the near-wall
// distance. Writes the yPlus field and yPlus.dat (min, max, arithmetic
// average per patch).
// wallShearStress: -(Sf/|Sf|) & devReff on wall patches (or `patches`),
// written as a field plus min/max per patch in wallShearStress.dat.
class WallFunctionObject : public FunctionObject {
public:
    enum class Kind { yPlus, wallShearStress };
    WallFunctionObject(Host& host, std::string name, const io::Dictionary& dict, Kind kind);
    std::string type() const override { return kind_ == Kind::yPlus ? "yPlus" : "wallShearStress"; }
    void execute() override;
    void write() override;

private:
    void computeYPlus();
    void computeWallShearStress();

    Kind kind_;
    std::vector<label> patches_;
    Array<scalar> y_;                        // near-wall distance per boundary face
    std::vector<std::string> nutPatchType_;  // per patch
    std::unique_ptr<fv::volScalarField> yPlus_;
    std::unique_ptr<fv::volVectorField> tau_;
    bool headerWritten_ = false;
};

}  // namespace vela::functionObjects
