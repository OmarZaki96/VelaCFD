// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Solvers of OpenFOAM's "basic" group, on a given velocity field:
//   ScalarTransportSolver  scalarTransportFoam (passive scalar T)
//   PotentialSolver        potentialFoam (velocity potential, U and phi)
//   LaplacianSolver        laplacianFoam (diffusion of T)
//   FinancialSolver        financialFoam (Black-Scholes equation for V)
//   MoveDynamicMeshSolver  moveDynamicMesh (moves the mesh of constant/dynamicMeshDict)

#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

class ScalarTransportSolver : public IncompressibleSolver {
public:
    ScalarTransportSolver(const std::string& caseDir, std::ostream& log);
    int run() override;
    // One time step: the T equation with nNonOrthogonalCorrectors + 1 solves.
    void iterate();
    // simpleControl residualControl on the last step's residuals.
    bool converged() const;
    const fv::volScalarField& T() const { return *T_; }

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    void reloadExtraFields(const std::string& t) override;

private:
    const io::Dictionary& dict() const;
    io::FieldData Tdata_;
    std::unique_ptr<fv::volScalarField> T_;
    std::unique_ptr<fv::volScalarField> DT_;  // uniform diffusivity (laplacian(DT,T))
};

// potentialFoam: solves laplacian(Phi) == div(phi) for the velocity
// potential from U's fixed boundary values, corrects phi, writes U =
// reconstruct(phi) (and with options phi, Phi and the approximate p).
class PotentialSolver : public IncompressibleSolver {
public:
    // potentialFoam's command-line options (set by the app before
    // construction).
    struct Options {
        bool writephi = false, writePhi = false, writep = false;
        bool initialiseUBCs = false, withFunctionObjects = false;
        std::string pName = "p";
    };
    static Options& options();

    PotentialSolver(const std::string& caseDir, std::ostream& log);
    ~PotentialSolver() override;
    int run() override;

protected:
    PotentialSolver(const std::string& caseDir, std::ostream& log, Setup setup);
    // overPotentialFoam: the overset mesh (moved once, before the solve).
    std::shared_ptr<fv::Overset> overset_;
    std::string application_ = "potentialFoam";

private:
    const io::Dictionary& dict() const;
    // A pressure-like scalar field read from <time>/<name> if present, else
    // built with the given patch types (constraint patches keep theirs).
    std::unique_ptr<fv::volScalarField> scalarField(const std::string& name, const std::vector<std::string>& types,
                                                    io::FieldData& data);
    label refCell(const fv::volScalarField& f, const std::string& prefix, scalar& refValue) const;
    io::FieldData pPotData_, PhiData_;
    std::unique_ptr<fv::volScalarField> pPot_, Phi_;
};

// overPotentialFoam: potentialFoam on a dynamicOversetFvMesh (the mesh is
// moved once and the stencil built; pisoControl's nCorrectors repeat the
// potential solve, U reconstruction and its overset interpolation).
class OverPotentialSolver : public PotentialSolver {
public:
    OverPotentialSolver(const std::string& caseDir, std::ostream& log);
};

// acousticFoam (OpenFOAM v2412): the acoustic pressure wave equation
//   d2dt2(pa) - c0^2 laplacian(pa) = 0   (laplacian explicit)
// solved PIMPLE nCorrectors times per step (unless PIMPLE
// solvePrimaryRegion is false, which only re-evaluates the boundary), with
// c0 (and rho, unused) from constant/transportProperties.
class AcousticSolver : public IncompressibleSolver {
public:
    AcousticSolver(const std::string& caseDir, std::ostream& log);
    int run() override;
    void iterate();
    const fv::volScalarField& pa() const { return *pa_; }

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    io::FieldData paData_;
    std::unique_ptr<fv::volScalarField> pa_;
    scalar c0_ = 0;
    label nCorr_ = 1;
    bool solvePrimary_ = true;
};

// laplacianFoam: ddt(T) - laplacian(DT, T) == fvOptions(T), with
// nNonOrthogonalCorrectors + 1 solves per step. DT is the field <time>/DT
// if present, else the uniform DT of transportProperties. At write times
// gradTx, gradTy, gradTz and flux (DT grad(T)) are written as well.
class LaplacianSolver : public IncompressibleSolver {
public:
    LaplacianSolver(const std::string& caseDir, std::ostream& log);
    int run() override;
    void iterate();
    bool converged() const;
    const fv::volScalarField& T() const { return *T_; }

protected:
    LaplacianSolver(const std::string& caseDir, std::ostream& log, Setup setup);
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    void reloadExtraFields(const std::string& t) override;
    // The T equation (nNonOrthogonalCorrectors + 1 solves), T's old level
    // already stored.
    void solveT();
    // After each T solve (the matrix keeps its unmodified coefficients).
    virtual void afterTSolve(const fv::fvScalarMatrix& /*M*/) {}
    // write.H: the components of grad(T) (and DT grad(T) with `flux`).
    void writeGradT(std::vector<io::FieldData>& data, bool flux) const;
    const io::Dictionary& dict() const;
    io::FieldData Tdata_, DTdata_;
    bool DTfromFile_ = false;
    bool writeDerived_ = false;  // gradT components and flux (write.H)
    std::unique_ptr<fv::volScalarField> T_, DT_;
};

// financialFoam: ddt(V) + div(phi, V) - Sp(div(phi), V) - laplacian(DV, V)
// == -Sp(r, V) with phi = (sigma^2 - r) (Cf & Sf) and DV = sigma^2 x^2 / 2;
// V starts as max(x - strike, 0) and delta = d(V)/dx (from the previous
// step's V) is written with it.
class FinancialSolver : public IncompressibleSolver {
public:
    FinancialSolver(const std::string& caseDir, std::ostream& log);
    int run() override;
    void iterate();

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    void writeGraphs() const;
    io::FieldData Vdata_;
    scalar strike_ = 0, r_ = 0, sigma_ = 0;
    std::unique_ptr<fv::volScalarField> V_, DV_, delta_;
    std::unique_ptr<fv::surfaceScalarField> phiV_;
};

// moveDynamicMesh: moves the mesh by constant/dynamicMeshDict over the
// run's times (no flow), writing the points, meshPhi and the motion
// solver's fields at the write times.
// overLaplacianDyMFoam: laplacianFoam's T equation on a moving overset
// mesh (dynamicOversetFvMesh); writes the gradient components of T.
class OverLaplacianSolver : public LaplacianSolver {
public:
    OverLaplacianSolver(const std::string& caseDir, std::ostream& log);
    ~OverLaplacianSolver() override;
    int run() override;

protected:
    void afterTSolve(const fv::fvScalarMatrix& M) override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    void step();
    std::shared_ptr<fv::Overset> overset_;
    bool staticOverset_ = false;   // staticOversetFvMesh
    bool patchErrOutput_ = false;  // SIMPLE/oversetPatchErrOutput
};

class MoveDynamicMeshSolver : public IncompressibleSolver {
public:
    // The OpenFOAM utility emulated: moveDynamicMesh; moveMesh (the
    // motionSolver of dynamicMeshDict alone); moveEngineMesh (the engine
    // mesh of constant/engineGeometry).
    enum class Utility { moveDynamicMesh, moveMesh, moveEngineMesh };
    MoveDynamicMeshSolver(const std::string& caseDir, std::ostream& log, Utility u = Utility::moveDynamicMesh);
    int run() override;
    // moveDynamicMesh -overwrite (v2412+): one step, the mesh written back
    // to its own instance (constant) instead of the time directory.
    static bool& overwrite() {
        static bool v = false;
        return v;
    }
};

// moveMesh: the motionSolver of dynamicMeshDict alone.
class MoveMeshSolver : public MoveDynamicMeshSolver {
public:
    MoveMeshSolver(const std::string& caseDir, std::ostream& log)
        : MoveDynamicMeshSolver(caseDir, log, Utility::moveMesh) {}
};

// moveEngineMesh: the engine mesh (constant/engineGeometry) alone.
class MoveEngineMeshSolver : public MoveDynamicMeshSolver {
public:
    MoveEngineMeshSolver(const std::string& caseDir, std::ostream& log)
        : MoveDynamicMeshSolver(caseDir, log, Utility::moveEngineMesh) {}
};

}  // namespace vela::solvers
