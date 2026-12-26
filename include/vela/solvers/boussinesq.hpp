// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once
// Buoyant incompressible solvers with the Boussinesq approximation:
//   BoussinesqSimpleSolver  steady SIMPLE  (buoyantBoussinesqSimpleFoam equivalent)
//   BoussinesqPimpleSolver  transient PIMPLE (buoyantBoussinesqPimpleFoam equivalent)
// They solve for p_rgh = p - rhok g.h with the kinematic density
// rhok = 1 - beta (T - TRef), and a temperature equation with the
// diffusivity nu/Pr + alphat (alphat = nut/Prt). The p_rgh machinery is
// the shared one of vela/solvers/incompressible.hpp (p_rgh.cpp).
#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

class BoussinesqSolver : public IncompressibleSolver {
public:
    BoussinesqSolver(const std::string& caseDir, std::ostream& log, const std::string& algorithm);
    ~BoussinesqSolver() override;

    const fv::volScalarField& T() const { return *T_; }
    const fv::volScalarField& rhok() const { return *rhok_; }
    const fv::volScalarField& alphat() const { return *alphat_; }
    // Kinematic static pressure p = p_rgh + rhok g.h (p() is p_rgh).
    const fv::volScalarField& pStatic() const { return *pStatic_; }

    // Building blocks. Public because nvcc does not allow device lambdas in
    // private or protected member functions.

    // TEqn.H: alphat = nut/Prt (wall functions), then
    // ddt(T) + div(phi, T) - laplacian(nu/Pr + alphat, T) == fvOptions(T),
    // relaxed and solved, then rhok.
    void solveTemperature(bool transient, bool finalIter);
    void updateAlphat();
    void updateRhok();
    // incompressible alphatJayatillekeWallFunction on patch patchi.
    void alphatJayatillekeWallFunction(label patchi, scalar Prt, scalar kappa, scalar E);
    // OpenFOAM v2412 atmAlphatkWallFunction patches (Prt and z0 per face).
    struct AtmAlphatkPatch {
        label patchi;
        scalar Cmu, kappa, Pr;
        Array<scalar> Prt, z0;
    };
    void atmAlphatkWallFunction(const AtmAlphatkPatch& ap);

protected:
    const fv::volScalarField& pRghDensity() const override { return *rhok_; }
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    // -postProcess: T (and alphat, p where written) of each time; rhok
    // follows T.
    void reloadExtraFields(const std::string& t) override;
    const io::Dictionary& algorithmDict() const;

    scalar beta_ = 0, TRef_ = 0, Pr_ = 1, Prt_ = 1;
    io::FieldData Tdata_, alphatData_;
    std::unique_ptr<fv::volScalarField> T_, rhok_, alphat_;
    struct JayatillekePatch {
        label patchi;
        scalar Prt, kappa, E;
    };
    std::vector<JayatillekePatch> jayatilleke_;
    std::vector<AtmAlphatkPatch> atmAlphatk_;
    Array<scalar> wallY_, yPlusB_;
};

class BoussinesqSimpleSolver : public BoussinesqSolver {
public:
    BoussinesqSimpleSolver(const std::string& caseDir, std::ostream& log);
    int run() override;
    void iterate();
    bool converged() const;
};

class BoussinesqPimpleSolver : public BoussinesqSolver {
public:
    BoussinesqPimpleSolver(const std::string& caseDir, std::ostream& log);
    int run() override;
    void step();

private:
    void setDeltaT(bool initial, scalar co);
};

}  // namespace vela::solvers
