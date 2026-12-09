// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// PDRFoam (OpenFOAM v1912): premixed / partially-premixed combustion in
// congested regions, with the porosity/distributed resistance (PDR) sub-grid
// obstacle model. The obstacles are not meshed: the fields betav (volume
// porosity), Lobs, Aw, CR, CT, Nv, nsv and B describe them per cell. Every
// time derivative carries betav, the momentum predictor is explicit with
// the drag tensor (U = inv(I A + Dcu) & (H - betav grad p)), the pressure
// equation has the tensor diffusivity rho inv(I A + Dcu), the flame
// wrinkling Xi is transported with the obstacle-generated turbulence
// (constant/PDRProperties: drag basic, XiModel transport with the XiEq and
// XiG model trees) and the laminar flame speed is SCOPE's correlation.

#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/xi.hpp"

namespace vela::solvers {

class PDRSolver : public XiSolver {
public:
    PDRSolver(const std::string& caseDir, std::ostream& log);
    ~PDRSolver() override;
    int run() override;
    void step();

    // A node of the XiEq or XiG model tree of constant/PDRProperties.
    struct ModelNode {
        std::string type;
        scalar c1 = 0, c2 = 0, c3 = 0, c4 = 0;  // coefficients (see pdr.cpp)
        bool schelkin = false;
        std::vector<std::unique_ptr<ModelNode>> sub;
    };
    // SCOPE laminar flame speed polynomial.
    struct ScopePoly {
        scalar a[7] = {0, 0, 0, 0, 0, 0, 0};
        scalar ll = 0, ul = 0, llv = 0, ulv = 0, lu = 0;
    };
    struct Scope {
        scalar LFL = 0, UFL = 0, Texp = 0, pexp = 0;
        ScopePoly SuL, SuU, MaL, MaU;
    };

    // Algorithm building blocks (public: nvcc does not allow device lambdas
    // in private member functions).
    void solveContinuityPDR();
    std::unique_ptr<fv::fvVectorMatrix> assembleMomentumPDR(bool finalIter);
    void computeInvA(fv::fvVectorMatrix& UEqn);
    void predictVelocity(fv::fvVectorMatrix& UEqn);
    void solveBPDR(bool finalIter);
    void solveFtPDR(bool finalIter);
    void solveUnburntEnergyPDR(bool finalIter);
    void solveEnergyPDR(bool finalIter);
    void correctPressurePDR(fv::fvVectorMatrix& UEqn, bool finalInner);
    void flameWrinkling(const fv::surfaceScalarField& phiSt, const fv::surfaceScalarField& nf);
    // Values on cells (first) and boundary faces of the XiEq and XiG
    // models, and the flame diffusivity Db.
    void xiEq(const ModelNode& m, Array<scalar>& c, Array<scalar>& b) const;
    void xiG(const ModelNode& m, Array<scalar>& c, Array<scalar>& b) const;
    void xiGDb(const ModelNode& m, Array<scalar>& c, Array<scalar>& b) const;
    void scopeFlameSpeed(fv::volScalarField& Su0) const;
    void scopeMa(Array<scalar>& c, Array<scalar>& b) const;
    Array<scalar> dragGk() const;
    using XiSolver::addRhoDdt;
    void addRhoDdt(fv::fvScalarMatrix& eqn, const fv::volScalarField& psi) override;
    void addWriteData(std::vector<io::FieldData>& data) const override;
    // activePressureForceBaffleVelocity (OpenFOAM v1912): once per time
    // step, at the first momentum matrix, updates the open fraction from the
    // pressure difference across the cyclic and rescales the face areas of
    // the wall (1 - fraction) and of both cyclic halves (fraction).
    void updateActiveBaffles();

private:
    template <class T>
    std::unique_ptr<fv::VolField<T>> readObstacleField(const std::string& name);

    std::unique_ptr<fv::volScalarField> betav_, Lobs_, Nv_, Aw_;
    std::unique_ptr<fv::VolField<SymmTensor>> CT_, nsv_, CR_, B_;
    bool drag_ = false;
    scalar Csu_ = 0, Csk_ = 0;
    std::unique_ptr<ModelNode> XiEqModel_, XiGModel_;
    Scope scope_;
    // inv(I A + Dcu) of the momentum equation (cells and boundary faces).
    std::unique_ptr<fv::VolField<SymmTensor>> invA_;
    // Flame diffusivity Db and the flame normal magnitude mgb of the b
    // equation (used by ft, hau, ha and the Xi model).
    std::unique_ptr<fv::volScalarField> Db_, mgb_;
    scalar StCoNum_ = 0;
    bool finalXi_ = false;  // final outer iteration (Xi's solver)
    // Index of each boundary face within its patch (SCOPEXiEq reads the
    // cell value at that index for its boundary values, as OpenFOAM).
    Array<label> bLocal_;
    struct ActiveBaffle {
        label wall = -1, cyc = -1, nbr = -1;  // patch indices
        std::vector<Vec3> initWallSf, initCyclicSf, nbrCyclicSf;
        scalar openFraction = 0, openingTime = 0, maxOpenFractionDelta = 0, minThresholdValue = 0;
        bool forceBased = false, opening = false, activated = false;
        long long curTimeIndex = -1;
        std::string pName = "p";
    };
    std::vector<ActiveBaffle> baffles_;
};

}  // namespace vela::solvers
