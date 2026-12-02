// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// RAS eddy-viscosity models (OpenFOAM incompressible RASModels) and the
// standard wall functions they use.

#include <string>
#include <vector>

#include "vela/models/momentum_transport.hpp"

namespace vela::models {

// Wall-function data for the wall patches of a mesh, built once at
// start-up on the host and kept on the device.
struct WallData {
    // Near-wall distance of every boundary face of a wall patch (OpenFOAM
    // nearWallDist: smallest distance from the face cell's centre to the
    // point-connected faces of the patch); 0 elsewhere. [nBoundaryFaces]
    Array<scalar> y;
    // Boundary faces with an epsilon/omega wall function, grouped by cell:
    // wallCells[i] owns faces wallFaces[wallOffsets[i] .. wallOffsets[i+1]),
    // as boundary-face indices. Each face's corner weight is
    // 1/(number of such faces of its cell).
    Array<label> wallCells, wallOffsets, wallFaces;
    label nWallCells = 0;
    // 1 for cells in wallCells, else 0 (fvMatrix::setValues mask). [nCells]
    Array<scalar> wallCellMask;
};

// Near-wall distance of every boundary face (host), as OpenFOAM
// nearWallDist; 0 on faces of non-wall patches. [nBoundaryFaces]
std::vector<scalar> nearWallDistance(const PolyMesh& mesh, const std::vector<Vec3>& cellCentres);

// Builds the wall-function data. wallFunctionPatch[i] marks the patches
// whose cells get epsilon/omega wall-function values.
WallData makeWallData(const PolyMesh& mesh, const std::vector<Vec3>& cellCentres,
                      const std::vector<bool>& wallFunctionPatch);

// Wall-function constants (OpenFOAM nutWallFunction defaults).
struct WallFunctionCoeffs {
    scalar Cmu = 0.09, kappa = 0.41, E = 9.8;
    scalar yPlusLam() const;  // log-law / laminar intersection
};

// Base of the linear eddy-viscosity RAS models: nut field (read from
// <time>/nut with its wall-function boundary conditions) and nuEff = nu + nut.
class EddyViscosity : public IncompressibleMomentumTransport {
public:
    explicit EddyViscosity(const ModelContext& mc);
    const fv::volScalarField& nuEff() const override { return nuEff_; }
    const fv::volScalarField& nut() const { return nut_; }

    // Building blocks for the derived models. Public because nvcc does not
    // allow device lambdas in private or protected member functions.
    // Updates nuEff = nu + nut on cells and boundary faces.
    void updateNuEff();
    // nut/sigma + nu on cells and boundary faces (DkEff, DepsilonEff, ...).
    fv::volScalarField diffusivity(const std::string& name, scalar sigma) const;
    // Equation relaxation and solution with the "<name>[Final]" settings.
    void relax(fv::fvScalarMatrix& eqn, bool finalIter) const;
    void solve(fv::fvScalarMatrix& eqn, bool finalIter);
    // OpenFOAM bound(): clips psi to psiMin, replacing negative values by
    // the local average of max(psi, psiMin).
    void bound(fv::volScalarField& psi, scalar psiMin);
    // Copies the boundary values of patch `patchi` into its fixed value, so
    // that correctBoundaryConditions() keeps them (calculated and
    // wall-function patches).
    static void fixPatchValues(fv::volScalarField& f, label patchi);
    // Boundary-face values of nut from nutkWallFunction on the given patches.
    void nutkWallFunction(const fv::volScalarField& k, const std::vector<label>& patches);

protected:
    io::FieldData nutData_;
    fv::volScalarField nut_;
    fv::volScalarField nuEff_;
    WallFunctionCoeffs wf_;
    WallData wall_;  // set up by the derived model
    const PolyMesh& polyMesh_;
};

// Standard k-epsilon (Launder & Spalding), OpenFOAM kEpsilon, with
// nutkWallFunction, epsilonWallFunction and kqRWallFunction.
class KEpsilon : public EddyViscosity {
public:
    KEpsilon(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "kEpsilon"; }
    void validate() override;
    void correct(bool finalIter) override;
    void storeOldTimes() override;
    std::vector<io::FieldData> writeData() const override;

    const fv::volScalarField& k() const { return k_; }
    const fv::volScalarField& epsilon() const { return epsilon_; }

    // Public for nvcc (device lambdas).
    // nut = Cmu k^2/epsilon, then the nut wall functions; updates nuEff.
    void correctNut();
    // epsilonWallFunction: epsilon and G in the wall cells, epsilon on the
    // wall faces (OpenFOAM calculateTurbulenceFields).
    void epsilonWallFunction(Array<scalar>& G);

private:
    scalar Cmu_ = 0.09, C1_ = 1.44, C2_ = 1.92, C3_ = 0, sigmak_ = 1.0, sigmaEps_ = 1.3;
    scalar kMin_ = 1e-15, epsilonMin_ = 1e-15;
    io::FieldData kData_, epsData_;
    fv::volScalarField k_, epsilon_;
    std::vector<label> nutWallPatches_;  // patches with nutkWallFunction
    std::vector<label> epsWallPatches_;  // patches with epsilonWallFunction
};

}  // namespace vela::models
