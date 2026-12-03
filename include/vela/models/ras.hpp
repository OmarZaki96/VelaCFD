// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// RAS eddy-viscosity models (OpenFOAM incompressible RASModels) and the
// standard wall functions they use.

#include <string>
#include <vector>

#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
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

// Distance from each cell centre and boundary face centre to the nearest
// wall (patches of type wall), as OpenFOAM wallDist with the meshWave method
// and correctWalls: a face-cell wave of the nearest wall-face centre, with
// (if correctWalls) exact distances for the cells that share a face or a
// point with a wall.
// Boundary values include OpenFOAM's +SMALL (so wall faces are not 0).
// geom is in PolyMesh numbering (computeGeometry(mesh), not
// FvMesh::hostGeometry, whose faces are renumbered when there are coupled
// patches). With couplings (from buildCouplings), the wave crosses cyclic
// patches like OpenFOAM's FaceCellWave, carrying the wall point through the
// patch transform.
struct WallDistance {
    std::vector<scalar> cells;     // [nCells]
    std::vector<scalar> boundary;  // [nBoundaryFaces]
};
WallDistance meshWaveWallDistance(const PolyMesh& mesh, const MeshGeometry& geom, bool correctWalls = true,
                                  const Couplings* couplings = nullptr);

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
    const fv::volScalarField* findField(const std::string& name) const override {
        return name == "nut" ? &nut_ : IncompressibleMomentumTransport::findField(name);
    }

    // Building blocks for the derived models. Public because nvcc does not
    // allow device lambdas in private or protected member functions.
    // Updates nuEff = nu + nut on cells and boundary faces.
    void updateNuEff();
    // nut/sigma + nu on cells and boundary faces (DkEff, DepsilonEff, ...).
    fv::volScalarField diffusivity(const std::string& name, scalar sigma) const;
    // ddt(psi) + div(phi, psi) - laplacian(D, psi) with the case schemes
    // (ddt only for transient runs).
    fv::fvScalarMatrix transportMatrix(fv::volScalarField& psi, const fv::volScalarField& D) const;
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
    // nutUBlendedWallFunction on one patch: u_tau from the blended
    // viscous/log law (exponent n, default 4), iterated from the previous
    // wall nut, then nut_w = u_tau^2/|snGrad(U)| - nu.
    void nutUBlendedWallFunction(label patchi);
    // Finds the nut wall-function patches of the nut file; throws for
    // wall functions that are not implemented.
    void readNutWallFunctions(const std::string& model);
    // All nut wall functions (OpenFOAM's evaluation in
    // nut.correctBoundaryConditions()). Needs wall_ to be set up.
    void nutWallFunctions(const fv::volScalarField& k);

protected:
    io::FieldData nutData_;
    fv::volScalarField nut_;
    fv::volScalarField nuEff_;
    WallFunctionCoeffs wf_;
    WallData wall_;  // set up by the derived model
    const PolyMesh& polyMesh_;
    std::vector<label> nutkPatches_, nutUBlendedPatches_;
    Array<scalar> nutBlendN_;  // nutUBlendedWallFunction exponent per boundary face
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
    const fv::volScalarField* findField(const std::string& name) const override {
        if (name == "k") return &k_;
        if (name == "epsilon") return &epsilon_;
        return EddyViscosity::findField(name);
    }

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
    std::vector<label> epsWallPatches_;  // patches with epsilonWallFunction
};

// k-omega SST (Menter 2003), OpenFOAM kOmegaSST with nutkWallFunction,
// omegaWallFunction and kqRWallFunction, and the meshWave wall distance.
class KOmegaSST : public EddyViscosity {
public:
    KOmegaSST(const ModelContext& mc, const io::Dictionary& coeffs);
    std::string type() const override { return "kOmegaSST"; }
    void validate() override;
    void correct(bool finalIter) override;
    void storeOldTimes() override;
    std::vector<io::FieldData> writeData() const override;

    const fv::volScalarField& k() const { return k_; }
    const fv::volScalarField& omega() const { return omega_; }
    const fv::volScalarField* findField(const std::string& name) const override {
        if (name == "k") return &k_;
        if (name == "omega") return &omega_;
        return EddyViscosity::findField(name);
    }
    // Wall distance on cells and boundary faces.
    const Array<scalar>& yCells() const { return yCells_; }
    const Array<scalar>& yBoundary() const { return yBoundary_; }

    // Public for nvcc (device lambdas).
    // S2 = 2 |symm(grad U)|^2 on cells and boundary faces.
    void strainRate(const fv::volTensorField& gradU, fv::volScalarField& S2) const;
    // Blending functions on cells and boundary faces.
    void F1(const fv::volScalarField& CDkOmega, fv::volScalarField& F1) const;
    // F2, times F3 when the F3 switch is on.
    void F23(fv::volScalarField& F23) const;
    // F1*(psi1 - psi2) + psi2 blended diffusivity alpha(F1)*nut + nu.
    fv::volScalarField blendedDiffusivity(const std::string& name, const fv::volScalarField& F1, scalar a1,
                                          scalar a2) const;
    // nut = a1 k/max(a1 omega, b1 F23 sqrt(S2)), then the nut wall functions.
    void correctNut(const fv::volScalarField& S2);
    // omegaWallFunction: omega and G in the wall cells, omega on the wall faces.
    void omegaWallFunction(Array<scalar>& G);

private:
    scalar alphaK1_ = 0.85, alphaK2_ = 1.0, alphaOmega1_ = 0.5, alphaOmega2_ = 0.856;
    scalar gamma1_ = scalar(5.0 / 9.0), gamma2_ = 0.44, beta1_ = 0.075, beta2_ = 0.0828, betaStar_ = 0.09;
    scalar a1_ = 0.31, b1_ = 1.0, c1_ = 10.0;
    bool F3_ = false;
    scalar kInf_ = 0, omegaInf_ = 0;  // decay control (0 when off)
    scalar kMin_ = 1e-15, omegaMin_ = 1e-15;
    io::FieldData kData_, omegaData_;
    fv::volScalarField k_, omega_;
    Array<scalar> yCells_, yBoundary_;
    std::vector<label> omegaWallPatches_;  // patches with omegaWallFunction
    // omegaWallFunction settings per boundary face: beta1 and blended (1/0).
    Array<scalar> wallBeta1_, wallBlended_;
};

}  // namespace vela::models
