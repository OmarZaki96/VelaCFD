// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Two incompressible, isothermal, immiscible fluids with a geometric VOF
// interface (OpenFOAM interIsoFoam), on a static mesh: interFoam's mixture,
// momentum and p_rgh equations, with the phase fraction advected by the
// isoAdvector method (vela/fv/iso_advection.hpp) instead of MULES:
//
//  * alpha1 moves by the fluid volumes dVf through the faces, rhoPhi =
//    (rho1 - rho2) dVf/dt + rho2 phi;
//  * with several outer correctors, alpha1 is advected again from the step
//    start in each, with the mean of the start and latest U and phi;
//  * optional sub-cycles (rhoPhi is their time-weighted mean).
//
// The advection runs on the host; see docs/multiphase.md for the mapping to
// OpenFOAM and the settings that are refused.

#include <memory>
#include <string>

#include "vela/fv/iso_advection.hpp"
#include "vela/solvers/inter.hpp"

namespace vela::solvers {

class InterIsoSolver : public InterSolver {
public:
    InterIsoSolver(const std::string& caseDir, std::ostream& log);
    ~InterIsoSolver() override;

    void step() override;

    // Building blocks (public for nvcc's device lambdas).

    // alphaEqnSubCycle.H: the outer-corrector averaging of U and phi, the
    // advection (with sub-cycles) and rho.
    void solveIsoAlpha(bool firstIter, bool multipleOuter);
    // alphaEqn.H: one advection of length dt, rhoPhi, alpha2, the mixture.
    // On a moving mesh U is made relative to the mesh motion around the
    // advection, with fvMesh's Vsc0 and Vsc volumes (null: static mesh).
    void isoAlphaEqn(scalar dt, const std::vector<scalar>* Vsc0, const std::vector<scalar>* Vsc);
    // U = 0.5 U_prev + 0.5 U (average) or U = 2 U - U_prev (restore), on
    // cells and patches (with OpenFOAM's assignment semantics), and the
    // same for phi.
    void blendFlow(bool average);
    // v2412 porosity (constant/porosityProperties, JensenEtAl2014): the
    // Darcy-Forchheimer and added-mass terms, then the equation over the
    // pore volume (UEqnAddPorosity.H).
    void finishMomentumEquation(fv::fvVectorMatrix& UEqn) override;
    // rhoPhi /= interpolate(porosity), as alphaEqn.H after the advection.
    void porousRhoPhi();
    // porousCourantNo.H: the pore volume (alpha Courant in InterSolver).
    void courantNumber(scalar& mean, scalar& max) const override;
    // alpha from the mapped plicRDF planes after a refinement. Public for
    // nvcc device lambdas.
    void mapPlicAlpha();

protected:
    void readAlphaControls() override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;
    // v2412 interIsoFoam on a dynamicRefineFvMesh: the interface is
    // reconstructed before every mesh update, and its plicRDF planes are
    // mapped through a refinement (alpha rebuilt from them).
    void beforeMeshRefinement() override;
    void snapshotExtraData(std::vector<io::FieldData>& data) const override;

private:
    fv::IsoAdvection::Controls isoControls_;
    long long interfaceSurfaceStep_ = -1;  // time step of the interface surface's reconstruction
    std::unique_ptr<fv::IsoAdvection> iso_;
    // Outer-corrector start values (prevIter).
    Array<scalar> alphaPrev_, alphaPrevB_, phiPrev_;
    // v2412 with sub-cycles: alpha at the step start (written as <alpha>_0).
    std::vector<scalar> alphaStart_, alphaStartB_;
    Array<Vec3> UPrev_, UPrevB_;
    // Cell volumes at the start of the time step (moving mesh: V0).
    std::vector<scalar> isoV0_;
    bool writeIsoFields_ = false;  // v2412 writeFields
    bool plicMapPending_ = false;  // rebuilt after a refinement with mapped planes
    // v2412 porosity: the porosity field (0/porosity, written with the
    // results) and the JensenEtAl2014 coefficients.
    void readPorosity();
    std::unique_ptr<fv::volScalarField> porosity_;
    io::FieldData porosityData_;
    scalar porAlpha_ = 0, porBeta_ = 0, porD50_ = 0, porKC_ = 0, porGammaP_ = 0;
    std::string porCoeffsMissing_;  // porosityProperties without JensenEtAl2014Coeffs
};

// v2412 reconstructionSchemes output: with writeFields interfaceNormal.<phase>
// (area vectors) and interfaceCentre.<phase> of the last reconstruction
// (calculated fields with zero patch values); with plicRDF always RDF.
void appendIsoInterfaceFields(const fv::FvContext& ctx, const fv::IsoAdvection& iso, const std::string& phase,
                              bool writeFields, std::vector<io::FieldData>& data);

// v2412 `reconstructionScheme` (isoAlpha, gradAlpha, plicRDF and the
// plicRDF controls) of the alpha solver dictionary into controls; refuses
// the others. plicRDF on contact-angle walls is refused by
// refuseIsoContactAngle once the alpha field exists.
void readIsoReconstructionScheme(const io::Dictionary& alphaDict, fv::IsoAdvection::Controls& controls);
void refuseIsoContactAngle(const fv::IsoAdvection::Controls& controls, const fv::volScalarField& alpha);

}  // namespace vela::solvers
