// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// N incompressible, isothermal, immiscible phases with volume-of-fluid
// interfaces (OpenFOAM multiphaseInterFoam), on a static mesh. Every phase
// has its own phase fraction alpha.<phase>, advanced by explicit MULES with
// pairwise interface compression; the limited corrections are made to sum
// to zero over the phases (MULES::limitSum), and the phase fractions are
// rescaled to sum to one. Surface tension acts between each pair of phases
// with its own sigma. The momentum and p_rgh equations are interFoam's on
// the mixture density and viscosity; see docs/multiphase.md.

#include <map>
#include <string>
#include <utility>
#include <vector>

#include "vela/solvers/inter.hpp"

namespace vela::solvers {

class MultiphaseInterSolver : public InterSolver {
public:
    MultiphaseInterSolver(const std::string& caseDir, std::ostream& log);
    ~MultiphaseInterSolver() override;

    void step() override;

    label nPhases() const { return static_cast<label>(phases_.size()); }
    const fv::volScalarField& alpha(label i) const { return *phases_[static_cast<std::size_t>(i)].alpha; }
    const std::string& phaseName(label i) const { return phases_[static_cast<std::size_t>(i)].name; }
    const fv::volScalarField& alphas() const { return *alphas_; }

    // Building blocks. Public because nvcc does not allow device lambdas in
    // private or protected member functions.

    // multiphaseMixture::solve: the phase fractions (sub-cycled), rhoPhi
    // and the mixture viscosity.
    void solveMixture();
    virtual void solveAlphas(scalar dt);
    // The limited high-order corrections of every phase's flux (the first
    // part of solveAlphas): flux(phi, alpha_i) plus the pairwise
    // compression, MULES-limited to [0, 1], then limitSum over the phases.
    std::vector<fv::surfaceScalarField> limitedCorrections(scalar dt);
    // alphaPhi_i = corr_i + upwind flux of alpha_i, in place.
    void addUpwindFlux(label i, fv::surfaceScalarField& corr) const;
    // nHatfv(alpha_i, alpha_j) & Sf (with the contact-angle correction on
    // alpha_i's alphaContactAngle walls if asked), and the curvature -div of
    // the corrected one.
    // interpolate(grad(alpha_k)) and interpolate(alpha_k) of every phase,
    // computed once and shared by the pairs of one nHatf/curvature sweep
    // (the alphas must not change in between).
    struct AlphaFaces {
        std::vector<fv::surfaceVectorField> gradf;
        std::vector<fv::surfaceScalarField> af;
    };
    AlphaFaces alphaFaces() const;
    // The phase fraction the interface normals are made of: alpha_k, or its
    // copy limited to [0, 1] (cells and patches) with limitedNormals_.
    fv::volScalarField normalAlpha(label k) const;
    bool limitedNormals_ = false;  // icoReactingMultiphaseInterFoam since v2206
    fv::surfaceScalarField nHatf(label i, label j, bool contactAngle = false, const AlphaFaces* faces = nullptr) const;
    fv::volScalarField curvature(label i, label j, const AlphaFaces* faces = nullptr) const;
    void updateRho() override;
    void correctMixture() override;
    void calcAlphas();
    fv::surfaceScalarField pRghFaceForce() const override;
    void alphaCourantNumber(scalar& mean, scalar& max) const override;
    void logPhaseFractions(const Array<scalar>& sumAlpha);
    void flushPhaseFractions();
    void initMultiphaseFields();
    // alpha.<phase> of every phase (with their alphaContactAngle angles),
    // alpha1, alphas and deltaN.
    void readPhaseFractions();

protected:
    // For a derived solver (compressibleMultiphaseInterFoam): only the
    // common set-up runs; the derived solver reads its phases with
    // readPhaseFractions(), readSigmas() and readMultiphaseControls().
    MultiphaseInterSolver(const std::string& caseDir, std::ostream& log, DeferSetup d);
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;

    // sigmas ( (a b) value ... ) of `d`, checked against the phases.
    void readSigmas(const io::Dictionary& d, const std::string& file);
    // fvSolution alpha controls: nAlphaSubCycles, cAlpha, each phase's MULES.
    void readMultiphaseControls();

    struct ThetaProps {
        std::string first;  // the pair as written: (first other)
        scalar theta0 = 90, uTheta = 0, thetaA = 0, thetaR = 0;
    };
    struct Phase {
        std::string name;
        scalar rho = 0, nu = 0;
        io::FieldData data;
        std::unique_ptr<fv::volScalarField> alpha;
        fv::mules::Controls mules;
        Array<scalar> old;        // value at the start of the (sub-)step
        Array<scalar> updatable;  // 1 on boundary faces the drift correction updates (built once)
        // alphaContactAngle angles per patch, by interface.
        std::vector<std::map<std::pair<std::string, std::string>, ThetaProps>> theta;
    };
    scalar sigma(label i, label j) const;

    std::vector<Phase> phases_;
    std::map<std::pair<std::string, std::string>, scalar> sigmas_;
    std::unique_ptr<fv::volScalarField> alphas_;

private:
    void readMultiphase();

    Array<scalar> fractionStats_;  // pending logPhaseFractions results (SumsMaxes<2> each)
    label pendingFractions_ = 0;
    Array<scalar> phicMax_;  // device-resident max |phi/|Sf|| (SumsMaxes<0>)
};

}  // namespace vela::solvers
