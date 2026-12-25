// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Detached-eddy simulation models (OpenFOAM LESModels of the DES family):
// Spalart-Allmaras DES/DDES/IDDES and k-omega SST DES/DDES/IDDES. They are
// selected with simulationType LES and use the LES filter width (`delta`;
// IDDESDelta for the IDDES variants).

#include <memory>
#include <string>

#include "vela/io/case.hpp"
#include "vela/models/ras.hpp"

namespace vela::models {

class VanDriestDelta;
class VorticityDelta;

// DES (Spalart et al. 1997, Strelets 2001), delayed DES (Spalart et al. 2006,
// Gritskevich et al. 2012) and improved delayed DES (Shur et al. 2008).
enum class DesMode { DES, DDES, IDDES };

// Coefficients of the IDDES blending functions.
struct IddesCoeffs {
    scalar Cdt1, Cdt2, Cl, Ct;
    bool fe = true;  // v2412 `fe false`: lerp(lLES, lRAS, fdTilda) (Gritskevich et al. 2011)
};

// SpalartAllmarasDES (with the ft2 term and the low-Reynolds-number
// correction psi), SpalartAllmarasDDES (shielding function fd) and
// SpalartAllmarasIDDES (blending of the RAS and LES length scales with fB,
// fdt and the elevating function fe).
class SpalartAllmarasDES : public SpalartAllmaras {
public:
    SpalartAllmarasDES(const ModelContext& mc, const io::TurbulenceProperties& props, DesMode mode);
    ~SpalartAllmarasDES() override;
    std::string type() const override;
    // The wall distance (SpalartAllmaras) and the LES deltas follow the mesh.
    void meshMoved() override;
    void correct(bool finalIter) override;
    bool lesRegion(scalar* out) const override;
    bool desFd(scalar* out, scalar* boundary) const override;
    const Array<scalar>* lesDeltaField(const std::string& name) const override {
        if (name == "delta") return &delta_;
        return name == "hmax" && hmax_.size() > 0 ? &hmax_ : nullptr;
    }

    struct DesCoeffs {
        scalar CDES, ck, Ct3, Ct4, fwStar, Cd1, Cd2;
        bool lowReCorrection;
        // OpenFOAM v2412 builds the DES models on SpalartAllmarasBase: the
        // ft2 trip term only with `ft2 true` (v1912 always has it).
        bool ft2 = true;
        // v2412 useSigma: the sigma-model strain (Ctrans) in Stilda where
        // the model is in LES mode.
        bool useSigma = false;
        scalar Ctrans = 67.7;
        // v2412 IDDES `fe false`: the Gritskevich et al. (2011) form.
        bool fe = true;
        // v2412 SpalartAllmarasDDES `shielding ZDES2020` (Deck & Renard):
        // fd is reduced by the nuTilda and vorticity wall-normal gradients.
        bool zdes = false, usefP2 = false;
        scalar Cd3 = 25, Cd4 = 0.03, betaZDES = 2.5;
        // psi without the low-Re correction: 1 in v1912, 0 in v2412 (its
        // psi field starts at zero and only the correction fills it).
        scalar psiUncorrected = 1;
        DesMode mode;
        IddesCoeffs iddes;
    };

private:
    DesMode mode_;
    io::Dictionary les_;  // the LES dictionary (delta entries)
    DesCoeffs d_{};
    Array<scalar> delta_;  // LES filter width [nCells]
    Array<scalar> hmax_;   // IDDES: the hmax of IDDESDelta [nCells]
    std::unique_ptr<VanDriestDelta> vanDriest_;  // delta vanDriest
    std::unique_ptr<VorticityDelta> vortDelta_;  // delta DeltaOmegaTilde or SLADelta (v2412)
    void updateVorticityDelta();
    Array<Vec3> wallN_;  // ZDES2020: wallDist n [nCells]

public:
    // ZDES2020: grad(nuTilda) & n and grad(mag(curl(U))) & n per cell.
    // (Public: CUDA device lambdas need a public enclosing function.)
    void zdesTerms(Array<scalar>& gn, Array<scalar>& gw) const;
};

// kOmegaSSTDES, kOmegaSSTDDES and kOmegaSSTIDDES: k dissipation
// sqrt(k)^3/dTilda with dTilda = min(CDES delta, lRAS) (delayed by fd in
// DDES, blended as in Shur et al. 2008 in IDDES), and no production limiter
// in the omega equation.
class KOmegaSSTDES : public KOmegaSST {
public:
    KOmegaSSTDES(const ModelContext& mc, const io::TurbulenceProperties& props, DesMode mode);
    ~KOmegaSSTDES() override;
    std::string type() const override;
    // delta vanDriest is recomputed first (OpenFOAM LESModel::correct).
    void correct(bool finalIter) override;
    // The wall distance (kOmegaSST) and the LES deltas follow the mesh.
    void meshMoved() override;
    void epsilonByk(const fv::volScalarField& F1, const fv::volTensorField& gradU, Array<scalar>& out) const override;
    bool sigmaS2(const fv::volTensorField& gradU, fv::volScalarField& S2) const override;
    bool lesRegion(scalar* out) const override;
    bool lesRegionBoundary(scalar* boundary) const override;
    const Array<scalar>* lesDeltaField(const std::string& name) const override {
        if (name == "delta") return &delta_;
        return name == "hmax" && hmax_.size() > 0 ? &hmax_ : nullptr;
    }
    // Public only because they launch device lambdas (nvcc refuses extended
    // lambdas in private member functions).
    // F1 of the current k and omega (cells and boundary faces).
    void currentF1(fv::volScalarField& F1f) const;
    // dTilda per cell: out = sqrt(k)/dTilda (epsilonByk), or with region
    // the LES region neg(dTilda - lRAS).
    void dTildaCells(const fv::volScalarField& F1, const fv::volTensorField& gradU, Array<scalar>& out,
                     bool region) const;

private:
    DesMode mode_;
    bool useSigma_ = false;  // v2412
    scalar Ctrans_ = 60;
    io::Dictionary les_;  // the LES dictionary (delta entries)
    scalar kappa_ = 0.41, CDESkom_ = 0.82, CDESkeps_ = 0.60, Cd1_ = 20, Cd2_ = 3;
    IddesCoeffs iddes_{20, 3, 5, 1.87};
    Array<scalar> delta_;
    Array<scalar> hmax_;  // IDDES: the hmax of IDDESDelta [nCells]
    std::unique_ptr<VanDriestDelta> vanDriest_;  // delta vanDriest
    std::unique_ptr<VorticityDelta> vortDelta_;  // delta DeltaOmegaTilde or SLADelta (v2412)
    void updateVorticityDelta();
};

}  // namespace vela::models
