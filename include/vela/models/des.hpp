// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Detached-eddy simulation models (OpenFOAM LESModels of the DES family):
// Spalart-Allmaras DES/DDES and k-omega SST DES/DDES. They are selected with
// simulationType LES and use the LES filter width (`delta`).

#include <string>

#include "vela/io/case.hpp"
#include "vela/models/ras.hpp"

namespace vela::models {

// SpalartAllmarasDES (Spalart et al. 1997, with the ft2 term and the
// low-Reynolds-number correction psi) and SpalartAllmarasDDES (Spalart et
// al. 2006: delayed DES with the shielding function fd).
class SpalartAllmarasDES : public SpalartAllmaras {
public:
    SpalartAllmarasDES(const ModelContext& mc, const io::TurbulenceProperties& props, bool delayed);
    std::string type() const override { return delayed_ ? "SpalartAllmarasDDES" : "SpalartAllmarasDES"; }
    void correct(bool finalIter) override;

    struct DesCoeffs {
        scalar CDES, ck, Ct3, Ct4, fwStar, Cd1, Cd2;
        bool lowReCorrection, delayed;
    };

private:
    bool delayed_;
    DesCoeffs d_{};
    Array<scalar> delta_;  // LES filter width [nCells]
};

// kOmegaSSTDES (Strelets 2001) and kOmegaSSTDDES (Gritskevich et al. 2012):
// k dissipation sqrt(k)^3/dTilda with dTilda = min(CDES delta, lRAS)
// (delayed by fd in DDES), and no production limiter in the omega equation.
class KOmegaSSTDES : public KOmegaSST {
public:
    KOmegaSSTDES(const ModelContext& mc, const io::TurbulenceProperties& props, bool delayed);
    std::string type() const override { return delayed_ ? "kOmegaSSTDDES" : "kOmegaSSTDES"; }
    void epsilonByk(const fv::volScalarField& F1, const fv::volTensorField& gradU, Array<scalar>& out) const override;

private:
    bool delayed_;
    scalar kappa_ = 0.41, CDESkom_ = 0.82, CDESkeps_ = 0.60, Cd1_ = 20, Cd2_ = 3;
    Array<scalar> delta_;
};

}  // namespace vela::models
