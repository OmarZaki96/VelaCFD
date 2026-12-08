// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// shallowWaterFoam (OpenFOAM v1912): transient inviscid shallow-water
// equations with rotation, PIMPLE on the depth h and the momentum hU.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "vela/solvers/incompressible.hpp"

namespace vela::solvers {

// Solved fields: h (depth) and hU (velocityName), with phi the flux of hU.
// The bed height h0 is read from constant/h0 if present (else 0). Writes h,
// hU, phi, U = hU/h and hTotal = h + h0.
class ShallowWaterSolver : public IncompressibleSolver {
public:
    ShallowWaterSolver(const std::string& caseDir, std::ostream& log);
    int run() override;
    // One time step: the PIMPLE outer and pressure correctors.
    void step();

    const fv::volScalarField& h() const { return *h_; }

    // Algorithm pieces (public: nvcc allows no device lambdas in private
    // member functions).
    // h + h0 with the boundary values summed (a calculated field).
    fv::volScalarField depthPlusBed() const;
    // HbyA = rAU (H - F ^ hU), the boundary values as OpenFOAM's field
    // assignment leaves them (see shallow_water.cpp).
    fv::volVectorField hbyA(const fv::fvVectorMatrix& hUEqn, const fv::volScalarField& rAU) const;
    void correctHeight(fv::fvVectorMatrix& hUEqn, bool finalOuter, bool finalCorr, label nNonOrth);
    // hU -= (gHat & hU) gHat on 3D meshes.
    void constrainToSurface();
    void updateDerived();
    void logCourant() const;

protected:
    const fv::volScalarField* findExtraScalarField(const std::string& name) const override;
    void extraWriteData(std::vector<io::FieldData>& data) const override;

private:
    io::FieldData hData_, hTotalData_;
    bool hTotalFromFile_ = false;
    std::unique_ptr<fv::volScalarField> h_, h0_, hTotal_;
    std::unique_ptr<fv::volVectorField> Uplain_;  // U = hU/h
    Vec3 F_{};       // Coriolis vector ((2 Omega) & gHat) gHat
    Vec3 gHat_{};
    scalar magg_ = 0;
};

}  // namespace vela::solvers
