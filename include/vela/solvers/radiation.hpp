// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Thermal radiation of the compressible and buoyant solvers
// (constant/radiationProperties, OpenFOAM's radiationModel):
//
//   radiation on; radiationModel P1; solverFreq 1;
//   absorptionEmissionModel constantAbsorptionEmission;
//   constantAbsorptionEmissionCoeffs { absorptivity ...; emissivity ...; E ...; }
//
// P1: the incident radiation G solves
//   laplacian(gammaRad, G) - a G = -4 e sigma T^4 - E,  gammaRad = 1/(3a + sigmaEff),
// with MarshakRadiation(FixedTemperature) walls (emissivity from
// constant/boundaryRadiationProperties), and the energy equation gets
//   Sh = Ru - fvm::Sp(4 Rp T^3/Cpv, he) - Rp T^3 (T - 4 he/Cpv),
//   Ru = a G - E, Rp = 4 e sigma.
// The wall heat flux qr = -gammaRad snGrad(G) is written with G and a.
// G is solved after the energy equation (and the thermo update) on the
// first iteration and then every solverFreq time steps or iterations.
//
// fvDOM (radiationModel fvDOM; fvDOMCoeffs { nPhi; nTheta; tolerance;
// maxIter; }): discrete ordinates, one intensity field ILambda_<i>_0 per
// ray with greyDiffusiveRadiation walls; see docs/heat-transfer.md.
//
// viewFactor: grey surface-to-surface exchange between the agglomerated
// walls (constant[/<region>]/finalAgglom, globalFaceFaces, F of OpenFOAM's
// faceAgglomerate and viewFactorsGen); qr on greyDiffusiveRadiationViewFactor
// patches, no gas source.
//
// solarLoad: direct, sky-diffuse and ground-reflected sunlight per band on
// the walls (qr, qprimaryRad_<band>) with v1912's shading rays; no gas
// source, single-region solvers only.
//
// laserDTRM: a laser beam as discrete transfer rays tracked through the
// cells (laser_dtrm.cpp); its absorbed power Q is the energy source.

#include <functional>
#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_matrix.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/linalg/solver.hpp"

namespace vela::thermo {
class FluidThermo;
}

namespace vela::solvers {

class Radiation {
public:
    // constant[/<region>]/radiationProperties; null when the file is absent,
    // radiation is off or the model is none. Refuses other models.
    static std::unique_ptr<Radiation> New(const fv::FvContext& ctx, const io::Case& c, const fv::FvSchemes& schemes,
                                          const std::string& startTime, thermo::FluidThermo& thermo, std::ostream& log);
    // v1912/v2412/v2606 build the named model even with `radiation off;`
    // (only its solve is switched off): P1 reads G (MUST_READ) and writes
    // it back unchanged. New keeps that G for the mesh, and the solvers
    // write it with their fields, so OpenFOAM can continue from them.
    static std::vector<io::FieldData> inactiveWriteData(const fv::FvContext& ctx);
    virtual ~Radiation() = default;

    // radiation->correct(): solves on the first call and every solverFreq
    // time indices (solver "GFinal" on the final outer corrector of a
    // transient step).
    void correct(long long timeIndex, bool finalIter);
    // EEqn == radiation->Sh(thermo, he).
    virtual void addSh(fv::fvScalarMatrix& E) const = 0;
    // Fields written at write times (the model's, then soot).
    std::vector<io::FieldData> writeData() const;
    // Radiative heat flux on the boundary faces (qr), for coupled walls.
    virtual const fv::volScalarField& qr() const = 0;
    // The incident radiation G of P1 and fvDOM (null for other models), for
    // function objects that look it up by name.
    virtual const fv::volScalarField* G() const { return nullptr; }
    // Logs (and records for residualControl) the solves of G or the rays;
    // without one they go to the log stream.
    using SolveLogger = std::function<void(const std::vector<linalg::SolverPerformance>&)>;
    void setSolveLogger(SolveLogger f) { logger_ = std::move(f); }
    // The heat release rate field Qdot [W/m^3] that
    // greyMeanAbsorptionEmission's EhrrCoeff turns into emission (v1912
    // looks it up by name; without it E is zero).
    void setHeatRelease(const fv::volScalarField* Qdot) { Qdot_ = Qdot; }
    // P1 with cloudAbsorptionEmission (alone or as binaryAbsorptionEmission's
    // second model) and cloudScatter: the clouds whose parcels absorb and
    // emit, and their per-cell absorption aDisp = sum ap [1/m] and emission
    // EDisp = 4 sum Ep [W/m3] of the current step (set before correct()).
    // v1912's ThermoCloud::sigmap() is always zero, so cloudScatter adds
    // nothing.
    virtual const std::vector<std::string>& cloudNames() const {
        static const std::vector<std::string> none;
        return none;
    }
    // The incident radiation G (P1; null for the other models).
    virtual const fv::volScalarField* incidentRadiation() const { return nullptr; }
    void setDispersed(const Array<scalar>* aDisp, const Array<scalar>* EDisp) {
        aDisp_ = aDisp;
        EDisp_ = EDisp;
    }
    // The emissivity of the walls whose boundaryRadiationProperties take it
    // from the solid region behind them (opaqueDiffusive with
    // solidAbsorption), per face of the patch; host values.
    using WallEmissivityFn = std::function<std::vector<double>(label patchi)>;
    void setWallEmissivity(WallEmissivityFn f) { wallEmissivity_ = std::move(f); }
    // The solver's volScalarFields by name (null if none): the phase
    // fractions that localDensityAbsorptionEmission looks up.
    using FieldLookup = std::function<const fv::volScalarField*(const std::string&)>;
    void setFieldLookup(FieldLookup f) { fieldLookup_ = std::move(f); }
    // Files other than fields written at write times into <case>/<time>
    // (laserDTRM's DTRMCloud).
    virtual void writeFiles(const std::string& /*timeDir*/, int /*precision*/) const {}

    // sootModel mixtureFractionSoot<...> (v1912): an output field
    // soot = sootMax mapField/mapFieldMax, set after every correct(); it
    // does not enter the radiation. The solver of a singleStepReactingMixture
    // supplies sootMax and mapFieldMax from its reaction (setSootSource);
    // other solvers refuse it at the first correct().
    struct SootSettings {
        double nuSoot = 0, Wsoot = 0;
        std::string mappingField;  // empty: the first product of the reaction
    };
    const SootSettings* soot() const { return sootOn_ ? &soot_ : nullptr; }
    void setSootSource(const fv::volScalarField& mapField, double sootMax, double mapFieldMax);

protected:
    const fv::volScalarField* Qdot_ = nullptr;
    WallEmissivityFn wallEmissivity_;
    FieldLookup fieldLookup_;
    const Array<scalar>*aDisp_ = nullptr, *EDisp_ = nullptr;

    explicit Radiation(long long solverFreq) : solverFreq_(solverFreq) {}
    virtual void calculate(bool finalIter) = 0;
    virtual std::vector<io::FieldData> modelWriteData() const = 0;
    void logSolve(const std::vector<linalg::SolverPerformance>& perfs, std::ostream& log, int precision) const;

private:
    void initSoot(const fv::FvContext& ctx, const io::Case& c, const std::string& startTime, const io::Dictionary& dict,
                  std::ostream& log);
    void correctSoot();

    long long solverFreq_ = 1;
    bool first_ = true;
    SolveLogger logger_;
    bool sootOn_ = false;
    SootSettings soot_;
    io::FieldData sootData_;
    std::unique_ptr<fv::volScalarField> sootField_;
    std::vector<char> sootKeep_;  // per patch: 1 keeps its value (fixedValue)
    const fv::volScalarField* sootMap_ = nullptr;
    double sootMax_ = 0, sootMapMax_ = 1;
};

// Stefan-Boltzmann constant as OpenFOAM computes it from the constants of
// its etc/controlDict (k 1.38065e-23, h 6.62607e-34, c 2.99792e8).
double stefanBoltzmann();

}  // namespace vela::solvers
