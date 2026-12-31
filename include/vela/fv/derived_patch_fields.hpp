// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Boundary conditions built on the basic ones of patch_fields.hpp. Each
// keeps the OpenFOAM type name and dictionary keywords, so case files carry
// over unchanged. Most are MixedPatchField specialisations whose updateCoeffs()
// recomputes refValue / valueFraction on the device; constructors only read
// settings and do host-side setup (nvcc does not allow device lambdas in
// constructors), the kernels live in free functions.

#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "vela/fv/coded_patch_function1.hpp"
#include "vela/fv/expr_patch_fields.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/patch_fields.hpp"

namespace vela::fv {

// totalPressure (incompressible, kinematic pressure):
//   p = p0 - 0.5 |U|^2 where the flux enters (phi < 0), p = p0 elsewhere.
// Keywords: p0 (uniform or per face), U (default U), phi (default phi).
class TotalPressurePatchField : public MixedPatchField<scalar> {
public:
    // uniform: uniformTotalPressure, p0 a Function1 of time.
    // rotating: rotatingTotalPressure, the velocity seen by the total
    // pressure is U + omega x (Cf - a (a.Cf)), omega a Function1 of time.
    TotalPressurePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec,
                            bool uniform = false, const char* typeName = nullptr, bool rotating = false);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
    const Array<scalar>& p0() const { return p0_; }
    // Pressure in Pa (variable-density solvers such as interFoam):
    // p0 - 0.5 rho |U|^2 on inflow, rho from the field named by the
    // condition's `rho` entry (default rho). OpenFOAM selects this form
    // from the field's dimensions; the solver calls it for such fields.
    void useDensity();
    const std::string& rhoName() const { return rhoName_; }

protected:
    // The total pressure used by the next update (fanPressure shifts it).
    Array<scalar>& p0Ref() { return p0_; }
    const std::string& phiName() const { return phiName_; }

private:
    Array<scalar> p0_;
    std::unique_ptr<Function1<scalar>> p0Fn_;  // uniformTotalPressure
    std::unique_ptr<Function1<Vec3>> omega_;   // rotatingTotalPressure
    Array<Vec3> Urot_;
    std::string UName_, phiName_, rhoName_, psiName_;
    scalar gamma_ = 1;
    bool density_ = false;
};

// fanPressure: totalPressure with p0 raised (direction in) or lowered
// (direction out) by the fan curve's pressure at the patch's volume flow
// rate (OpenFOAM's fanPressureFvPatchScalarField; the curve is an
// interpolationTable read with the openFoam reader).
class FanPressurePatchField : public TotalPressurePatchField {
public:
    FanPressurePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    std::vector<double> p0File_;
    std::vector<std::pair<double, double>> curve_;
    std::unique_ptr<Function1<scalar>> fanCurve_;  // v2412 fanCurve entry (no file)
    int dir_ = 1;                                  // 2*direction - 1: in -1, out +1
    bool nonDimensional_ = false;
    double rpm_ = 0, dm_ = 0;
};

// prghTotalHydrostaticPressure (fireFoam): p_rgh = ph_rgh - 0.5 rho |U|^2
// where the flux enters (ph_rgh is the hydrostatic p_rgh of fireFoam's
// hydrostatic initialisation; the condition's p0 is not used).
class PrghTotalHydrostaticPressurePatchField : public MixedPatchField<scalar> {
public:
    PrghTotalHydrostaticPressurePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    std::string UName_, phiName_, rhoName_, phRghName_;
};

// prghPressure (p_rgh solvers): the fixed value p_rgh = p - rho (g.Cf -
// ghRef) for a given static pressure p (keyword p, uniform or per face),
// with rho the patch values of the field named by `rho` (default rho) and
// g, ghRef the solver's gravity.
//
// prghTotalPressure (total = true): p_rgh = p0 - 0.5 rho (1 - pos0(phi))
// |U|^2 - rho (g.Cf - ghRef), keywords p0, U, phi, rho (defaults U, phi,
// rho).
// prghEntrainmentPressure (OpenFOAM 13, entrainment = true): p_rgh = p0 +
// rho 0.5 negPart(Un) |Un| - rho (g.Cf - ghRef), Un = phi/magSf (keywords
// p0, phi, rho).
// phaseHydrostaticPressure: mixed, the hydrostatic value pRefValue +
// rho g.(Cf - pRefPoint) weighted by the bounded phase fraction on the
// patch, zero gradient elsewhere (OpenFOAM's
// phaseHydrostaticPressureFvPatchScalarField).
// totalFlowRateAdvectiveDiffusive (the gas species on a pyrolysis
// region's mapped wall): constructed as OpenFOAM does (refValue 1, the
// file's value), so that a case whose gas is not solved can run; using it
// in an equation is not supported yet (its valueFraction needs the
// turbulence model's alphaEff).
// totalFlowRateAdvectiveDiffusive: a species entering with the flux phi at
// the mass fraction massFluxFraction (refValue), against its diffusion:
// valueFraction = 1/(1 + alphaEff*deltaCoeffs*magSf/max(|phi|, SMALL)),
// alphaEff = the registered thermo:alpha plus alphat.
class TotalFlowRateAdvectiveDiffusivePatchField : public MixedPatchField<scalar> {
public:
    TotalFlowRateAdvectiveDiffusivePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    std::string phiName_ = "phi";
    scalar massFluxFraction_ = 1;
};

// semiPermeableBaffleMassFraction (OpenFOAM's
// semiPermeableBaffleMassFractionFvPatchScalarField, a membrane between two
// baffle patches): mixed with refValue 0,
//   valueFraction = phi/(phi - deltaCoeffs*magSf*muEff),
//   refGradient   = -phiY/(magSf*muEff),
//   phiY = c*magSf*(Y_cell - Y_cell of the nearest face of samplePatch),
// muEff = mu + mut of the turbulence model (the registry's boundaryMuEff).
// c = 0 (the default) gives phiY 0. Serial runs only.
class SemiPermeableBaffleMassFractionPatchField : public MixedPatchField<scalar> {
public:
    SemiPermeableBaffleMassFractionPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
    // phiY of this patch from the cell values Y of its field, one value per
    // face (device).
    void phiY(const scalar* Y, scalar* out) const;

private:
    void buildSampling();

    scalar c_ = 0;
    std::string phiName_ = "phi", samplePatch_;
    Array<label> nbrFaces_;  // mesh face of the sampled face, per face
    Array<scalar> phiY_;
};

// semiPermeableBaffleVelocity: fixed value nf*sum_i(phiY_i)/(rho*magSf),
// the summed membrane fluxes of all species (their conditions on this
// patch must all be semiPermeableBaffleMassFraction).
class SemiPermeableBaffleVelocityPatchField : public MixedPatchField<Vec3> {
public:
    SemiPermeableBaffleVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    std::string rhoName_ = "rho";
    Array<scalar> sum_, part_;
};

// OpenFOAM 13's specieTransfer conditions (multicomponentFluid membrane):
// semiPermeableBaffleMassFraction sets mixed coefficients so that
// convection and diffusion together carry the specie flux phiYp through
// the face, phiYp = magSf/(1/c + 1/(DEff deltaCoeffs) + 1/(DEff
// deltaCoeffs)_nbr) (Yc - Yc_nbr) (mass fractions; computed once per time
// step); specieTransferVelocity is a fixed value whose normal component
// carries sum_i phiYp_i (inflow: fixed value, outflow: fixed gradient in
// convection), and specieTransferTemperature (calculated temperature) sets
// the energy's mixed coefficients from sum_i phiYp_i hei.
class SpecieTransferMassFraction13PatchField : public MixedPatchField<scalar> {
public:
    SpecieTransferMassFraction13PatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    // OpenFOAM's mixed snGrad: always from the coefficients (the inert
    // specie, never solved, keeps its constructed ones: zero).
    bool snGradFromValue() const override { return false; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
    // The specie mass flux through each face (device, patch size), from
    // the cell values Y of its field; computed at the first call of a time
    // step.
    const Array<scalar>& phiYp(const scalar* Y) const;

private:
    scalar c_ = 0;
    std::string phiName_ = "phi", UName_ = "U";
    Array<label> nbrFaces_;  // mesh face of the neighbour patch, per face
    mutable Array<scalar> phiYp_;
    mutable double phiYpTime_ = 0;
    mutable bool phiYpSet_ = false;
};

class SpecieTransferVelocity13PatchField : public MixedPatchField<Vec3> {
public:
    SpecieTransferVelocity13PatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
    void valueInternalCoeffs(Vec3* out) const override;
    void valueBoundaryCoeffs(const Vec3* internal, const Vec3* boundary, Vec3* out) const override;
    // sum_i phiYp_i (device, patch size).
    Array<scalar> phip() const;

private:
    const scalar* flux() const;
    std::string phiName_ = "phi", rhoName_ = "rho";
};

class SpecieTransferTemperature13PatchField : public MixedPatchField<scalar> {
public:
    SpecieTransferTemperature13PatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    // Calculated: the thermo sets the values from the energy.
    bool fixesValue() const override { return false; }
    bool assignable() const override { return true; }
    // calculated: snGrad = (value - cell) deltaCoeffs.
    bool snGradFromValue() const override { return true; }
    bool snGradZero() const override { return false; }
    void assign(const scalar* values, scalar* boundary) const override;
    void updateCoeffs(const PatchUpdateArgs& args) override;
    void evaluate(const scalar* internal, scalar* boundary) const override;
    // The energy's mixed coefficients (device, patch size), set by
    // updateCoeffs.
    const Array<scalar>& heValueFraction() const { return heVf_; }
    const Array<scalar>& heRefValue() const { return heRv_; }
    const Array<scalar>& heRefGrad() const { return heRg_; }

private:
    std::string phiName_ = "phi", UName_ = "U";
    Array<scalar> heVf_, heRv_, heRg_;
};

// mappedFlowRate: the velocity of the flux nbrPhi of a coupled region on
// the sampled patch, U = -nf*nbrPhi/magSf (divided by the face density
// when phi is a mass flux). The coupled region's solver provides the flux
// (FieldRegistry::setMappedFlux).
class MappedFlowRatePatchField : public MixedPatchField<Vec3> {
public:
    MappedFlowRatePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    std::string nbrPhiName_ = "phi", phiName_ = "phi", rhoName_ = "rho";
    Array<scalar> nbrPhi_;
};

// filmPyrolysisVelocityCoupled (fireFoam, a surface film over a pyrolysis
// region): alpha Us + (1 - alpha) (-phiGas/(rho magSf)) nf from the film's
// wet fraction and surface velocity and the pyrolysis gas flux.
class FilmPyrolysisVelocityPatchField : public MixedPatchField<Vec3> {
public:
    FilmPyrolysisVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    std::string phiName_ = "phi", rhoName_ = "rho";
};

class PhaseHydrostaticPressurePatchField : public MixedPatchField<scalar> {
public:
    PhaseHydrostaticPressurePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    std::string alphaName_;
    double rho_ = 0, pRefValue_ = 0;
    Vec3 pRefPoint_{};
};

class PrghPressurePatchField : public MixedPatchField<scalar> {
public:
    PrghPressurePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec, bool total = false,
                           bool entrainment = false);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    Array<scalar> p_;
    std::string rhoName_, UName_, phiName_;
    bool total_ = false, entrainment_ = false;
};

// prghPermeableAlphaTotalPressure (v2412): a mixed condition on p_rgh. The
// pressure equation sets it (updateSnGrad from constrainPressure, the same
// gradient as fixedFluxPressure): refValue = p0 - 0.5 rho neg(phi) |U|^2 -
// rho (g.Cf - ghRef), refGrad = that gradient and, with `alpha`, a value
// fraction 1 - pos(alpha - alphaMin) (fixed total pressure where the phase
// is below alphaMin, the fixed-flux gradient elsewhere). Until then it keeps
// refValue 1, refGrad 0 and valueFraction 0 (the dictionary constructor's),
// and its value is the file's.
class PrghPermeableAlphaTotalPressurePatchField : public MixedPatchField<scalar> {
public:
    PrghPermeableAlphaTotalPressurePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    // OpenFOAM's mixed snGrad comes from the coefficients.
    bool snGradFromValue() const override { return false; }
    // The coefficients change only in updateSnGrad.
    void updateCoeffs(const PatchUpdateArgs&) override {}
    // After the pressure equation wrote refGrad: the rest of the update.
    void updateSnGrad();

private:
    Array<scalar> p0_;
    std::unique_ptr<Function1<scalar>> p0Fn_;  // p given as a Function1
    std::string phiName_, rhoName_, UName_, alphaName_;
    double alphaMin_ = 1;
};

// copiedFixedValue (reactingEulerFoam): the boundary values of another
// registered field (sourceFieldName), copied at each update.
// entrainmentPressure (OpenFOAM 13): fixed value p0 + rho 0.5 negPart(Un)
// |Un| with Un = phi/|Sf| (divided by the face density for a mass flux);
// without the density for a kinematic pressure (no registered `rho` and a
// volumetric flux).
class EntrainmentPressurePatchField : public MixedPatchField<scalar> {
public:
    EntrainmentPressurePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    Array<scalar> p0_;
    std::string rhoName_, phiName_;
};

class CopiedFixedValuePatchField : public MixedPatchField<scalar> {
public:
    CopiedFixedValuePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    std::string source_;
};

// fixedMultiPhaseHeatFlux (reactingEulerFoam): the wall temperature at
// which the phases together take the heat flux q,
//   T = (1 - relax) T + relax max(Tmin, (q + A)/B),
//   A = sum_phases alpha kappaEff deltaCoeffs T_P, B = sum alpha kappaEff
//   deltaCoeffs (relax default 1, Tmin 273). The sums need the phase
// system, so the solver sets `update`, which gets q and writes the new
// values into refValue().
class FixedMultiPhaseHeatFluxPatchField : public MixedPatchField<scalar> {
public:
    FixedMultiPhaseHeatFluxPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
    const Array<scalar>& q() const { return q_; }
    scalar relax() const { return relax_; }
    scalar Tmin() const { return Tmin_; }
    std::function<void(FixedMultiPhaseHeatFluxPatchField&)> update;

private:
    Array<scalar> q_;
    scalar relax_ = 1, Tmin_ = 273;
};

// totalTemperature (OpenFOAM totalTemperatureFvPatchScalarField):
//   T = T0/(1 + 0.5 psi (gamma-1)/gamma |U|^2) where the flux enters
//   (phi < 0), T = T0 elsewhere. Keywords: T0, gamma, U, phi, psi
//   (defaults U, phi, thermo:psi).
class TotalTemperaturePatchField : public MixedPatchField<scalar> {
public:
    TotalTemperaturePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    Array<scalar> T0_;
    std::string UName_, phiName_, psiName_;
    scalar gamma_ = 1;
};

// A condition with a source on its face cells (OpenFOAM v2412's
// boundarySourcePatch, read by the patchCellsSource fvOption): per face, a
// rate per unit volume of the face cell.
class BoundarySourcePatch {
public:
    virtual ~BoundarySourcePatch() = default;
    virtual Array<scalar> patchSource() const = 0;
};

// speciesSorption (v2412): zeroGradient mass fraction of a specie adsorbed
// by the patch (Langmuir equilibrium cEq = max kl X p/(1 + kl X p), X the
// face cells' mole fraction, PseudoFirstOrder kinetics dfldp = kabs (cEq -
// mass), mass += dfldp dt at every update, as OpenFOAM: once per equation
// built on the field and at every evaluation after one). The source on the
// face cells is -dfldp (thickness magSf rhoS) W 1e-3/V [kg/m3/s].
class SpeciesSorptionPatchField : public MixedPatchField<scalar>, public BoundarySourcePatch {
public:
    SpeciesSorptionPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    ~SpeciesSorptionPatchField() override;
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
    void evaluate(const scalar* internal, scalar* boundary) const override;
    bool batchableEvaluate() const override { return false; }
    std::vector<std::pair<std::string, std::string>> stateEntries() const override;
    Array<scalar> patchSource() const override;
    const Array<scalar>& mass() const { return mass_; }
    // Public: nvcc needs an extended __device__ lambda's enclosing function to be.
    void update(const scalar* internal) const;

private:
    std::string fieldName_, pName_ = "p";
    scalar kabs_ = 1, kl_ = 0, max_ = 1, rhoS_ = 0;
    bool allowDesorption_ = true;  // OpenFOAM v2606
    Array<scalar> thickness_;
    Array<label> cells_;
    mutable Array<scalar> dfldp_, mass_;
    mutable bool updated_ = false;
};

// enthalpySorption (v2412): zeroGradient temperature of a patch whose
// speciesSorption specie releases dhdt per kg (estimated -C Hvap, or
// calculated from the enthalpyTable Function1 of the adsorbed mass); the
// source on the face cells is (dhdt + Hs(p, T)) times the specie's source.
class EnthalpySorptionPatchField : public MixedPatchField<scalar>, public BoundarySourcePatch {
public:
    EnthalpySorptionPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
    std::vector<std::pair<std::string, std::string>> stateEntries() const override;
    Array<scalar> patchSource() const override;

private:
    const SpeciesSorptionPatchField& specie() const;
    void update() const;

    bool calculated_ = true, includeHs_ = true;
    scalar C_ = 0, Hvap_ = 0;
    std::string speciesName_, pName_ = "p", TName_ = "T";
    std::unique_ptr<Function1<scalar>> table_;
    mutable std::vector<scalar> dhdt_;
};

// syringePressure: the pressure of a syringe of volume Vs(t) (piston area
// Ap, speed Sp, accelerating over [tas, tae], decelerating over [tds, tde])
// holding the gas mass ams, which changes with the patch flux:
// p = (psI VsI + ams/psi)/Vs(t). As v1912 the flux is summed over the
// local faces only (not over processors).
class SyringePressurePatchField : public MixedPatchField<scalar> {
public:
    SyringePressurePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;
    std::vector<std::pair<std::string, std::string>> stateEntries() const override;
    double Vs(double t) const;

    double Ap_ = 0, Sp_ = 0, VsI_ = 0, tas_ = 0, tae_ = 0, tds_ = 0, tde_ = 0, psI_ = 0, psi_ = 0, ams_ = 0, ams0_ = 0;
    std::string phiName_ = "phi";
    long long timeIndex_ = -1;
};

// inletOutletTotalTemperature: inletOutlet whose inflow value is the
// totalTemperature value T0/(1 + 0.5 psi (gamma-1)/gamma |U|^2).
class InletOutletTotalTemperaturePatchField : public MixedPatchField<scalar> {
public:
    InletOutletTotalTemperaturePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;

    Array<scalar> T0_;
    std::string UName_, psiName_;
    scalar gamma_ = 1;
};

// fixedPressureCompressibleDensity (cavitatingFoam's rho): fixed value
// rholSat + psil (p - pSat) from the pressure's patch values and
// constant/thermodynamicProperties, at every update (as v1912).
class FixedPressureCompressibleDensityPatchField : public MixedPatchField<scalar> {
public:
    FixedPressureCompressibleDensityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    std::string pName_ = "p";
    bool haveConstants_ = false;
    scalar rholSat_ = 0, pSat_ = 0, psil_ = 0;
};

// uniformDensityHydrostaticPressure: fixed value pRefValue + rho g.(Cf -
// pRefPoint). Starts from the file's value when there is one.
class UniformDensityHydrostaticPressurePatchField : public MixedPatchField<scalar> {
public:
    UniformDensityHydrostaticPressurePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return fromFile_; }
    bool updateOnConstruction() const override { return !fromFile_; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

    double rho_ = 0, pRefValue_ = 0;
    Vec3 pRefPoint_{};
    bool fromFile_ = false;
};

// outletMappedUniformInletHeatAddition (temperature): a fixed value equal
// to the flux-weighted mean T of `outletPatch` plus Q/(sum(phi) <Cp>)
// (<Cp> the plain mean over the outlet faces), clipped to [TMin, TMax];
// the area-weighted outlet mean while the outlet flux is not positive.
class OutletMappedUniformInletHeatAdditionPatchField : public MixedPatchField<scalar> {
public:
    OutletMappedUniformInletHeatAdditionPatchField(const FvContext& ctx, label patchi,
                                                   const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    label outlet_ = -1;
    std::string phiName_;
    double Q_ = 0, TMin_ = 0, TMax_ = 0;
};

// meanInletOutlet (OpenFOAM 14, scalar): inletOutlet whose inlet value is
// the area-weighted mean of the patch's cell values, clamped to [0, 1],
// recomputed at every update (a value entry only sets the start value).
class MeanInletOutletPatchField : public MixedPatchField<scalar> {
public:
    MeanInletOutletPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;
};

// wallHeatTransfer (temperature): a mixed condition towards the ambient
// temperature Tinf through a wall heat transfer coefficient alphaWall:
// refValue = Tinf, refGradient 0, valueFraction = 1/(1 + kappaEff
// deltaCoeffs/alphaWall), kappaEff = Cp (alpha + alphat) on the face.
class WallHeatTransferPatchField : public MixedPatchField<scalar> {
public:
    WallHeatTransferPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return valueGiven_; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    bool valueGiven_ = false;
    Array<scalar> alphaWall_;
};

// lumpedMassWallTemperature outside multi-region cases (the multi-region
// solvers update it themselves): a wall of lumped heat capacity mass*Cp
// whose uniform temperature changes once per time step, at the first update
// of the step, by Tp -= Q/(mass Cp) deltaT with Q = gSum(kappaEff snGrad(T)
// magSf); then refValue = Tp, refGrad 0, valueFraction 1. kappaEff is the
// fluid's (kappaMethod fluidThermo).
class LumpedMassWallTemperaturePatchField : public MixedPatchField<scalar> {
public:
    LumpedMassWallTemperaturePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    scalar mass_ = 0, Cp_ = 0;
    long long timeIndex_ = -1;
};

// externalWallHeatFluxTemperature outside multi-region cases (the
// multi-region solvers update it themselves): a wall given a power Q (W, a
// Function1 of time, spread over the patch area), a flux q (W/m^2) or a heat
// transfer coefficient h to an ambient Ta through optional layers
// (thicknessLayers/kappaLayers). Every update recomputes the coefficients
// from the fluid's kappaEff on the face (kappaMethod fluidThermo): power and
// flux give refGrad = q/kappaEff and valueFraction 0; coefficient gives
// hp = 1/(1/h + sum t/k), refValue Ta, refGrad 0 and valueFraction
// hp/(hp + kappaEff deltaCoeffs).
class ExternalWallHeatFluxTemperaturePatchField : public MixedPatchField<scalar> {
public:
    ExternalWallHeatFluxTemperaturePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;
    // qrPrevious when qr is not none (written back for restarts).
    std::vector<std::pair<std::string, std::string>> stateEntries() const override;

private:
    int mode_ = 0;  // 0 power, 1 flux, 2 coefficient
    // The radiative flux qr (a radiation model's field) relaxed against its
    // value at the previous update: qr = r*qr + (1 - r)*qrPrevious.
    std::string qrName_ = "none";
    scalar qrRelaxation_ = 1;
    Array<scalar> qrPrevious_;
    std::unique_ptr<Function1<scalar>> Q_, Ta_;
    // OpenFOAM 13/14: q (and OpenFOAM 13's h) as Function1s of time.
    std::unique_ptr<Function1<scalar>> qF1_, hF1_;
    Array<scalar> q_, h_;
    // OpenFOAM v2412: h is a PatchFunction1; a coded one is evaluated at
    // every update (it may look up the temperature itself).
    std::unique_ptr<CodedPatchFunction1<scalar>> hCoded_;
    std::string fieldName_;
    scalar area_ = 0, solidRes_ = 0;
    scalar emissivity_ = 0, relaxation_ = 1;
    // A restart (refValue/refGradient/valueFraction written): OpenFOAM keeps
    // the written face values until the first update, which then relaxes
    // against the written coefficients. They wait here until that update.
    bool pendingCoeffs_ = false;
    // OpenFOAM 13/14 externalTemperature: Q, q and h combine.
    bool foundation_ = false;
    std::vector<scalar> pendRefValue_, pendRefGrad_, pendValueFraction_;
};

// partialSlip (vectors): value = valueFraction*refValue + (1 -
// valueFraction)*(I - nn).U_P, a blend of a fixed value and slip; the
// coefficients are those of OpenFOAM's transformFvPatchField with
// snGradTransformDiag = valueFraction + (1 - valueFraction)*|n|.
// Keywords: valueFraction (required), refValue (default 0).
class PartialSlipPatchField : public PatchField<Vec3> {
public:
    PartialSlipPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec,
                          std::string typeName = "partialSlip");
    std::string type() const override { return typeName_; }
    bool assignable() const override { return false; }
    void evaluate(const Vec3* internal, Vec3* boundary) const override;
    void valueInternalCoeffs(Vec3* out) const override;
    void valueBoundaryCoeffs(const Vec3* internal, const Vec3* boundary, Vec3* out) const override;
    void gradientInternalCoeffs(Vec3* out) const override;
    void gradientBoundaryCoeffs(const Vec3* internal, const Vec3* boundary, Vec3* out) const override;
    Array<Vec3>& refValue() { return refValue_; }
    Array<scalar>& valueFraction() { return valueFraction_; }

protected:
    std::string typeName_;
    Array<Vec3> refValue_;
    Array<scalar> valueFraction_;
};

// maxwellSlipU (rarefied gas walls, rhoCentralFoam): partialSlip with
//   C1 = sqrt(psi pi/2) (2 - sigma)/sigma, nu = mu/rho,
//   valueFraction = 1/(1 + deltaCoeffs C1 nu),
//   refValue = Uwall - thermal creep 3 nu/(4 T) (I - nn).grad(T)
//              - curvature C1/rho (I - nn).(n.tauMC).
// Keywords: accommodationCoeff (sigma), Uwall, thermalCreep, curvature
// (default on), T, rho, psi, mu, tauMC (defaults T, rho, thermo:psi,
// thermo:mu, tauMC). Starts from the file's value, refValue and
// valueFraction.
class MaxwellSlipUPatchField : public PartialSlipPatchField {
public:
    MaxwellSlipUPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    bool initialValueFromFile() const override { return valueGiven_; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    bool valueGiven_ = false;
    std::string TName_, rhoName_, psiName_, muName_, tauMCName_;
    scalar accommodationCoeff_ = 1;
    Array<Vec3> Uwall_;
    bool thermalCreep_ = true, curvature_ = true;
    long long startIndex_ = 0;
};

// JohnsonJacksonParticleSlip (granular phase walls, kinetic theory): a
// partialSlip whose value fraction c/(c + deltaCoeffs) follows the phase's
// kinetic theory state, c = pi alpha gs0 specularity sqrt(3 Theta)/
// max(6 (nut - nuFric) alphaMax, SMALL), from the phase's registered
// alpha, gs0, nut, nuFric and Theta (alpha when there is no Theta) on the
// patch. The solver sets alphaMax (the kineticTheory coefficient).
class JohnsonJacksonParticleSlipPatchField : public PartialSlipPatchField {
public:
    JohnsonJacksonParticleSlipPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
    void setAlphaMax(scalar a) { alphaMax_ = a; }

private:
    std::string phase_;
    scalar specularity_ = 0, alphaMax_ = -1;
    long long startIndex_ = 0;
};

// JohnsonJacksonParticleTheta (granular temperature at walls): a mixed
// condition with refValue (2/3) specularity |U|^2/(1 - e^2) and value
// fraction c/(c + deltaCoeffs), c = pi alpha gs0 (1 - e^2) sqrt(3 Theta)/
// max(4 kappa alphaMax, SMALL) (Theta from the cells); for a restitution
// coefficient e of 1 a fixed gradient pos0(alpha - SMALL) pi specularity
// alpha gs0 sqrt(3 Theta) |U|^2/max(6 kappa alphaMax, SMALL).
class JohnsonJacksonParticleThetaPatchField : public MixedPatchField<scalar> {
public:
    JohnsonJacksonParticleThetaPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
    void setAlphaMax(scalar a) { alphaMax_ = a; }

private:
    std::string phase_;
    scalar restitution_ = 0, specularity_ = 0, alphaMax_ = -1;
    long long startIndex_ = 0;
};

// supersonicFreestream (velocity, sonicFoam/rhoCentralFoam far fields): a
// mixed condition that turns the velocity by the Prandtl-Meyer angle for
// the local pressure: outflow faces (p >= pInf) expand, inflow faces
// compress, from the freestream state UInf, pInf, TInf and gamma (keywords
// T, p, psi name the fields). Subsonic outflow faces become zero-gradient.
class SupersonicFreestreamPatchField : public MixedPatchField<Vec3> {
public:
    SupersonicFreestreamPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    bool initialValueFromFile() const override { return valueGiven_; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    bool valueGiven_ = false;
    std::string TName_, pName_, psiName_;
    Vec3 UInf_{};
    scalar pInf_ = 0, TInf_ = 0, gamma_ = 0;
};

// smoluchowskiJumpT (rarefied gas walls, rhoCentralFoam): mixed with
//   C2 = mu/rho sqrt(psi pi/2) 2 gamma/(Pr (gamma + 1)) (2 - sigma)/sigma,
//   valueFraction = 1/(1 + deltaCoeffs C2), refValue = Twall, refGrad 0.
// Pr is read from thermophysicalProperties mixture/transport. Keywords:
// accommodationCoeff (sigma), Twall, gamma (default 1.4), U, rho, psi, mu.
class SmoluchowskiJumpTPatchField : public MixedPatchField<scalar> {
public:
    SmoluchowskiJumpTPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return valueGiven_; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    bool valueGiven_ = false;
    std::string rhoName_, psiName_, muName_;
    scalar accommodationCoeff_ = 1, gamma_ = 1.4, Pr_ = -1;
    Array<scalar> Twall_;
    long long startIndex_ = 0;
};

// constantAlphaContactAngle (two-phase VOF walls): a fixed-gradient
// condition on the phase fraction whose gradient is set by the interface
// calculation so that the interface meets the wall at theta0 (degrees). The
// `limit` keyword bounds the result: none, gradient (the face value stays
// in [0, 1]), zeroGradient, or alpha (the face value is clipped to [0, 1]).
//
// timeVaryingAlphaContactAngle: the angle goes linearly from thetaT0 at t0
// to thetaTe at te (constant outside). dynamicAlphaContactAngle: theta0 +
// (thetaA - thetaR) tanh(u/uTheta), where u is the velocity of the cell
// relative to the wall, along the wall, resolved in the direction of the
// interface normal projected onto the wall.
class AlphaContactAnglePatchField : public MixedPatchField<scalar> {
public:
    enum class Limit { none, gradient, zeroGradient, alpha };
    enum class Model { constant, timeVarying, dynamic };
    AlphaContactAnglePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    void evaluate(const scalar* internal, scalar* boundary) const override;
    // OpenFOAM's fixedGradient snGrad: the stored gradient, not the face
    // value's. They differ where the alpha limit clipped the face value, and
    // the gradient's wall value (so the next stored gradient) follows it.
    bool snGradFromValue() const override { return false; }
    Model model() const { return model_; }
    // The angle in degrees at time t for the constant and time-varying
    // models (the dynamic model's static angle theta0).
    scalar theta0(double t = 0) const;
    // dynamicAlphaContactAngle coefficients.
    scalar uTheta() const { return uTheta_; }
    scalar thetaA() const { return thetaA_; }
    scalar thetaR() const { return thetaR_; }
    Limit limit() const { return limit_; }

private:
    Model model_ = Model::constant;
    scalar theta0_ = 90;
    scalar t0_ = 0, thetaT0_ = 0, te_ = 0, thetaTe_ = 0;
    scalar uTheta_ = 0, thetaA_ = 0, thetaR_ = 0;
    Limit limit_ = Limit::none;
    // The first evaluation (when the field is read) is OpenFOAM's
    // constructor: the fixed-gradient value of the gradient read, unlimited.
    mutable bool faceValueSet_ = false;

public:
    // A mesh change's mapped gradient (OpenFOAM's autoMap of gradient_).
    void restoreGradient(const std::vector<scalar>& g) { refGrad().assign(g); }
};

// variableHeightFlowRate (phase fraction): where the flux enters
// (phi < -SMALL) the face value is fixed to 0 if the cell value is below
// lowerBound, 1 if above upperBound, the cell value otherwise; elsewhere
// zero gradient. OpenFOAM's mixed condition with refValue and valueFraction
// set in updateCoeffs. Keywords: lowerBound, upperBound, phi (default phi).
// OpenFOAM 13 interfaceCompression (alpha): fixed value, set at each update
// to pos0(alpha_P - 0.5) from the face cells (0 or 1, so the face flux of
// a phase at a wall is either all or nothing). OpenFOAM 13 evaluates it when
// the field is read, so the file's "value" is never used.
class InterfaceCompressionPatchField : public MixedPatchField<scalar> {
public:
    InterfaceCompressionPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool updateOnConstruction() const override { return true; }
    bool fixesValue() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
};

class VariableHeightFlowRatePatchField : public MixedPatchField<scalar> {
public:
    VariableHeightFlowRatePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    // OpenFOAM's mixed snGrad (refValue, valueFraction), not from the value.
    bool snGradFromValue() const override { return false; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    scalar lower_ = 0, upper_ = 1;
    std::string fluxName_ = "phi";
};

// permeableAlphaPressureInletOutletVelocity (v2412): a mixed condition with
// refValue (phi/|Sf|) n (phi/(rho |Sf|) for a mass flux) and valueFraction
// neg(phi); with `alpha`, valueFraction max(pos(alpha - alphaMin), neg(phi))
// and refValue 0 where it is 1 (a wall to the phase). Assignment blends the
// assigned value with its normal part by the value fraction.
class PermeableAlphaPressureInletOutletVelocityPatchField : public MixedPatchField<Vec3> {
public:
    PermeableAlphaPressureInletOutletVelocityPatchField(const FvContext& ctx, label patchi,
                                                        const PatchFieldSpec<Vec3>& spec);
    bool initialValueFromFile() const override { return true; }
    bool snGradFromValue() const override { return false; }
    bool assignable() const override { return true; }
    void assign(const Vec3* values, Vec3* boundary) const override;
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    std::string phiName_, rhoName_, alphaName_;
    double alphaMin_ = 1;
};

// pressureInletOutletVelocity: zero gradient where the flux leaves; where it
// enters, the normal component keeps zero gradient and the tangential
// components are fixed to tangentialVelocity (default zero). OpenFOAM's
// directionMixed with valueFraction = neg(phi) (I - n n).
class PressureInletOutletVelocityPatchField : public PatchField<Vec3> {
public:
    PressureInletOutletVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    std::string type() const override { return "pressureInletOutletVelocity"; }
    // As OpenFOAM's directionMixed base: counts as fixing the value (flux
    // correction coupling, pressure reference decisions).
    bool fixesValue() const override { return true; }
    // OpenFOAM starts from the file's value (the initial flux of the outlet
    // faces comes from it), not from the cells.
    bool initialValueFromFile() const override { return true; }
    // OpenFOAM evaluates the patch inside updateCoeffs(), so terms assembled
    // after the update (grad(U) in the stress) see the new value fraction.
    bool valueSetOnUpdate() const override { return true; }
    bool evaluatesOnUpdate() const override { return true; }
    // valueFraction.refValue + (I - valueFraction).value (OpenFOAM's
    // operator=).
    void assign(const Vec3* values, Vec3* boundary) const override;
    void updateCoeffs(const PatchUpdateArgs& args) override;
    void evaluate(const Vec3* internal, Vec3* boundary) const override;
    // directionMixed's snGrad, from the condition rather than the stored
    // value (they differ until the value is first evaluated).
    bool snGradFromValue() const override { return false; }
    void snGrad(const Vec3* internal, Vec3* out) const override;
    void valueInternalCoeffs(Vec3* out) const override;
    void valueBoundaryCoeffs(const Vec3* internal, const Vec3* boundary, Vec3* out) const override;
    void gradientInternalCoeffs(Vec3* out) const override;
    void gradientBoundaryCoeffs(const Vec3* internal, const Vec3* boundary, Vec3* out) const override;
    // OpenFOAM 14 with no "value" entry: the constructor sets the value
    // fraction from the cells next to the patch, neg(Up & n) (I - n n), and
    // evaluates the patch. It holds until the first update.
    void evaluateWithoutValue(const Vec3* internal, Vec3* boundary);

    // Device data, per patch face: tangential reference velocity and the
    // inflow indicator (1 where phi < 0).
    Array<Vec3>& refValue() { return refValue_; }
    Array<scalar>& inflow() { return inflow_; }
    // OpenFOAM 13: tangentialVelocity is a Function1 of time (null when the
    // entry is absent or a v1912/v2412 field).
    const Function1<Vec3>* tangentialFunction() const { return tangentialFn_.get(); }

private:
    std::unique_ptr<Function1<Vec3>> tangentialFn_;  // OpenFOAM 13 tangentialVelocity
    Array<Vec3> refValue_;
    Array<scalar> inflow_;
    std::string phiName_;
};

// movingWallSlipVelocity (OpenFOAM Foundation): directionMixed with
// valueFraction n n, refGrad 0 and refValue n Un, Un = meshPhi/|Sf| on a
// moving mesh (set by the solver), else the normal part of the file's value:
// slip relative to the wall's normal motion.
class MovingWallSlipVelocityPatchField : public PatchField<Vec3> {
public:
    MovingWallSlipVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    std::string type() const override { return "movingWallSlipVelocity"; }
    bool fixesValue() const override { return true; }
    bool assignable() const override { return false; }
    bool valueSetOnUpdate() const override { return true; }
    bool evaluatesOnUpdate() const override { return true; }
    void assign(const Vec3* values, Vec3* boundary) const override;
    void evaluate(const Vec3* internal, Vec3* boundary) const override;
    bool snGradFromValue() const override { return false; }
    void snGrad(const Vec3* internal, Vec3* out) const override;
    void valueInternalCoeffs(Vec3* out) const override;
    void valueBoundaryCoeffs(const Vec3* internal, const Vec3* boundary, Vec3* out) const override;
    void gradientInternalCoeffs(Vec3* out) const override;
    void gradientBoundaryCoeffs(const Vec3* internal, const Vec3* boundary, Vec3* out) const override;
    // n Un per face (host values).
    void setNormalVelocity(const std::vector<Vec3>& nUn);

private:
    Array<Vec3> refValue_;
};

// rotatingPressureInletOutletVelocity: pressureInletOutletVelocity whose
// inflow tangential velocity is that of the rotation omega (a Function1 of
// time, evaluated when the condition is built, as v1912's):
// t = (-omega) x (Cf - a (a.Cf)), refValue = t - n (n.t).
class RotatingPressureInletOutletVelocityPatchField : public PressureInletOutletVelocityPatchField {
public:
    RotatingPressureInletOutletVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    std::string type() const override { return "rotatingPressureInletOutletVelocity"; }
};

// The velocity from the flux of the pressure solution (v1912):
//   pressureInletVelocity             U = n phi/(|Sf| [rho])
//   pressureInletUniformVelocity      U = n sum(Sf.Uf)/sum(|Sf|) with Uf the above
//   pressureDirectedInletVelocity     U = d phi/((n.d) |Sf| [rho])
//   pressureDirectedInletOutletVelocity, pressureNormalInletOutletVelocity
//     mixed: refValue as the directed/normal inlet, valueFraction
//     1 - pos0(phi) (zero gradient where the flux leaves).
// rho divides when phi is a mass flux. All are altered by assignment
// (U = HbyA - rAU grad p) with the projection of the assigned value on n or
// d (the mixed ones only where valueFraction is 1).
class PressureInletVelocityPatchField : public MixedPatchField<Vec3> {
public:
    enum class Mode { inlet, uniformInlet, directedInlet, directedInletOutlet, normalInletOutlet };
    PressureInletVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec, Mode mode);
    bool assignable() const override { return true; }
    void assign(const Vec3* values, Vec3* boundary) const override;
    void updateCoeffs(const PatchUpdateArgs& args) override;
    // The mixed modes keep the file's value until their first evaluation
    // (OpenFOAM's dictionary constructor sets valueFraction 0 and leaves
    // the read value): explicit terms of the first momentum equation (the
    // gradient in the stress) see it, while the matrix uses the updated
    // coefficients.
    bool initialValueFromFile() const override { return mixed(); }

    // Public for nvcc.
    Mode mode_;
    Array<Vec3> dir_;  // inletDirection (directed modes)
    std::string phiName_ = "phi", rhoName_ = "rho";

private:
    bool directed() const { return mode_ == Mode::directedInlet || mode_ == Mode::directedInletOutlet; }
    bool mixed() const { return mode_ == Mode::directedInletOutlet || mode_ == Mode::normalInletOutlet; }
};

// plenumPressure (v1912): the pressure of a lumped plenum fed with
// supplyMassFlowRate at supplyTotalTemperature and drained through the
// patch (mass flow -sum(phi), or -sum(rho phi) with a volumetric flux);
// isentropic inflow from the plenum where phi < 0, max(p, plenum pressure)
// elsewhere, relaxed towards the old-time p with timeScale. The plenum
// state advances once per time step and is written back.
class PlenumPressurePatchField : public MixedPatchField<scalar> {
public:
    PlenumPressurePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;
    scalar plenumDensity() const { return rho_; }
    scalar plenumTemperature() const { return T_; }

private:
    scalar gamma_, R_, supplyMassFlowRate_, supplyTotalTemperature_, plenumVolume_;
    scalar rho_, T_, rhoOld_ = 0, TOld_ = 0;
    scalar rhoFixed_ = 1;
    bool hasRho_ = false;
    scalar inletAreaRatio_, inletDischargeCoefficient_, timeScale_ = 0;
    std::string phiName_ = "phi", UName_ = "U", fieldName_;
    long long timeIndex_ = -1;
};

// OpenFOAM 13/14 flowRateInletVelocity `profile` of an undecomposed mesh's
// patch (decomposePar writes the evaluated value): the faces' distance from
// the walls over the patch, divided by its largest value, through the
// profile (laminarBL, turbulentBL or a Function1).
std::vector<scalar> flowRateInletProfile(const PolyMesh& mesh, const std::vector<Vec3>& faceCentres, label patchi,
                                         const io::Dictionary& d);

// flowRateInletVelocity: velocity normal to the patch giving the flow rate
// volumetricFlowRate or massFlowRate, a Function1 of time; the density is
// the registered rho field (compressible solvers) or else rhoInlet.
// Uniform profile, or with extrapolateProfile the profile of the adjacent
// cells (tangential part kept, reverse flow removed, normal part scaled or
// offset to the flow rate).
class FlowRateInletVelocityPatchField : public MixedPatchField<Vec3> {
public:
    FlowRateInletVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    bool updateOnConstruction() const override { return extrapolate_ && !deferred_; }
    // OpenFOAM keeps the file's "value" until the first update (it
    // evaluates at construction only without one): a restart's inlet
    // velocity is the last step's, from the density field then, not the
    // rhoInlet guess.
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
    // A mass flow rate: a solver whose density field is registered after the
    // velocity updates the condition again once it is.
    bool massFlow() const { return mass_; }

    // Public for nvcc: the state used by the update kernels.
    std::unique_ptr<Function1<scalar>> flowRate_;
    bool mass_ = false;  // massFlowRate (with a density)
    std::string rhoName_ = "rho";
    scalar rhoInlet_ = -1;  // constant density when no rho field is registered
    bool deferred_ = false;
    bool extrapolate_ = false;
    scalar area_ = 0;
    // OpenFOAM 13 / v2412 `profile`: a Function1 of the face's distance from
    // the walls over the patch, normalised by its largest value (laminarBL
    // y(2 - y), turbulentBL y^exponent with exponent 1/7), and `meanVelocity`.
    std::vector<scalar> profile_;  // host, one per face (empty: uniform)
    Array<scalar> profileDev_;
    bool meanVelocity_ = false;
    bool profiled_ = false;  // a profile or meanVelocity (profileUpdate)

    // Public only because it holds extended __device__ lambdas (nvcc).
    void profileUpdate(scalar Q);

private:
    bool hasDensityField() const;        // mass flow rate with a registered density
    const scalar* densityField() const;  // face density, null when none
    scalar rho0() const;                 // constant density (1 when volumetric)
};

// flowRateOutletVelocity (volumetricFlowRate): the cell velocity with its
// outward normal component (reverse flow removed) scaled to the flow rate
// when the extrapolated rate is above half of it, else shifted by the
// missing rate over the patch area, as OpenFOAM v1912. Evaluated at
// construction when the file has no value.
class FlowRateOutletVelocityPatchField : public MixedPatchField<Vec3> {
public:
    FlowRateOutletVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    bool updateOnConstruction() const override { return !fileValue_ && !deferred_; }
    bool startsFromDensity() const override { return !fileValue_ && mass_; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

    // Public for nvcc: the state used by the update kernels.
    std::unique_ptr<Function1<scalar>> flowRate_;
    bool deferred_ = false;  // no density to evaluate with at construction
    bool fileValue_ = false;
    scalar area_ = 0;
    // massFlowRate: the density field's name (rho) or the constant rhoOutlet.
    bool mass_ = false;
    std::string rhoName_ = "rho";
    scalar rhoOutlet_ = -1;
};

// variableHeightFlowRateInletVelocity: U = n avgU alpha with alpha the
// phase fraction's patch values clipped to [0, 1] and avgU =
// -flowRate(t)/sum(|Sf| alpha) (OpenFOAM v1912): the inlet flow rate is
// carried by the wetted part of the patch.
class VariableHeightFlowRateInletVelocityPatchField : public MixedPatchField<Vec3> {
public:
    VariableHeightFlowRateInletVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;

    std::unique_ptr<Function1<scalar>> flowRate_;
    std::string alphaName_;
};

// outletPhaseMeanVelocity: mixed condition that brings the alpha-weighted
// mean normal velocity of the zero-gradient values to Umean (v1912): with
// Uzg the phase mean of the cell velocities, refValue 0 and valueFraction
// 1 - Umean/Uzg when Uzg >= Umean, else refValue (Umean + Uzg) n and
// valueFraction 1 - Uzg/Umean.
class OutletPhaseMeanVelocityPatchField : public MixedPatchField<Vec3> {
public:
    OutletPhaseMeanVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;
    // The file's value stays until the first evaluation; the snGrad is
    // always that of the coefficients (OpenFOAM mixedFvPatchField).
    bool initialValueFromFile() const override { return true; }
    bool snGradFromValue() const override { return false; }

    scalar Umean_ = 0;
    std::unique_ptr<Function1<scalar>> UnMeanFn_;
    std::string alphaName_;
};

// interstitialInletVelocity: the interstitial velocity of a phase with
// volume fraction alpha (registered field `alpha`, the patch values):
// U = inletVelocity/alpha. Until that field exists the file value is kept.
class InterstitialInletVelocityPatchField : public MixedPatchField<Vec3> {
public:
    InterstitialInletVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;

    Array<Vec3> inlet_;
    bool uniformInlet_ = true;
    std::string alphaName_ = "alpha";
};

// surfaceNormalFixedValue: U = refValue * n (outward normal, so negative
// refValue is inflow), optionally times a ramp Function1 of time.
class SurfaceNormalFixedValuePatchField : public MixedPatchField<Vec3> {
public:
    SurfaceNormalFixedValuePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;

    Array<scalar> normalValue_;
    std::unique_ptr<Function1<scalar>> ramp_;
};

// uniformNormalFixedValue: uniformValue n ramp(t), uniformValue a
// PatchFunction1 (uniform/nonuniform/constant per face, or a Function1 of
// time). Starts from the file's value when there is one.
class UniformNormalFixedValuePatchField : public MixedPatchField<Vec3> {
public:
    UniformNormalFixedValuePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    bool initialValueFromFile() const override { return fromFile_; }
    bool updateOnConstruction() const override { return !fromFile_; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

    Array<scalar> normalValue_;  // per face, when not a Function1 of time
    std::unique_ptr<Function1<scalar>> value_, ramp_;
    bool fromFile_ = false;
};

// matchedFlowRateOutletVelocity: the cells' velocity with its normal
// component (outflow only) scaled, or shifted, so that the outlet flow rate
// (volumetric, or mass with `rho`) equals the inflow through `inletPatch`.
class MatchedFlowRateOutletVelocityPatchField : public MixedPatchField<Vec3> {
public:
    MatchedFlowRateOutletVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    bool initialValueFromFile() const override { return fromFile_; }
    bool updateOnConstruction() const override { return !fromFile_ && !deferred_; }
    bool startsFromDensity() const override { return !fromFile_ && !volumetric_; }
    label readsPatch() const override { return inlet_; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

    label inlet_ = -1;
    bool volumetric_ = true, fromFile_ = false;
    bool deferred_ = false;  // no density to evaluate with at construction
    std::string rhoName_ = "rho", fieldName_;
};

// fixedShearStress: the wall velocity that gives the shear stress tau
// (kinematic) with the model's effective viscosity:
// U = t (t . (tau/(nuEff deltaCoeff) + U_P)), t = tau/|tau|.
// outletMachNumberPressure (compressible solvers): a fixed value that
// holds the outlet Mach number M (choked) or the one of the A1/c1 nozzle
// relation for the back pressure pBack, from the total pressure of the
// old-time boundary p and the (relaxed) boundary velocity, then relaxed
// towards the old-time p (OpenFOAM's
// outletMachNumberPressureFvPatchScalarField).
class OutletMachNumberPressurePatchField : public MixedPatchField<scalar> {
public:
    OutletMachNumberPressurePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    std::string fieldName_, phiName_, rhoName_, UName_;
    double M_ = 0, pBack_ = 0, c1_ = 0, A1_ = 0, relax_ = 0;
    bool choked_ = false;
};

class FixedShearStressPatchField : public MixedPatchField<Vec3> {
public:
    FixedShearStressPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    Vec3 tau0_{};
};

// rotatingWallVelocity: the velocity of a wall turning at omega(t) about
// the axis through origin, without its normal component:
// U = -omega (Cf - origin) x a, minus n (n . U).
// translatingWallVelocity: U = U(t) - n (n & U(t)) (a Function1 of time;
// the normal part removed for walls that are not flat). OpenFOAM evaluates
// it at construction, so the file's value is not used.
class TranslatingWallVelocityPatchField : public MixedPatchField<Vec3> {
public:
    TranslatingWallVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    void set();
    std::unique_ptr<Function1<Vec3>> U_;
};

class RotatingWallVelocityPatchField : public MixedPatchField<Vec3> {
public:
    RotatingWallVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    Vec3 origin_{}, axis_{};
    std::unique_ptr<Function1<scalar>> omega_;
};

// cylindricalInletVelocity: axial, radial and swirl (rpm) velocity about
// the axis through origin, each a Function1 of time:
// U = omega a x d + axialVelocity a + radialVelocity d/|d|, with d the face
// centre's distance vector from the axis.
// swirlInletVelocity: axial, radial and tangential velocity components,
// each a Function1 of the face's distance from the axis through origin
// (OpenFOAM's swirlInletVelocityFvPatchVectorField).
class SwirlInletVelocityPatchField : public MixedPatchField<Vec3> {
public:
    SwirlInletVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    bool updateOnConstruction() const override { return evaluateAtStart_; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    // Foundation: constant speeds (axial, radial, tangential) or omega/rpm in
    // place of the tangential one, evaluated at construction without `value`.
    bool constant_ = false, rpmUnits_ = false, evaluateAtStart_ = false;
    Vec3 speeds_{};
    std::unique_ptr<Function1<scalar>> omega_;
    Vec3 origin_{}, axis_{};
    std::unique_ptr<Function1<scalar>> axial_, radial_, tangential_;
};

// swirlFlowRateInletVelocity: a flow rate through the patch plus a swirl
// about an axis (default: the patch's inward mean normal through its
// centroid). OpenFOAM.com (v1912, v2412, v2606): U = -n Q/A (divided by
// the face density with a mass flux) + axis x (omega (Cf - origin)), from
// `flowRate` and `rpm`. Foundation (OpenFOAM 13, 14): U = Q/sum(rho |Sf|)
// axis + radialVelocity rHat + tangentialVelocity (axis x rHat), from
// volumetricFlowRate or massFlowRate, radialVelocity and omega/rpm or
// tangentialVelocity (Function2 of time and radius: constant forms only).
class SwirlFlowRateInletVelocityPatchField : public MixedPatchField<Vec3> {
public:
    SwirlFlowRateInletVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    bool updateOnConstruction() const override { return evaluateAtStart_ && !deferred_; }
    bool startsFromDensity() const override { return evaluateAtStart_ && mass_; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    bool foundation_ = false, evaluateAtStart_ = false, deferred_ = false;
    Vec3 origin_{}, axis_{};
    std::unique_ptr<Function1<scalar>> flowRate_, rpm_;
    std::string phiName_ = "phi", rhoName_ = "rho";
    // Foundation: mass flow rate, constant density, radial and tangential
    // speeds (tangential_ < 0 slot unused when omega/rpm is given).
    bool mass_ = false, omegaGiven_ = false, rpmUnits_ = false;
    scalar rhoInlet_ = -1, radial_ = 0, tangential_ = 0;
};

// pressurePIDControlInletVelocity (OpenFOAM's
// pressurePIDControlInletVelocityFvPatchVectorField): a uniform inlet
// velocity -n Q/A whose flow rate Q holds the area-averaged pressure drop
// between two faceZones (`upstream`, `downstream`; pressure linearly
// interpolated to the faces; as in OpenFOAM only internal faces count) at
// `deltaP`, from a lossless analysis of the
// duct between them (transient unless ddt is steadyState; `shapeFactor`
// blends a linear and a step area change) corrected by a PID controller
// on the flow-rate error (gains P, I, D). Stateful: the old-time flow rate
// and errors advance once per time step. Serial runs.
class PressurePIDControlInletVelocityPatchField : public MixedPatchField<Vec3> {
public:
    PressurePIDControlInletVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    struct ZoneFaces {
        std::vector<label> faces;  // FvMesh faces, zone order
        std::vector<label> owner, neighbour;
        std::vector<scalar> weight, magSf;
        std::vector<Vec3> Cf;
        Array<label> cellsOwn, cellsNei;  // device gather indices
        Array<scalar> pOwn, pNei;
    };
    void resolveZones();
    void zoneAverage(ZoneFaces& z, scalar& area, Vec3* x, scalar* p);

    std::string upstream_, downstream_, pName_, phiName_, rhoName_;
    scalar deltaP_ = 1, shapeFactor_ = 0, P_ = 0, I_ = 0, D_ = 0;
    scalar Q_ = 0, error_ = 0, errorIntegral_ = 0, oldQ_ = 0, oldError_ = 0, oldErrorIntegral_ = 0;
    long long timeIndex_ = 0;
    bool resolved_ = false;
    ZoneFaces up_, down_;
};

class CylindricalInletVelocityPatchField : public MixedPatchField<Vec3> {
public:
    CylindricalInletVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    Vec3 origin_{}, axis_{};
    std::unique_ptr<Function1<scalar>> axial_, radial_, rpm_;
};

// atmBoundaryLayerInletVelocity / K / Epsilon: inletOutlet conditions whose
// inlet value is the neutral atmospheric boundary layer profile of
// Hargreaves and Wright (OpenFOAM's atmBoundaryLayer): with
// U* = kappa Uref/ln((Zref + z0)/z0) and z = zDir . Cf,
// U = flowDir U*/kappa ln((z - zGround + z0)/z0), k = U*^2/sqrt(Cmu),
// epsilon = U*^3/(kappa (z - zGround + z0)). flowDir, zDir, Uref and Zref
// are Function1s of time, z0 and zGround patch values.
// In a v2412 case, as v2412: no zGround; the ground is the lowest patch
// point along zDir (over all processors) plus the patch values d, k and
// epsilon carry the factor sqrt(C1 ln((z - ground + z0)/z0) + C2), and
// with initABL (default true) the starting value is the profile, not the
// file's value. atmBoundaryLayerInletOmega (v2412 only):
// omega = U*/(kappa sqrt(Cmu) (z - ground + z0)).
template <class T>
class AtmBoundaryLayerInletPatchField : public MixedPatchField<T> {
public:
    enum class Quantity { velocity, k, epsilon, omega };
    AtmBoundaryLayerInletPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec, Quantity q);
    void updateCoeffs(const PatchUpdateArgs& args) override;
    // OpenFOAM 13 constructs it with valueFraction 1: before the first
    // update an assignment leaves the profile (refValue).
    void assign(const T* values, T* boundary) const override;
    // v2412 writes initABL false once the condition is constructed (the
    // value then comes from the file on a restart).
    std::vector<std::pair<std::string, std::string>> stateEntries() const override {
        if (!v2412_) return {};
        return {{"initABL", "0"}};
    }

private:
    std::vector<T> profile() const;
    Quantity q_;
    std::unique_ptr<Function1<Vec3>> flowDir_, zDir_;
    std::unique_ptr<Function1<scalar>> Uref_, Zref_;
    bool initialValueFromFile() const override { return !initProfile_ && MixedPatchField<T>::initialValueFromFile(); }
    scalar kappa_ = scalar(0.41), Cmu_ = scalar(0.09), C1_ = 0, C2_ = 1;
    bool v2412_ = false, initProfile_ = false;
    // OpenFOAM 14's atmosphericBoundaryLayer* conditions: U from
    // max(z - zGround + z0, z0), and with Ulower the offsets (Ulower added
    // to U; kLower and epsilonLower below the ground).
    bool of14_ = false, offset_ = false;
    scalar Ulower_ = 0, kLower_ = 0, epsilonLower_ = 0;
    std::vector<double> z0_, zGround_;
    std::vector<Vec3> Cf_;
    Vec3 ppMin_{};
    bool constant_ = false;
};

// uniformFixedValue: fixed value uniformValue(t), a Function1 of time.
template <class T>
class UniformFixedValuePatchField : public MixedPatchField<T> {
public:
    UniformFixedValuePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec);
    ~UniformFixedValuePatchField() override;
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    void setFromPatchFunction();
    std::unique_ptr<Function1<T>> uniformValue_;
    // OpenFOAM.com: uniformValue is a PatchFunction1; a coded one gives
    // values per face.
    std::unique_ptr<CodedPatchFunction1<T>> patchFunction_;
    // OpenFOAM v2412: an expression uniformValue is a patch expression.
    std::unique_ptr<PatchExpression<T>> patchExpr_;
    bool set_ = false;
};

// timeVaryingMassSorption (OpenFOAM v2412, scalar): a fixed value that
// adsorbs from and desorbs to the adjacent cells, an explicit Euler step of
// the old-time value per update:
//   value = value0 + (kabs w max(cI - cp, 0) - kdes max(cp - cI, 0)) dt,
//   w = max(1 - cp/max, 0),
// cp the current value, cI the adjacent cell values. source() is the rate's
// negative (the cells' gain), which the v2412 interfaceOxideRate model adds
// to its mass transfer. Euler or CrankNicolson ddt only (backward refused).
class TimeVaryingMassSorptionPatchField : public MixedPatchField<scalar> {
public:
    TimeVaryingMassSorptionPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
    // -kabs w max(cI - cp, 0) + kdes max(cp - cI, 0) of the current value
    // and the given internal (cell) values.
    void source(const scalar* internal, scalar* out) const;
    // A sub-cycle of the time step (OpenFOAM subCycle): each sub-step's
    // old-time value is the value at its start and its time step is dt.
    // endSubCycle: the next update takes the current value as old again
    // (the field's time index is the last sub-step's).
    void beginSubStep(scalar dt);
    void endSubCycle();

private:
    scalar kabs_ = 0, max_ = 1, kdes_ = 0;
    Array<scalar> value0_;
    long long timeIndex_ = -1;
    scalar subDt_ = -1;
};

// fixedMean: fixed value equal to the adjacent cell values, scaled (or, when
// that is ill-conditioned, offset) so that the area-weighted patch mean is
// meanValue(t).
// fixedMeanOutletInlet (outletInlet = true): the same values where the flux
// leaves (refValue of an outletInlet condition), zero gradient where it
// enters.
template <class T>
class FixedMeanPatchField : public MixedPatchField<T> {
public:
    FixedMeanPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec, bool outletInlet = false);
    // The file's value stays until the first update, unless the condition
    // was evaluated when constructed.
    bool initialValueFromFile() const override { return !evaluateAtStart_; }
    // fixedMean is evaluated at construction without a "value" entry, and
    // always in OpenFOAM 13/14 (v1912/v2412 keep the entry).
    bool updateOnConstruction() const override { return evaluateAtStart_; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

    std::unique_ptr<Function1<T>> meanValue_;
    scalar area_ = 0;
    bool outletInlet_ = false;
    bool evaluateAtStart_ = false;
};

// uniformFixedGradient: fixed gradient uniformGradient(t), a Function1 of
// time; evaluated at construction (OpenFOAM's
// uniformFixedGradientFvPatchField).
template <class T>
class UniformFixedGradientPatchField : public MixedPatchField<T> {
public:
    UniformFixedGradientPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;
    bool initialValueFromFile() const override;  // v2412 keeps the value entry

    std::unique_ptr<Function1<T>> gradient_;
};

// OpenFOAM v2412 atmTurbulentHeatFluxTemperature: fixed gradient
// q/(Cp0 alphaEff + SMALL) (heatSource flux) or q/(A Cp0 alphaEff + SMALL)
// (power, A the patch area), alphaEff the patch values of the registered
// field `alphaEff`; Cp0 a Function1 of time, q a fixed patch field.
// g = q/(c alphaEff + SMALL) (a free function: it holds a device lambda).
void atmHeatFluxGradient(scalar* g, const scalar* q, const scalar* alphaEff, label n, scalar c);
class AtmTurbulentHeatFluxTemperaturePatchField : public MixedPatchField<scalar> {
public:
    AtmTurbulentHeatFluxTemperaturePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;

    bool power_ = true;
    std::string alphaEffName_;
    std::unique_ptr<Function1<scalar>> Cp0_;
    Array<scalar> q_;
    scalar area_ = 0;
};

// freestream with a freestreamBC sub-condition (v2412): inletOutlet whose
// inlet value is, at every update, the sub-condition's evaluated value.
// to[i] = from[i] on the device (a free function: it holds a device lambda).
template <class T>
void copyPatchSlice(const T* from, T* to, label n);

template <class T>
class FreestreamBCPatchField : public MixedPatchField<T> {
public:
    FreestreamBCPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;

    std::unique_ptr<PatchField<T>> inner_;
    Array<T> work_;  // [nBoundaryFaces] the sub-condition's values
};

// fixedProfile: fixed value profile(d . Cf - origin), profile a Function1 of
// the distance along the unit `direction` (OpenFOAM's
// fixedProfileFvPatchField); set at construction.
template <class T>
class FixedProfilePatchField : public MixedPatchField<T> {
public:
    FixedProfilePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec);
};

// outletMappedUniformInlet: fixed value equal to the flux-weighted mean of
// the field on `outletPatch` (area-weighted while the outlet flux is not
// positive).
template <class T>
class OutletMappedUniformInletPatchField : public MixedPatchField<T> {
public:
    OutletMappedUniformInletPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

    std::string fieldName_, phiName_;
    label outlet_ = -1;

private:
    // OpenFOAM v2412's form: an `outlets` dictionary of outlet patches,
    // each with optional offset, fraction and timeDelay (Function1s of
    // time), and an optional uniformValue added to their sum. Evaluated
    // once per time step.
    struct Outlet {
        label patch = -1;
        std::unique_ptr<Function1<T>> offset;
        std::unique_ptr<Function1<scalar>> fraction, timeDelay;
        std::vector<double> mapTime;
        std::vector<T> mapField;
    };
    std::vector<Outlet> outlets_;
    std::unique_ptr<Function1<T>> uniformValue_;
    label timeIndex_ = -1;
    void updateOutlets();
    T outletAverage(label patch, const T* boundary, bool& byFlux) const;
};

// scaledFixedValue: the value of another fixed-value condition (the
// refValue sub-dictionary) times scale(t), a Function1 of time (OpenFOAM's
// scaledFixedValueFvPatchField; a uniform PatchFunction1 only).
template <class T>
class ScaledFixedValuePatchField : public MixedPatchField<T> {
public:
    ScaledFixedValuePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec);
    ~ScaledFixedValuePatchField() override;
    void updateCoeffs(const PatchUpdateArgs& args) override;
    // scale(t) times the reference values (public: CUDA device lambdas
    // cannot be defined in private members).
    void apply();

private:
    std::unique_ptr<Function1<scalar>> scale_;
    std::unique_ptr<PatchField<T>> ref_;
};

// A mixed (or fixed-value) condition whose coefficients a multi-region
// solver sets from another region whenever the field updates its
// conditions (OpenFOAM 13's filmSurfaceVelocity, and mappedValue sampling
// another region). Without a hook it keeps its coefficients.
template <class T>
class RegionHookPatchField : public MixedPatchField<T> {
public:
    using Hook = std::function<void(RegionHookPatchField<T>&, const PatchUpdateArgs&)>;
    RegionHookPatchField(const FvContext& ctx, label patchi, typename MixedPatchField<T>::Kind kind,
                         const PatchFieldSpec<T>& spec, std::string typeName)
        : MixedPatchField<T>(ctx, patchi, kind, spec, std::move(typeName)) {}
    void setHook(Hook h) { hook_ = std::move(h); }
    // As OpenFOAM 13 (mixed and mappedValue read `value`): the file's value
    // until the first update; another region may read it before that.
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override {
        if (hook_) hook_(*this, args);
        MixedPatchField<T>::updateCoeffs(args);
    }
    // Keeps the value-based snGrad of the coefficients (no batching: the
    // hook runs in updateCoeffs).
    bool batchableEvaluate() const override { return false; }

private:
    Hook hook_;
};

// mapped (OpenFOAM mappedFixedValue): fixed value equal to the field in the
// cells sampled by the mesh patch (mappedPatch / mappedWall, sampleMode
// nearestCell, interpolationScheme cell), optionally scaled or offset so
// that the area-weighted patch mean is `average` (setAverage).
//
// mappedVelocityFlux (OpenFOAM mappedVelocityFluxFixedValue; velocity only, `flux` = true): the sampled
// patch's boundary velocity (sampleMode nearestPatchFace or nearestFace),
// and on every update the face flux `phi` of this patch is overwritten with
// the sampled faces' flux, as OpenFOAM does (the sampled flux keeps the
// sign it has on the sampled face).
template <class T>
class MappedPatchField : public MixedPatchField<T> {
public:
    // name: the condition's type name (default mapped / mappedVelocityFlux).
    MappedPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec, bool flux = false,
                     const char* name = nullptr);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
    // Overwrites the patch flux (public: CUDA device lambdas cannot be
    // defined in private members).
    void mapFlux();

protected:
    // Sends the values of the cells (or boundary faces) sampled for other
    // ranks and stores the received ones in rv. faceOwners: the sampled
    // boundary faces send their owner cells' values instead (source then
    // holds cell values).
    void exchangeRemote(const T* source, T* rv, bool faceOwners = false);
    // The field sampled (this one unless `field` names another).
    const T* sampledField(const PatchUpdateArgs& args, bool internal) const;

    std::string fluxName_;  // mappedVelocityFluxFixedValue: the flux it sets
    Array<scalar> fluxBuf_;

    Array<label> sampleCells_;   // -1 for faces sampled on another rank
    bool samplesFaces_ = false;  // nearestPatchFace: sampleCells_ are boundary faces
    // Sampling another region (a surface film's Tsf/Usf): the values come
    // from FieldRegistry::regionPatchValues at each update.
    std::string sampleRegion_;
    // Decomposed runs (PatchMapping send/receive lists).
    std::vector<int> sendProcs_, recvProcs_;
    std::vector<label> sendOffsets_, recvOffsets_;
    Array<label> sendCells_, recvFaces_;
    Array<T> sendBuf_, recvBuf_;
    bool setAverage_ = false;
    T average_{};
    // The sampled field when it is not this one (OpenFOAM's "field"), looked
    // up at each update; empty for the field itself.
    std::string sourceField_;
    scalar area_ = 0;
};

// mappedFixedInternalValue / mappedFixedPushedInternalValue (OpenFOAM
// v1912): the mapped condition, and on every coefficient update the cells
// next to the patch are overwritten in the field itself (not the matrix):
// - internal (push = false): with the sampled patch's patchInternalField
//   (the cells next to the sampled faces; nearestPatchFace or nearestFace,
//   nearestCell is refused as OpenFOAM does);
// - pushed (push = true): with the patch's own new values.
// The fvm operators update the coefficients when they build the matrix,
// so the change reaches the solver's start values and every explicit term
// evaluated after it. In decomposed runs the cells of sampled faces on
// other processors are sent like the mapped values.
template <class T>
class MappedInternalValuePatchField : public MappedPatchField<T> {
public:
    MappedInternalValuePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec, bool push);
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    bool push_;
    // Face cells written, each once, with the patch face whose value it
    // takes (the last one, as OpenFOAM's sequential assignment).
    Array<label> cells_, cellFace_;
    Array<T> buf_;
};

// fluxCorrectedVelocity: zero gradient, with the normal component of the
// face value replaced by the face flux (phi, a volumetric flux) over |Sf|:
// U_b = U_P - n (n . U_P) + n phi_b/|Sf|. The matrix coefficients are those
// of zero gradient.
class FluxCorrectedVelocityPatchField : public MixedPatchField<Vec3> {
public:
    FluxCorrectedVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    void evaluate(const Vec3* internal, Vec3* boundary) const override;

private:
    std::string phiName_, rhoName_;
};

// freestreamVelocity: mixed condition blending continuously from fixed value
// (freestreamValue) where the flow enters to zero gradient where it leaves,
// by the angle between the current face velocity and the face normal:
// valueFraction = (1 - cos)/2.
// SRFVelocity (SRF solvers): fixed value inletValue, minus the frame
// velocity at the face centres unless `relative`. As OpenFOAM's, the patch
// holds the file's "value" until its first update (the initial flux and
// turbulence fields see that value).
// SRFWallVelocity (wall = true): fixed value minus the frame velocity at the
// face centres, without its component normal to the face.
class SrfVelocityPatchField : public MixedPatchField<Vec3> {
public:
    SrfVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec, bool wall = false);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    Array<Vec3> target_;
};

// adjointOutletPressure (adjointShapeOptimizationFoam): fixed value
// (phia/|Sf| - 1) phi/|Sf| + U & Ua, from the fields phi, phia, U and Ua.
class AdjointOutletPressurePatchField : public MixedPatchField<scalar> {
public:
    AdjointOutletPressurePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
};

// adjointOutletVelocity (adjointShapeOptimizationFoam): fixed value
// phia Sf/|Sf|^2 + (U - n |n & U|)/(|n & U| + SMALL).
class AdjointOutletVelocityPatchField : public MixedPatchField<Vec3> {
public:
    AdjointOutletVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
};

// SRFFreestreamVelocity (SRF solvers): mixed, refValue = UInf (rotated by
// omega t in transient runs) minus the frame velocity at the face centres
// (unless `relative`, steady runs only), valueFraction 1 - pos0(refValue.Sf).
class SrfFreestreamVelocityPatchField : public MixedPatchField<Vec3> {
public:
    SrfFreestreamVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    bool initialValueFromFile() const override { return true; }
    // An inletOutlet condition in OpenFOAM: assignable.
    bool assignable() const override { return true; }
    // OpenFOAM's mixed snGrad always comes from the coefficients, which
    // change (UInf rotates) between an update and the next evaluation.
    bool snGradFromValue() const override { return false; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    bool relative_ = false;
    Vec3 UInf_;
};

class FreestreamVelocityPatchField : public MixedPatchField<Vec3> {
public:
    FreestreamVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec,
                                 const char* type = "freestreamVelocity");
    bool initialValueFromFile() const override { return true; }
    // OpenFOAM's mixed snGrad comes from the coefficients, which change
    // between an update and the next evaluation (the face value read from
    // the file is not the blend of the first update).
    bool snGradFromValue() const override { return false; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
    const Array<Vec3>& freestreamValue() const { return refValue(); }
};

// MRFFreestreamVelocity (OpenFOAM 13): freestreamVelocity whose free stream
// freestreamValue0 turns with the MRF zone (MRFZoneName, or the only zone)
// the other way: cos(theta) U0 - sin(theta) (axis x U0), theta = |Omega| t.
class MrfFreestreamVelocityPatchField : public FreestreamVelocityPatchField {
public:
    MrfFreestreamVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    Vec3 U0_{};
    std::string zone_;
};

// MRFslip (OpenFOAM 13): fixed value from the face cells' velocity made
// relative to the MRF zone (MRFZoneName, or the only zone), its normal
// component removed ((u + (I - 2 n n) & u)/2) and made absolute again;
// zero, or the file's value, before the first update.
class MrfSlipPatchField : public MixedPatchField<Vec3> {
public:
    MrfSlipPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    bool initialValueFromFile() const override { return fromFile_; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    std::string zone_;
    bool fromFile_ = false;
};

// freestreamPressure: mixed condition blending from zero gradient where the
// flow enters to fixed value (freestreamValue) where it leaves, by the
// direction of the face velocity of U (which must be freestreamVelocity on
// the same patch): valueFraction = (1 + cos)/2, or (1 - cos)/2 with
// supersonic true.
class FreestreamPressurePatchField : public MixedPatchField<scalar> {
public:
    FreestreamPressurePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    // OpenFOAM's mixed snGrad comes from the coefficients, also after a
    // field relaxation blended the face values (simpleFoam p.relax()).
    bool snGradFromValue() const override { return false; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    std::string UName_;
    bool supersonic_ = false;
};

// advective / waveTransmissive (OpenFOAM advectiveFvPatchField and
// waveTransmissiveFvPatchField): non-reflecting outflow. The field is
// advected out of the domain with the wave speed w = max(phi/|Sf|, 0)
// (phi/(rho |Sf|) for a mass flux), plus the speed of sound sqrt(gamma/psi)
// for waveTransmissive; the ddt scheme of the field sets the mixed
// coefficients from the boundary values of the previous time steps, with an
// optional relaxation towards fieldInf over the length lInf.
template <class T>
class AdvectivePatchField : public MixedPatchField<T> {
public:
    // acoustic: v2412's acousticWaveTransmissive, advected at the constant
    // advectiveSpeed (no flux).
    AdvectivePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec, bool waveTransmissive,
                        bool acoustic = false);
    bool initialValueFromFile() const override { return valueGiven_; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
    // Until its first update in the time loop the snGrad is OpenFOAM's
    // constructor coefficients' (valueFraction 0, refGradient 0): zero,
    // whatever the face values (an explicit laplacian of the first step).
    // In the loop it is the mixed condition's, from the current refValue
    // and valueFraction: an update changes them before the face values are
    // evaluated (the gradient of the momentum equation's explicit stress).
    bool snGradFromValue() const override { return false; }
    void snGrad(const T* internal, T* out) const override;

private:
    bool inLoop_ = false;
    bool wave_;
    bool valueGiven_;
    std::string fieldName_, phiName_ = "phi", rhoName_ = "rho", psiName_ = "thermo:psi";
    scalar gamma_ = 0;
    scalar speed_ = -1;  // acousticWaveTransmissive advectiveSpeed
    scalar lInf_ = -1;
    T fieldInf_{};
    // Boundary values of the field at the end of the last two time steps
    // (OpenFOAM's field.oldTime() and oldTime().oldTime() on this patch),
    // taken at the first update of each time step.
    Array<T> old_, oldOld_;
    long long snapshotIndex_ = -1;
    long long startIndex_ = 0;  // time index when the field was read
};

// Turbulence inlet conditions (inletOutlet: the computed value where the
// flux enters, zero gradient where it leaves):
//   turbulentIntensityKineticEnergyInlet   k = 1.5 (I |U_b|)^2
//   turbulentMixingLengthDissipationRateInlet  epsilon = Cmu^0.75 k^1.5 / L
//   turbulentMixingLengthFrequencyInlet        omega = sqrt(k) / (Cmu^0.25 L)
class TurbulentInletPatchField : public MixedPatchField<scalar> {
public:
    enum class Model { intensityK, mixingLengthEpsilon, mixingLengthOmega };
    TurbulentInletPatchField(const FvContext& ctx, label patchi, Model model, const PatchFieldSpec<scalar>& spec);
    bool initialValueFromFile() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;

    Model model_;
    scalar coeff_ = 0;  // intensity, or mixing length
    scalar Cmu_ = 0.09;
    // OpenFOAM Foundation cases: the condition's own Cmu (default 0.09).
    bool dictCmu_ = false;
    std::string sourceName_;  // U or k
};

// wedge: axisymmetric constraint. Values are rotated between the wedge
// plane and the centre plane (OpenFOAM wedgeFvPatchField); scalars behave
// as zero gradient.
template <class T>
class WedgePatchField : public PatchField<T> {
public:
    WedgePatchField(const FvContext& ctx, label patchi);
    std::string type() const override { return "wedge"; }
    bool snGradFromValue() const override { return false; }
    void snGrad(const T* internal, T* out) const override;
    void evaluate(const T* internal, T* boundary) const override;
    void valueInternalCoeffs(T* out) const override;
    void valueBoundaryCoeffs(const T* internal, const T* boundary, T* out) const override;
    void gradientInternalCoeffs(T* out) const override;
    void gradientBoundaryCoeffs(const T* internal, const T* boundary, T* out) const override;

    // Rotation from the centre plane to the wedge plane (faceT) and across
    // the cell (cellT = faceT . faceT).
    // Recomputed after the mesh moves (OpenFOAM's wedge patch geometry
    // follows the points).
    const Tensor& faceT() const {
        refresh();
        return faceT_;
    }
    const Tensor& cellT() const {
        refresh();
        return cellT_;
    }

private:
    void refresh() const;
    mutable Tensor faceT_, cellT_;
    mutable long moves_ = -1;
};

// codedFixedValue and codedMixed: a fixed value, or the refValue, refGrad
// and valueFraction of a mixed condition, set by C++ code in the case
// (`code`, optionally `codeInclude` and `localCode`), compiled at run time
// with the system C++ compiler against VelaCFD's subset of the OpenFOAM
// interface (docs/coded.md). The code runs on the host at every update
// with the patch geometry, the time and the adjacent cell values; what it
// sets is copied to the device.
template <class T>
class CodedPatchField : public MixedPatchField<T> {
public:
    CodedPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec, bool mixed);
    // codedFixedValue starts from `value`; codedMixed, like mixed, from its
    // refValue, refGradient and valueFraction entries.
    bool initialValueFromFile() const override { return !mixed_; }
    // codedFixedValue's code sets the face values (operator==) when the
    // condition updates, as fixedValue-derived conditions do; codedMixed's
    // sets the mixed parameters, evaluated later.
    bool valueSetOnUpdate() const override { return !mixed_; }
    // OpenFOAM runs the code in a separate "redirect" condition with its
    // own updated flag: updateCoeffs() runs it only if that flag is clear
    // (else copies what it set last), and evaluate() first evaluates the
    // redirect condition (the code if not updated, then the flag cleared).
    // So the momentum predictor of every step after the first sees the
    // values the code set at the last evaluation of the step before.
    void updateCoeffs(const PatchUpdateArgs& args) override;
    void initEvaluate(const PatchUpdateArgs& args) override;

private:
    void runCode(const PatchUpdateArgs& args);
    void uploadCoded();
    bool mixed_;
    bool redirectUpdated_ = false;
    void* entry_ = nullptr;  // coded::EntryFunction
    std::string name_, fieldName_;
    std::vector<double> Cf_, Sf_, magSf_, deltaCoeffs_, internal_, values_, refValue_, refGrad_, valueFraction_;
    Array<T> cellValues_;
};

// ---------------------------------------------------- free-surface conditions
// (potentialFreeSurfaceFoam; free_surface_patch_fields.cpp)

// waveSurfacePressure (fixed value): the free-surface height zeta on the
// patch moves with the face flux, zeta = zeta0 + dt n phi/|Sf| (Euler and
// CrankNicolson; backward uses the two old levels), divided by the patch
// density when phi is a mass flux, and the value is -g.zeta. The condition
// keeps zeta's patch values and their old-time levels (OpenFOAM keeps them
// in the volVectorField zeta, written by the solver). Keywords: phi, zeta,
// rho (defaults phi, zeta, rho).
class WaveSurfacePressurePatchField : public MixedPatchField<scalar> {
public:
    WaveSurfacePressurePatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    void updateCoeffs(const PatchUpdateArgs& args) override;
    const std::string& zetaName() const { return zetaName_; }
    // zeta on this patch's faces (device; size() values).
    const Array<Vec3>& zeta() const { return zeta_; }
    // Initial zeta (the zeta file's patch values; one value = uniform).
    void setZeta(const std::vector<Vec3>& values);

private:
    std::string phiName_, zetaName_, rhoName_;
    Array<Vec3> zeta_, zeta0_, zeta00_;
    long long timeIndex_ = -1;
    bool haveOld_ = false;
};

// pressureInletOutletParSlipVelocity (mixed): zero gradient where the flux
// leaves; where it enters, the tangential cell velocity with the normal
// component of the flux, refValue = Ut + n phi/|Sf| (phi/rho for a mass
// flux), valueFraction = 1 - pos0(phi). Starts from the file's value.
class PressureInletOutletParSlipVelocityPatchField : public MixedPatchField<Vec3> {
public:
    PressureInletOutletParSlipVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    bool initialValueFromFile() const override { return true; }
    // As OpenFOAM's: assignable, a plain copy (HbyA keeps its own values).
    bool assignable() const override { return true; }
    void assign(const Vec3* values, Vec3* boundary) const override { PatchField<Vec3>::assign(values, boundary); }
    void updateCoeffs(const PatchUpdateArgs& args) override;
    // OpenFOAM's mixed snGrad comes from the coefficients, also between an
    // update and the next evaluation (the face value is then stale: e.g.
    // the stress gradient of a momentum equation when the flux at a face
    // has just turned inward).
    bool snGradFromValue() const override { return false; }

private:
    std::string phiName_, rhoName_;
};

// fixedNormalInletOutletVelocity (directionMixed): the normal component is
// that of the normalVelocity condition (fixedValue or uniformFixedValue),
// the tangential components have zero gradient, or with
// fixTangentialInflow are fixed to normalVelocity's where the flux enters:
// valueFraction = n n (+ neg(phi) (I - n n)). Starts from the file's value.
class FixedNormalInletOutletVelocityPatchField : public PatchField<Vec3> {
public:
    FixedNormalInletOutletVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    ~FixedNormalInletOutletVelocityPatchField() override;
    std::string type() const override { return "fixedNormalInletOutletVelocity"; }
    bool fixesValue() const override { return true; }
    // As OpenFOAM's: assignable (HbyA keeps its own values); an assignment
    // keeps the fixed directions, valueFraction.refValue + (I -
    // valueFraction).value.
    bool assignable() const override { return true; }
    void assign(const Vec3* values, Vec3* boundary) const override;
    bool initialValueFromFile() const override { return true; }
    // OpenFOAM evaluates the patch at the end of updateCoeffs().
    bool valueSetOnUpdate() const override { return true; }
    bool evaluatesOnUpdate() const override { return true; }
    void updateCoeffs(const PatchUpdateArgs& args) override;
    void evaluate(const Vec3* internal, Vec3* boundary) const override;
    bool snGradFromValue() const override { return false; }
    void snGrad(const Vec3* internal, Vec3* out) const override;
    void valueInternalCoeffs(Vec3* out) const override;
    void valueBoundaryCoeffs(const Vec3* internal, const Vec3* boundary, Vec3* out) const override;
    void gradientInternalCoeffs(Vec3* out) const override;
    void gradientBoundaryCoeffs(const Vec3* internal, const Vec3* boundary, Vec3* out) const override;

private:
    std::string phiName_;
    bool fixTangentialInflow_ = false;
    std::unique_ptr<Function1<Vec3>> uniformNormal_;  // uniformFixedValue normalVelocity
    Array<Vec3> refValue_;
    Array<scalar> inflow_;  // neg(phi) with fixTangentialInflow, else 0
};

// Reads a per-face entry ("uniform X" or "nonuniform List<T> N(...)") of a
// boundaryField dictionary: one value or `n` values.
template <class T>
std::vector<T> readPatchValues(const io::Dictionary& dict, const std::string& key, label n);

// Geometry of a wedge patch from its unit normal: the centre-plane normal
// is the coordinate axis the wedge normal leans towards, and faceT rotates
// it onto the wedge normal.
namespace waves {
class WaveModel;
}
// waveVelocity / waveAlpha (interFoam family): fixed values from the wave
// model of the patch (vela/fv/wave_models.hpp, constant/waveProperties or
// the dictionary named by waveDict), updated once per time index.
class WaveVelocityPatchField : public MixedPatchField<Vec3> {
public:
    WaveVelocityPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<Vec3>& spec);
    ~WaveVelocityPatchField() override;
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    std::string dictName_;
};
class WaveAlphaPatchField : public MixedPatchField<scalar> {
public:
    WaveAlphaPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec);
    ~WaveAlphaPatchField() override;
    void updateCoeffs(const PatchUpdateArgs& args) override;

private:
    std::string dictName_;
};

// OpenFOAM 13's (Foundation) waveVelocity and waveAlpha: the patch faces
// take the level-set average of the gas and liquid velocities / the liquid
// (or gas, `liquid false`) fraction of the wave superposition of
// constant/waveProperties (vela/fv/foundation_waves.hpp), cut on the faces'
// triangles. fixedValueInletOutlet: a fixed value, but where the flux
// leaves (phi >= 0) the value coefficients are those of a fixed gradient,
// value - cell value (OpenFOAM 13 fixedValueInletOutletFvPatchField).
template <class T>
class Wave13PatchField : public MixedPatchField<T> {
public:
    Wave13PatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<T>& spec, const char* typeName);
    ~Wave13PatchField() override;
    void updateCoeffs(const PatchUpdateArgs& args) override;
    bool updateOnConstruction() const override { return fromCells_; }
    void valueInternalCoeffs(T* out) const override;
    void valueBoundaryCoeffs(const T* internal, const T* boundary, T* out) const override;

private:
    void updateValues(double t);
    bool fromCells_ = false;  // OpenFOAM 14 waveAlpha/waveVelocity without a value
    bool liquid_ = true;
    std::string phiName_ = "phi";
    Array<scalar> outflow_;  // pos0(phi) per face
    bool cached_ = false;    // refValue holds the waves at cachedTime_
    double cachedTime_ = 0;
    std::uint64_t cachedGeneration_ = 0;
};
extern template class Wave13PatchField<scalar>;
extern template class Wave13PatchField<Vec3>;

// externalCoupled and externalCoupledTemperature: mixed conditions whose
// coefficients the externalCoupled function object sets from the external
// program's files (vela/solvers/external_coupled.hpp). As v1912,
// externalCoupledTemperature without refValue starts from the value with
// refGradient 0 and valueFraction 1; outputTemperature (wall|fluid) and
// htcRefTemperature (cell|user, Tref) choose the temperatures it reports.
// The coefficients are written back.
class ExternalCoupledMixedPatchField : public MixedPatchField<scalar> {
public:
    ExternalCoupledMixedPatchField(const FvContext& ctx, label patchi, const PatchFieldSpec<scalar>& spec,
                                   const std::string& type);
    std::vector<std::pair<std::string, std::string>> stateEntries() const override;
    bool temperature() const { return temperature_; }
    bool fluidOutput() const { return fluidOutput_; }
    bool userReference() const { return userRef_; }
    // The user reference temperature at the current time.
    scalar Tref() const;
    // OpenFOAM 13's own coupling settings (the condition exchanges its
    // values itself, before the energy equation): commsDir, file,
    // initByExternal and log; commsDir() is empty without them.
    const std::string& commsDir() const { return commsDir_; }
    const std::string& file() const { return file_; }
    bool initByExternal() const { return initByExternal_; }
    bool logExchange() const { return logExchange_; }

private:
    bool temperature_ = false, fluidOutput_ = false, userRef_ = false;
    scalar Tref_ = 0;
    std::shared_ptr<Function1<scalar>> TrefFn_;  // a time-varying Tref (v2412)
    std::string commsDir_, file_;
    bool initByExternal_ = false, logExchange_ = false;
};

void wedgeTransforms(const Vec3& wedgeNormal, Tensor& faceT, Tensor& cellT);
// Rotation tensor taking unit vector a to unit vector b (R . a = b).
Tensor rotationTensor(const Vec3& a, const Vec3& b);

}  // namespace vela::fv
