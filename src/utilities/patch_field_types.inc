// Generated from OpenFOAM v1912's patch field run-time tables (patchSummary
// with generic patch fields disallowed, which lists the valid types).
// Patch field types patchSummary constructs, per field class: always, and
// per library a case's controlDict `libs` entry loads (bit i = kLibs[i]).
// Libraries in kNoBcLibs add none.

constexpr const char* kLibs[] = {"overset", "fvMotionSolvers", "incompressibleTurbulenceModels", "turbulenceModelSchemes", "fieldFunctionObjects", "interfaceTrackingFvMesh", "thermalBaffleModels", "semiPermeableBaffle", "liquidPropertiesFvPatchFields", "distributed", "compressibleTurbulenceModels", "turbulenceModels", "sixDoFRigidBodyMotion"};
constexpr const char* kNoBcLibs[] = {"blockMesh", "OpenFOAM", "rigidBodyDynamics"};
struct LibType { const char* name; unsigned libs; };
struct ClassTypes { const char* cls; const char* base; std::vector<LibType> extra; };
const std::vector<ClassTypes>& patchFieldTypes() {
    static const std::vector<ClassTypes> t = {
        {"volScalarField",
         "advective calculated codedFixedValue codedMixed cyclic cyclicACMI cyclicAMI cyclicSlip "
         "directionMixed empty exprFixedValue exprMixed extrapolatedCalculated fan fanPressure "
         "fixedFluxExtrapolatedPressure fixedFluxPressure fixedGradient fixedInternalValue "
         "fixedJump fixedJumpAMI fixedMean fixedMeanOutletInlet fixedPressureCompressibleDensity "
         "fixedProfile fixedValue freestream freestreamPressure generic inletOutlet "
         "inletOutletTotalTemperature interfaceCompression mapped mappedField "
         "mappedFixedInternalValue mappedFixedPushedInternalValue mixed nonuniformTransformCyclic "
         "outletInlet outletMappedUniformInlet partialSlip phaseHydrostaticPressure plenumPressure "
         "prghPressure prghTotalHydrostaticPressure prghTotalPressure processor processorCyclic "
         "rotatingTotalPressure scaledFixedValue sliced slip symmetry symmetryPlane syringePressure "
         "timeVaryingMappedFixedValue totalPressure totalTemperature turbulentInlet "
         "turbulentIntensityKineticEnergyInlet uniformDensityHydrostaticPressure "
         "uniformFixedGradient uniformFixedValue uniformInletOutlet uniformJump uniformJumpAMI "
         "uniformTotalPressure variableHeightFlowRate waveSurfacePressure waveTransmissive wedge "
         "zeroGradient ",
         {{"MarshakRadiation", 0x157au}, {"MarshakRadiationFixedTemperature", 0x157au}, {"alphatJayatillekeWallFunction", 0x103eu}, {"cellMotion", 0x22u}, {"compressible::alphatJayatillekeWallFunction", 0x157au}, {"compressible::alphatWallFunction", 0x157au}, {"compressible::thermalBaffle", 0x40u}, {"compressible::thermalBaffle1D<hConstSolidThermoPhysics>", 0x157au}, {"compressible::thermalBaffle1D<hPowerSolidThermoPhysics>", 0x157au}, {"compressible::turbulentTemperatureCoupledBaffleMixed", 0x157au}, {"compressible::turbulentTemperatureRadCoupledMixed", 0x157au}, {"convectiveHeatTransfer", 0x157au}, {"energyJump", 0x15fau}, {"energyJumpAMI", 0x15fau}, {"epsilonWallFunction", 0x1dfeu}, {"externalCoupled", 0x10u}, {"externalCoupledTemperature", 0x10u}, {"externalWallHeatFluxTemperature", 0x157au}, {"fWallFunction", 0x1dfeu}, {"fixedEnergy", 0x15fau}, {"fixedIncidentRadiation", 0x157au}, {"fixedUnburntEnthalpy", 0x15fau}, {"freeSurfacePressure", 0x20u}, {"gradientEnergy", 0x15fau}, {"gradientUnburntEnthalpy", 0x15fau}, {"greyDiffusiveRadiation", 0x157au}, {"greyDiffusiveRadiationViewFactor", 0x157au}, {"humidityTemperatureCoupledMixed", 0x100u}, {"kLowReWallFunction", 0x1dfeu}, {"kqRWallFunction", 0x1dfeu}, {"lumpedMassWallTemperature", 0x157au}, {"mixedEnergy", 0x15fau}, {"mixedUnburntEnthalpy", 0x15fau}, {"nutLowReWallFunction", 0x1dfeu}, {"nutTabulatedWallFunction", 0x1dfeu}, {"nutUBlendedWallFunction", 0x1dfeu}, {"nutURoughWallFunction", 0x1dfeu}, {"nutUSpaldingWallFunction", 0x1dfeu}, {"nutUWallFunction", 0x1dfeu}, {"nutkRoughWallFunction", 0x1dfeu}, {"nutkWallFunction", 0x1dfeu}, {"omegaWallFunction", 0x1dfeu}, {"outletMachNumberPressure", 0x157au}, {"outletMappedUniformInletHeatAddition", 0x157au}, {"overset", 0x1u}, {"porousBafflePressure", 0x1dfeu}, {"semiPermeableBaffleMassFraction", 0x80u}, {"surfaceSlipDisplacement", 0x22u}, {"totalFlowRateAdvectiveDiffusive", 0x157au}, {"turbulentMixingLengthDissipationRateInlet", 0x1dfeu}, {"turbulentMixingLengthFrequencyInlet", 0x1dfeu}, {"v2WallFunction", 0x1dfeu}, {"wallHeatTransfer", 0x157au}, {"wideBandDiffusiveRadiation", 0x157au}}},
        {"volVectorField",
         "SRFFreestreamVelocity SRFVelocity SRFWallVelocity activeBaffleVelocity "
         "activePressureForceBaffleVelocity advective calculated codedFixedValue codedMixed cyclic "
         "cyclicACMI cyclicAMI cyclicSlip cylindricalInletVelocity directionMixed empty "
         "exprFixedValue exprMixed extrapolatedCalculated fixedGradient fixedInternalValue "
         "fixedJump fixedJumpAMI fixedMean fixedMeanOutletInlet fixedNormalInletOutletVelocity "
         "fixedNormalSlip fixedProfile fixedValue flowRateInletVelocity flowRateOutletVelocity "
         "fluxCorrectedVelocity freestream freestreamVelocity generic inletOutlet "
         "interstitialInletVelocity mapped mappedField mappedFixedInternalValue "
         "mappedFixedPushedInternalValue mappedFlowRate mappedVelocityFlux "
         "matchedFlowRateOutletVelocity mixed movingWallVelocity noSlip nonuniformTransformCyclic "
         "outletInlet outletMappedUniformInlet outletPhaseMeanVelocity partialSlip "
         "pressureDirectedInletOutletVelocity pressureDirectedInletVelocity "
         "pressureInletOutletParSlipVelocity pressureInletOutletVelocity "
         "pressureInletUniformVelocity pressureInletVelocity pressureNormalInletOutletVelocity "
         "pressurePIDControlInletVelocity processor processorCyclic "
         "rotatingPressureInletOutletVelocity rotatingWallVelocity scaledFixedValue sliced slip "
         "supersonicFreestream surfaceNormalFixedValue swirlFanVelocity swirlFlowRateInletVelocity "
         "swirlInletVelocity symmetry symmetryPlane timeVaryingMappedFixedValue "
         "translatingWallVelocity turbulentDFSEMInlet turbulentDigitalFilterInlet turbulentInlet "
         "uniformFixedGradient uniformFixedValue uniformInletOutlet uniformJump uniformJumpAMI "
         "uniformNormalFixedValue variableHeightFlowRateInletVelocity waveTransmissive wedge "
         "zeroGradient ",
         {{"cellMotion", 0x22u}, {"externalCoupled", 0x10u}, {"fixedShearStress", 0x1dfeu}, {"freeSurfaceVelocity", 0x20u}, {"kqRWallFunction", 0x1dfeu}, {"overset", 0x1u}, {"semiPermeableBaffleVelocity", 0x80u}, {"surfaceSlipDisplacement", 0x22u}}},
        {"volSphericalTensorField",
         "advective calculated codedFixedValue codedMixed cyclic cyclicACMI cyclicAMI cyclicSlip "
         "directionMixed empty exprFixedValue exprMixed extrapolatedCalculated fixedGradient "
         "fixedInternalValue fixedJump fixedJumpAMI fixedMean fixedMeanOutletInlet fixedProfile "
         "fixedValue freestream generic inletOutlet mapped mappedField mappedFixedInternalValue "
         "mappedFixedPushedInternalValue mixed nonuniformTransformCyclic outletInlet "
         "outletMappedUniformInlet partialSlip processor processorCyclic scaledFixedValue sliced "
         "slip symmetry symmetryPlane timeVaryingMappedFixedValue turbulentInlet "
         "uniformFixedGradient uniformFixedValue uniformInletOutlet uniformJump uniformJumpAMI "
         "waveTransmissive wedge zeroGradient ",
         {{"cellMotion", 0x22u}, {"externalCoupled", 0x10u}, {"kqRWallFunction", 0x1dfeu}, {"overset", 0x1u}, {"surfaceSlipDisplacement", 0x22u}}},
        {"volSymmTensorField",
         "advective calculated codedFixedValue codedMixed cyclic cyclicACMI cyclicAMI cyclicSlip "
         "directionMixed empty exprFixedValue exprMixed extrapolatedCalculated fixedGradient "
         "fixedInternalValue fixedJump fixedJumpAMI fixedMean fixedMeanOutletInlet fixedProfile "
         "fixedValue freestream generic inletOutlet mapped mappedField mappedFixedInternalValue "
         "mappedFixedPushedInternalValue mixed nonuniformTransformCyclic outletInlet "
         "outletMappedUniformInlet partialSlip processor processorCyclic scaledFixedValue sliced "
         "slip symmetry symmetryPlane timeVaryingMappedFixedValue turbulentInlet "
         "uniformFixedGradient uniformFixedValue uniformInletOutlet uniformJump uniformJumpAMI "
         "waveTransmissive wedge zeroGradient ",
         {{"cellMotion", 0x22u}, {"externalCoupled", 0x10u}, {"kqRWallFunction", 0x1dfeu}, {"overset", 0x1u}, {"surfaceSlipDisplacement", 0x22u}}},
        {"volTensorField",
         "advective calculated codedFixedValue codedMixed cyclic cyclicACMI cyclicAMI cyclicSlip "
         "directionMixed empty exprFixedValue exprMixed extrapolatedCalculated fixedGradient "
         "fixedInternalValue fixedJump fixedJumpAMI fixedMean fixedMeanOutletInlet fixedNormalSlip "
         "fixedProfile fixedValue freestream generic inletOutlet mapped mappedField "
         "mappedFixedInternalValue mappedFixedPushedInternalValue mixed nonuniformTransformCyclic "
         "outletInlet outletMappedUniformInlet partialSlip processor processorCyclic "
         "scaledFixedValue sliced slip symmetry symmetryPlane timeVaryingMappedFixedValue "
         "turbulentInlet uniformFixedGradient uniformFixedValue uniformInletOutlet uniformJump "
         "uniformJumpAMI waveTransmissive wedge zeroGradient ",
         {{"cellMotion", 0x22u}, {"externalCoupled", 0x10u}, {"kqRWallFunction", 0x1dfeu}, {"overset", 0x1u}, {"surfaceSlipDisplacement", 0x22u}}},
        {"pointScalarField",
         "calculated codedFixedValue cyclic cyclicACMI cyclicAMI cyclicSlip empty exprValue "
         "fixedNormalSlip fixedValue generic nonuniformTransformCyclic processor processorCyclic "
         "slip symmetry symmetryPlane timeVaryingUniformFixedValue value wedge zeroGradient ",
         {{"timeVaryingMappedFixedValue", 0x22u}, {"uniformFixedValue", 0x22u}}},
        {"pointVectorField",
         "calculated codedFixedValue cyclic cyclicACMI cyclicAMI cyclicSlip empty exprValue "
         "fixedNormalSlip fixedValue generic nonuniformTransformCyclic processor processorCyclic "
         "slip symmetry symmetryPlane timeVaryingUniformFixedValue value wedge zeroGradient ",
         {{"angularOscillatingDisplacement", 0x22u}, {"angularOscillatingVelocity", 0x22u}, {"oscillatingDisplacement", 0x22u}, {"oscillatingVelocity", 0x22u}, {"sixDoFRigidBodyDisplacement", 0x1000u}, {"solidBodyMotionDisplacement", 0x177bu}, {"surfaceDisplacement", 0x22u}, {"surfaceSlipDisplacement", 0x22u}, {"timeVaryingMappedFixedValue", 0x22u}, {"uncoupledSixDoFRigidBodyDisplacement", 0x1000u}, {"uniformFixedValue", 0x22u}, {"uniformInterpolatedDisplacement", 0x22u}, {"waveDisplacement", 0x22u}}},
        {"pointSphericalTensorField",
         "calculated codedFixedValue cyclic cyclicACMI cyclicAMI cyclicSlip empty exprValue "
         "fixedNormalSlip fixedValue generic nonuniformTransformCyclic processor processorCyclic "
         "slip symmetry symmetryPlane timeVaryingUniformFixedValue value wedge zeroGradient ",
         {{"timeVaryingMappedFixedValue", 0x22u}, {"uniformFixedValue", 0x22u}}},
        {"pointSymmTensorField",
         "calculated codedFixedValue cyclic cyclicACMI cyclicAMI cyclicSlip empty exprValue "
         "fixedNormalSlip fixedValue generic nonuniformTransformCyclic processor processorCyclic "
         "slip symmetry symmetryPlane timeVaryingUniformFixedValue value wedge zeroGradient ",
         {{"timeVaryingMappedFixedValue", 0x22u}, {"uniformFixedValue", 0x22u}}},
        {"pointTensorField",
         "calculated codedFixedValue cyclic cyclicACMI cyclicAMI cyclicSlip empty exprValue "
         "fixedNormalSlip fixedValue generic nonuniformTransformCyclic processor processorCyclic "
         "slip symmetry symmetryPlane timeVaryingUniformFixedValue value wedge zeroGradient ",
         {{"timeVaryingMappedFixedValue", 0x22u}, {"uniformFixedValue", 0x22u}}},
    };
    return t;
}
