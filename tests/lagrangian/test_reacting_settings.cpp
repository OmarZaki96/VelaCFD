// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Reacting cloud settings: a one-way water droplet cloud of the
// reactingParcelFoam kind (singleMixtureFraction, liquidEvaporation,
// RanzMarshall) and a spray cloud (singlePhaseMixture, liquidEvaporationBoil).
#include "../test_util.hpp"
#include "vela/io/parser.hpp"
#include "vela/lagrangian/reacting_settings.hpp"

using namespace vela;

static void run() {
    const io::Dictionary thermo = io::parseDictionary("liquids { H2O; } solids {}", "thermo");
    const io::Dictionary cloud = io::parseDictionary(R"(
solution
{
    coupled false;
    sourceTerms { schemes { rho explicit 1; U explicit 1; Yi explicit 1; h semiImplicit 0.5; } }
    integrationSchemes { U Euler; T analytical; }
}
constantProperties { rho0 1000; T0 350; Cp0 4100; constantVolume false; }
subModels
{
    heatTransferModel RanzMarshall;
    RanzMarshallCoeffs { BirdCorrection off; }
    compositionModel singleMixtureFraction;
    singleMixtureFractionCoeffs
    {
        phases ( gas {} liquid { H2O 1; } solid {} );
        YGasTot0 0; YLiquidTot0 1; YSolidTot0 0;
    }
    phaseChangeModel liquidEvaporation;
    liquidEvaporationCoeffs { enthalpyTransfer enthalpyDifference; activeLiquids ( H2O ); }
    devolatilisationModel none;
    surfaceReactionModel none;
}
)",
                                                     "cloud");
    lagrangian::ReactingSettings s =
        lagrangian::readReactingSettings(lagrangian::CloudKind::reactingMultiphase, cloud, thermo, "cloud");
    CHECK(s.T0 == 350 && s.Cp0 == 4100 && s.TMin == 200 && s.TMax == 5000 && s.pMin == 1000);
    CHECK(s.integT == 1 && s.heatTransfer && !s.bird);
    CHECK(s.hSemiImplicit && s.hCoeff == 0.5);
    CHECK(s.idGas == 0 && s.idLiquid == 1 && s.idSolid == 2);
    CHECK(s.YMixture0.size() == 3 && s.YMixture0[1] == 1);
    CHECK(s.nY() == 4 && s.phaseOffset(1) == 3);
    CHECK(s.phaseChange.model == 1 && s.phaseChange.enthalpyTransfer == 1 && s.phaseChange.nActive == 1);
    lagrangian::mapCarrierSpecies(s, {"air", "H2O"}, "cloud");
    CHECK(s.phaseChange.carrierId[0] == 1);
    CHECK(s.phases[1].carrierIds[0] == 1);
    CHECK(s.phases[1].stateLabel() == "(l)");

    // A spray cloud: one liquid phase, ReitzDiwakar breakup, Bird correction.
    const io::Dictionary thermoC7 = io::parseDictionary("liquids { C7H16; } solids {}", "thermo");
    const io::Dictionary spray = io::parseDictionary(R"(
solution
{
    coupled true;
    cellValueSourceCorrection on;
    sourceTerms { schemes { rho explicit 1; U explicit 1; Yi explicit 1; h explicit 1; } }
    integrationSchemes { U Euler; T analytical; }
}
constantProperties { T0 320; rho0 1000; Cp0 4187; constantVolume false; }
subModels
{
    heatTransferModel RanzMarshall;
    RanzMarshallCoeffs { BirdCorrection true; }
    compositionModel singlePhaseMixture;
    singlePhaseMixtureCoeffs { phases ( liquid { C7H16 1; } ); }
    phaseChangeModel liquidEvaporationBoil;
    liquidEvaporationBoilCoeffs { enthalpyTransfer enthalpyDifference; activeLiquids ( C7H16 ); }
    atomizationModel none;
    breakupModel ReitzDiwakar;
    ReitzDiwakarCoeffs { solveOscillationEq yes; Cbag 6; Cb 0.785; Cstrip 0.5; Cs 10; }
}
)",
                                                     "cloud");
    const lagrangian::ReactingSettings sp =
        lagrangian::readReactingSettings(lagrangian::CloudKind::reacting, spray, thermoC7, "cloud", true);
    CHECK(sp.spray && sp.breakup == 1 && sp.bird && sp.idLiquid == 0);
    CHECK(sp.Cbag == 6 && sp.Cb == 0.785 && sp.Cstrip == 0.5 && sp.Cs == 10 && sp.y0 == 0 && sp.yDot0 == 0);
    CHECK(sp.phaseChange.model == 2);
}

VELA_TEST_MAIN(run)
