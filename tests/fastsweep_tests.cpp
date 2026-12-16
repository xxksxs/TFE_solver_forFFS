#include "fastsweep/Cases.hpp"

#include <exception>
#include <iostream>

int main() try {
    using namespace fastsweep_tests;
    testCheckedMatrixProduct();
    testFactorizedSolveSessionCounts();
#ifdef BPFEM_USE_MKL
    testPardisoFactorizedLifecycle();
#endif
    testPolynomialMomentRecurrence();
    testTfeEquivalence();
    testModalDirect();
    testMgawePaper();
    testLosslessP1FiniteDifference();
    testPadeApproximant();
    testLanczosPadeModel();
    testStandardBilateralLanczosInvariants();
    testLanczosBreakdownPaths();
    testWellConditionedBasisBuilder();
    testIncrementalWcaweGram();
    testUpperTriangularBlockAction();
    testWcawePortCombination();
    testPolynomialWcaweRecurrence();
    testWcaweRejectsNaiveNormalizedRecurrence();
    testWcaweBreakdownStopsRecurrence();
    testGalerkinReducedModel();
    testDirectedPortLineIntegratesElementTraces();
    testDirectedPortLineOrientsEveryModeRepresentation();
    testUndrivenHigherWaveModeUsesOutgoingBoundary();
    testUnitPortExcitationAndMatrixColumn();
    testDominantPortProjectionsAndCutoff();
    testFullMatrixFrequencyDerivative();
    testMatrixDiagnostics();
    testDiagnosticStatesAndColumnSummary();
    testSweepOutputIsolation();
    testSelectedMatrixFieldsMatchTheirScatteringColumns();
    testUniformPortMaterialUsesDielectricCutoffAndPower();
    testUniformPortMaterialMatchesAssemblyTaylorAndSweep();
    testMgaweDeflationIsRelativeToMomentNorm();
    testWcaweLowOrderProjection();
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
