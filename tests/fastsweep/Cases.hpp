#pragma once

namespace fastsweep_tests {
void testMgawePaper();
void testTfeEquivalence();
void testModalDirect();

// SolverLifecycle
void testCheckedMatrixProduct();
void testFactorizedSolveSessionCounts();
#ifdef BPFEM_USE_MKL
void testPardisoFactorizedLifecycle();
#endif

// MomentsAndPade
void testPolynomialMomentRecurrence();
void testLosslessP1FiniteDifference();
void testPadeApproximant();

// Lanczos
void testLanczosPadeModel();
void testStandardBilateralLanczosInvariants();
void testLanczosBreakdownPaths();

// WcaweRecurrence
void testIncrementalWcaweGram();
void testWellConditionedBasisBuilder();
void testUpperTriangularBlockAction();
void testWcawePortCombination();
void testPolynomialWcaweRecurrence();
void testWcaweRejectsNaiveNormalizedRecurrence();
void testWcaweBreakdownStopsRecurrence();

// GalerkinProjection
void testGalerkinReducedModel();
void testMgaweDeflationIsRelativeToMomentNorm();
void testWcaweLowOrderProjection();

// WavePorts
void testDirectedPortLineIntegratesElementTraces();
void testDirectedPortLineOrientsEveryModeRepresentation();
void testUndrivenHigherWaveModeUsesOutgoingBoundary();
void testUniformPortMaterialUsesDielectricCutoffAndPower();
void testUniformPortMaterialMatchesAssemblyTaylorAndSweep();

// ScatteringMatrix
void testUnitPortExcitationAndMatrixColumn();
void testDominantPortProjectionsAndCutoff();
void testFullMatrixFrequencyDerivative();

// Diagnostics
void testSweepOutputIsolation();
void testDiagnosticStatesAndColumnSummary();
void testMatrixDiagnostics();
void testSelectedMatrixFieldsMatchTheirScatteringColumns();

}  // namespace fastsweep_tests
