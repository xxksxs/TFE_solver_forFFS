"""Run directly with python tests/module_dependencies_tests.py."""

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


CHECKER = Path(__file__).resolve().parents[1] / "scripts" / "check_module_dependencies.py"


class ModuleDependencies(unittest.TestCase):
    def check(self, sources):
        with tempfile.TemporaryDirectory() as root:
            for filename, text in sources.items():
                path = Path(root, filename)
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(text, encoding="utf-8")
            return subprocess.run([sys.executable, "-B", str(CHECKER), root], capture_output=True, text=True)

    def assert_rejected(self, bad):
        run = self.check(bad)
        self.assertEqual(run.returncode, 1, run.stderr)
        for filename in bad:
            self.assertIn(f"{filename}:1:", run.stderr)
        self.assertEqual(len(run.stderr.splitlines()), len(bad), run.stderr)

    def test_reports_all_violations_with_locations(self):
        bad = {
            "src/linalg/K.cpp": '#include "bpfem/fem/FEMAssembler.hpp"',
            "include/bpfem/fem/F.hpp": '# include <bpfem/tfe/ModalSystem.hpp>',
            "src/fem/New.cpp": '#include "../tfe/ModalSystem.hpp"',
            "src/fastsweep/P.cpp": '#include "bpfem/post/VfOutput.hpp"',
            "src/sweep/awe/A.cpp": 'std::ofstream file("hidden.csv");',
            "src/sweep/vf/V.cpp": 'std::filesystem::create_directories(dir);',
            "src/sweep/direct/D.cpp": 'post::SweepOutput(dir).diagnostics(d);',
        }
        self.assert_rejected(bad)

    def test_reverse_dependencies_in_both_source_trees(self):
        self.assert_rejected({
            "src/main.cpp": '#include "bpfem/factory/SparseSolverFactory.hpp"',
            "src/io/A.cpp": '#include <bpfem/fem/FEMAssembler.hpp>',
            "include/bpfem/apm/A.hpp": '#include "../tfe/TransfiniteElementBuilder.hpp"',
            "src/tfe/A.cpp": '#include "bpfem/sweep/ISweepStrategy.hpp"',
            "include/bpfem/bc/A.hpp": '#include "bpfem/fem/FEMAssembler.hpp"',
            "src/fem/A.cpp": '#include "bpfem/bc/WavePortBC.hpp"',
            "src/factory/A.cpp": '#include "bpfem/app/Application.hpp"',
            "src/app/A.cpp": '#include "bpfem/sweep/direct/DirectSweep.hpp"',
            "src/fastsweep/A.cpp": '#include "bpfem/factory/SparseSolverFactory.hpp"',
            "src/sweep/direct/A.cpp": '#include "bpfem/io/NGMeshParser.hpp"',
            "src/sweep/vf/A.cpp": '#include "bpfem/app/Application.hpp"',
            "src/mor/A.cpp": '#include "bpfem/post/OutputWriter.hpp"',
            "src/core/A.cpp": '#include "bpfem/linalg/SparseMatrix.hpp"',
            "src/post/A.cpp": '#include "bpfem/sweep/ISweepStrategy.hpp"',
        })

    def test_concrete_backends_and_strategies_belong_in_their_factories(self):
        self.assert_rejected({
            "src/app/ModelBuilder.cpp": '#include "bpfem/linalg/PardisoBackend.hpp"',
            "src/sweep/wcawe/W.cpp": '#include "bpfem/linalg/MumpsBackend.hpp"',
            "src/fastsweep/A.cpp": '#include "bpfem/linalg/PreconSchwarz.hpp"',
            "include/bpfem/factory/SweepStrategyFactory.hpp": '#include "bpfem/sweep/AlpsSweep.hpp"',
            "include/bpfem/factory/SparseSolverFactory.hpp": '#include "bpfem/linalg/BiCGStabBackend.hpp"',
            "src/factory/SparseSolverFactory.cpp": '#include "bpfem/sweep/wcawe/WcaweSweep.hpp"',
            "src/factory/SweepStrategyFactory.cpp": '#include "bpfem/linalg/GmresBackend.hpp"',
        })

    def test_no_private_headers_across_modules_or_in_public_headers(self):
        self.assert_rejected({
            "src/app/RunPublisher.cpp": '#include "../core/SweepNames.hpp"',
            "src/post/Diagnostics.cpp": '#include "../core/JsonFormatting.hpp"',
            "include/bpfem/app/Application.hpp": '#include "../../../src/app/CommandLine.hpp"',
            "include/bpfem/sweep/awe/A.hpp": '#include "../../../../src/sweep/awe/Private.hpp"',
        })

    def test_only_analytic_builder_can_import_the_shared_fem_triangle_from_apm(self):
        triangle = '#include "bpfem/fem/detail/PortTriangle.hpp"'
        valid = self.check({
            "src/apm/AnalyticPortBuilder.cpp": triangle,
            "include/bpfem/fem/detail/PortTriangle.hpp": '#include "bpfem/core/Math.hpp"',
        })
        self.assertEqual(valid.returncode, 0, valid.stderr)
        self.assert_rejected({
            "src/apm/Other.cpp": triangle,
            "include/bpfem/apm/AnalyticPortBuilder.hpp": triangle,
            "src/apm/AnalyticPortBuilder.cpp": '#include "bpfem/fem/detail/Other.hpp"',
        })

    def test_sweep_implementations_cannot_leak_through_compatibility_headers(self):
        self.assert_rejected({
            "src/sweep/mgawe/M.cpp": '#include "bpfem/sweep/wcawe/PolynomialWcaweRecurrence.hpp"',
            "src/sweep/wcawe/W.cpp": '#include "bpfem/sweep/MgaweSweep.hpp"',
            "src/sweep/alps/A.cpp": '#include "bpfem/fastsweep/VectorFitting.hpp"',
            "src/sweep/vf/V.cpp": '#include "bpfem/mor/AlpsSweep.hpp"',
            "src/sweep/awe/A.cpp": '#include "../mgawe/MgawePaper.hpp"',
            "src/sweep/gawe/G.cpp": '#include "bpfem/sweep/mgawe/MgawePrivate.hpp"',
            "src/sweep/FullOrderPortSampler.cpp": '#include "direct/PortBatch.hpp"',
            "src/fastsweep/Shared.cpp": '#include "bpfem/sweep/ISweepStrategy.hpp"',
            "src/fastsweep/Shared2.cpp": '#include "bpfem/fastsweep/PadeApproximant.hpp"',
            "include/bpfem/fastsweep/VectorFitting.hpp": '#include "bpfem/sweep/awe/PadeApproximant.hpp"',
            "include/bpfem/sweep/WcaweSweep.hpp": '#include "bpfem/sweep/mgawe/MgaweSweep.hpp"',
            "include/bpfem/fastsweep/extra/MomentDiagnostics.hpp": '#include "bpfem/post/MomentDiagnostics.hpp"',
        })

    def test_normalizes_include_paths_and_keeps_physical_line_numbers(self):
        run = self.check({
            "include/bpfem/core/Head.hpp": '/* line 1\n line 2 */\n# include <./bpfem//app/Application.hpp>',
            "src/sweep/mgawe/Step.cpp": r'#include "..\wcawe\WcaweGroup.hpp"',
            "src/sweep/mgawe/Step2.cpp": r'#include "bpfem\fastsweep\PolynomialWcaweRecurrence.hpp"',
            "src/io/Read.cxx": '#include "../../include/bpfem/core/../app/Application.hpp"',
            "src/linalg/Matrix.cpp": '#include "bpfem/core/../../bpfem/app/Application.hpp"',
        })
        self.assertEqual(run.returncode, 1, run.stderr)
        self.assertIn("include/bpfem/core/Head.hpp:3:", run.stderr)
        for source in ("sweep/mgawe/Step.cpp", "sweep/mgawe/Step2.cpp", "io/Read.cxx", "linalg/Matrix.cpp"):
            self.assertIn(f"src/{source}:1:", run.stderr)
        self.assertEqual(len(run.stderr.splitlines()), 5, run.stderr)

    def test_windows_case_variants_do_not_hide_legacy_algorithm_owners(self):
        self.assert_rejected({
            "include/bpfem/core/A.hpp": '#include <BPFEM/app/Application.hpp>',
            "src/sweep/alps/A.cpp": '#include "bpfem/fastsweep/vectorfitting.hpp"',
            "src/sweep/mgawe/A.cpp": '#include "bpfem/sweep/WCAWESWEEP.hpp"',
        })

    def test_comments_and_quoted_examples_do_not_trigger_or_mask_violations(self):
        run = self.check({
            "src/sweep/vf/V.cpp": (
                'const char *msg = "std::ofstream and std::fopen";\n'
                'const char *example = R"doc(\n#include "bpfem/app/Application.hpp"\n)doc";\n'
                '/* disabled std::ofstream */\n'
                'auto url = "http://host"; std::ofstream stream;\n'
            ),
            "include/bpfem/core/C.hpp": (
                '// /* opening delimiter in comment\n'
                '#include /* model */ "bpfem/fem/FEMAssembler.hpp"\n'
                '// closing delimiter */\n'
            ),
        })
        self.assertEqual(run.returncode, 1, run.stderr)
        self.assertIn("src/sweep/vf/V.cpp:6:", run.stderr)
        self.assertIn("include/bpfem/core/C.hpp:2:", run.stderr)
        self.assertEqual(len(run.stderr.splitlines()), 2, run.stderr)

    def test_new_modules_cannot_silently_bypass_the_scan(self):
        run = self.check({
            "include/bpfem/core/Types.hpp": "#pragma once",
            "src/new_module/Unclassified.cpp": '#include "bpfem/core/Types.hpp"',
        })
        self.assertEqual(run.returncode, 1, run.stderr)
        self.assertIn("src/new_module/Unclassified.cpp", run.stderr)

    def test_model_contracts_and_injection_points(self):
        valid = {
            "src/main.cpp": '#include "bpfem/app/Application.hpp"',
            "src/app/Application.cpp": '#include "CommandLine.hpp"\n#include "bpfem/factory/SweepStrategyFactory.hpp"',
            "src/app/RunPublisher.cpp": '#include "bpfem/sweep/ISweepStrategy.hpp"',
            "src/io/Parser.cpp": '#include "../../include/bpfem/core/Types.hpp"',
            "src/tfe/ModalSystem.cpp": '#include "bpfem/fem/FEMAssembler.hpp"',
            "include/bpfem/tfe/TransfiniteElementBuilder.hpp": '#include "bpfem/apm/AnalyticPortBuilder.hpp"',
            "include/bpfem/apm/AnalyticPortBuilder.hpp": '#include "bpfem/fem/EdgeTopology.hpp"',
            "src/fem/FEMAssembler.cpp": '#include "bpfem/bc/WavePortBC.hpp"',
            "include/bpfem/bc/WavePortBC.hpp": '#include "bpfem/fem/PortModeSolver.hpp"',
            "src/factory/SweepStrategyFactory.cpp": '#include <bpfem/sweep/vf/VfSweep.hpp>',
            "src/factory/SparseSolverFactory.cpp": '#include "bpfem/linalg/PreconSchwarz.hpp"',
            "include/bpfem/factory/SparseSolverFactory.hpp": '#include "bpfem/linalg/ISparseSolver.hpp"',
            "src/core/Build.cpp": '#include <openssl/evp.h>\n#include "BpfemBuildProvenance.hpp"',
        }
        run = self.check(valid)
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertIn(f"Checked {len(valid)} source files", run.stdout)

    def test_sweep_sharing_and_exact_legacy_redirects(self):
        run = self.check({
            "include/bpfem/sweep/gawe/GaweSweep.hpp": '#include "bpfem/sweep/mgawe/MgaweSweep.hpp"',
            "include/bpfem/sweep/VfProbeSampling.hpp": '#include "vf/VfProbeSampling.hpp"',
            "include/bpfem/mor/AlpsSweep.hpp": '#include "bpfem/sweep/AlpsSweep.hpp"',
            "include/bpfem/fastsweep/VectorFitting.hpp": '#include "bpfem/sweep/vf/VectorFitting.hpp"',
            "include/bpfem/fastsweep/MomentDiagnostics.hpp": '#include "bpfem/post/MomentDiagnostics.hpp"',
            "src/sweep/vf/V.cpp": '#include "bpfem/sweep/FullOrderPortSampler.hpp"',
            "src/sweep/direct/D.cpp": '#include "../PortBatch.hpp"',
            "src/sweep/mgawe/M.cpp": '#include "bpfem/fastsweep/PolynomialMomentRecurrence.hpp"',
            "src/sweep/wcawe/W.cpp": '#include "../BacksolveWindow.hpp"\n#include "WcaweGroup.hpp"',
            "src/fastsweep/F.cpp": '#include "bpfem/linalg/FactorizedSolveSession.hpp"',
        })
        self.assertEqual(run.returncode, 0, run.stderr)

    def test_compatible_headers_and_comments(self):
        run = self.check({
            "src/linalg/K.cpp": '#include "bpfem/core/Types.hpp"',
            "include/bpfem/fem/F.hpp": '#include "bpfem/bc/IBoundaryCondition.hpp"',
            "include/bpfem/fastsweep/FastSweepDiagnostics.hpp": '#include "bpfem/post/FastSweepDiagnostics.hpp"',
            "src/sweep/direct/D.cpp": '#include "bpfem/post/ResultExtractor.hpp"\n// std::ofstream',
            "src/post/SweepOutput.cpp": '#include <fstream>',
        })
        self.assertEqual(run.returncode, 0, run.stderr)


if __name__ == "__main__":
    unittest.main()
