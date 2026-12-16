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
            return subprocess.run([sys.executable, str(CHECKER), root], capture_output=True, text=True)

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
        run = self.check(bad)
        self.assertEqual(run.returncode, 1, run.stderr)
        for filename in bad:
            self.assertIn(f"{filename}:1:", run.stdout + run.stderr)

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
