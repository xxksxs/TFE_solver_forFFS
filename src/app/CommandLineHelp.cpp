#include "CommandLine.hpp"

#include <ostream>

namespace fem::cli {

void writeHelp(std::ostream& out) {
    out << "Usage: bp_fem_solver [--aedt wg_bp_filter.aedt] [--mesh current.ngmesh] [--out result]\n"
        << "                     [--input-pairing <manifest>]\n"
        << "                     [--sweep-points <count>] [--max-sweep-points 101]\n"
        << "                     [--max-iterations 400] [--tolerance 1e-7]\n"
        << "                     [--basis-order 0|1] [--field-output-order 1|2|3]\n"
        << "                     [--write-all-fields|--no-write-all-fields]\n"
        << "                     [--field-incident <1-based channel>] (matrix field output, default channel 1)\n"
        << "                     [--sweep direct|alps|awe|gawe|mgawe|wcawe|vf]\n"
        << "                     [--s-output matrix|legacy] (VF requires matrix output)\n"
        << "                     [--alps-order 12] [--alps-krylov-order <deprecated-alias>] [--alps-expansion <Hz>]\n"
        << "                     [--alps-model block|pade|projected|ritz] [--alps-adaptive (block/ritz)]\n"
        << "                     ALPS defaults to fixed block, 12 steps and full matrix output.\n"
        << "                     Other models and --alps-adaptive use legacy output. Block and Ritz require oneMKL.\n"
        << "                     Modal TFE Block matrix: [--alps-port-adaptive [--alps-port-cond-max 1e12] [--alps-port-max-order 21]]\n"
        << "                     [--alps-eigen-adaptive [--alps-s-tol 1e-7] [--alps-response-guard]] (--alps-order limits block steps)\n"
        << "                     [--mgawe-model taylor|chebyshev|residual|paper] (fixed paper: numerical --s-output matrix or modal TFE also supported)\n"
        << "                     [--mgawe-matrix-degree 8] [--mgawe-rhs-degree 8]\n"
        << "                     [--awe-order 8] [--awe-expansion <Hz>] [--awe-field-pade]\n"
        << "                     [--gawe-order 12] [--gawe-expansion <Hz>] [--gawe-drop-tolerance 1e-10]\n"
        << "                     [--mgawe-points 3] [--mgawe-order 12] [--mgawe-drop-tolerance 1e-10] [--mgawe-adaptive|--mgawe-2001]\n"
        << "                     [--mgawe-adaptive-true-residual] [--mgawe-true-residual-tolerance 1e-3]\n"
        << "                     [--mgawe-expansion <Hz> <order>] (repeatable)\n"
        << "                     [--wcawe-order 12] [--wcawe-drop-tolerance 1e-12] [--wcawe-check-moments] [--wcawe-residual-diagnostics]\n"
        << "                     [--report-true-residual <tolerance>] for MGAWE/WCAWE or projected/block/ritz ALPS (diagnostics only)\n"
        << "                     [--vf-poles 6] [--vf-max-iters 10] [--vf-samples 13] [--vf-check-points 6]\n"
        << "                     [--vf-sampling fixed|adaptive|adaptive-probe] (default fixed)\n"
        << "                     --vf-samples sets the fixed count or the adaptive training limit\n"
        << "                     adaptive-probe requires --vf-seed-count N --vf-max-gap-hz Hz --vf-solve-budget N\n"
        << "                       [--vf-seed-layout uniform|chebyshev] (budget includes final blind checks)\n"
        << "                     [--vf-atol 1e-4] [--vf-rtol 1e-2] (VF requires oneMKL)\n"
        << "                     [--vf-slope off|all|cost (adaptive-probe only)]\n"
        << "                     [--vf-diagnostic derivative|reference --vf-diagnostic-hz Hz[,Hz...]]\n"
        << "                     [--port-method numerical|analytic|tfe] [--tfe-modes-per-port N]\n"
        << "                     [--tfe-formulation legacy|modal] (modal: Direct, MGAWE paper, Block ALPS matrix, or WCAWE --s-output matrix with one mode per port)\n"
        << "                     [--wave-port-extra-modes N] (numerical Direct/VF ports, default 0)\n"
        << "                     [--linear-solver auto|direct|bicgstab|gmres|mumps]\n"
        << "                     [--precon none|jacobi|ilu0|schwarz] [--gmres-restart 30]\n"
        << "                     [--iterative-spmv native|mkl]\n"
        << "                     [--pardiso-mode incore|ooc] [--mumps-mode incore|ooc|blr]\n"
        << "                     [--mumps-blr-tolerance 1e-10] [--schwarz-subdomains 8]\n"
        << "                     [--schwarz-overlap 1] [--schwarz-local-solver pardiso|mumps]\n";
}

}  // namespace fem::cli
