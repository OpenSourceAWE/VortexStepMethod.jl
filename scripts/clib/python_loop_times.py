"""Time the circulation loops of the Python Vortex-Step-Method (awegroup) on the V3 kite,
each at its defaults and at its fastest settings, from a cold and from a warm start, as
julia_loop_times.jl does for Julia.

Usage: OPENBLAS_NUM_THREADS=1 python python_loop_times.py <package dir>
Needs `pip install casadi git+https://github.com/awegroup/Vortex-Step-Method@v2.3.0`.
"""

import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import yaml

from VSM.core.BodyAerodynamics import BodyAerodynamics
from VSM.core.Solver import Solver

# allowed_error bounds the relaxed step in "base" and "anderson", the residual in Newton.
LOOPS = {
    "base, defaults": dict(gamma_loop_type="base"),
    "base, tuned": dict(gamma_loop_type="base", relaxation_factor=0.04,
                        allowed_error=4e-7),
    "anderson, defaults": dict(gamma_loop_type="anderson"),
    "anderson, tuned": dict(gamma_loop_type="anderson", relaxation_factor=0.1,
                            anderson_depth=12),
    "casadi_newton, defaults": dict(gamma_loop_type="casadi_newton"),
    "casadi_newton, tuned": dict(gamma_loop_type="casadi_newton", allowed_error=1e-4),
}
# The force model of the Julia defaults.
FORCE_MODEL = dict(is_aoa_corrected=False, is_with_attached_trailed_vortex_force=False)
N_SOLVES = 20
ALPHA = 7.4  # [°] angle of attack of the timed solves
ALPHA_STEP = 0.5  # [°] change in angle of attack between two warm solves


def v3_kite(package):
    """The V3 kite, its polar paths under the key the Python VSM reads."""
    wing_dir = package / "data" / "TUDELFT_V3_KITE"
    geometry = yaml.safe_load((wing_dir / "aero_geometry.yaml").read_text())
    for row in geometry["wing_airfoils"]["data"]:
        row[2] = {"csv_file_path": str(wing_dir / row[2]["polar_file_path"])}
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "aero_geometry.yaml"
        path.write_text(yaml.safe_dump(geometry))
        return BodyAerodynamics.instantiate(
            n_panels=50, file_path=path, spanwise_panel_distribution="uniform")


def solve_at(solver, body, alpha, gamma=None):
    """Seconds one solve takes, and the circulation it finds."""
    body.va_initialize(2.82, alpha, 0.0)
    start = time.perf_counter()
    results = solver.solve(body, gamma)
    seconds = time.perf_counter() - start
    if not results["gamma_converged"]:
        raise RuntimeError(f"{solver.gamma_loop_type}: no convergence at {alpha} degrees")
    return seconds, np.array(results["gamma_distribution"])


def circulation_error(solver, reference, body, alpha):
    gamma, gamma_reference = (solve_at(each, body, alpha)[1]
                              for each in (solver, reference))
    return np.max(np.abs(gamma - gamma_reference)) / np.max(np.abs(gamma_reference))


def median_times(solvers, body, alphas, warm):
    """Median milliseconds per solve. The loops take turns solve by solve, so a change in
    the machine's speed hits all alike."""
    gammas = [solve_at(solver, body, alphas[-1])[1] for solver in solvers]
    seconds = np.zeros((N_SOLVES, len(solvers)))
    for i in range(N_SOLVES):
        for j, solver in enumerate(solvers):
            seconds[i, j], gammas[j] = solve_at(
                solver, body, alphas[i % len(alphas)], gammas[j] if warm else None)
    return 1e3 * np.median(seconds, axis=0)


def main(package):
    body = v3_kite(package)
    solvers = [Solver(**settings, **FORCE_MODEL) for settings in LOOPS.values()]
    reference = Solver(gamma_loop_type="casadi_newton", allowed_error=1e-12, **FORCE_MODEL)
    errors = [max(circulation_error(solver, reference, body, alpha)
                  for alpha in np.arange(0, 10.1, 0.5)) for solver in solvers]
    cold = median_times(solvers, body, [ALPHA], warm=False)
    warm = median_times(solvers, body, [ALPHA, ALPHA + ALPHA_STEP], warm=True)
    for name, cold_ms, warm_ms, error in zip(LOOPS, cold, warm, errors):
        print(f"Python VSM {name}: cold {cold_ms:.1f} ms, warm {warm_ms:.1f} ms, "
              f"circulation error at 0-10° {error:.0e}")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
