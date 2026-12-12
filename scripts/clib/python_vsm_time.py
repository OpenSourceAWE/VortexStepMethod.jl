"""Time each circulation loop of the Python Vortex-Step-Method (awegroup) on the V3 kite
at the inflow of call_vsm.py.

Usage: python python_vsm_time.py <package dir>
Needs `pip install casadi git+https://github.com/awegroup/Vortex-Step-Method@v2.3.0`.
"""

import statistics
import sys
import tempfile
import time
from pathlib import Path

import yaml

from VSM.core.BodyAerodynamics import BodyAerodynamics
from VSM.core.Solver import Solver


def python_geometry(package, directory):
    """The V3 geometry file, its polar paths under the key the Python VSM reads."""
    wing_dir = package / "data" / "TUDELFT_V3_KITE"
    geometry = yaml.safe_load((wing_dir / "aero_geometry.yaml").read_text())
    for row in geometry["wing_airfoils"]["data"]:
        row[2] = {"csv_file_path": str(wing_dir / row[2]["polar_file_path"])}
    path = Path(directory) / "aero_geometry.yaml"
    path.write_text(yaml.safe_dump(geometry))
    return path


def main(package):
    with tempfile.TemporaryDirectory() as directory:
        body = BodyAerodynamics.instantiate(
            n_panels=50, file_path=python_geometry(package, directory),
            spanwise_panel_distribution="uniform")
    body.va_initialize(2.82, 7.4, 0.0)
    for loop in ("base", "anderson", "casadi_newton"):
        solver = Solver(gamma_loop_type=loop, max_iterations=5000, allowed_error=1e-6,
                        relaxation_factor=0.01,
                        gamma_initial_distribution_type="elliptical",
                        reference_point=[0.422646, 0.0, 9.3667], is_aoa_corrected=False,
                        is_with_attached_trailed_vortex_force=False,
                        is_with_artificial_viscosity=False)
        results = solver.solve(body)
        seconds = []
        for _ in range(20):
            start = time.perf_counter()
            solver.solve(body)
            seconds.append(time.perf_counter() - start)
        force = [results["Fx"], results["Fy"], results["Fz"]]
        print(f"Python VSM {loop}: converged {results['gamma_converged']}, "
              f"force {force} N, median solve {1e3 * statistics.median(seconds):.1f} ms")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
