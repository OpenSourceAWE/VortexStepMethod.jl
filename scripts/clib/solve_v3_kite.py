"""Solve the TU Delft V3 kite from Python with the library build_clib.jl builds.

Usage: python solve_v3_kite.py
Needs numpy, not Julia.
"""

import ctypes
from pathlib import Path

import numpy as np

LIBRARY = Path(__file__).parent / "build" / "bundle" / "lib" / "libvsm.so"
FAILURES = {1: "the circulation did not converge", 2: "Julia threw an error",
            3: "the library was built for another number of sections"}


def load_library(path=LIBRARY):
    lib = ctypes.CDLL(str(path))
    lib.vsm_n_panels.restype = ctypes.c_int64
    vector = np.ctypeslib.ndpointer(dtype=float, shape=(3,))
    circulation = np.ctypeslib.ndpointer(dtype=float, shape=(lib.vsm_n_panels(),))
    lib.vsm_solve.argtypes = [vector, vector, vector, vector, circulation]
    return lib


def solve(lib, va, omega=(0, 0, 0)):
    """Force [N], moment [Nm] and circulation per panel [m²/s] at wind va [m/s] and
    body rates omega [rad/s]. Raises RuntimeError when the solve fails."""
    force, moment, gamma = np.zeros(3), np.zeros(3), np.zeros(lib.vsm_n_panels())
    status = lib.vsm_solve(np.array(va, dtype=float), np.array(omega, dtype=float),
                           force, moment, gamma)
    if status != 0:
        raise RuntimeError(f"solve failed at va = {va} m/s, omega = {omega} rad/s: "
                           f"{FAILURES[status]}")
    return force, moment, gamma


if __name__ == "__main__":
    lib = load_library()
    alpha = np.deg2rad(8)
    force, moment, gamma = solve(lib, va=[10 * np.cos(alpha), 0, 10 * np.sin(alpha)])
    print(f"force {force.round(1)} N, moment {moment.round(1)} Nm")
    print(f"circulation of {gamma.size} panels, at most {gamma.max():.2f} m²/s")

    try:
        solve(lib, va=[0, 0, 0])
    except RuntimeError as error:
        print(error)
