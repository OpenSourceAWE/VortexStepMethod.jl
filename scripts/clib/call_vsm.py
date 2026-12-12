"""Check the solve, Jacobian and failures of libvsm against Julia, and time them.

Usage: python call_vsm.py
Reads the library build_clib.jl builds and the results julia_reference.jl writes.
Needs numpy, not Julia.
"""

import ctypes
import statistics
import sys
import time

import numpy as np

from solve_v3_kite import FAILURES, LIBRARY, load_library, solve

TOLERANCE = 1e-9
FAILING_INFLOWS = {1: ([10, 0, 0], [0, 0, 5]), 2: ([0, 0, 0], [0, 0, 0])}


def solve_jacobian(lib, va, omega):
    lib.vsm_n_sections.restype = ctypes.c_int64
    n_results = 6 + lib.vsm_n_sections()
    jacobian, results = np.zeros((n_results, 6), order="F"), np.zeros(n_results)
    lib.vsm_jacobian.argtypes = [np.ctypeslib.ndpointer(dtype=float)] * 4
    status = lib.vsm_jacobian(va, omega, jacobian, results)
    if status != 0:
        raise RuntimeError(f"Jacobian failed: {FAILURES[status]}")
    return jacobian


def fails_as(lib, va, omega, reason):
    try:
        solve(lib, va, omega)
    except RuntimeError as error:
        print(error)
        return reason in str(error)
    return False


def relative_error(value, reference):
    return np.max(np.abs(value - reference)) / np.max(np.abs(reference))


def main():
    start = time.perf_counter()
    lib = load_library()
    load_seconds = time.perf_counter() - start

    bundle = LIBRARY.parent.parent
    lines = (bundle.parent / "julia_reference.txt").read_text().split("\n")
    va, *references, jacobian_jl = (
        np.array(line.split(), dtype=float) for line in lines[:5])
    julia_seconds = float(lines[5])

    start = time.perf_counter()
    solve(lib, va)
    first_solve_seconds = time.perf_counter() - start
    seconds = []
    for _ in range(200):
        start = time.perf_counter()
        solve(lib, va)
        seconds.append(time.perf_counter() - start)

    jacobian = solve_jacobian(lib, va, np.zeros(3))
    failures_ok = all([fails_as(lib, *inflow, FAILURES[status])
                       for status, inflow in FAILING_INFLOWS.items()])
    force, moment, gamma = solve(lib, va)
    errors = {name: relative_error(value, reference) for name, value, reference in zip(
        ("force", "moment", "gamma", "Jacobian"),
        (force, moment, gamma, jacobian.ravel(order="F")), (*references, jacobian_jl))}

    bundle_bytes = sum(file.stat().st_size for file in bundle.rglob("*")
                       if file.is_file() and not file.is_symlink())
    print(f"force {force} N, moment {moment} Nm")
    print("max relative difference to Julia: " +
          ", ".join(f"{name} {error:.1e}" for name, error in errors.items()))
    print(f"median solve: from Python {1e3 * statistics.median(seconds):.3f} ms, "
          f"in Julia {1e3 * julia_seconds:.3f} ms")
    print(f"library load and first call {1e3 * load_seconds:.0f} ms, first solve "
          f"{1e3 * first_solve_seconds:.1f} ms")
    print(f"libvsm.so {LIBRARY.stat().st_size / 2**20:.1f} MiB, "
          f"bundle {bundle_bytes / 2**20:.0f} MiB")
    ok = failures_ok and max(errors.values()) < TOLERANCE
    print("PASS" if ok else "FAIL", f"(tolerance {TOLERANCE:g})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
