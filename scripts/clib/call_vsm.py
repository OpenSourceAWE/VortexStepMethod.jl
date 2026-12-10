"""Solve the wing of libvsm from Python and compare with Julia.

Usage: python call_vsm.py <package dir>
Reads the library build_clib.jl wrote to scripts/clib/build/bundle and the results
julia_reference.jl wrote beside it. Needs numpy, not Julia.
"""

import ctypes
import statistics
import sys
import time
from pathlib import Path

import numpy as np

DOUBLE_P = ctypes.POINTER(ctypes.c_double)
TOLERANCE = 1e-9


def load_library(path):
    lib = ctypes.CDLL(str(path))
    lib.vsm_n_panels.restype = ctypes.c_int64
    lib.vsm_n_sections.restype = ctypes.c_int64
    lib.vsm_solve.restype = ctypes.c_int32
    lib.vsm_solve.argtypes = [DOUBLE_P] * 5
    lib.vsm_jacobian.restype = ctypes.c_int32
    lib.vsm_jacobian.argtypes = [DOUBLE_P] * 4
    return lib


def pointers(*arrays):
    return [array.ctypes.data_as(DOUBLE_P) for array in arrays]


def relative_error(value, reference):
    return np.max(np.abs(value - reference)) / np.max(np.abs(reference))


def main(package):
    build = package / "scripts" / "clib" / "build"
    library = build / "bundle" / "lib" / "libvsm.so"
    start = time.perf_counter()
    lib = load_library(library)
    n_panels = lib.vsm_n_panels()
    load_seconds = time.perf_counter() - start

    lines = (build / "julia_reference.txt").read_text().split("\n")
    va, force_jl, moment_jl, gamma_jl, jacobian_jl = (
        np.array(line.split(), dtype=float) for line in lines[:5])
    julia_seconds = float(lines[5])

    omega, force, moment = np.zeros(3), np.zeros(3), np.zeros(3)
    gamma = np.zeros(n_panels)
    arguments = pointers(va, omega, force, moment, gamma)
    start = time.perf_counter()
    status = lib.vsm_solve(*arguments)
    first_solve_seconds = time.perf_counter() - start
    seconds = []
    for _ in range(200):
        start = time.perf_counter()
        lib.vsm_solve(*arguments)
        seconds.append(time.perf_counter() - start)

    n_results = 6 + lib.vsm_n_sections()
    jacobian = np.zeros((n_results, 6), order="F")
    results = np.zeros(n_results)
    jacobian_status = lib.vsm_jacobian(*pointers(va, omega, jacobian, results))

    errors = {"force": relative_error(force, force_jl),
              "moment": relative_error(moment, moment_jl),
              "gamma": relative_error(gamma, gamma_jl),
              "Jacobian": relative_error(jacobian.ravel(order="F"), jacobian_jl)}
    bundle_bytes = sum(f.stat().st_size for f in (build / "bundle").rglob("*")
                       if f.is_file() and not f.is_symlink())
    print(f"solve status {status}, Jacobian status {jacobian_status} (0 = converged)")
    print(f"force {force} N, moment {moment} Nm")
    print("max relative difference to Julia: " +
          ", ".join(f"{name} {error:.1e}" for name, error in errors.items()))
    print(f"median solve: from Python {1e3 * statistics.median(seconds):.3f} ms, "
          f"in Julia {1e3 * julia_seconds:.3f} ms")
    print(f"library load and first call {1e3 * load_seconds:.0f} ms, first solve "
          f"{1e3 * first_solve_seconds:.1f} ms, libvsm.so "
          f"{library.stat().st_size / 2**20:.1f} MiB, bundle {bundle_bytes / 2**20:.0f} MiB")
    ok = status == 0 and jacobian_status == 0 and max(errors.values()) < TOLERANCE
    print("PASS" if ok else "FAIL", f"(tolerance {TOLERANCE:g})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1]).resolve()))
