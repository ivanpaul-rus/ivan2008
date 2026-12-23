"""ctypes bindings for the native kernels in libfastmatmul.so.

Build the library first with `make` (requires a C compiler with OpenMP).
All functions expect float64 square matrices; non-power-of-two sizes are
zero-padded for Strassen. If the library is not built, AVAILABLE is False
and calling these functions raises RuntimeError.
"""

from __future__ import annotations

import ctypes
import os

import numpy as np

_LIB_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "libfastmatmul.so")


def _load() -> ctypes.CDLL | None:
    if not os.path.exists(_LIB_PATH):
        return None
    lib = ctypes.CDLL(_LIB_PATH)
    matrix = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    lib.gemm_mul.argtypes = [ctypes.c_int, matrix, matrix, matrix]
    lib.gemm_mul.restype = None
    lib.strassen_mul.argtypes = [ctypes.c_int, matrix, matrix, matrix, ctypes.c_int]
    lib.strassen_mul.restype = ctypes.c_int
    return lib


_lib = _load()
AVAILABLE = _lib is not None


def _require_lib() -> ctypes.CDLL:
    if _lib is None:
        raise RuntimeError("libfastmatmul.so not built; run `make` first")
    return _lib


def _prepare(a: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    a = np.ascontiguousarray(a, dtype=np.float64)
    b = np.ascontiguousarray(b, dtype=np.float64)
    if a.ndim != 2 or b.ndim != 2 or a.shape != b.shape or a.shape[0] != a.shape[1]:
        raise ValueError("expected two square matrices of equal shape")
    return a, b


def native_gemm(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Blocked conventional O(n^3) multiplication, native C with OpenMP."""
    lib = _require_lib()
    a, b = _prepare(a, b)
    n = a.shape[0]
    out = np.empty((n, n), dtype=np.float64)
    if n:
        lib.gemm_mul(n, a, b, out)
    return out


def native_strassen(a: np.ndarray, b: np.ndarray, base_case: int = 64) -> np.ndarray:
    """Strassen O(n^2.807) multiplication, native C with OpenMP base cases."""
    lib = _require_lib()
    a, b = _prepare(a, b)
    if base_case < 1:
        raise ValueError("base_case must be >= 1")
    n = a.shape[0]
    if n == 0:
        return np.zeros((0, 0), dtype=np.float64)
    original_n = n
    if n & (n - 1):
        size = 1 << (n - 1).bit_length()
        a_padded = np.zeros((size, size))
        b_padded = np.zeros((size, size))
        a_padded[:n, :n] = a
        b_padded[:n, :n] = b
        a, b = a_padded, b_padded
        n = size
    out = np.empty((n, n), dtype=np.float64)
    rc = lib.strassen_mul(n, a, b, out, base_case)
    if rc != 0:
        raise RuntimeError(f"strassen_mul failed with code {rc}")
    return out[:original_n, :original_n]
