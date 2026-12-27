"""ctypes bindings for the native kernels in libfastmatmul.so.

Build the library first with `make` (requires a C compiler with OpenMP).
Both float64 and float32 matrices are supported natively; other dtypes are
upcast to float64. Strassen zero-pads non-power-of-two sizes. If the
library is not built, AVAILABLE is False and calling these functions
raises RuntimeError.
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
    f64 = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    f32 = np.ctypeslib.ndpointer(np.float32, flags="C_CONTIGUOUS")
    lib.gemm_mul_f64.argtypes = [ctypes.c_int, f64, f64, f64]
    lib.gemm_mul_f64.restype = None
    lib.strassen_mul_f64.argtypes = [ctypes.c_int, f64, f64, f64, ctypes.c_int]
    lib.strassen_mul_f64.restype = ctypes.c_int
    lib.gemm_mul_f32.argtypes = [ctypes.c_int, f32, f32, f32]
    lib.gemm_mul_f32.restype = None
    lib.strassen_mul_f32.argtypes = [ctypes.c_int, f32, f32, f32, ctypes.c_int]
    lib.strassen_mul_f32.restype = ctypes.c_int
    lib.strassen_mul_winograd_f64.argtypes = [ctypes.c_int, f64, f64, f64, ctypes.c_int]
    lib.strassen_mul_winograd_f64.restype = ctypes.c_int
    lib.strassen_mul_winograd_f32.argtypes = [ctypes.c_int, f32, f32, f32, ctypes.c_int]
    lib.strassen_mul_winograd_f32.restype = ctypes.c_int
    return lib


_lib = _load()
AVAILABLE = _lib is not None


def _require_lib() -> ctypes.CDLL:
    if _lib is None:
        raise RuntimeError("libfastmatmul.so not built; run `make` first")
    return _lib


def _prepare(a: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.dtype]:
    """Validate shapes and convert to a native compute dtype.

    float32 inputs stay float32; everything else is upcast to float64.
    """
    a = np.asarray(a)
    b = np.asarray(b)
    if a.ndim != 2 or b.ndim != 2 or a.shape != b.shape or a.shape[0] != a.shape[1]:
        raise ValueError("expected two square matrices of equal shape")
    dtype = np.result_type(a, b)
    compute = np.dtype(np.float32) if dtype == np.dtype(np.float32) else np.dtype(np.float64)
    return (
        np.ascontiguousarray(a, dtype=compute),
        np.ascontiguousarray(b, dtype=compute),
        compute,
    )


def native_gemm(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Blocked conventional O(n^3) multiplication, native C with OpenMP.

    float32 inputs produce a float32 result; other dtypes upcast to float64.
    """
    lib = _require_lib()
    a, b, dtype = _prepare(a, b)
    n = a.shape[0]
    out = np.empty((n, n), dtype=dtype)
    if n:
        if dtype == np.dtype(np.float32):
            lib.gemm_mul_f32(n, a, b, out)
        else:
            lib.gemm_mul_f64(n, a, b, out)
    return out


def _native_strassen_impl(
    a: np.ndarray, b: np.ndarray, base_case: int | None, winograd: bool
) -> np.ndarray:
    lib = _require_lib()
    a, b, dtype = _prepare(a, b)
    n = a.shape[0]
    if base_case is None:
        # Adaptive default: the largest base case (up to 512) benchmarks
        # fastest at every size; for n <= 512 this degenerates to the
        # blocked GEMM, which is also fastest at those sizes.
        base_case = min(512, 1 << (n - 1).bit_length()) if n else 1
    if base_case < 1:
        raise ValueError("base_case must be >= 1")
    if n == 0:
        return np.zeros((0, 0), dtype=dtype)
    original_n = n
    if n & (n - 1):
        size = 1 << (n - 1).bit_length()
        a_padded = np.zeros((size, size), dtype=dtype)
        b_padded = np.zeros((size, size), dtype=dtype)
        a_padded[:n, :n] = a
        b_padded[:n, :n] = b
        a, b = a_padded, b_padded
        n = size
    out = np.empty((n, n), dtype=dtype)
    if winograd:
        fn = (
            lib.strassen_mul_winograd_f32
            if dtype == np.dtype(np.float32)
            else lib.strassen_mul_winograd_f64
        )
    else:
        fn = (
            lib.strassen_mul_f32
            if dtype == np.dtype(np.float32)
            else lib.strassen_mul_f64
        )
    rc = fn(n, a, b, out, base_case)
    if rc != 0:
        raise RuntimeError(f"strassen_mul failed with code {rc}")
    return out[:original_n, :original_n]


def native_strassen(a: np.ndarray, b: np.ndarray, base_case: int | None = None) -> np.ndarray:
    """Strassen O(n^2.807) multiplication, native C with OpenMP base cases.

    float32 inputs produce a float32 result; other dtypes upcast to float64.
    If ``base_case`` is None (default), it is set to min(512, next power of
    two >= n), the fastest choice in benchmarks; for n <= 512 this
    degenerates to the blocked GEMM.
    """
    return _native_strassen_impl(a, b, base_case, winograd=False)


def native_strassen_winograd(a: np.ndarray, b: np.ndarray, base_case: int | None = None) -> np.ndarray:
    """Winograd's 15-addition variant of native Strassen multiplication.

    float32 inputs produce a float32 result; other dtypes upcast to float64.
    If ``base_case`` is None (default), it is set to min(512, next power of
    two >= n), the fastest choice in benchmarks; for n <= 512 this
    degenerates to the blocked GEMM.
    """
    return _native_strassen_impl(a, b, base_case, winograd=True)
