"""Matrix multiplication optimized along several axes at once.

Options, all benchmarked and combined by the hybrid ``matmul`` entry point:

1. Asymptotic: Strassen's algorithm, O(n^log2(7)) ~= O(n^2.807), toward the
   theoretical lower bound of Omega(n^2) (read 2*n^2 inputs, write n^2 outputs).
2. Optimized base case: recursion bottoms out in a cache-blocked, OpenMP
   parallel GEMM (native C) or NumPy's BLAS, with the base-case size
   auto-tuned per matrix size from candidates 32/64/128/256/512/1024.
3. Constant factors: one preallocated workspace reused at every recursion
   level, in-place quadrant operations, C-contiguous inputs, and Winograd's
   variant of Strassen's algorithm (15 additions per level instead of 18,
   as ``strassen_winograd`` and ``native_strassen_winograd``).
4. Native kernels: ``fastmatmul.c`` provides a cache-blocked conventional
   GEMM and a full C Strassen, both OpenMP-parallel (build with `make`).
5. Precision: float32 inputs halve memory traffic and roughly double BLAS
   throughput versus float64.

``matmul(strategy="auto")`` benchmarks every available option once per
(size, dtype) and caches the fastest, so the choice is measured rather
than guessed. Native options require `make` and support float32/float64.

Theoretical note: the Coppersmith-Winograd family reaches O(n^2.371...) but
is of only theoretical interest. Strassen is the largest practical exponent
reduction. At any single fixed size a tuned BLAS/native kernel is usually
fastest in wall-clock time; Strassen's win is asymptotic and shows in
multiplication counts and scaling.
"""

from __future__ import annotations

import time

import numpy as np

import native

DEFAULT_BASE_CASE = 64
_BASE_CASE_CANDIDATES = (32, 64, 128, 256, 512, 1024)

# (n, dtype) -> best base-case size / winning strategy, filled by auto-tuning.
_BASE_CASE_CACHE: dict[tuple[int, str, bool], int] = {}
_STRATEGY_CACHE: dict[tuple[int, str], str] = {}

_STRATEGIES = (
    "auto", "blas", "strassen", "strassen_winograd", "native", "native_strassen",
    "native_strassen_winograd",
)


def _next_power_of_two(n: int) -> int:
    return 1 << (n - 1).bit_length()


def _validate(a: np.ndarray, b: np.ndarray) -> None:
    if a.ndim != 2 or b.ndim != 2 or a.shape != b.shape or a.shape[0] != a.shape[1]:
        raise ValueError("expected two square matrices of equal shape")


def _workspace_size(n: int, base_case: int) -> int:
    """Elements needed for 7 product blocks + 2 temporaries per recursion level."""
    total = 0
    size = n
    while size > base_case:
        k = size // 2
        total += 9 * k * k
        size = k
    return total


def _strassen_into(
    a: np.ndarray,
    b: np.ndarray,
    out: np.ndarray,
    base_case: int,
    workspace: np.ndarray,
    offset: int,
) -> None:
    n = a.shape[0]
    if n <= base_case:
        out[...] = a @ b
        return

    k = n // 2
    m1, m2, m3, m4, m5, m6, m7, t1, t2 = workspace[
        offset : offset + 9 * k * k
    ].reshape(9, k, k)
    offset += 9 * k * k

    a11, a12 = a[:k, :k], a[:k, k:]
    a21, a22 = a[k:, :k], a[k:, k:]
    b11, b12 = b[:k, :k], b[:k, k:]
    b21, b22 = b[k:, :k], b[k:, k:]

    np.add(a11, a22, out=t1)
    np.add(b11, b22, out=t2)
    _strassen_into(t1, t2, m1, base_case, workspace, offset)

    np.add(a21, a22, out=t1)
    _strassen_into(t1, b11, m2, base_case, workspace, offset)

    np.subtract(b12, b22, out=t1)
    _strassen_into(a11, t1, m3, base_case, workspace, offset)

    np.subtract(b21, b11, out=t1)
    _strassen_into(a22, t1, m4, base_case, workspace, offset)

    np.add(a11, a12, out=t1)
    _strassen_into(t1, b22, m5, base_case, workspace, offset)

    np.subtract(a21, a11, out=t1)
    np.add(b11, b12, out=t2)
    _strassen_into(t1, t2, m6, base_case, workspace, offset)

    np.subtract(a12, a22, out=t1)
    np.add(b21, b22, out=t2)
    _strassen_into(t1, t2, m7, base_case, workspace, offset)

    c11, c12 = out[:k, :k], out[:k, k:]
    c21, c22 = out[k:, :k], out[k:, k:]
    np.add(m1, m4, out=c11)
    np.subtract(c11, m5, out=c11)
    np.add(c11, m7, out=c11)
    np.add(m3, m5, out=c12)
    np.add(m2, m4, out=c21)
    np.add(m1, m3, out=c22)
    np.subtract(c22, m2, out=c22)
    np.add(c22, m6, out=c22)


def strassen_multiply(
    a: np.ndarray, b: np.ndarray, base_case: int | None = None
) -> np.ndarray:
    """Multiply two square matrices with Strassen's algorithm (NumPy).

    Non-power-of-two sizes are zero-padded internally and the result is
    trimmed back to (n, n). Matrices at or below ``base_case`` size use
    BLAS directly. If ``base_case`` is None (default), it is set to
    min(512, next power of two >= n), the fastest choice in benchmarks;
    for n <= 512 this degenerates to a direct BLAS multiplication.
    The compute dtype follows the input dtype (float32 inputs give a
    float32 result).
    """
    return _multiply_with(a, b, base_case, _strassen_into, _workspace_size)


def _winograd_workspace_size(n: int, base_case: int) -> int:
    """Elements needed for 7 product blocks + 3 temporaries per level."""
    total = 0
    size = n
    while size > base_case:
        k = size // 2
        total += 10 * k * k
        size = k
    return total


def _strassen_winograd_into(
    a: np.ndarray,
    b: np.ndarray,
    out: np.ndarray,
    base_case: int,
    workspace: np.ndarray,
    offset: int,
) -> None:
    """Winograd's variant of Strassen's algorithm: 7 multiplications and
    15 additions per level (vs 18 for the original formulation).

    Input sums (Equation 2 of De Silva, Gustafson & Wong, HiPC 2018):
      s1 = a21+a22, s2 = s1-a11, s3 = a11-a21, s4 = a12-s2
      s5 = b12-b11, s6 = b22-s5, s7 = b22-b12, s8 = b21-s6
    Products (Equation 3): m1 = a11*b11, m2 = a12*b21, m3 = s1*s5,
      m4 = s2*s6, m5 = s3*s7, m6 = s4*b22, m7 = a22*s8
    Outputs (Equation 4): t1 = m1+m4, t2 = t1+m5, t3 = t1+m3,
      c11 = m1+m2, c12 = t3+m6, c21 = t2+m7, c22 = t2+m3
    The evaluation order below reuses temporaries so only 3 are needed.
    """
    n = a.shape[0]
    if n <= base_case:
        out[...] = a @ b
        return

    k = n // 2
    m1, m2, m3, m4, m5, m6, m7, t1, t2, t3 = workspace[
        offset : offset + 10 * k * k
    ].reshape(10, k, k)
    offset += 10 * k * k

    a11, a12 = a[:k, :k], a[:k, k:]
    a21, a22 = a[k:, :k], a[k:, k:]
    b11, b12 = b[:k, :k], b[:k, k:]
    b21, b22 = b[k:, :k], b[k:, k:]

    # s1 = a21+a22, s5 = b12-b11; m3 = s1*s5
    np.add(a21, a22, out=t1)
    np.subtract(b12, b11, out=t2)
    _strassen_winograd_into(t1, t2, m3, base_case, workspace, offset)
    # s2 = s1-a11, s6 = b22-s5; m4 = s2*s6
    np.subtract(t1, a11, out=t1)
    np.subtract(b22, t2, out=t2)
    _strassen_winograd_into(t1, t2, m4, base_case, workspace, offset)
    # s4 = a12-s2; m6 = s4*b22
    np.subtract(a12, t1, out=t1)
    _strassen_winograd_into(t1, b22, m6, base_case, workspace, offset)
    # s3 = a11-a21, s7 = b22-b12, s8 = b21-s6
    np.subtract(a11, a21, out=t1)
    np.subtract(b22, b12, out=t3)
    np.subtract(b21, t2, out=t2)
    _strassen_winograd_into(t1, t3, m5, base_case, workspace, offset)  # m5
    _strassen_winograd_into(a22, t2, m7, base_case, workspace, offset)  # m7
    _strassen_winograd_into(a11, b11, m1, base_case, workspace, offset)  # m1
    _strassen_winograd_into(a12, b21, m2, base_case, workspace, offset)  # m2

    # t1 = m1+m4, t2 = t1+m5, t3 = t1+m3
    np.add(m1, m4, out=t1)
    np.add(t1, m5, out=t2)
    np.add(t1, m3, out=t3)
    c11, c12 = out[:k, :k], out[:k, k:]
    c21, c22 = out[k:, :k], out[k:, k:]
    np.add(m1, m2, out=c11)
    np.add(t3, m6, out=c12)
    np.add(t2, m7, out=c21)
    np.add(t2, m3, out=c22)


def _multiply_with(
    a: np.ndarray,
    b: np.ndarray,
    base_case: int | None,
    into,
    workspace_size,
) -> np.ndarray:
    """Shared driver for the Strassen variants: validate, pad, allocate."""
    a = np.asarray(a)
    b = np.asarray(b)
    _validate(a, b)
    n = a.shape[0]
    if base_case is None:
        # Adaptive default: the largest base case (up to 512) benchmarks
        # fastest at every size; for n <= 512 this degenerates to a direct
        # BLAS multiplication, which is also fastest at those sizes.
        base_case = min(512, _next_power_of_two(n)) if n else 1
    if base_case < 1:
        raise ValueError("base_case must be >= 1")

    if n == 0:
        return np.zeros((0, 0), dtype=np.result_type(a, b))
    original_n = n

    dtype = np.result_type(a, b)
    a = np.ascontiguousarray(a, dtype=dtype)
    b = np.ascontiguousarray(b, dtype=dtype)
    if n & (n - 1):
        size = _next_power_of_two(n)
        a_padded = np.zeros((size, size), dtype=dtype)
        b_padded = np.zeros((size, size), dtype=dtype)
        a_padded[:n, :n] = a
        b_padded[:n, :n] = b
        a, b = a_padded, b_padded
        n = size

    out = np.empty((n, n), dtype=dtype)
    workspace = np.empty(workspace_size(n, base_case), dtype=dtype)
    into(a, b, out, base_case, workspace, 0)
    return out[:original_n, :original_n]


def winograd_multiply(
    a: np.ndarray, b: np.ndarray, base_case: int | None = None
) -> np.ndarray:
    """Multiply two square matrices with Winograd's variant of Strassen's
    algorithm (NumPy): 7 multiplications and 15 additions per level.

    Non-power-of-two sizes are zero-padded internally and the result is
    trimmed back to (n, n). Matrices at or below ``base_case`` size use
    BLAS directly. If ``base_case`` is None (default), it is set to
    min(512, next power of two >= n), the fastest choice in benchmarks;
    for n <= 512 this degenerates to a direct BLAS multiplication.
    The compute dtype follows the input dtype.
    """
    return _multiply_with(a, b, base_case, _strassen_winograd_into, _winograd_workspace_size)


def _time_call(fn, repeats: int) -> float:
    best = float("inf")
    for _ in range(repeats):
        start = time.perf_counter()
        fn()
        best = min(best, time.perf_counter() - start)
    return best


def _random_pair(n: int, dtype: np.dtype) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(0)
    a = rng.standard_normal((n, n)).astype(dtype)
    b = rng.standard_normal((n, n)).astype(dtype)
    return a, b


_NATIVE_DTYPES = (np.dtype(np.float32), np.dtype(np.float64))


def _native_allowed(dtype: np.dtype) -> bool:
    return native.AVAILABLE and np.dtype(dtype) in _NATIVE_DTYPES


def _tune_base_case(
    n: int, dtype: np.dtype, repeats: int, use_native: bool = False, winograd: bool = False
) -> int:
    """Return the fastest Strassen base-case size for n, benchmarking once."""
    key = (n, np.dtype(dtype).str, use_native, winograd)
    if key in _BASE_CASE_CACHE:
        return _BASE_CASE_CACHE[key]

    candidates = [c for c in _BASE_CASE_CANDIDATES if c < n]
    if not candidates:
        _BASE_CASE_CACHE[key] = DEFAULT_BASE_CASE
        return DEFAULT_BASE_CASE

    a, b = _random_pair(n, dtype)
    if use_native:
        multiply = (
            native.native_strassen_winograd if winograd else native.native_strassen
        )
    elif winograd:
        multiply = winograd_multiply
    else:
        multiply = strassen_multiply
    best_base, best_time = candidates[0], float("inf")
    for candidate in candidates:
        candidate_time = _time_call(
            lambda c=candidate: multiply(a, b, base_case=c), repeats
        )
        if candidate_time < best_time:
            best_base, best_time = candidate, candidate_time
    _BASE_CASE_CACHE[key] = best_base
    return best_base


def _tune_strategy(n: int, dtype: np.dtype, repeats: int) -> str:
    """Benchmark every available option at size n; return the fastest name."""
    key = (n, np.dtype(dtype).str)
    if key in _STRATEGY_CACHE:
        return _STRATEGY_CACHE[key]

    a, b = _random_pair(n, dtype)
    options: dict[str, object] = {
        "blas": lambda: a @ b,
        "strassen": lambda: strassen_multiply(
            a, b, base_case=_tune_base_case(n, dtype, repeats)
        ),
        "strassen_winograd": lambda: winograd_multiply(
            a, b, base_case=_tune_base_case(n, dtype, repeats, winograd=True)
        ),
    }
    if _native_allowed(dtype):
        options["native"] = lambda: native.native_gemm(a, b)
        options["native_strassen"] = lambda: native.native_strassen(
            a, b, base_case=_tune_base_case(n, dtype, repeats, use_native=True)
        )
        options["native_strassen_winograd"] = lambda: native.native_strassen_winograd(
            a,
            b,
            base_case=_tune_base_case(n, dtype, repeats, use_native=True, winograd=True),
        )

    best_name, best_time = None, float("inf")
    for name, fn in options.items():
        option_time = _time_call(fn, repeats)
        if option_time < best_time:
            best_name, best_time = name, option_time
    _STRATEGY_CACHE[key] = best_name
    return best_name


def matmul(
    a: np.ndarray,
    b: np.ndarray,
    strategy: str = "auto",
    base_case: int | None = None,
    repeats: int = 3,
    dtype: np.dtype | None = None,
) -> np.ndarray:
    """Multiply two square matrices, choosing the fastest option per size.

    strategy:
      "auto"            benchmark every available option once per (size,
                        dtype) and cache the fastest
      "blas"            NumPy's BLAS-backed matmul
      "strassen"        NumPy Strassen with ``base_case`` (auto-tuned if None)
      "strassen_winograd"  NumPy Strassen, Winograd's 15-addition variant
      "native"          native C blocked GEMM (float64, requires `make`)
      "native_strassen" native C Strassen (float64, requires `make`)
      "native_strassen_winograd"  native C Strassen, Winograd variant

    ``base_case`` is only used by the Strassen strategies. ``dtype``
    optionally casts the inputs to a compute precision (e.g. np.float32,
    which roughly doubles BLAS throughput at the cost of precision); the
    result has that dtype. Native kernels support float32 and float64
    inputs in their matching precision and are unavailable for other
    compute dtypes.
    """
    a = np.asarray(a)
    b = np.asarray(b)
    if dtype is not None:
        a = a.astype(dtype, copy=False)
        b = b.astype(dtype, copy=False)
    _validate(a, b)
    if strategy not in _STRATEGIES:
        raise ValueError(f"unknown strategy: {strategy!r}")

    n = a.shape[0]
    if n == 0:
        return a @ b

    dtype = np.result_type(a, b)
    if strategy == "auto":
        strategy = _tune_strategy(n, dtype, repeats)

    if strategy == "blas":
        return a @ b
    if strategy == "strassen":
        if base_case is None:
            base_case = _tune_base_case(n, dtype, repeats)
        return strassen_multiply(a, b, base_case=base_case)
    if strategy == "strassen_winograd":
        if base_case is None:
            base_case = _tune_base_case(n, dtype, repeats, winograd=True)
        return winograd_multiply(a, b, base_case=base_case)
    if not _native_allowed(dtype):
        raise RuntimeError(f"strategy {strategy!r} requires the native library "
                           "(run `make`) and float64 inputs")
    if strategy == "native":
        return native.native_gemm(a, b)
    if strategy == "native_strassen_winograd":
        if base_case is None:
            base_case = _tune_base_case(n, dtype, repeats, use_native=True, winograd=True)
        return native.native_strassen_winograd(a, b, base_case=base_case)
    if base_case is None:
        base_case = _tune_base_case(n, dtype, repeats, use_native=True)
    return native.native_strassen(a, b, base_case=base_case)


def benchmark(n: int = 1024) -> None:
    """Time every available option at size n x n and verify correctness."""
    rng = np.random.default_rng(42)
    a = rng.standard_normal((n, n))
    b = rng.standard_normal((n, n))

    reference = a @ b
    a32 = a.astype(np.float32)
    b32 = b.astype(np.float32)
    reference32 = a32 @ b32
    # (fn, reference, rtol, atol); float32 options get looser tolerances
    # because dot-product rounding at n=1024 exceeds float64-level epsilons.
    options: dict[str, tuple[object, np.ndarray, float, float]] = {
        "blas (float64)": (lambda: a @ b, reference, 1e-5, 1e-5),
        "blas (float32)": (lambda: a32 @ b32, reference32, 1e-3, 1e-3),
        "strassen (numpy)": (
            lambda: strassen_multiply(
                a, b, base_case=_tune_base_case(n, np.dtype(np.float64), 3)
            ),
            reference,
            1e-5,
            1e-5,
        ),
        "strassen (winograd)": (
            lambda: winograd_multiply(
                a, b, base_case=_tune_base_case(n, np.dtype(np.float64), 3, winograd=True)
            ),
            reference,
            1e-5,
            1e-5,
        ),
        "hybrid auto (float64)": (lambda: matmul(a, b, strategy="auto"), reference, 1e-5, 1e-5),
        "hybrid auto (float32)": (
            lambda: matmul(a, b, strategy="auto", dtype=np.float32),
            reference32,
            1e-3,
            1e-3,
        ),
    }
    if native.AVAILABLE:
        options["gemm (native, f64)"] = (lambda: native.native_gemm(a, b), reference, 1e-5, 1e-5)
        options["strassen (native, f64)"] = (
            lambda: native.native_strassen(
                a, b, base_case=_tune_base_case(n, np.dtype(np.float64), 3, use_native=True)
            ),
            reference,
            1e-5,
            1e-5,
        )
        options["strassen (native winograd, f64)"] = (
            lambda: native.native_strassen_winograd(
                a,
                b,
                base_case=_tune_base_case(
                    n, np.dtype(np.float64), 3, use_native=True, winograd=True
                ),
            ),
            reference,
            1e-5,
            1e-5,
        )
        options["gemm (native, f32)"] = (
            lambda: native.native_gemm(a32, b32), reference32, 1e-3, 1e-3
        )
        options["strassen (native, f32)"] = (
            lambda: native.native_strassen(
                a32, b32, base_case=_tune_base_case(n, np.dtype(np.float32), 3, use_native=True)
            ),
            reference32,
            1e-3,
            1e-3,
        )
        options["strassen (native winograd, f32)"] = (
            lambda: native.native_strassen_winograd(
                a32,
                b32,
                base_case=_tune_base_case(
                    n, np.dtype(np.float32), 3, use_native=True, winograd=True
                ),
            ),
            reference32,
            1e-3,
            1e-3,
        )

    print(f"n = {n} x {n}")
    results = []
    for name, (fn, ref, rtol, atol) in options.items():
        elapsed = _time_call(fn, 3)
        result = fn()
        if not np.allclose(result, ref, rtol=rtol, atol=atol):
            raise AssertionError(f"{name} result does not match BLAS at n={n}")
        results.append((elapsed, name))
    for elapsed, name in sorted(results):
        print(f"  {name:<22} {elapsed:.4f}s")
    print("  All results match BLAS within floating-point tolerance.")

    if n & (n - 1) == 0:
        levels = n.bit_length() - 1
        strassen_counts = 7**levels
        print(f"  Scalar multiplications at n={n}, 1x1 base case:")
        print(f"    naive O(n^3):         n^3 = {n**3:,}")
        print(f"    Strassen O(n^2.807):  7^{levels} = {strassen_counts:,}"
              f" ({n**3 / strassen_counts:.1f}x fewer)")
        print(f"    theoretical lower bound Omega(n^2): n^2 = {n**2:,}")


if __name__ == "__main__":
    benchmark()
