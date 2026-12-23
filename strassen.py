"""Matrix multiplication optimized along three axes at once.

1. Asymptotic: Strassen's algorithm reduces the cost from naive O(n^3) to
   O(n^log2(7)) ~= O(n^2.807), toward the theoretical lower bound of
   Omega(n^2) (every algorithm must read 2*n^2 inputs and write n^2 outputs).
2. Optimized base case: recursion bottoms out in NumPy's BLAS-backed matmul,
   which is cache-blocked and SIMD-vectorized, and the base-case size is
   auto-tuned per matrix size.
3. Constant factors: one preallocated workspace is carved into per-level
   temporaries (no repeated allocation), and all quadrant sums/differences
   and final combinations use in-place ``out=`` operations.

A hybrid ``matmul`` entry point benchmarks BLAS against Strassen once per
matrix size and caches the faster option, so small/medium sizes get plain
BLAS while large sizes get the asymptotically better Strassen path.

Theoretical note: the Coppersmith-Winograd family reaches O(n^2.371...) but
is of only theoretical interest. Strassen is the largest practical exponent
reduction. For any single fixed size (e.g. 1024 x 1024) a tuned BLAS kernel
is usually fastest in wall-clock time; Strassen's win is asymptotic and
shows in multiplication counts and scaling, which is why ``matmul`` measures
instead of guessing.
"""

from __future__ import annotations

import time

import numpy as np

DEFAULT_BASE_CASE = 64
_BASE_CASE_CANDIDATES = (32, 64, 128, 256, 512)

# (n, dtype) -> best base-case size / winning strategy, filled by auto-tuning.
_BASE_CASE_CACHE: dict[tuple[int, str], int] = {}
_STRATEGY_CACHE: dict[tuple[int, str], str] = {}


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
    a: np.ndarray, b: np.ndarray, base_case: int = DEFAULT_BASE_CASE
) -> np.ndarray:
    """Multiply two square matrices with Strassen's algorithm.

    Non-power-of-two sizes are zero-padded internally and the result is
    trimmed back to (n, n). Matrices at or below ``base_case`` size use
    BLAS directly.
    """
    a = np.asarray(a)
    b = np.asarray(b)
    _validate(a, b)
    if base_case < 1:
        raise ValueError("base_case must be >= 1")

    n = a.shape[0]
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
    workspace = np.empty(_workspace_size(n, base_case), dtype=dtype)
    _strassen_into(a, b, out, base_case, workspace, 0)
    return out[:original_n, :original_n]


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


def _tune_base_case(n: int, dtype: np.dtype, repeats: int) -> int:
    """Return the fastest Strassen base-case size for n, benchmarking once."""
    key = (n, np.dtype(dtype).str)
    if key in _BASE_CASE_CACHE:
        return _BASE_CASE_CACHE[key]

    candidates = [c for c in _BASE_CASE_CANDIDATES if c < n]
    if not candidates:
        _BASE_CASE_CACHE[key] = DEFAULT_BASE_CASE
        return DEFAULT_BASE_CASE

    a, b = _random_pair(n, dtype)
    best_base, best_time = candidates[0], float("inf")
    for candidate in candidates:
        candidate_time = _time_call(
            lambda c=candidate: strassen_multiply(a, b, base_case=c), repeats
        )
        if candidate_time < best_time:
            best_base, best_time = candidate, candidate_time
    _BASE_CASE_CACHE[key] = best_base
    return best_base


def _tune_strategy(n: int, dtype: np.dtype, repeats: int) -> str:
    """Return "blas" or "strassen", whichever is faster at size n (cached)."""
    key = (n, np.dtype(dtype).str)
    if key in _STRATEGY_CACHE:
        return _STRATEGY_CACHE[key]

    a, b = _random_pair(n, dtype)
    blas_time = _time_call(lambda: a @ b, repeats)
    base_case = _tune_base_case(n, dtype, repeats)
    strassen_time = _time_call(
        lambda: strassen_multiply(a, b, base_case=base_case), repeats
    )
    strategy = "strassen" if strassen_time < blas_time else "blas"
    _STRATEGY_CACHE[key] = strategy
    return strategy


def matmul(
    a: np.ndarray,
    b: np.ndarray,
    strategy: str = "auto",
    base_case: int | None = None,
    repeats: int = 3,
) -> np.ndarray:
    """Multiply two square matrices, choosing the fastest option per size.

    strategy:
      "auto"      benchmark BLAS vs Strassen once per (size, dtype) and cache
                  the faster option, including the best base-case size
      "blas"      always use NumPy's BLAS-backed matmul
      "strassen"  always use Strassen with ``base_case`` (auto-tuned if None)

    ``base_case`` is only used by the "strassen" strategy.
    """
    a = np.asarray(a)
    b = np.asarray(b)
    _validate(a, b)
    if strategy not in ("auto", "blas", "strassen"):
        raise ValueError(f"unknown strategy: {strategy!r}")

    n = a.shape[0]
    if n == 0 or strategy == "blas":
        return a @ b

    dtype = np.result_type(a, b)
    if strategy == "auto":
        strategy = _tune_strategy(n, dtype, repeats)
        if strategy == "blas":
            return a @ b

    if base_case is None:
        base_case = _tune_base_case(n, dtype, repeats)
    return strassen_multiply(a, b, base_case=base_case)


def benchmark(n: int = 1024, base_case: int = DEFAULT_BASE_CASE) -> None:
    """Time BLAS vs Strassen vs the auto-tuned hybrid at size n x n."""
    rng = np.random.default_rng(42)
    a = rng.standard_normal((n, n))
    b = rng.standard_normal((n, n))

    reference = a @ b
    blas_time = _time_call(lambda: a @ b, 3)
    strassen_time = _time_call(lambda: strassen_multiply(a, b, base_case=base_case), 3)
    hybrid_time = _time_call(lambda: matmul(a, b, strategy="auto"), 3)

    for label, result in (
        ("strassen", strassen_multiply(a, b, base_case=base_case)),
        ("hybrid", matmul(a, b, strategy="auto")),
    ):
        if not np.allclose(result, reference):
            raise AssertionError(f"{label} result does not match BLAS at n={n}")

    strategy = _STRATEGY_CACHE[(n, a.dtype.str)]
    tuned_base = _BASE_CASE_CACHE[(n, a.dtype.str)]
    print(f"n = {n} x {n}")
    print(f"  BLAS:                                  {blas_time:.4f}s")
    print(f"  Strassen (base case {base_case}):      {strassen_time:.4f}s")
    print(f"  Hybrid auto ({strategy}, base {tuned_base}):     {hybrid_time:.4f}s")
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
