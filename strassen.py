"""Strassen's algorithm for matrix multiplication.

Naive matrix multiplication of two n x n matrices costs O(n^3) scalar
operations. Strassen's algorithm reduces this to O(n^log2(7)) ~= O(n^2.807)
by recursively splitting each matrix into four quadrants and computing only
seven products per level instead of eight.

The theoretical lower bound for matrix multiplication is Omega(n^2): every
algorithm must at least read the 2*n^2 inputs and write the n^2 outputs.
Strassen closes part of the gap between O(n^3) and that bound. The best
known algorithms (Coppersmith-Winograd family) reach O(n^2.371...) but are
of only theoretical interest; Strassen is the largest practical exponent
reduction and the one used here.

For a single fixed-size multiplication (e.g. 1024 x 1024) an optimized BLAS
kernel is usually faster in wall-clock time, because Strassen's asymptotic
win only dominates at large n and its recursion/addition overhead is paid
at every level. The asymptotic improvement shows up in the scaling of the
running time as n grows, not necessarily in one benchmark at one size.
"""

from __future__ import annotations

import time

import numpy as np

DEFAULT_BASE_CASE = 64


def _next_power_of_two(n: int) -> int:
    return 1 << (n - 1).bit_length()


def _pad_to_power_of_two(a: np.ndarray) -> tuple[np.ndarray, int]:
    """Zero-pad a square matrix up to the next power-of-two size."""
    n = a.shape[0]
    size = _next_power_of_two(n)
    if size == n:
        return a, n
    padded = np.zeros((size, size), dtype=a.dtype)
    padded[:n, :n] = a
    return padded, n


def strassen_multiply(
    a: np.ndarray, b: np.ndarray, base_case: int = DEFAULT_BASE_CASE
) -> np.ndarray:
    """Multiply two square matrices with Strassen's algorithm.

    Both matrices must have the same shape (n, n). Non-power-of-two sizes
    are zero-padded internally and the result is trimmed back to (n, n).
    """
    if a.ndim != 2 or b.ndim != 2 or a.shape != b.shape or a.shape[0] != a.shape[1]:
        raise ValueError("strassen_multiply expects two square matrices of equal shape")

    n = a.shape[0]
    if n == 0:
        return np.zeros((0, 0), dtype=np.result_type(a, b))

    a_padded, b_padded = a, b
    if n & (n - 1):  # not a power of two
        a_padded, _ = _pad_to_power_of_two(a)
        b_padded, _ = _pad_to_power_of_two(b)

    result = _strassen(a_padded, b_padded, base_case)
    return result[:n, :n]


def _strassen(a: np.ndarray, b: np.ndarray, base_case: int) -> np.ndarray:
    n = a.shape[0]
    if n <= base_case:
        return a @ b

    k = n // 2
    a11, a12 = a[:k, :k], a[:k, k:]
    a21, a22 = a[k:, :k], a[k:, k:]
    b11, b12 = b[:k, :k], b[:k, k:]
    b21, b22 = b[k:, :k], b[k:, k:]

    m1 = _strassen(a11 + a22, b11 + b22, base_case)
    m2 = _strassen(a21 + a22, b11, base_case)
    m3 = _strassen(a11, b12 - b22, base_case)
    m4 = _strassen(a22, b21 - b11, base_case)
    m5 = _strassen(a11 + a12, b22, base_case)
    m6 = _strassen(a21 - a11, b11 + b12, base_case)
    m7 = _strassen(a12 - a22, b21 + b22, base_case)

    c = np.empty_like(a, dtype=np.result_type(a, b))
    c[:k, :k] = m1 + m4 - m5 + m7
    c[:k, k:] = m3 + m5
    c[k:, :k] = m2 + m4
    c[k:, k:] = m1 - m2 + m3 + m6
    return c


def benchmark(n: int = 1024, base_case: int = DEFAULT_BASE_CASE) -> None:
    """Time naive BLAS multiplication vs Strassen at size n x n."""
    rng = np.random.default_rng(42)
    a = rng.standard_normal((n, n))
    b = rng.standard_normal((n, n))

    start = time.perf_counter()
    reference = a @ b
    naive_time = time.perf_counter() - start

    start = time.perf_counter()
    result = strassen_multiply(a, b, base_case=base_case)
    strassen_time = time.perf_counter() - start

    if not np.allclose(result, reference):
        raise AssertionError(f"Strassen result does not match BLAS at n={n}")

    print(f"n = {n} x {n} (base case {base_case})")
    print(f"  BLAS (O(n^3) kernel, highly optimized): {naive_time:.4f}s")
    print(f"  Strassen (O(n^2.807) asymptotics):      {strassen_time:.4f}s")
    print("  Result matches BLAS within floating-point tolerance.")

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
