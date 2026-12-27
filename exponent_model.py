"""Operation-count model for matrix multiplication exponents.

Compares schoolbook O(n^3), Strassen O(n^log2(7)), and hypothetical
lower-exponent algorithms (e.g. the best peer-reviewed bound
omega < 2.371177 as of November 2026). Counts ignore constant factors, so
this is an asymptotic illustration only: real galactic algorithms have
constants that make them lose to schoolbook/BLAS at every present-day size.

Run `python3 exponent_model.py` for a table and crossover estimates.
"""

from __future__ import annotations

import math

STRASSEN_OMEGA = math.log2(7)  # ~2.807355
BEST_PEER_REVIEWED_OMEGA = 2.371177  # Dupont et al., 2026
CLAIMED_UNVERIFIED_OMEGA = 2.25  # OpenAI Lean claim, November 2026, unverified


def naive_ops(n: int) -> int:
    """Schoolbook scalar multiplications: n^3."""
    return n**3


def strassen_ops(n: int) -> int:
    """Exact scalar multiplications for Strassen with a 1x1 base case.

    Requires a power-of-two n: T(n) = 7*T(n/2), T(1) = 1, so T(n) = 7^log2(n).
    """
    if n < 1 or n & (n - 1):
        raise ValueError("strassen_ops requires a positive power-of-two n")
    return 7 ** (n.bit_length() - 1)


def hypothetical_ops(n: int, omega: float) -> float:
    """n^omega operations for an algorithm with exponent omega (no constants)."""
    return n**omega


def crossover_size(
    const_a: float,
    omega_a: float,
    const_b: float,
    omega_b: float,
) -> float:
    """Size n where const_a * n^omega_a overtakes const_b * n^omega_b.

    Assumes omega_a > omega_b: below the crossover B is faster, above it A
    is faster. Returns n = (const_b / const_a) ^ (1 / (omega_a - omega_b)).
    """
    if omega_a <= omega_b:
        raise ValueError("expected omega_a > omega_b")
    return (const_b / const_a) ** (1.0 / (omega_a - omega_b))


def main() -> None:
    print("Scalar multiplications (constant factors ignored):")
    print(f"{'n':>12} {'naive n^3':>16} {'Strassen 7^log2(n)':>22}"
          f" {'hypothetical n^2.371177':>26}")
    for k in (10, 20, 30, 40):
        n = 2**k
        print(f"{n:>12} {naive_ops(n):>16,} {strassen_ops(n):>22,}"
              f" {hypothetical_ops(n, BEST_PEER_REVIEWED_OMEGA):>26,.3e}")

    print("\nStrassen vs schoolbook, equal constants:")
    for k in (10, 20, 30, 40):
        n = 2**k
        print(f"  n = 2^{k}: Strassen needs {naive_ops(n) / strassen_ops(n):.1f}x fewer")

    print("\nCrossover sizes n where a lower-exponent algorithm overtakes Strassen")
    print("(Strassen constant = 1, hypothetical constant varies):")
    for const in (1.0, 1e6, 1e12, 1e18):
        n = crossover_size(1.0, STRASSEN_OMEGA, const, BEST_PEER_REVIEWED_OMEGA)
        print(f"  hypothetical constant {const:.0e}: crossover at n = {n:.3e}")


if __name__ == "__main__":
    main()
