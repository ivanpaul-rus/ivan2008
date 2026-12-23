"""Group-theoretic matrix multiplication via the triple product property (TPP).

Implements the construction from Cohn, Kleinberg, Szegedy, and Umans,
"Group-theoretic Algorithms for Matrix Multiplication" (FOCS 2005,
arXiv:math.GR/0511460), Section 2:

  H = Cyc_n^3 (additive), G = H^2 x Cyc_2, where Cyc_2 switches the two
  factors of H^2. Elements are written (a, b) z^i with a, b in H and
  i in {0, 1}, and z (a, b) z = (b, a). The subsets

    S_i = { (a, b) z^j : a in H_i \\ {0}, b in H_{i+1}, j in {0, 1} }

  (indices mod 3, H_4 = H_1) satisfy the triple product property, so G
  realizes <2n(n-1), 2n(n-1), 2n(n-1)>.

This module provides:
  - CksuGroup: the finite group with its multiplication and inverse tables
  - right_quotient / check_tpp: brute-force verification of the TPP
    (Definition 1.3: for q_i in Q(S_i), q_1 q_2 q_3 = 1 implies all are 1)
  - tpp_matmul: matrix multiplication via group algebra multiplication,
    following the read-off in the proof of Theorem 5.3 / Theorem 1.6:
    with alpha = sum A_{s,t} s^-1 t and beta = sum B_{t,u} t^-1 u, the
    coefficient of s^-1 u in alpha*beta is exactly (A B)_{s,u}
  - cksu_exponent_bound: reproduces the paper's omega < 2.9088 at n = 17

For n = 2 the group has 128 elements and realizes <4,4,4>; for n = 3 it
has 1458 elements and realizes <12,12,12>. These are small enough to
verify everything by brute force; the asymptotic speedup only appears at
the paper's scale (n = 17, |G| = 2 * 17^6).
"""

from __future__ import annotations

import math

import numpy as np


def right_quotient(table: np.ndarray, inv: np.ndarray, S: np.ndarray) -> np.ndarray:
    """Q(S) = { s1 * s2^-1 : s1, s2 in S } from multiplication/inverse tables."""
    S = np.asarray(S)
    return np.unique(table[S][:, inv[S]])


def check_tpp(
    table: np.ndarray, inv: np.ndarray, S1: np.ndarray, S2: np.ndarray, S3: np.ndarray
):
    """Brute-force TPP check (Definition 1.3); identity has index 0.

    Returns (ok, counterexample); ok is True iff for all q_i in Q(S_i),
    q_1 q_2 q_3 = 1 implies q_1 = q_2 = q_3 = 1.
    """
    Q1 = right_quotient(table, inv, S1)
    Q2 = right_quotient(table, inv, S2)
    Q3 = right_quotient(table, inv, S3)
    P = table[Q1][:, Q2]  # P[i, j] = Q1[i] * Q2[j]
    invQ3 = inv[Q3]
    for k, q3 in enumerate(Q3):
        for i, j in np.argwhere(P == invQ3[k]):
            q1, q2 = int(Q1[i]), int(Q2[j])
            if not (q1 == 0 and q2 == 0 and q3 == 0):
                return False, (q1, q2, int(q3))
    return True, None


def tpp_matmul(
    table: np.ndarray,
    inv: np.ndarray,
    N: int,
    S1: np.ndarray,
    S2: np.ndarray,
    S3: np.ndarray,
    A: np.ndarray,
    B: np.ndarray,
) -> np.ndarray:
    """Multiply A (rows S1, cols S2) by B (rows S2, cols S3) via R[G].

    Follows Theorem 1.6 / the proof of Theorem 5.3: the coefficient of
    s^-1 u in alpha*beta equals (A B)_{s,u}, with alpha and beta built
    from s^-1 t and t^-1 u terms. Valid when the TPP holds; the identity
    element of G must have index 0.
    """
    S1, S2, S3 = map(np.asarray, (S1, S2, S3))
    dtype = np.result_type(A, B, np.float64)
    alpha = np.zeros(N, dtype=dtype)
    beta = np.zeros(N, dtype=dtype)
    for ii, s in enumerate(S1):
        for jj, t in enumerate(S2):
            alpha[table[inv[s], t]] += A[ii, jj]
    for jj, t in enumerate(S2):
        for kk, u in enumerate(S3):
            beta[table[inv[t], u]] += B[jj, kk]
    xs = np.nonzero(alpha)[0]
    ys = np.nonzero(beta)[0]
    prod_idx = table[xs][:, ys].ravel()
    coeff = np.outer(alpha[xs], beta[ys]).ravel()
    gamma = np.zeros(N, dtype=dtype)
    np.add.at(gamma, prod_idx, coeff)
    C = np.zeros((len(S1), len(S3)), dtype=dtype)
    for ii, s in enumerate(S1):
        for kk, u in enumerate(S3):
            C[ii, kk] = gamma[table[inv[s], u]]
    return C


class CksuGroup:
    """G = (Cyc_n^3)^2 x Cyc_2 with Cyc_2 switching the two factors."""

    def __init__(self, n: int):
        if n < 2:
            raise ValueError("n must be >= 2")
        self.n = n
        self.m = n**3  # |H|
        self.N = 2 * self.m * self.m  # |G| = 2 n^6
        g = np.arange(self.N)
        self.i = g % 2
        t = g // 2
        a_code = t // self.m
        b_code = t % self.m
        self.a = np.stack(
            [a_code % n, (a_code // n) % n, a_code // (n * n)], axis=1
        )
        self.b = np.stack(
            [b_code % n, (b_code // n) % n, b_code // (n * n)], axis=1
        )
        self.table = self._build_table()
        self.inv = self._build_inverse()

    def _encode(self, a_coords: np.ndarray, b_coords: np.ndarray, i: np.ndarray) -> np.ndarray:
        n, m = self.n, self.m
        a_code = a_coords[..., 0] + n * a_coords[..., 1] + n * n * a_coords[..., 2]
        b_code = b_coords[..., 0] + n * b_coords[..., 1] + n * n * b_coords[..., 2]
        return (a_code * m + b_code) * 2 + i

    def _build_table(self) -> np.ndarray:
        """Multiplication table T with T[x, y] = x * y (chunked over rows)."""
        n, m, N = self.n, self.m, self.N
        table = np.empty((N, N), dtype=np.int32)
        for start in range(0, N, 256):
            stop = min(start + 256, N)
            ix = self.i[start:stop][:, None, None]  # (chunk, 1, 1)
            iy = self.i[None, :, None]  # (1, N, 1)
            ax = self.a[start:stop][:, None, :]  # (chunk, 1, 3)
            bx = self.b[start:stop][:, None, :]
            ay = self.a[None, :, :]  # (1, N, 3)
            by = self.b[None, :, :]
            swap = ix == 1
            ar = np.where(swap, ax + by, ax + ay) % n
            br = np.where(swap, bx + ay, bx + by) % n
            ri = ((ix + iy) % 2)[..., 0]
            table[start:stop] = self._encode(ar, br, ri).astype(np.int32)
        return table

    def _build_inverse(self) -> np.ndarray:
        # (a, b, 0)^-1 = (-a, -b, 0); (a, b, 1)^-1 = (-b, -a, 1)
        n, m = self.n, self.m
        aneg = (-self.a) % n
        bneg = (-self.b) % n
        swap = self.i == 1
        a_inv = np.where(swap[:, None], bneg, aneg)
        b_inv = np.where(swap[:, None], aneg, bneg)
        return self._encode(a_inv, b_inv, self.i).astype(np.int32)

    def right_quotient(self, S: np.ndarray) -> np.ndarray:
        """Q(S) = { s1 * s2^-1 : s1, s2 in S }."""
        return right_quotient(self.table, self.inv, S)

    def check_tpp(self, S1: np.ndarray, S2: np.ndarray, S3: np.ndarray):
        """Brute-force TPP check (Definition 1.3)."""
        return check_tpp(self.table, self.inv, S1, S2, S3)

    def tpp_matmul(
        self, S1: np.ndarray, S2: np.ndarray, S3: np.ndarray, A: np.ndarray, B: np.ndarray
    ) -> np.ndarray:
        """Multiply A (rows S1, cols S2) by B (rows S2, cols S3) via R[G]."""
        return tpp_matmul(self.table, self.inv, self.N, S1, S2, S3, A, B)


def cksu_subsets(n: int) -> tuple[CksuGroup, list[np.ndarray]]:
    """Build the Section 2 group and its TPP subsets S_1, S_2, S_3."""
    G = CksuGroup(n)
    m, N = G.m, G.N

    def factor_codes(coord: int, nonzero: bool) -> list[int]:
        codes = []
        for x in range(n):
            if nonzero and x == 0:
                continue
            coords = [0, 0, 0]
            coords[coord] = x
            codes.append(coords[0] + n * coords[1] + n * n * coords[2])
        return codes

    nonzero = [factor_codes(i, True) for i in range(3)]  # H_i \\ {0}
    full = [factor_codes(i, False) for i in range(3)]  # H_i
    subsets = []
    for i in range(3):
        elems = [
            (ac * m + bc) * 2 + j
            for ac in nonzero[i]
            for bc in full[(i + 1) % 3]
            for j in (0, 1)
        ]
        subsets.append(np.array(elems, dtype=np.int32))
    return G, subsets


def cksu_exponent_bound(n: int) -> float:
    """Omega bound from Corollary 1.9 for the Section 2 construction.

    |S_i| = 2n(n-1), |G| = 2 n^6, and all character degrees are at most 2
    (H^2 is abelian of index 2). Corollary 1.9 with d = 2 gives
    (s^3)^(omega/3) <= 2^(omega-2) * 2 n^6, i.e. (s/2)^omega <= n^6 / 2.
    """
    s = 2 * n * (n - 1)
    return math.log(n**6 / 2) / math.log(s / 2)
