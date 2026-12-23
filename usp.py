"""Strong USPs and the CKSU omega < 2.48 construction.

Implements Section 3 of Cohn, Kleinberg, Szegedy, and Umans
(arXiv:math.GR/0511460):

  - USP / strong USP / local strong USP checkers (Definitions in 3.1 and 6.1)
  - Lemma 3.7 route: for USPs with only two symbols per coordinate, the USP
    property is equivalent to the triple product property for three
    subgroups H1, H2, H3 of Sym(U); this makes verification of larger
    examples feasible without enumerating all permutation triples
  - Proposition 3.1 construction: strong USP of size 2^k and width 2k
  - Proposition 3.8 triangle construction: strong USP of size
    2^(k-1) (2^k + 1) and width 3k
  - The paper's explicit strong USP of size 8 and width 6 (grid below)
  - Corollary 3.6 exponent bounds, reproducing omega < 2.67 (Proposition
    3.1, m = 9) and omega < 2.48 (strong USP capacity >= 2^(2/3)), plus
    the conditional omega = 2 consequence of Conjecture 3.4 at m = 3
  - Theorem 6.2: local strong USP -> simultaneous TPP subsets in Cyc_l^k,
    with brute-force verification of the simultaneous TPP and a check of
    the Theorem 5.5 exponent inequality

Permutations of rows are tuples p with p[i] = j meaning pi maps row i to
row j; composition is (p . q)[i] = p[q[i]].
"""

from __future__ import annotations

import itertools
import math

import numpy as np

from tpp import check_tpp, right_quotient, tpp_matmul

LOCAL_STRONG_PATTERNS = {
    (1, 2, 1),
    (1, 2, 2),
    (1, 1, 3),
    (1, 3, 3),
    (2, 2, 3),
    (3, 2, 3),
}

# The paper's explicit strong USP of size 8 and width 6 (Section 3.1).
GRID_EXAMPLE = (
    (3, 3, 3, 3, 3, 3),
    (1, 3, 3, 2, 3, 3),
    (3, 1, 3, 3, 2, 3),
    (1, 1, 3, 2, 2, 3),
    (3, 3, 1, 3, 3, 2),
    (1, 3, 1, 2, 3, 2),
    (3, 1, 1, 3, 2, 2),
    (1, 1, 1, 2, 2, 2),
)


def _rows(U) -> list[tuple[int, ...]]:
    return [tuple(int(x) for x in row) for row in U]


def _permutation_condition(rows, p1, p2, p3, strong: bool) -> bool:
    """Check the USP/strong-USP condition for one permutation triple."""
    n = len(rows)
    k = len(rows[0])
    for r in range(n):
        r1, r2, r3 = rows[p1[r]], rows[p2[r]], rows[p3[r]]
        for i in range(k):
            count = (r1[i] == 1) + (r2[i] == 2) + (r3[i] == 3)
            if (strong and count == 2) or (not strong and count >= 2):
                return True
    return False


def _check_permutations(U, strong: bool) -> bool:
    rows = _rows(U)
    n = len(rows)
    perms = list(itertools.permutations(range(n)))
    for p1 in perms:
        for p2 in perms:
            for p3 in perms:
                if p1 == p2 == p3:
                    continue
                if not _permutation_condition(rows, p1, p2, p3, strong):
                    return False
    return True


def is_usp(U) -> bool:
    """Brute-force USP check over all permutation triples (small |U|)."""
    return _check_permutations(U, strong=False)


def is_strong_usp(U) -> bool:
    """Brute-force strong USP check over all permutation triples (small |U|)."""
    return _check_permutations(U, strong=True)


def is_local_strong_usp(U) -> bool:
    """Local strong USP check (Section 6.1), efficient for any size."""
    rows = _rows(U)
    k = len(rows[0])
    for u, v, w in itertools.product(rows, repeat=3):
        if u == v == w:
            continue
        if not any((u[i], v[i], w[i]) in LOCAL_STRONG_PATTERNS for i in range(k)):
            return False
    return True


def two_symbols_per_coordinate(U) -> bool:
    rows = _rows(U)
    k = len(rows[0])
    return all(len({row[i] for row in rows}) == 2 for i in range(k))


def _permutations_preserving(rows, coords) -> list[tuple[int, ...]]:
    """All row permutations preserving the given coordinates' values."""
    n = len(rows)
    if not coords:
        return list(itertools.permutations(range(n)))
    signatures = [tuple(row[i] for i in coords) for row in rows]
    classes: dict[tuple, list[int]] = {}
    for r, sig in enumerate(signatures):
        classes.setdefault(sig, []).append(r)
    class_perms = [list(itertools.permutations(cls)) for cls in classes.values()]
    result = []
    for combo in itertools.product(*class_perms):
        p = list(range(n))
        for cls, perm in zip(classes.values(), combo):
            for src, dst in zip(cls, perm):
                p[src] = dst
        result.append(tuple(p))
    return result


def two_symbol_subgroups(U) -> tuple[list[tuple], list[tuple], list[tuple]]:
    """H1, H2, H3 of Lemma 3.7 for a two-symbols-per-coordinate USP.

    H1 preserves coordinates using only {1,2}, H2 those using only {2,3},
    H3 those using only {1,3}.
    """
    rows = _rows(U)
    k = len(rows[0])
    col_symbols = [{row[i] for row in rows} for i in range(k)]
    coords12 = [i for i in range(k) if col_symbols[i] == {1, 2}]
    coords23 = [i for i in range(k) if col_symbols[i] == {2, 3}]
    coords13 = [i for i in range(k) if col_symbols[i] == {1, 3}]
    return (
        _permutations_preserving(rows, coords12),
        _permutations_preserving(rows, coords23),
        _permutations_preserving(rows, coords13),
    )


def _compose(p, q) -> tuple[int, ...]:
    return tuple(p[q[i]] for i in range(len(p)))


def _inverse(p) -> tuple[int, ...]:
    inv = [0] * len(p)
    for i, j in enumerate(p):
        inv[j] = i
    return tuple(inv)


def check_subgroup_tpp(H1, H2, H3, n: int) -> bool:
    """TPP for subgroups of Sym(n): h1 h2 h3 = 1 implies all are identity.

    Uses the set formulation: with P = {h1 . h2}, a violation exists iff
    some non-identity h3 has its inverse in P, or some non-identity h1 has
    its inverse in H2 (the h3 = identity case).
    """
    identity = tuple(range(n))
    H2set = set(H2)
    P = {_compose(h1, h2) for h1 in H1 for h2 in H2}
    for h1 in H1:
        if h1 != identity and _inverse(h1) in H2set:
            return False
    for h3 in H3:
        if h3 != identity and _inverse(h3) in P:
            return False
    return True


def verify_two_symbol_usp(U) -> bool:
    """Verify a two-symbols-per-coordinate USP is a strong USP (Lemma 3.7).

    Checks that U is a USP via the subgroup TPP, which for two-symbol USPs
    is equivalent to being a strong USP.
    """
    if not two_symbols_per_coordinate(U):
        raise ValueError("Lemma 3.7 route requires two symbols per coordinate")
    rows = _rows(U)
    H1, H2, H3 = two_symbol_subgroups(rows)
    return check_subgroup_tpp(H1, H2, H3, len(rows))


def prop3_1_usp(k: int) -> list[tuple[int, ...]]:
    """Proposition 3.1: strong USP of size 2^k and width 2k."""
    rows = []
    for bits in itertools.product((1, 3), repeat=k):
        row = list(bits) + [2 if b == 1 else 3 for b in bits]
        rows.append(tuple(row))
    return rows


def prop3_8_usp(k: int) -> list[tuple[int, ...]]:
    """Proposition 3.8 triangle construction: size 2^(k-1)(2^k+1), width 3k.

    Rows are indexed by Delta_n with n = 2^k; each of the three blocks of
    k coordinates carries one pattern, numbered by the corresponding
    element of Delta_n.
    """
    n = 2**k
    delta = [(a, b, c) for a in range(n) for b in range(n) for c in range(n)
             if a + b + c == n - 1]

    def pattern(index: int, block: int) -> tuple[int, ...]:
        bits = [(index >> j) & 1 for j in range(k)]
        if block == 0:  # symbols {1, 2}
            return tuple(1 + bit for bit in bits)
        if block == 1:  # symbols {2, 3}
            return tuple(2 + bit for bit in bits)
        return tuple(1 + 2 * bit for bit in bits)  # symbols {1, 3}

    rows = []
    for a, b, c in delta:
        rows.append(pattern(a, 0) + pattern(b, 1) + pattern(c, 2))
    return rows


def corollary_3_6_bound(size: int, width: int, m: int) -> float:
    """Corollary 3.6: omega <= 3 log m/log(m-1) - 3 log(|U|!)/(|U| k log(m-1))."""
    return 3 * math.log(m) / math.log(m - 1) - 3 * math.lgamma(size + 1) / (
        size * width * math.log(m - 1)
    )


def capacity_bound(capacity: float, m: int) -> float:
    """Corollary 3.6 asymptotic form: omega <= 3(log m - log C)/log(m-1)."""
    return 3 * (math.log(m) - math.log(capacity)) / math.log(m - 1)


def prop3_1_limit(m: int) -> float:
    """Limiting bound from Proposition 3.1 (size 2^k, width 2k) as k grows."""
    return 3 * math.log(m / math.sqrt(2)) / math.log(m - 1)


def theorem_6_2_subsets(U, ell: int) -> dict[tuple[str, tuple], list[tuple[int, ...]]]:
    """Theorem 6.2: subsets A_u, B_u, C_u of Cyc_ell^k for a local strong USP.

    A_u = {x : x_j != 0 iff u_j = 1}, and analogously for B_u (symbol 2)
    and C_u (symbol 3).
    """
    rows = _rows(U)
    k = len(rows[0])
    subsets = {}
    for u in rows:
        for symbol, name in ((1, "A"), (2, "B"), (3, "C")):
            free = [j for j in range(k) if u[j] == symbol]
            elems = []
            for values in itertools.product(range(1, ell), repeat=len(free)):
                x = [0] * k
                for j, v in zip(free, values):
                    x[j] = v
                elems.append(tuple(x))
            subsets[(name, u)] = elems
    return subsets


def _minkowski_sum(S1, S2, S3, ell: int, k: int) -> set[tuple[int, ...]]:
    result = set()
    for a in S1:
        for b in S2:
            ab = tuple((a[i] + b[i]) % ell for i in range(k))
            for c in S3:
                result.add(tuple((ab[i] + c[i]) % ell for i in range(k)))
    return result

def check_simultaneous_tpp(U, ell: int) -> bool:
    """Brute-force check of the simultaneous TPP for Theorem 6.2 subsets.

    For all u, v, w in U not all equal, the Minkowski sums
    A_u + B_v + C_w and A_v + B_w + C_u must be disjoint in Cyc_ell^k.
    """
    rows = _rows(U)
    k = len(rows[0])
    subsets = theorem_6_2_subsets(rows, ell)
    for u, v, w in itertools.product(rows, repeat=3):
        if u == v == w:
            continue
        left = _minkowski_sum(subsets[("A", u)], subsets[("B", v)], subsets[("C", w)], ell, k)
        right = _minkowski_sum(subsets[("A", v)], subsets[("B", w)], subsets[("C", u)], ell, k)
        if left & right:
            return False
    return True


def theorem_5_5_bound(size: int, width: int, ell: int) -> float:
    """Bound from Theorem 5.5 for a local strong USP.

    Each u contributes a_u b_u c_u = (ell-1)^width, and H = Cyc_ell^width
    is abelian with |H| = ell^width, so |U| (ell-1)^(width*omega/3) <=
    ell^width.
    """
    return 3 * (width * math.log(ell) - math.log(size)) / (width * math.log(ell - 1))


class StrongUspGroup:
    """G = H ⋊ Sym(U) from Section 3.2 of CKSU for a strong USP U.

    H is the abelian group of functions U x [k] -> Cyc_m (pointwise
    addition), and Sym(U) acts by pi(h)(u, i) = h(pi^-1(u), i). Elements
    are encoded as h_code * n! + pi_index with the identity permutation
    first, so the identity element has index 0 and the generic TPP and
    group-algebra routines from tpp.py apply directly.
    """

    def __init__(self, U, m: int):
        rows = _rows(U)
        self.U = rows
        self.m = m
        self.n = len(rows)
        self.k = len(rows[0])
        self.perms = list(itertools.permutations(range(self.n)))
        self.nperm = len(self.perms)
        self.perm_index = {p: idx for idx, p in enumerate(self.perms)}
        self.nk = self.n * self.k
        self.H_size = m**self.nk
        self.N = self.H_size * self.nperm
        self.powers = m ** np.arange(self.nk)
        digits = ((np.arange(self.H_size)[:, None] // self.powers[None, :]) % m).astype(
            np.int32
        )
        self.digits = digits
        sum_digits = (digits[:, None, :] + digits[None, :, :]) % m
        self.H_add = (sum_digits @ self.powers).astype(np.int32)
        self.action = self._build_action()
        self.table = self._build_table()
        self.inv = np.argmax(self.table == 0, axis=1).astype(np.int32)

    def _build_action(self) -> np.ndarray:
        """action[a][h] = code of pi_a · h in H."""
        H, n, k = self.H_size, self.n, self.k
        action = np.empty((self.nperm, H), dtype=np.int32)
        reshaped = self.digits.reshape(H, n, k)
        for a, p in enumerate(self.perms):
            inv_p = _inverse(p)
            moved = reshaped[:, inv_p, :]  # new[r, j] = old[inv_p[r], j]
            action[a] = (moved.reshape(H, self.nk) @ self.powers).astype(np.int32)
        return action

    def _build_table(self) -> np.ndarray:
        H, N, nperm = self.H_size, self.N, self.nperm
        h2_all = np.arange(N) // nperm
        b_all = np.arange(N) % nperm
        comp = np.empty((self.nperm, self.nperm), dtype=np.int32)
        for a, p1 in enumerate(self.perms):
            for b, p2 in enumerate(self.perms):
                comp[a, b] = self.perm_index[_compose(p1, p2)]
        table = np.empty((N, N), dtype=np.int32)
        h_index = np.arange(H)
        for a in range(self.nperm):
            acted = self.action[a][h2_all]  # (N,)
            hres = self.H_add[h_index[:, None], acted[None, :]]  # (H, N)
            block = hres * nperm + comp[a, b_all][None, :]
            table[h_index * nperm + a] = block
        return table

    def right_quotient(self, S: np.ndarray) -> np.ndarray:
        return right_quotient(self.table, self.inv, S)

    def check_tpp(self, S1: np.ndarray, S2: np.ndarray, S3: np.ndarray):
        return check_tpp(self.table, self.inv, S1, S2, S3)

    def tpp_matmul(self, S1, S2, S3, A: np.ndarray, B: np.ndarray) -> np.ndarray:
        return tpp_matmul(self.table, self.inv, self.N, S1, S2, S3, A, B)


def strong_usp_subsets(U, m: int) -> tuple[StrongUspGroup, list[np.ndarray]]:
    """Section 3.2 subsets S_1, S_2, S_3 of G = H ⋊ Sym(U).

    S_i consists of all h*pi with pi in Sym(U) and h in H satisfying
    h(u, j) != 0 iff u_j = i.
    """
    group = StrongUspGroup(U, m)
    rows, n, k = group.U, group.n, group.k
    subsets = []
    for symbol in (1, 2, 3):
        positions = [(r, j) for r in range(n) for j in range(k) if rows[r][j] == symbol]
        elems = []
        for pi_idx in range(group.nperm):
            for values in itertools.product(range(1, m), repeat=len(positions)):
                digits = np.zeros(group.nk, dtype=np.int64)
                for (r, j), v in zip(positions, values):
                    digits[r * k + j] = v
                h_code = int(digits @ group.powers)
                elems.append(h_code * group.nperm + pi_idx)
        subsets.append(np.array(elems, dtype=np.int32))
    return group, subsets


def corollary_1_9_bound(n: int, m: int, p: int, d: int, group_order: int) -> float:
    """Direct Corollary 1.9 bound: (nmp)^(omega/3) <= d^(omega-2) |G|."""
    return (math.log(group_order) - 2 * math.log(d)) / (
        math.log(n * m * p) / 3 - math.log(d)
    )


def local_strong_usp_from_strong_usp(U) -> list[tuple[int, ...]]:
    """Proposition 6.3 conversion: strong USP U -> local strong USP.

    Returns the set of concatenations pi(u_1) ... pi(u_|U|) over all
    permutations pi of U; has size |U|! and width |U| * width(U).
    """
    rows = _rows(U)
    n = len(rows)
    converted = []
    for pi in itertools.permutations(range(n)):
        row = []
        for r in range(n):
            row.extend(rows[pi[r]])
        converted.append(tuple(row))
    return converted
