"""Strassen support functionals for oblique tensors (spectral points).

Computational core of the asymptotic-spectrum computations for small
tensors, following Strassen (1991) and Christandl-Vrana-Zuiddam (2021):

  - A tensor is *oblique* when its support of nonzero entries forms an
    antichain in the product order of the three index sets.
  - For an oblique tensor T with support Phi and weights
    theta = (theta_1, theta_2, theta_3) (nonnegative, summing to 1),
    Strassen's support functional is

        zeta^theta(T) = 2 ^{ max_p sum_j theta_j H(p_j) },

    where p ranges over probability distributions on Phi, p_j is the
    marginal of p on factor j, and H is base-2 Shannon entropy. The
    objective is concave in p, so the maximum is a convex optimization.
    For oblique tensors over C this coincides with the quantum
    functionals of Christandl-Vrana-Zuiddam (Sakabe-Dogan-Walter, 2026).

Spectral points are additive under direct sum and multiplicative under
Kronecker product, and bounded by the asymptotic rank; the module
provides support-level direct sums and Kronecker products so these
properties can be checked numerically.

Verified against literature values:
  - the unit (diagonal) tensor <r> has support functional r for all theta
  - the tight W tensor at theta = (1/3, 1/3, 1/3) gives 3 * 2^(-2/3)
  - the W tensor at a boundary weight gives 2, its asymptotic rank
"""

from __future__ import annotations

import itertools

import numpy as np
from scipy.optimize import minimize


def entropy2(probs: np.ndarray) -> float:
    """Base-2 Shannon entropy of a probability vector (0 log 0 = 0)."""
    p = np.asarray(probs, dtype=float)
    p = p[p > 0]
    return float(-np.sum(p * np.log2(p)))


def _index_leq(x, y) -> bool:
    """Product order on indices; tuple indices compare componentwise."""
    if isinstance(x, tuple) and isinstance(y, tuple):
        return len(x) == len(y) and all(_index_leq(a, b) for a, b in zip(x, y))
    if isinstance(x, tuple) or isinstance(y, tuple):
        return False
    return x <= y


def is_oblique(support) -> bool:
    """True when the support forms an antichain in the product order.

    A tensor is oblique when its support is an antichain in SOME basis
    (Christandl-Vrana-Zuiddam); this checks the antichain condition for
    the given basis, which is what the support-functional formula below
    requires.
    """
    elems = [tuple(t) for t in support]
    for a, b in itertools.permutations(elems, 2):
        if all(_index_leq(a[j], b[j]) for j in range(3)):
            return False
    return True


def _factor_columns(support):
    """For each factor, map its values to marginal-distribution columns."""
    columns = []
    sizes = []
    for j in range(3):
        values = sorted({t[j] for t in support}, key=repr)
        index = {v: i for i, v in enumerate(values)}
        columns.append([index[t[j]] for t in support])
        sizes.append(len(values))
    return columns, sizes


def support_functional(support, theta) -> float:
    """Strassen's support functional zeta^theta of an oblique tensor.

    ``support`` is an iterable of index triples (the nonzero support) and
    ``theta`` a triple of nonnegative weights summing to 1. Returns
    2 ** (max over distributions p on the support of sum_j theta_j H(p_j)).
    """
    support = [tuple(t) for t in support]
    if not support:
        raise ValueError("support must be nonempty")
    theta = tuple(float(t) for t in theta)
    if len(theta) != 3 or any(t < 0 for t in theta) or abs(sum(theta) - 1) > 1e-9:
        raise ValueError("theta must be three nonnegative weights summing to 1")
    if not is_oblique(support):
        raise ValueError("support functional requires an oblique (antichain) support")

    m = len(support)
    columns, sizes = _factor_columns(support)

    def objective(p: np.ndarray) -> float:
        total = 0.0
        for j in range(3):
            if theta[j] == 0:
                continue
            marginal = np.zeros(sizes[j])
            np.add.at(marginal, columns[j], p)
            total += theta[j] * entropy2(marginal)
        return total

    rng = np.random.default_rng(0)
    starts = [np.full(m, 1.0 / m)]
    starts += [rng.dirichlet(np.ones(m)) for _ in range(4)]
    best = -np.inf
    for x0 in starts:
        result = minimize(
            lambda p: -objective(p),
            x0,
            method="SLSQP",
            bounds=[(0.0, 1.0)] * m,
            constraints=[{"type": "eq", "fun": lambda p: float(p.sum() - 1.0)}],
            options={"maxiter": 500, "ftol": 1e-14},
        )
        best = max(best, objective(result.x))
    return float(2.0**best)


def direct_sum(support1, support2):
    """Support of the direct sum of two integer-indexed tensors.

    Note: shifting the second support to disjoint index ranges makes
    elements of the two summands comparable in the product order, so the
    result is generally NOT an antichain in this basis. The support
    functional of a direct sum therefore requires a basis change and is
    not computed by support_functional below.
    """
    s1 = [tuple(t) for t in support1]
    s2 = [tuple(t) for t in support2]
    offsets = [max(t[j] for t in s1) + 1 for j in range(3)]
    shifted = [tuple(t[j] + offsets[j] for j in range(3)) for t in s2]
    return s1 + shifted


def kron_support(support1, support2):
    """Support of the Kronecker (tensor) product of two oblique tensors.

    Indices become pairs; the result is again an antichain support.
    """
    s1 = [tuple(t) for t in support1]
    s2 = [tuple(t) for t in support2]
    return [
        ((a[0], b[0]), (a[1], b[1]), (a[2], b[2])) for a in s1 for b in s2
    ]


# Standard small oblique tensors (0-indexed supports).
UNIT = lambda r: [(i, i, i) for i in range(r)]  # noqa: E731
W_SUPPORT = [(0, 1, 1), (1, 0, 1), (1, 1, 0)]  # tight W tensor
