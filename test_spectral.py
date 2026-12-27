"""Tests for Strassen support functionals (spectral.py).

Scope: tensors whose support is an antichain in the GIVEN basis, which is
what the support-functional formula requires. General oblique tensors
(antichain only in some other basis) need a basis search and are out of
scope here.
"""

import unittest

from spectral import W_SUPPORT, is_oblique, kron_support, support_functional

UNIFORM = (1 / 3, 1 / 3, 1 / 3)


class ObliqueTest(unittest.TestCase):
    def test_antichain_check(self):
        self.assertTrue(is_oblique(W_SUPPORT))
        # Diagonal supports are chains in the product order, hence not
        # antichains in this basis.
        self.assertFalse(is_oblique([(i, i, i) for i in range(4)]))
        self.assertFalse(is_oblique([(0, 0, 0), (0, 0, 1)]))
        self.assertFalse(is_oblique([(0, 0, 0), (1, 1, 1)]))

    def test_two_element_antichain(self):
        # {(0,1,1),(1,0,0)} is an antichain; every marginal is a binary
        # distribution with the same entropy, so the weighted objective is
        # maximized at probability 1/2 and zeta = 2 for every theta.
        support = [(0, 1, 1), (1, 0, 0)]
        self.assertTrue(is_oblique(support))
        for theta in (UNIFORM, (0.5, 0.3, 0.2), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)):
            with self.subTest(theta=theta):
                self.assertAlmostEqual(support_functional(support, theta), 2.0, places=6)

    def test_requires_antichain_support(self):
        with self.assertRaises(ValueError):
            support_functional([(0, 0, 0), (0, 0, 1)], UNIFORM)


class SupportFunctionalTest(unittest.TestCase):
    def test_w_tensor_uniform_weight(self):
        # Literature value: quantum/support functional of W at uniform
        # weights is 3 * 2^(-2/3).
        expected = 3 * 2 ** (-2 / 3)
        self.assertAlmostEqual(
            support_functional(W_SUPPORT, UNIFORM), expected, places=6
        )

    def test_w_tensor_boundary_weight(self):
        # At a boundary weight the W tensor attains its asymptotic rank 2.
        self.assertAlmostEqual(
            support_functional(W_SUPPORT, (1.0, 0.0, 0.0)), 2.0, places=6
        )
        self.assertAlmostEqual(
            support_functional(W_SUPPORT, (0.0, 1.0, 0.0)), 2.0, places=6
        )

    def test_w_tensor_bounded_by_asymptotic_rank(self):
        # No weight exceeds the asymptotic rank of W, which is 2.
        for theta in (
            (0.5, 0.25, 0.25),
            (0.2, 0.5, 0.3),
            (0.1, 0.1, 0.8),
            (0.4, 0.4, 0.2),
        ):
            with self.subTest(theta=theta):
                self.assertLessEqual(
                    support_functional(W_SUPPORT, theta), 2.0 + 1e-6
                )

    def test_multiplicativity_under_kronecker_product(self):
        # Spectral points are multiplicative: zeta(T (x) T) = zeta(T)^2.
        # The Kronecker support of two antichains is again an antichain.
        zz = kron_support(W_SUPPORT, W_SUPPORT)
        self.assertTrue(is_oblique(zz))
        value = support_functional(zz, UNIFORM)
        single = support_functional(W_SUPPORT, UNIFORM)
        self.assertAlmostEqual(value, single**2, places=5)

    def test_invalid_theta_rejected(self):
        with self.assertRaises(ValueError):
            support_functional(W_SUPPORT, (0.5, 0.5, 0.5))
        with self.assertRaises(ValueError):
            support_functional(W_SUPPORT, (1.1, -0.1, 0.0))


if __name__ == "__main__":
    unittest.main()
