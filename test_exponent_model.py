"""Tests for the operation-count model in exponent_model.py."""

import math
import unittest

from exponent_model import (
    BEST_PEER_REVIEWED_OMEGA,
    STRASSEN_OMEGA,
    crossover_size,
    hypothetical_ops,
    naive_ops,
    strassen_ops,
)


class ExponentModelTest(unittest.TestCase):
    def test_naive_ops(self):
        self.assertEqual(naive_ops(1024), 1024**3)

    def test_strassen_ops_exact_counts(self):
        self.assertEqual(strassen_ops(1), 1)
        self.assertEqual(strassen_ops(2), 7)
        self.assertEqual(strassen_ops(1024), 7**10)
        self.assertLess(strassen_ops(1024), naive_ops(1024))

    def test_strassen_ops_rejects_non_power_of_two(self):
        for n in (0, 3, 100):
            with self.assertRaises(ValueError):
                strassen_ops(n)

    def test_strassen_exponent(self):
        self.assertAlmostEqual(STRASSEN_OMEGA, 2.807355, places=5)
        self.assertLess(BEST_PEER_REVIEWED_OMEGA, STRASSEN_OMEGA)
        self.assertGreater(BEST_PEER_REVIEWED_OMEGA, 2.0)

    def test_hypothetical_ops_scaling(self):
        self.assertAlmostEqual(
            hypothetical_ops(1024, BEST_PEER_REVIEWED_OMEGA),
            1024**BEST_PEER_REVIEWED_OMEGA,
        )

    def test_crossover_size(self):
        # Equal constants: the lower-exponent method overtakes immediately.
        n = crossover_size(1.0, STRASSEN_OMEGA, 1.0, BEST_PEER_REVIEWED_OMEGA)
        self.assertAlmostEqual(n, 1.0)
        # A large constant pushes the crossover to larger n.
        n_big = crossover_size(1.0, STRASSEN_OMEGA, 1e18, BEST_PEER_REVIEWED_OMEGA)
        self.assertGreater(n_big, 1e10)
        # At the crossover both cost models agree.
        const_b = 1e12
        n = crossover_size(1.0, STRASSEN_OMEGA, const_b, BEST_PEER_REVIEWED_OMEGA)
        self.assertAlmostEqual(
            n**STRASSEN_OMEGA, const_b * n**BEST_PEER_REVIEWED_OMEGA, delta=1e-6 * n**STRASSEN_OMEGA
        )
        with self.assertRaises(ValueError):
            crossover_size(1.0, 2.0, 1.0, 3.0)

    def test_lower_bound(self):
        # omega is at least 2: output alone has n^2 entries.
        self.assertGreaterEqual(BEST_PEER_REVIEWED_OMEGA, 2.0)
        self.assertTrue(math.isfinite(BEST_PEER_REVIEWED_OMEGA))


if __name__ == "__main__":
    unittest.main()
