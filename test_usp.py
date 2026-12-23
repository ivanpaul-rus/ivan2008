"""Tests for strong USPs and the omega < 2.48 construction (usp.py)."""

import math
import unittest

from usp import (
    GRID_EXAMPLE,
    capacity_bound,
    check_simultaneous_tpp,
    corollary_3_6_bound,
    is_local_strong_usp,
    is_strong_usp,
    is_usp,
    local_strong_usp_from_strong_usp,
    prop3_1_limit,
    prop3_1_usp,
    prop3_8_usp,
    theorem_5_5_bound,
    theorem_6_2_subsets,
    two_symbols_per_coordinate,
    verify_two_symbol_usp,
)


class UspCheckersTest(unittest.TestCase):
    def test_strong_usp_brute_force(self):
        # Proposition 3.1 with k = 1, 2 is small enough for the full
        # permutation-triple check.
        for k in (1, 2):
            with self.subTest(k=k):
                U = prop3_1_usp(k)
                self.assertEqual(len(U), 2**k)
                self.assertEqual(len(U[0]), 2 * k)
                self.assertTrue(two_symbols_per_coordinate(U))
                self.assertTrue(is_usp(U))
                self.assertTrue(is_strong_usp(U))

    def test_non_usp_detected(self):
        self.assertFalse(is_usp([(1,), (2,), (3,)]))
        self.assertFalse(is_strong_usp([(1,), (2,), (3,)]))

    def test_local_strong_usp_checker(self):
        converted = local_strong_usp_from_strong_usp(prop3_1_usp(1))
        self.assertEqual(len(converted), 2)  # |U|! = 2
        self.assertEqual(len(converted[0]), 4)  # |U| * width = 2 * 2
        self.assertTrue(is_local_strong_usp(converted))
        # Proposition 3.1 with k = 1 is a strong USP but not a local one.
        self.assertFalse(is_local_strong_usp(prop3_1_usp(1)))


class Lemma37RouteTest(unittest.TestCase):
    def test_grid_example(self):
        # The paper's explicit strong USP of size 8 and width 6.
        self.assertEqual(len(GRID_EXAMPLE), 8)
        self.assertEqual(len(GRID_EXAMPLE[0]), 6)
        self.assertTrue(two_symbols_per_coordinate(GRID_EXAMPLE))
        self.assertTrue(verify_two_symbol_usp(GRID_EXAMPLE))

    def test_prop3_1_larger_k(self):
        for k in (1, 2, 3):
            with self.subTest(k=k):
                self.assertTrue(verify_two_symbol_usp(prop3_1_usp(k)))

    def test_prop3_8_triangle_construction(self):
        # k = 1: size 3, width 3, verified by full permutation check.
        U1 = prop3_8_usp(1)
        self.assertEqual(len(U1), 3)
        self.assertEqual(len(U1[0]), 3)
        self.assertTrue(two_symbols_per_coordinate(U1))
        self.assertTrue(is_strong_usp(U1))
        self.assertTrue(verify_two_symbol_usp(U1))
        # k = 2: size 10, width 6, verified via the Lemma 3.7 route.
        U2 = prop3_8_usp(2)
        self.assertEqual(len(U2), 10)
        self.assertEqual(len(U2[0]), 6)
        self.assertTrue(two_symbols_per_coordinate(U2))
        self.assertTrue(verify_two_symbol_usp(U2))
        # Size formula 2^(k-1) (2^k + 1).
        for k in (1, 2, 3):
            self.assertEqual(len(prop3_8_usp(k)), 2 ** (k - 1) * (2**k + 1))


class ExponentBoundTest(unittest.TestCase):
    def test_prop3_1_gives_2_67(self):
        # Corollary 3.6 with Proposition 3.1 and m = 9 approaches 2.67.
        self.assertAlmostEqual(prop3_1_limit(9), 2.67, places=2)
        previous = None
        for k in (2, 4, 8, 16):
            bound = corollary_3_6_bound(2**k, 2 * k, 9)
            if previous is not None:
                self.assertLess(bound, previous)
            previous = bound
        # Finite-k bounds decrease toward the limit (Stirling correction
        # 3/(2k log(m-1))); at k = 1000 the gap is below 0.001.
        self.assertAlmostEqual(
            corollary_3_6_bound(2**1000, 2000, 9), prop3_1_limit(9), delta=0.001
        )

    def test_capacity_gives_2_48(self):
        # Strong USP capacity >= 2^(2/3) (Proposition 3.8) yields omega < 2.48.
        capacity = 2 ** (2 / 3)
        bounds = {m: capacity_bound(capacity, m) for m in range(3, 21)}
        best_m = min(bounds, key=bounds.get)
        self.assertEqual(best_m, 6)
        self.assertAlmostEqual(bounds[best_m], 2.48, places=2)

    def test_conjecture_3_4_gives_omega_2(self):
        # If the strong USP capacity equals 3/2^(2/3), then m = 3 gives omega = 2.
        capacity = 3 / 2 ** (2 / 3)
        self.assertAlmostEqual(capacity_bound(capacity, 3), 2.0, places=9)


class SimultaneousTppTest(unittest.TestCase):
    def test_theorem_6_2_construction(self):
        # Proposition 6.3 conversion of Proposition 3.1 with k = 1 gives a
        # local strong USP of size 2 and width 4.
        U = local_strong_usp_from_strong_usp(prop3_1_usp(1))
        self.assertTrue(is_local_strong_usp(U))
        ell = 3
        subsets = theorem_6_2_subsets(U, ell)
        # Each row has one 1, one 2, and two 3s, so |A| = |B| = 2, |C| = 4.
        for u in U:
            self.assertEqual(len(subsets[("A", u)]), 2)
            self.assertEqual(len(subsets[("B", u)]), 2)
            self.assertEqual(len(subsets[("C", u)]), 4)
        self.assertTrue(check_simultaneous_tpp(U, ell))

    def test_theorem_5_5_inequality(self):
        U = local_strong_usp_from_strong_usp(prop3_1_usp(1))
        ell, k = 3, 4
        omega = theorem_5_5_bound(len(U), k, ell)
        subsets = theorem_6_2_subsets(U, ell)
        total = 0.0
        for u in U:
            a = len(subsets[("A", u)])
            b = len(subsets[("B", u)])
            c = len(subsets[("C", u)])
            total += (a * b * c) ** (omega / 3)
        self.assertLessEqual(total, ell**k + 1e-9)

    def test_simultaneous_tpp_detects_violation(self):
        # A strong USP that is not a local strong USP does not satisfy the
        # Theorem 6.2 simultaneous TPP construction.
        self.assertFalse(check_simultaneous_tpp(prop3_1_usp(1), 3))


if __name__ == "__main__":
    unittest.main()
