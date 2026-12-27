"""Tests for the group-theoretic matrix multiplication in tpp.py."""

import unittest

import numpy as np

from tpp import CksuGroup, cksu_exponent_bound, cksu_subsets


class CksuGroupTest(unittest.TestCase):
    def test_group_tables_consistent(self):
        for n in (2, 3):
            with self.subTest(n=n):
                G, _ = cksu_subsets(n)
                self.assertEqual(G.N, 2 * n**6)
                # inverses are two-sided
                self.assertTrue(np.all(G.table[np.arange(G.N), G.inv] == 0))
                self.assertTrue(np.all(G.table[G.inv, np.arange(G.N)] == 0))
                # associativity on random samples
                rng = np.random.default_rng(0)
                x = rng.integers(0, G.N, 200)
                y = rng.integers(0, G.N, 200)
                z = rng.integers(0, G.N, 200)
                left = G.table[G.table[x, y], z]
                right = G.table[x, G.table[y, z]]
                self.assertTrue(np.array_equal(left, right))

    def test_subset_sizes(self):
        for n in (2, 3):
            G, S = cksu_subsets(n)
            for s in S:
                self.assertEqual(len(s), 2 * n * (n - 1))

    def test_tpp_holds(self):
        for n in (2, 3):
            with self.subTest(n=n):
                G, S = cksu_subsets(n)
                ok, counterexample = G.check_tpp(*S)
                self.assertTrue(ok, f"TPP violated at {counterexample}")

    def test_tpp_detects_violation(self):
        # The whole group does not satisfy the TPP: nontrivial quotients
        # multiply to the identity.
        G, _ = cksu_subsets(2)
        whole = np.arange(G.N, dtype=np.int32)
        ok, counterexample = G.check_tpp(whole, whole, whole)
        self.assertFalse(ok)
        self.assertIsNotNone(counterexample)

    def test_tpp_matmul_matches_numpy(self):
        rng = np.random.default_rng(1234)
        for n in (2, 3):
            with self.subTest(n=n):
                G, (S1, S2, S3) = cksu_subsets(n)
                A = rng.standard_normal((len(S1), len(S2)))
                B = rng.standard_normal((len(S2), len(S3)))
                C = G.tpp_matmul(S1, S2, S3, A, B)
                np.testing.assert_allclose(C, A @ B, rtol=1e-10, atol=1e-10)

    def test_tpp_matmul_integer_exact(self):
        G, (S1, S2, S3) = cksu_subsets(2)
        A = np.arange(16).reshape(4, 4)
        B = np.arange(16, 32).reshape(4, 4)
        C = G.tpp_matmul(S1, S2, S3, A, B)
        np.testing.assert_array_equal(C, A @ B)

    def test_exponent_bound_reproduces_paper(self):
        # The paper obtains omega < 2.9088 at n = 17.
        self.assertAlmostEqual(cksu_exponent_bound(17), 2.9088, places=3)
        bounds = {n: cksu_exponent_bound(n) for n in range(5, 60)}
        self.assertEqual(min(bounds, key=bounds.get), 17)


if __name__ == "__main__":
    unittest.main()
