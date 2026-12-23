"""Tests for strassen_multiply and the hybrid matmul against NumPy BLAS."""

import unittest

import numpy as np

import native
import strassen
from strassen import matmul, strassen_multiply


class StrassenMultiplyTest(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(1234)

    def _random_matrix(self, n, dtype=np.float64):
        return self.rng.standard_normal((n, n)).astype(dtype)

    def test_matches_blas_power_of_two_sizes(self):
        for n in (1, 2, 4, 8, 16, 32, 64, 128, 256):
            with self.subTest(n=n):
                a = self._random_matrix(n)
                b = self._random_matrix(n)
                np.testing.assert_allclose(
                    strassen_multiply(a, b), a @ b, rtol=1e-10, atol=1e-10
                )

    def test_matches_blas_non_power_of_two_sizes(self):
        for n in (3, 5, 6, 7, 9, 15, 17, 100, 1000):
            with self.subTest(n=n):
                a = self._random_matrix(n)
                b = self._random_matrix(n)
                np.testing.assert_allclose(
                    strassen_multiply(a, b), a @ b, rtol=1e-10, atol=1e-10
                )

    def test_1024_matches_blas(self):
        a = self._random_matrix(1024)
        b = self._random_matrix(1024)
        np.testing.assert_allclose(
            strassen_multiply(a, b), a @ b, rtol=1e-10, atol=1e-10
        )

    def test_base_case_forces_blas_path(self):
        a = self._random_matrix(16)
        b = self._random_matrix(16)
        np.testing.assert_allclose(
            strassen_multiply(a, b, base_case=16), a @ b, rtol=1e-10, atol=1e-10
        )

    def test_various_base_cases(self):
        a = self._random_matrix(128)
        b = self._random_matrix(128)
        for base_case in (1, 2, 7, 32, 64, 128, 256):
            with self.subTest(base_case=base_case):
                np.testing.assert_allclose(
                    strassen_multiply(a, b, base_case=base_case),
                    a @ b,
                    rtol=1e-10,
                    atol=1e-10,
                )

    def test_invalid_base_case_raises(self):
        a = self._random_matrix(8)
        with self.assertRaises(ValueError):
            strassen_multiply(a, a, base_case=0)

    def test_non_square_or_mismatched_shapes_raise(self):
        with self.assertRaises(ValueError):
            strassen_multiply(np.ones((2, 3)), np.ones((2, 3)))
        with self.assertRaises(ValueError):
            strassen_multiply(np.ones((2, 2)), np.ones((3, 3)))

    def test_empty_matrix(self):
        result = strassen_multiply(np.zeros((0, 0)), np.zeros((0, 0)))
        self.assertEqual(result.shape, (0, 0))

    def test_integer_matrices(self):
        a = np.arange(16).reshape(4, 4)
        b = np.arange(16, 32).reshape(4, 4)
        np.testing.assert_array_equal(strassen_multiply(a, b), a @ b)

    def test_float32(self):
        a = self._random_matrix(64, dtype=np.float32)
        b = self._random_matrix(64, dtype=np.float32)
        result = strassen_multiply(a, b)
        self.assertEqual(result.dtype, np.float32)
        np.testing.assert_allclose(result, a @ b, rtol=1e-5, atol=1e-5)

    def test_non_contiguous_inputs(self):
        a = self._random_matrix(128)[::2, ::2]
        b = self._random_matrix(128)[::2, ::2]
        self.assertFalse(a.flags.c_contiguous)
        np.testing.assert_allclose(
            strassen_multiply(a, b), a @ b, rtol=1e-10, atol=1e-10
        )

    def test_repeated_calls_are_consistent(self):
        a = self._random_matrix(128)
        b = self._random_matrix(128)
        first = strassen_multiply(a, b)
        for _ in range(3):
            np.testing.assert_array_equal(strassen_multiply(a, b), first)
        a2 = self._random_matrix(128)
        strassen_multiply(a2, b)
        np.testing.assert_array_equal(strassen_multiply(a, b), first)


class HybridMatmulTest(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(99)
        strassen._BASE_CASE_CACHE.clear()
        strassen._STRATEGY_CACHE.clear()

    def _random_matrix(self, n):
        return self.rng.standard_normal((n, n))

    def test_all_strategies_match_blas(self):
        strategies = ["blas", "strassen", "auto"]
        if native.AVAILABLE:
            strategies += ["native", "native_strassen"]
        for n in (1, 7, 32, 100, 128):
            a = self._random_matrix(n)
            b = self._random_matrix(n)
            for strategy in strategies:
                with self.subTest(n=n, strategy=strategy):
                    np.testing.assert_allclose(
                        matmul(a, b, strategy=strategy),
                        a @ b,
                        rtol=1e-10,
                        atol=1e-10,
                    )

    def test_auto_caches_tuning(self):
        a = self._random_matrix(64)
        b = self._random_matrix(64)
        matmul(a, b, strategy="auto")
        self.assertIn((64, np.dtype(np.float64).str), strassen._STRATEGY_CACHE)
        self.assertTrue(any(key[0] == 64 for key in strassen._BASE_CASE_CACHE))
        strategy = strassen._STRATEGY_CACHE[(64, np.dtype(np.float64).str)]
        self.assertIn(strategy, ("blas", "strassen", "native", "native_strassen"))

    def test_strassen_with_explicit_base_case(self):
        a = self._random_matrix(128)
        b = self._random_matrix(128)
        np.testing.assert_allclose(
            matmul(a, b, strategy="strassen", base_case=32),
            a @ b,
            rtol=1e-10,
            atol=1e-10,
        )

    def test_dtype_casts_compute_precision(self):
        a = self._random_matrix(64)
        b = self._random_matrix(64)
        result32 = matmul(a, b, strategy="blas", dtype=np.float32)
        self.assertEqual(result32.dtype, np.float32)
        np.testing.assert_allclose(
            result32,
            a.astype(np.float32) @ b.astype(np.float32),
            rtol=1e-5,
            atol=1e-5,
        )
        result64 = matmul(a, b, strategy="auto", dtype=np.float64)
        self.assertEqual(result64.dtype, np.float64)
        np.testing.assert_allclose(result64, a @ b, rtol=1e-10, atol=1e-10)

    def test_unknown_strategy_raises(self):
        a = self._random_matrix(8)
        with self.assertRaises(ValueError):
            matmul(a, a, strategy="quantum")

    def test_empty_matrix(self):
        result = matmul(np.zeros((0, 0)), np.zeros((0, 0)))
        self.assertEqual(result.shape, (0, 0))


if __name__ == "__main__":
    unittest.main()
