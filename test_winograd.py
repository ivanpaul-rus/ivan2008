"""Tests for Winograd's 15-addition variant of Strassen's algorithm."""

import unittest

import numpy as np

import native
import strassen
from strassen import matmul, winograd_multiply


class WinogradMultiplyTest(unittest.TestCase):
    def setUp(self):
        strassen._STRATEGY_CACHE.clear()
        strassen._BASE_CASE_CACHE.clear()
        self.rng = np.random.default_rng(1234)

    def _random_matrix(self, n: int, dtype=np.float64) -> np.ndarray:
        return self.rng.standard_normal((n, n)).astype(dtype)

    def test_matches_blas_various_sizes(self):
        for n in (1, 2, 3, 64, 100, 128, 256):
            with self.subTest(n=n):
                a = self._random_matrix(n)
                b = self._random_matrix(n)
                for base_case in (1, 32, 64, 128):
                    result = winograd_multiply(a, b, base_case=base_case)
                    np.testing.assert_allclose(result, a @ b, rtol=1e-10, atol=1e-10)

    def test_matches_original_strassen(self):
        for n in (64, 128, 256):
            a = self._random_matrix(n)
            b = self._random_matrix(n)
            expected = strassen.strassen_multiply(a, b, base_case=32)
            result = winograd_multiply(a, b, base_case=32)
            np.testing.assert_allclose(result, expected, rtol=1e-10, atol=1e-10)

    def test_float32(self):
        for n in (64, 100, 128):
            with self.subTest(n=n):
                a = self._random_matrix(n, np.float32)
                b = self._random_matrix(n, np.float32)
                result = winograd_multiply(a, b, base_case=32)
                self.assertEqual(result.dtype, np.float32)
                np.testing.assert_allclose(result, a @ b, rtol=1e-4, atol=1e-4)

    def test_single_recursion_level(self):
        # base_case = n/2 forces exactly one level of Winograd recursion.
        for n in (64, 128):
            with self.subTest(n=n):
                a = self._random_matrix(n)
                b = self._random_matrix(n)
                result = winograd_multiply(a, b, base_case=n // 2)
                np.testing.assert_allclose(result, a @ b, rtol=1e-10, atol=1e-10)

    def test_empty_and_validation(self):
        empty = np.zeros((0, 0))
        result = winograd_multiply(empty, empty)
        self.assertEqual(result.shape, (0, 0))
        with self.assertRaises(ValueError):
            winograd_multiply(np.zeros((4, 4)), np.zeros((4, 4)), base_case=0)
        with self.assertRaises(ValueError):
            winograd_multiply(np.zeros((4, 4)), np.zeros((8, 8)))

    def test_matmul_strategy(self):
        a = self._random_matrix(128)
        b = self._random_matrix(128)
        for base_case in (None, 32):
            with self.subTest(base_case=base_case):
                result = matmul(a, b, strategy="strassen_winograd", base_case=base_case)
                np.testing.assert_allclose(result, a @ b, rtol=1e-10, atol=1e-10)
        result = matmul(a, b, strategy="strassen_winograd", dtype=np.float32)
        self.assertEqual(result.dtype, np.float32)
        np.testing.assert_allclose(result, a.astype(np.float32) @ b.astype(np.float32),
                                   rtol=1e-4, atol=1e-4)

    def test_unknown_strategy_still_rejected(self):
        a = self._random_matrix(8)
        with self.assertRaises(ValueError):
            matmul(a, a, strategy="not_a_strategy")

    def test_auto_tuning_covers_winograd(self):
        a = self._random_matrix(64)
        b = self._random_matrix(64)
        matmul(a, b, strategy="auto")
        key = (64, np.dtype(np.float64).str)
        self.assertIn(key, strassen._STRATEGY_CACHE)
        self.assertIn(
            strassen._STRATEGY_CACHE[key],
            (
                "blas", "strassen", "strassen_winograd", "native", "native_strassen",
                "native_strassen_winograd",
            ),
        )
        # The winograd base-case tuning cache is keyed separately.
        strassen._tune_base_case(64, np.dtype(np.float64), 1, winograd=True)
        self.assertIn((64, np.dtype(np.float64).str, False, True), strassen._BASE_CASE_CACHE)


@unittest.skipUnless(native.AVAILABLE, "native library not built")
class NativeWinogradTest(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(99)

    def _random_matrix(self, n: int, dtype=np.float64) -> np.ndarray:
        return self.rng.standard_normal((n, n)).astype(dtype)

    def test_native_winograd_matches_blas(self):
        for n in (64, 100, 128, 256):
            a = self._random_matrix(n)
            b = self._random_matrix(n)
            for base_case in (32, 64, 128):
                with self.subTest(n=n, base_case=base_case):
                    result = native.native_strassen_winograd(a, b, base_case=base_case)
                    np.testing.assert_allclose(result, a @ b, rtol=1e-10, atol=1e-10)

    def test_native_winograd_float32(self):
        for n in (64, 128, 256):
            with self.subTest(n=n):
                a = self._random_matrix(n, np.float32)
                b = self._random_matrix(n, np.float32)
                reference = a @ b
                result = native.native_strassen_winograd(a, b, base_case=32)
                self.assertEqual(result.dtype, np.float32)
                # Strassen's additions amplify float32 rounding; check both a
                # per-element tolerance and the relative Frobenius error.
                np.testing.assert_allclose(result, reference, rtol=1e-3, atol=1e-3)
                rel_err = np.linalg.norm(result - reference) / np.linalg.norm(reference)
                self.assertLess(rel_err, 1e-5)

    def test_native_winograd_1024(self):
        a = self._random_matrix(1024)
        b = self._random_matrix(1024)
        result = native.native_strassen_winograd(a, b, base_case=512)
        np.testing.assert_allclose(result, a @ b, rtol=1e-10, atol=1e-10)

    def test_matmul_native_winograd_strategy(self):
        a = self._random_matrix(128)
        b = self._random_matrix(128)
        result = matmul(a, b, strategy="native_strassen_winograd", base_case=32)
        np.testing.assert_allclose(result, a @ b, rtol=1e-10, atol=1e-10)
        result = matmul(a, b, strategy="native_strassen_winograd", dtype=np.float32)
        self.assertEqual(result.dtype, np.float32)
        np.testing.assert_allclose(result, a.astype(np.float32) @ b.astype(np.float32),
                                   rtol=1e-4, atol=1e-4)


if __name__ == "__main__":
    unittest.main()
