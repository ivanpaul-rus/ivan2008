"""Tests for the native C kernels (skipped when libfastmatmul.so is not built)."""

import unittest

import numpy as np

import native
import strassen
from strassen import matmul


@unittest.skipUnless(native.AVAILABLE, "libfastmatmul.so not built; run `make`")
class NativeKernelTest(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(2024)
        strassen._BASE_CASE_CACHE.clear()
        strassen._STRATEGY_CACHE.clear()

    def _random_matrix(self, n):
        return self.rng.standard_normal((n, n))

    def test_gemm_matches_blas(self):
        for n in (1, 2, 3, 64, 100, 128, 256):
            with self.subTest(n=n):
                a = self._random_matrix(n)
                b = self._random_matrix(n)
                np.testing.assert_allclose(
                    native.native_gemm(a, b), a @ b, rtol=1e-10, atol=1e-10
                )

    def test_native_strassen_matches_blas(self):
        for n in (2, 8, 64, 100, 128, 256):
            a = self._random_matrix(n)
            b = self._random_matrix(n)
            for base_case in (2, 32, 64, 128):
                with self.subTest(n=n, base_case=base_case):
                    np.testing.assert_allclose(
                        native.native_strassen(a, b, base_case=base_case),
                        a @ b,
                        rtol=1e-10,
                        atol=1e-10,
                    )

    def test_native_strassen_1024(self):
        a = self._random_matrix(1024)
        b = self._random_matrix(1024)
        np.testing.assert_allclose(
            native.native_strassen(a, b, base_case=64), a @ b, rtol=1e-10, atol=1e-10
        )

    def test_native_rejects_bad_input(self):
        with self.assertRaises(ValueError):
            native.native_gemm(np.ones((2, 3)), np.ones((2, 3)))
        with self.assertRaises(ValueError):
            native.native_strassen(np.ones((4, 4)), np.ones((4, 4)), base_case=0)

    def test_matmul_native_strategies(self):
        a = self._random_matrix(128)
        b = self._random_matrix(128)
        np.testing.assert_allclose(
            matmul(a, b, strategy="native"), a @ b, rtol=1e-10, atol=1e-10
        )
        np.testing.assert_allclose(
            matmul(a, b, strategy="native_strassen", base_case=32),
            a @ b,
            rtol=1e-10,
            atol=1e-10,
        )

    def test_native_strategies_reject_float32(self):
        a = self._random_matrix(64).astype(np.float32)
        with self.assertRaises(RuntimeError):
            matmul(a, a, strategy="native")

    def test_auto_tuning_covers_all_options(self):
        a = self._random_matrix(64)
        b = self._random_matrix(64)
        result = matmul(a, b, strategy="auto")
        np.testing.assert_allclose(result, a @ b, rtol=1e-10, atol=1e-10)
        strategy = strassen._STRATEGY_CACHE[(64, np.dtype(np.float64).str)]
        self.assertIn(strategy, ("blas", "strassen", "native", "native_strassen"))


if __name__ == "__main__":
    unittest.main()
