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
        # Includes sizes not divisible by the microkernel width (32 for
        # float64), which exercise the scalar edge cleanup paths.
        for n in (1, 2, 3, 33, 37, 38, 64, 100, 128, 130, 256):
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

    def test_native_strategies_reject_non_float_dtypes(self):
        a = np.arange(64).reshape(8, 8)
        with self.assertRaises(RuntimeError):
            matmul(a, a, strategy="native")

    def test_gemm_float32_matches_blas(self):
        # Includes sizes not divisible by the microkernel width (64 for
        # float32), which exercise the scalar edge cleanup paths.
        for n in (32, 64, 65, 96, 100, 128, 256):
            with self.subTest(n=n):
                a = self._random_matrix(n).astype(np.float32)
                b = self._random_matrix(n).astype(np.float32)
                result = native.native_gemm(a, b)
                self.assertEqual(result.dtype, np.float32)
                np.testing.assert_allclose(result, a @ b, rtol=1e-4, atol=1e-4)

    def test_native_strassen_float32(self):
        for n in (64, 100, 128, 256):
            a = self._random_matrix(n).astype(np.float32)
            b = self._random_matrix(n).astype(np.float32)
            for base_case in (32, 64, 128):
                with self.subTest(n=n, base_case=base_case):
                    result = native.native_strassen(a, b, base_case=base_case)
                    self.assertEqual(result.dtype, np.float32)
                    np.testing.assert_allclose(result, a @ b, rtol=1e-4, atol=1e-4)

    def test_native_strassen_1024_float32(self):
        a = self._random_matrix(1024).astype(np.float32)
        b = self._random_matrix(1024).astype(np.float32)
        reference = a @ b
        result = native.native_strassen(a, b, base_case=64)
        self.assertEqual(result.dtype, np.float32)
        # Strassen's additions amplify float32 rounding; check both a
        # per-element tolerance and the relative Frobenius error.
        np.testing.assert_allclose(result, reference, rtol=1e-3, atol=1e-3)
        rel_err = np.linalg.norm(result - reference) / np.linalg.norm(reference)
        self.assertLess(rel_err, 1e-5)

    def test_matmul_native_strategies_float32(self):
        a = self._random_matrix(128).astype(np.float32)
        b = self._random_matrix(128).astype(np.float32)
        for strategy in ("native", "native_strassen"):
            with self.subTest(strategy=strategy):
                result = matmul(a, b, strategy=strategy)
                self.assertEqual(result.dtype, np.float32)
                np.testing.assert_allclose(result, a @ b, rtol=1e-4, atol=1e-4)
        auto = matmul(a, b, strategy="auto", dtype=np.float32)
        self.assertEqual(auto.dtype, np.float32)
        np.testing.assert_allclose(auto, a @ b, rtol=1e-4, atol=1e-4)

    def test_auto_tuning_covers_native_float32(self):
        a = self._random_matrix(64).astype(np.float32)
        b = self._random_matrix(64).astype(np.float32)
        matmul(a, b, strategy="auto")
        key = (64, np.dtype(np.float32).str)
        self.assertIn(key, strassen._STRATEGY_CACHE)
        self.assertIn(
            strassen._STRATEGY_CACHE[key],
            ("blas", "strassen", "native", "native_strassen"),
        )

    def test_auto_tuning_covers_all_options(self):
        a = self._random_matrix(64)
        b = self._random_matrix(64)
        result = matmul(a, b, strategy="auto")
        np.testing.assert_allclose(result, a @ b, rtol=1e-10, atol=1e-10)
        strategy = strassen._STRATEGY_CACHE[(64, np.dtype(np.float64).str)]
        self.assertIn(strategy, ("blas", "strassen", "native", "native_strassen"))


if __name__ == "__main__":
    unittest.main()
