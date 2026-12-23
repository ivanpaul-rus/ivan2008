"""Tests for strassen_multiply against NumPy's BLAS-backed matmul."""

import unittest

import numpy as np

from strassen import strassen_multiply


class StrassenMultiplyTest(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(1234)

    def _random_matrix(self, n):
        return self.rng.standard_normal((n, n))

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


if __name__ == "__main__":
    unittest.main()
