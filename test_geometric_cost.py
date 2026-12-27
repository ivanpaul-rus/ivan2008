"""Tests for the ATG convex-hull geometric cost (geometric_cost.py)."""

import math
import unittest

from geometric_cost import convex_hull, half_perimeter, shared_index_cost


class ConvexHullTest(unittest.TestCase):
    def test_hull_excludes_interior_points(self):
        square = [(0, 0), (1, 0), (1, 1), (0, 1), (0.5, 0.5), (0.2, 0.7)]
        hull = convex_hull(square)
        self.assertEqual(len(hull), 4)
        self.assertNotIn((0.5, 0.5), hull)

    def test_single_and_two_points(self):
        self.assertEqual(half_perimeter([(3, 4)]), 0.0)
        self.assertAlmostEqual(half_perimeter([(0, 0), (3, 4)]), 5.0)

    def test_collinear_points(self):
        # Degenerate hull: half perimeter is the extreme distance.
        self.assertAlmostEqual(half_perimeter([(0, 0), (1, 0), (2, 0), (1, 0)]), 2.0)


class SharedIndexCostTest(unittest.TestCase):
    def test_unit_equilateral_triangle(self):
        # ATG example: one bit shared by the vertices of a unit equilateral
        # triangle costs 3/2, half its perimeter.
        h = math.sqrt(3) / 2
        triangle = [(0.0, 0.0), (1.0, 0.0), (0.5, h)]
        self.assertAlmostEqual(half_perimeter(triangle), 1.5, places=12)
        self.assertAlmostEqual(shared_index_cost(triangle, 2), 1.5, places=12)

    def test_two_points_cost_equals_distance(self):
        # ATG example: one bit shared by two points costs their distance.
        self.assertAlmostEqual(shared_index_cost([(0, 0), (3, 4)], 2), 5.0)
        self.assertAlmostEqual(shared_index_cost([(0, 0), (3, 4)], 4), 10.0)

    def test_unit_square(self):
        square = [(0, 0), (1, 0), (1, 1), (0, 1)]
        self.assertAlmostEqual(half_perimeter(square), 2.0)
        self.assertAlmostEqual(shared_index_cost(square, 2), 2.0)

    def test_single_point_and_d_one(self):
        self.assertEqual(shared_index_cost([(1, 1)], 2), 0.0)
        self.assertEqual(shared_index_cost([(0, 0), (1, 0)], 1), 0.0)

    def test_invalid_d_rejected(self):
        with self.assertRaises(ValueError):
            shared_index_cost([(0, 0), (1, 0)], 0)


if __name__ == "__main__":
    unittest.main()
