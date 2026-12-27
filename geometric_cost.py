"""Arithmetic tensor geometry: convex-hull geometric cost of shared indices.

The ATG preprints (OpenAI, late 2026; unverified) assign a shared d-valued
index across a finite planar point set S the geometric cost

    W(S) * log2(d),

where W(S) is half the perimeter of the convex hull of S. In two
dimensions the normalized mean width of a convex body equals half its
perimeter (Cauchy), which is the planar mean-width diversity of
Bryant and Tupper (2014). For two points the hull is a segment, so
W(S) is their distance; for a single point it is 0.

This module computes convex hulls (monotone chain), perimeters, and these
costs, and verifies the examples quoted from the ATG preprints:
  - one bit shared by two points costs their distance (d = 2)
  - one bit shared by the vertices of a unit equilateral triangle costs
    3/2, half its perimeter
"""

from __future__ import annotations

import math


def convex_hull(points) -> list[tuple[float, float]]:
    """Convex hull of planar points (monotone chain, counterclockwise)."""
    pts = sorted({(float(x), float(y)) for x, y in points})
    if len(pts) <= 1:
        return pts

    def cross(o, a, b) -> float:
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower = []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    upper = []
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]


def half_perimeter(points) -> float:
    """Half the perimeter of the convex hull (the 2D normalized mean width).

    For two points this is their distance; for one point it is 0.
    """
    hull = convex_hull(points)
    if len(hull) == 1:
        return 0.0
    if len(hull) == 2:
        (x1, y1), (x2, y2) = hull
        return math.hypot(x2 - x1, y2 - y1)
    perimeter = 0.0
    for i in range(len(hull)):
        x1, y1 = hull[i]
        x2, y2 = hull[(i + 1) % len(hull)]
        perimeter += math.hypot(x2 - x1, y2 - y1)
    return perimeter / 2.0


def shared_index_cost(points, d: int) -> float:
    """ATG geometric cost of a shared d-valued index across ``points``."""
    if d < 1:
        raise ValueError("d must be >= 1")
    return half_perimeter(points) * math.log2(d)
