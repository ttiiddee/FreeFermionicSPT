"""Uniform polar angle on the closed upper hemisphere, with radius R."""
from fractions import Fraction
import math
import numpy as np
from .numerics import IV, Inconclusive, exact_interval, interval_float


class HemisphereParameterization:
    """theta_R(x) = (cos(phi), sin(phi) x/|x|), phi=min(pi|x|/(2R), pi/2).

    Outside the ball, retain the direction-dependent equatorial point.
    A narrow floating-point boundary band is treated as the equator, so that
    rounded non-Cartesian lattice coordinates retain complete group orbits.
    Boundary points have k0 exactly zero, not cos(pi/2) roundoff.
    """

    def __init__(self, R, dimension):
        if isinstance(R, bool) or not math.isfinite(R) or R <= 0:
            raise ValueError('R must be finite and positive')
        if isinstance(dimension, bool) or not isinstance(dimension, int) or dimension < 0:
            raise ValueError('dimension must be a nonnegative integer')
        self.radius = float(R)
        self.dimension = dimension
        self._radius_squared = Fraction(self.radius) ** 2
        self.boundary_tolerance = 64*np.finfo(float).eps*self.radius
        self._interior_squared = Fraction(self.radius-self.boundary_tolerance) ** 2
        self.cache = {}

    def coordinates(self, point):
        if len(point) != self.dimension or any(not math.isfinite(x) for x in point):
            raise ValueError('invalid Cartesian site coordinates')
        return [exact_interval(x) for x in point]

    def contains(self, point):
        self.coordinates(point)
        return sum((Fraction(float(x)) ** 2 for x in point), Fraction(0)) < self._interior_squared

    def fields(self, point):
        point = tuple(point)
        if point in self.cache:
            return self.cache[point]
        coordinates = self.coordinates(point)
        if all(x == 0 for x in point):
            answer = IV.mpf(1), IV.mpf(0), [IV.mpf(0) for _ in point]
        else:
            radius = IV.sqrt(sum((x*x for x in coordinates), IV.mpf(0)))
            direction = [x/radius for x in coordinates]
            if not self.contains(point):
                answer = IV.mpf(0), IV.mpf(1), direction
            else:
                phi = IV.pi*radius/(2*exact_interval(self.radius))
                t, s = IV.cos(phi), IV.sin(phi)
                if t.a <= 0:
                    raise Inconclusive('active support is unresolved at coordinate precision')
                answer = t, s, direction
        self.cache[point] = answer
        return answer

    def __call__(self, point):
        t, s, direction = self.fields(point)
        value = 0. if t.a == t.b == 0 else interval_float(t)[0]
        return value, np.asarray([interval_float(s*x)[0] for x in direction])

    def description(self):
        return dict(name='uniform upper hemisphere', R=self.radius,
                    angle='min(pi*|x|/(2*R), pi/2)',
                    exterior='(0, x/|x|)', active_sites='|x| < R',
                    numerical_boundary_tolerance=self.boundary_tolerance)
