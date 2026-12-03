"""Regression tests for null-geodesic scattering in the browser lensing model.

The integration follows the equatorial null-geodesic equation of the
Morris–Thorne metric. The reference values use the UI defaults and the same
finite-radius (10,000 r0) trapezoidal integration domain.
"""
import math
import unittest


def deflection_angle(r0, beta, alpha, phi0, impact_factor, n=4000):
    phi = lambda r: phi0 * (r0 / r) ** alpha
    critical = r0 * math.exp(-phi0)
    impact = impact_factor * critical

    def turning_function(r):
        return r * math.exp(-phi(r)) - impact

    lo = r0 * (1 + 1e-8)
    hi = max(impact * 2, r0 * 2)
    while turning_function(hi) < 0 and hi < r0 * 1e6:
        hi *= 2
    if turning_function(hi) < 0:
        raise ValueError("No exterior turning point found")

    for _ in range(90):
        mid = (lo + hi) / 2
        if turning_function(mid) > 0:
            hi = mid
        else:
            lo = mid
    r_turn = (lo + hi) / 2

    u_max = math.sqrt(10000 * r0 - r_turn)
    eps = 1e-5

    def integrand(u):
        r = r_turn + u * u
        b = r0 * (r0 / r) ** beta
        redshift = phi(r)
        radial_factor = max(1e-18, 1 - b / r)
        null_factor = max(1e-18, math.exp(-2 * redshift) - impact**2 / r**2)
        return (
            2 * u * impact
            / (r**2 * math.sqrt(radial_factor) * math.sqrt(null_factor))
        )

    previous_u = eps
    previous_value = integrand(eps)
    half_angle = 0.0
    for i in range(1, n + 1):
        u = eps + (u_max - eps) * i / n
        value = integrand(u)
        half_angle += (previous_value + value) * (u - previous_u) / 2
        previous_u, previous_value = u, value

    return 2 * half_angle - math.pi


class TestWormholeLensing(unittest.TestCase):
    def test_default_scattering_reference_angles(self):
        expected = {
            1.08: 0.8242282,
            1.35: 0.1672359,
            1.80: 0.0349596,
        }
        for factor, reference in expected.items():
            with self.subTest(impact_factor=factor):
                actual = deflection_angle(1.0, 4.0, 5.0, -0.1, factor)
                self.assertTrue(math.isfinite(actual))
                self.assertAlmostEqual(actual, reference, delta=2e-4)

    def test_deflection_decreases_for_these_default_scattering_rays(self):
        angles = [
            deflection_angle(1.0, 4.0, 5.0, -0.1, factor)
            for factor in (1.08, 1.35, 1.80)
        ]
        self.assertGreater(angles[0], angles[1])
        self.assertGreater(angles[1], angles[2])
        self.assertTrue(all(angle > 0 for angle in angles))


if __name__ == "__main__":
    unittest.main()
