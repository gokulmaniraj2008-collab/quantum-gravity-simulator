"""Independent analytic checks for the Morris–Thorne model used by index.html.

Run with: python -m unittest discover -s tests -v
Units: geometrized units G = c = 1.
"""
import math
import unittest


def model(r0, beta, alpha, phi0, r):
    """Recompute the displayed model equations independently."""
    b = r0 * (r0 / r) ** beta
    b_prime = -beta * b / r
    phi = phi0 * (r0 / r) ** alpha
    phi_prime = 0.0 if alpha == 0 else -alpha * phi / r
    rho = b_prime / (8 * math.pi * r**2)
    radial_pressure = (
        -b / r**3 + 2 * (1 - b / r) * phi_prime / r
    ) / (8 * math.pi)
    return {
        "b": b,
        "b_prime": b_prime,
        "phi": phi,
        "rho": rho,
        "p_r": radial_pressure,
        "nec": rho + radial_pressure,
    }


class TestWormholeModel(unittest.TestCase):
    def test_default_throat_values(self):
        r0, beta = 1.0, 4.0
        result = model(r0, beta, 5.0, -0.1, r0)
        self.assertAlmostEqual(result["b"], r0)
        self.assertAlmostEqual(result["b_prime"], -4.0)
        self.assertAlmostEqual(result["rho"], -0.15915494309189535)
        self.assertAlmostEqual(result["p_r"], -0.039788735772973836)
        self.assertAlmostEqual(result["nec"], -0.1989436788648692)

    def test_throat_analytic_identities(self):
        for r0, beta, alpha, phi0 in [
            (0.5, 0.2, 0.0, 0.0),
            (1.0, 2.5, 3.0, 0.2),
            (2.5, 5.0, 5.0, -0.5),
        ]:
            result = model(r0, beta, alpha, phi0, r0)
            self.assertAlmostEqual(result["b_prime"], -beta)
            self.assertAlmostEqual(result["rho"], -beta / (8 * math.pi * r0**2))
            self.assertAlmostEqual(result["p_r"], -1 / (8 * math.pi * r0**2))
            self.assertAlmostEqual(
                result["nec"], -(beta + 1) / (8 * math.pi * r0**2)
            )

    def test_nec_is_negative_at_throat_for_positive_beta(self):
        for beta in (0.2, 1.0, 4.0, 5.0):
            self.assertLess(model(1.3, beta, 2.0, 0.1, 1.3)["nec"], 0)

    def test_shape_function_is_below_r_outside_throat(self):
        for beta in (0.2, 1.0, 4.0, 5.0):
            r0 = 1.7
            for factor in (1.01, 1.5, 2.0, 8.0):
                r = factor * r0
                result = model(r0, beta, 2.0, -0.1, r)
                self.assertLess(result["b"] / r, 1.0)

    def test_alpha_zero_gives_constant_redshift(self):
        result = model(1.0, 2.0, 0.0, 0.3, 2.0)
        self.assertAlmostEqual(result["phi"], 0.3)


if __name__ == "__main__":
    unittest.main()
