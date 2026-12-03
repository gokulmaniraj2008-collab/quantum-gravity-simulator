import math
import unittest
from quantum_gravity_simulator import Model, stress_energy, scan

class SimulatorTests(unittest.TestCase):
    def test_throat_shape_and_flare_out(self):
        m = Model()
        self.assertAlmostEqual(m.b(m.r0), m.r0)
        self.assertLess(m.bp(m.r0), 1.0)

    def test_asymptotic_flatness_shape_ratio(self):
        m = Model()
        self.assertLess(m.b(1e6) / 1e6, 1e-20)

    def test_stress_energy_is_finite_outside_throat(self):
        self.assertTrue(all(math.isfinite(x) for x in stress_energy(Model(), 1.001)))

    def test_scan_detects_negative_density_and_nec(self):
        rows = scan(Model(), rmax=10, n=1001)
        self.assertTrue(any(x["rho"] < 0 for x in rows))
        self.assertTrue(any(x["NEC_radial"] < 0 for x in rows))

    def test_exact_throat_not_passed_to_outer_formula(self):
        with self.assertRaises(ValueError):
            stress_energy(Model(), 1.0)

if __name__ == "__main__":
    unittest.main()
