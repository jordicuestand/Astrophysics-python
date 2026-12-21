"""Numerical and plotting checks. Run with python -m unittest discover -s tests."""

import io
import re
import runpy
import sys
import unittest
from contextlib import redirect_stdout
from importlib import import_module
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import matplotlib
import numpy as np
from scipy.optimize import brentq

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
parallax = import_module("02_distance_measurement.01_stellar_parallax.stellar_parallax")
orbit = import_module("03_newtonian_mechanics.01_two_body_problem.two_body_problem")
hubble = import_module("03_cosmology.01_hubble_law.hubble_law")
lcdm = import_module("03_cosmology.02_lcdm_expansion.lcdm_expansion")


class LabTest(unittest.TestCase):
    def tearDown(self):
        plt.close("all")

    def check_finite(self, *values):
        for value in values:
            self.assertTrue(np.all(np.isfinite(value)), "Non-finite computed value")

    def test_default_runs(self):
        for module, expected in [
            (parallax, "Theoretical parallax (arcsec): 0.1"),
            (orbit, "Impact time (s): 333.54"),
            (hubble, "Estimated H0:         69.56"),
            (lcdm, "E(a=1):              1.0000000000"),
        ]:
            with self.subTest(script=module.__name__), patch.object(plt, "show") as show:
                with redirect_stdout(io.StringIO()) as output:
                    runpy.run_path(module.__file__, run_name="__main__")
                self.assertIn(expected, output.getvalue())
                self.assertNotRegex(output.getvalue().lower(), r"\b(nan|inf|infinity)\b")
                show.assert_called_once()
                self.assertEqual(len(plt.get_fignums()), 1)
                fig = plt.gcf()
                fig.canvas.draw()
                for ax in fig.axes:
                    for line in ax.lines:
                        self.check_finite(line.get_xydata())
                    for collection in ax.collections:
                        self.check_finite(collection.get_offsets())
                    for legend in fig.legends:
                        self.assertFalse(legend.get_window_extent().overlaps(ax.bbox))
                plt.close(fig)

    def test_local_links(self):
        for guide in [ROOT / "README.md", *ROOT.glob("0*/**/README.*")]:
            for link in re.findall(r"\]\(([^)]+)\)", guide.read_text(encoding="utf-8")):
                if "://" not in link:
                    self.assertTrue((guide.parent / link.split("#")[0]).exists(), (guide, link))

    def test_parallax_axes_and_phases(self):
        for beta in (-90, -45, 0, 45, 90):
            for count in (4, 499, 500):
                with self.subTest(beta=beta, count=count):
                    phase, x, y = parallax.parallax(10, beta, count)
                    self.check_finite(phase, x, y)
                    self.assertEqual(len(np.unique(phase)), count)
                    self.assertLess(phase[-1], 2 * np.pi)
                    expected = [0.1, 0.1 * abs(np.sin(np.radians(beta)))]
                    np.testing.assert_allclose([np.ptp(x)/2, np.ptp(y)/2], expected,
                                               atol=2e-6, rtol=0)
                    i, j = np.argmin(x), np.argmax(x)
                    np.testing.assert_allclose(phase[[i, j]], [np.pi/2, 3*np.pi/2])
                    self.assertAlmostEqual(x[j] - x[i], 0.2, places=10)

    def test_parallax_invalid(self):
        for args in [(0, 45, 500), (-1, 0, 4), (np.inf, 0, 4), (10, -91, 4),
                     (10, 91, 4), (10, np.nan, 4), (10, 0, 3), (10, 0, 4.5)]:
            with self.subTest(args=args), self.assertRaises(ValueError):
                parallax.parallax(*args)

    def launch(self, mode, altitude, factor=1.0):
        with redirect_stdout(io.StringIO()):
            sol, states, e = orbit.run_orbit(mode, altitude, factor)
        self.check_finite(sol.t, states, e)
        self.assertTrue(sol.success)
        np.testing.assert_allclose(plt.gca().lines[0].get_xydata(), states[:2].T / 1000)
        plt.close()
        return sol, states, e

    def test_surface_contact(self):
        sol, states, e = self.launch("custom", 100e3, 0.9)
        self.assertAlmostEqual(e, 0.19)
        self.assertAlmostEqual(sol.t_events[0][0], 333.54135425, places=4)
        self.assertAlmostEqual(np.linalg.norm(states[:2, -1]), 6371000, places=5)
        np.testing.assert_allclose(states[:, -1], sol.y_events[0][0])

    def test_circular_orbits(self):
        for h in (1, 400e3, 1000e3, 10000e3):
            for mode in ("circular", "custom"):
                with self.subTest(h=h, mode=mode):
                    sol, states, e = self.launch(mode, h)
                    self.assertAlmostEqual(e, 0)
                    self.assertEqual(len(sol.t_events[0]), 0)
                    radius = 6371000 + h
                    self.assertAlmostEqual(sol.t[-1], 6*np.pi*np.sqrt(radius**3 / orbit.mu))
                    np.testing.assert_allclose(np.linalg.norm(states[:2], axis=0),
                                               radius, atol=0.03, rtol=0)

    def test_grazing_orbits(self):
        for offset in (-1, -0.01, 0.01, 1):
            perigee = orbit.R_earth + offset
            factor = np.sqrt(2 * perigee / (perigee + orbit.R_earth + 100e3))
            sol, _, _ = self.launch("custom", 100e3, factor)
            self.assertEqual(len(sol.t_events[0]), int(offset < 0))

    def test_orbital_invariants(self):
        for mode, expected in [("circular", 0), ("elliptical", 0.44), ("escape", 1.205)]:
            _, (x, y, vx, vy), e = self.launch(mode, 400e3)
            self.assertAlmostEqual(e, expected)
            energy = (vx**2 + vy**2)/2 - orbit.mu / np.hypot(x, y)
            momentum = x*vy - y*vx
            for values in (energy, momentum):
                self.check_finite(values)
                np.testing.assert_allclose(values, values[0], rtol=1e-8)
            if mode == "circular":
                self.assertAlmostEqual(vy[0]/1000, 7.672599, places=5)
            if mode == "escape":
                self.assertAlmostEqual(vy[0]/1050, 10.850693, places=5)

    def test_invalid_orbit(self):
        for args in [("custom", 0, 1), ("custom", -1, 1), ("custom", 100, np.nan)]:
            with self.assertRaises(ValueError):
                orbit.run_orbit(*args)

    def test_hubble_fit_and_scales(self):
        for sigma, limit, expected in [(250, 200, 69.557252), (250, 20, 66.260414), (0, 200, 70)]:
            d, v = hubble.simulate(70, 50, 5, limit, sigma, 42)
            slope = hubble.fit_hubble(d, v)
            radius, time = hubble.hubble_scales(slope)
            self.check_finite(d, v, slope, radius, time)
            self.assertAlmostEqual(slope, expected, places=5)
            self.assertAlmostEqual(slope, np.linalg.lstsq(d[:, None], v, rcond=None)[0][0])
            if sigma == 0:
                np.testing.assert_allclose(v - slope*d, 0, atol=1e-10)
                self.assertAlmostEqual(radius, 4282.75, places=2)
                self.assertAlmostEqual(time, 13.9685, places=4)

    def test_hubble_residuals(self):
        for sigma in (250, 0):
            d, v = hubble.simulate(70, 50, 5, 200, sigma, 42)
            slope = hubble.fit_hubble(d, v)
            fig = hubble.plot_hubble(d, v, 70, slope, sigma)
            residuals = fig.axes[1].collections[0].get_offsets()
            np.testing.assert_allclose(residuals[:, 1], v - slope*d)
            if sigma:
                peak = residuals[np.argmax(residuals[:, 1])]
                np.testing.assert_allclose(peak, [49.25, 395.54], atol=0.01)
            else:
                self.assertEqual(len(fig.axes[1].lines), 1)
            for ax in fig.axes:
                self.assertFalse(ax.texts)
                self.assertIsNone(ax.get_legend())

    def test_invalid_hubble_inputs(self):
        for args in [(0, 50, 5, 200, 250, 42), (70, 0, 5, 200, 250, 42),
                     (70, 2, -1, 200, 250, 42), (70, 2, 5, 5, 250, 42),
                     (70, 2, 20, 5, 250, 42), (70, 2, 5, np.inf, 250, 42),
                     (70, 2, 5, 200, -1, 42), (70, 2, 5, 200, 1, -1)]:
            with self.subTest(args=args), self.assertRaises(ValueError):
                hubble.simulate(*args)
        for d, v in [(0, 1), (1, 0), (1, -1), (1, np.nan)]:
            with self.assertRaises(ValueError):
                hubble.fit_hubble(np.array([d]), np.array([v]))

        for slope in (0, -1, np.inf, np.nan):
            with self.assertRaises(ValueError):
                hubble.hubble_scales(slope)

    def test_friedmann_model(self):
        r, m, vacuum = lcdm.Omega_r, lcdm.Omega_m, lcdm.Omega_lambda
        a, E, fractions = lcdm.expansion(r, m, vacuum, 1e-6, 10, 701)
        self.check_finite(a, E, fractions)
        self.assertTrue(np.all(np.diff(E) < 0))
        self.assertAlmostEqual(E[600], 1, places=10)
        np.testing.assert_allclose(fractions.sum(axis=0), 1, atol=1e-12, rtol=0)
        rm, mv = lcdm.equalities(r, m, vacuum)
        self.assertAlmostEqual(rm, 0.0003)
        self.assertAlmostEqual(mv, 0.753979756)
        minimum = brentq(lambda x: 2*vacuum*x**4 - m*x - 2*r, 0.1, 1)
        self.assertAlmostEqual(minimum, 0.598634)
        self.assertLess(minimum, mv)

    def test_single_component_models(self):
        for i, exponent in enumerate((-2, -1.5, 0)):
            densities = np.eye(3)[i]
            a, E, fractions = lcdm.expansion(*densities, 1e-6, 10, 100)
            self.check_finite(E, fractions)
            np.testing.assert_allclose(E, a**exponent)
            np.testing.assert_allclose(fractions[i], 1)
            self.assertEqual(lcdm.equalities(*densities), (None, None))
            fig = lcdm.plot_expansion(a, E, fractions, (None, None))
            fig.canvas.draw()
            self.assertEqual("Constant" in fig.axes[0].get_title(), i == 2)

    def test_late_interval(self):
        densities = (0.00009, 0.3, 0.69991)
        a, E, fractions = lcdm.expansion(*densities, 2, 100, 100)
        fig = lcdm.plot_expansion(a, E, fractions, lcdm.equalities(*densities))
        for ax in fig.axes:
            np.testing.assert_allclose(ax.get_xlim(), [2, 100])
        self.assertEqual(len(fig.axes[0].lines), 1)
        self.assertAlmostEqual(E[-1], 0.83660642)

    def test_invalid_cosmology(self):
        for args in [(0, 1, 0, 0, 1, 2), (0, 1, 0, 1, 1, 2), (0, 1, 0, 2, 1, 2),
                     (0, 1, 0, 1, np.inf, 2), (0, 1, 0, 1, 2, 1), (0, -1, 2, 1, 2, 10),
                     (0.00009, 0.3, 0.7, 1, 2, 10), (0, np.nan, 0, 1, 2, 10)]:
            with self.subTest(args=args), self.assertRaises(ValueError):
                lcdm.expansion(*args)

    def test_optional_save_location(self):
        for module in (lcdm, hubble):
            with TemporaryDirectory() as tmp, patch.object(plt, "show"), redirect_stdout(io.StringIO()):
                path = Path(tmp) / Path(module.__file__).name
                with patch.object(module, "__file__", str(path)), patch.object(module, "save_figure", True):
                    module.main()
                self.assertTrue((path.parent / "output" / path.with_suffix(".png").name).is_file())
                self.assertFalse((path.parent / "images").exists())
