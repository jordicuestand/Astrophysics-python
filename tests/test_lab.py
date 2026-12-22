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
from scipy.constants import Julian_year, parsec, sigma
from scipy.integrate import trapezoid
from scipy.optimize import brentq

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
parallax = import_module("02_distance_measurement.01_stellar_parallax.stellar_parallax")
orbit = import_module("03_newtonian_mechanics.01_two_body_problem.two_body_problem")
rv = import_module("03_newtonian_mechanics.02_radial_velocity.radial_velocity")
hubble = import_module("03_cosmology.01_hubble_law.hubble_law")
lcdm = import_module("03_cosmology.02_lcdm_expansion.lcdm_expansion")
scale = import_module("03_cosmology.03_scale_factor.scale_factor")
planck = import_module("04_radiation.01_blackbody_spectrum.blackbody_spectrum")
wien = import_module("04_radiation.02_wien_law.wien_law")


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
            (rv, "Radial velocity semi-amplitude K: 24.6076 m/s"),
            (scale, "Acceleration begins at a = 0.598634, t = -6.13389 Gyr"),
            (hubble, "Estimated H0:         69.56"),
            (lcdm, "E(a=1):              1.0000000000"),
            (planck, "Betelgeuse · 3,500 K  0.8279 µm"),
            (wien, "CMB · 2.725 K  1.063403 mm"),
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

    def test_figure_109(self):
        # Figure 109 remains reproducible independently of the stellar defaults.
        wavelength, curves = planck.spectra((3000, 4000, 5000), 0.05, 3.0, 29501)
        self.check_finite(wavelength, curves)
        self.assertTrue(np.all(curves > 0))
        self.assertTrue(np.all(np.diff(curves, axis=0) > 0))
        peaks = [planck.sampled_peak(wavelength, curve) for curve in curves]
        # Read the positions in µm and heights in kW m^-2 sr^-1 nm^-1.
        np.testing.assert_allclose(peaks, [(0.9659, 0.995249), (0.7244, 4.19397),
                                           (0.5796, 12.7990)], rtol=3e-6)

    def test_stellar_and_cmb_examples(self):
        temperatures = (3500, 5772, 9940, 12100)
        self.assertEqual(planck.temperatures_k, temperatures)
        self.assertEqual(wien.hot_temperatures_k, temperatures)
        self.assertEqual(planck.cold_temperatures_k, (2.725, 3.0))
        self.assertEqual(wien.cold_temperatures_k, planck.cold_temperatures_k)
        self.assertEqual(planck.EXAMPLES, wien.EXAMPLES)
        wavelength, curves = planck.spectra(temperatures, planck.min_um,
                                            planck.max_um, planck.n_points)
        self.check_finite(wavelength, curves)
        self.assertTrue(np.all(curves > 0))
        self.assertTrue(np.all(np.diff(curves, axis=0) > 0))
        peaks = [planck.sampled_peak(wavelength, curve) for curve in curves]
        np.testing.assert_allclose(peaks, [(0.8279, 2.15113), (0.5020, 26.2396),
                                           (0.2915, 397.427), (0.2395, 1062.31)], rtol=3e-6)
        np.testing.assert_allclose(wien.peak_wavelength_m(temperatures) * 1e6,
                                   [0.827935, 0.502039, 0.291526, 0.239485], atol=5e-7, rtol=0)
        cold_um, cold_curves = planck.cold_spectra()
        cmb_um, _ = planck.sampled_peak(cold_um, cold_curves[0])
        self.assertAlmostEqual(cmb_um / 1000, 1.0634, places=4)

    def test_visible_light_comparison(self):
        # The blue/red ratio in the guide compares the continuum at two wavelengths.
        ratios = []
        for temperature in planck.temperatures_k:
            blue, red = planck.planck_lambda([450e-9, 650e-9], temperature)
            ratios.append(blue/red)
        np.testing.assert_allclose(ratios, [0.38, 1.12, 2.17, 2.52], atol=0.005, rtol=0)
        self.assertTrue(np.all(np.diff(ratios) > 0))

    def test_radiation_labels_and_visible_band(self):
        for module, axis in [(planck, 0), (wien, 1)]:
            with self.subTest(script=module.__name__), patch.object(plt, "show"):
                with redirect_stdout(io.StringIO()) as output:
                    module.main()
                fig = plt.gcf()
                stars, cold = fig.axes
                for ax, labels in [(stars, ("Betelgeuse · 3,500 K", "Sun · 5,772 K",
                                            "Sirius A · 9,940 K", "Rigel · 12,100 K",
                                            "400–700 nm")),
                                   (cold, ("CMB · 2.725 K", "Reference · 3 K"))]:
                    text = [t.get_text() for t in ax.texts]
                    text.extend(ax.get_legend_handles_labels()[1])
                    for label in labels:
                        self.assertTrue(any(label in item for item in text), label)
                        if label.endswith(" K"):
                            self.assertIn(label, output.getvalue())
                self.assertIn("Cosmic microwave background", cold.get_title())
                # Convert the shaded patch to data coordinates across Matplotlib versions.
                band = stars.patches[0]
                bounds = band.get_window_extent().transformed(stars.transData.inverted())
                np.testing.assert_allclose(bounds.get_points()[:, axis], [0.40, 0.70])
                self.assertFalse(cold.patches)
                plt.close(fig)

    def test_wien_and_planck_agree(self):
        # The two measurements use grids with a factor of 1000 between them.
        for temperatures, scale in [(wien.cold_temperatures_k, 1000),
                                    (wien.hot_temperatures_k, 1),
                                    ((3000, 4000, 5000), 1)]:
            wavelength, curves = planck.spectra(temperatures, 0.05*scale, 3*scale, 29501)
            self.check_finite(wavelength, curves)
            for temperature, curve in zip(temperatures, curves):
                with self.subTest(temperature=temperature):
                    peak, _ = planck.sampled_peak(wavelength, curve)
                    prediction = wien.peak_wavelength_m(temperature) * 1e6
                    self.assertAlmostEqual(peak, prediction, delta=0.5 * (wavelength[1] - wavelength[0]))

    def test_wien_examples(self):
        temperatures = np.array([2.725, 3, 3000, 4000, 5000])
        peaks = wien.peak_wavelength_m(temperatures)
        self.check_finite(peaks)
        np.testing.assert_allclose(peaks, [1.063403e-3, 0.965924e-3, 0.965924e-6,
                                           0.724443e-6, 0.579554e-6], rtol=1e-6)
        np.testing.assert_allclose(peaks * temperatures, 2.897771955e-3, rtol=1e-10)

    def test_integrated_blackbody_radiance(self):
        # Integrate over wavelength and the outward hemisphere. The result
        # should agree with the Stefan–Boltzmann law, including the factor π.
        wavelength_m = np.geomspace(1e-8, 1, 100001)
        for temperature in (2.725, 3, 3000, 4000, 5000, *planck.temperatures_k):
            with self.subTest(temperature=temperature), np.errstate(all="raise"):
                radiance = planck.planck_lambda(wavelength_m, temperature)
                self.check_finite(radiance)
                self.assertTrue(np.all(radiance >= 0))
                # Multiplying the faintest tail by the grid spacing can
                # round a contribution to zero. Still reject overflow and NaN.
                with np.errstate(under="ignore"):
                    flux = np.pi * trapezoid(radiance, wavelength_m)
                np.testing.assert_allclose(flux, sigma * temperature**4, rtol=1e-7)

    def test_planck_peak_outside_interval(self):
        for start, end in [(0.1, 0.4), (1.1, 3.0)]:
            x, curves = planck.spectra((3000,), start, end, 100)
            self.assertIsNone(planck.sampled_peak(x, curves[0]))

    def test_invalid_radiation_parameters(self):
        for value in (0, -1, np.inf, np.nan):
            with self.subTest(value=value):
                with self.assertRaises(ValueError):
                    planck.planck_lambda([1e-6, value], 3000)
                with self.assertRaises(ValueError):
                    planck.planck_lambda(1e-6, value)
                with self.assertRaises(ValueError):
                    wien.peak_wavelength_m([3, value])
        for args in [((), 1, 2, 10), ((3000,), 0, 3, 10), ((3000,), 3, 1, 10),
                     ((3000,), 1, np.inf, 10), ((3000,), 1, 2, 2), ((3000,), 1, 2, 5.5)]:
            with self.subTest(args=args), self.assertRaises(ValueError):
                planck.spectra(*args)
        with self.assertRaises(ValueError):
            wien.plot_wien((), (3000,))

    def test_barycentre_and_kepler(self):
        for star, planet, period in [(1, 1, 365.25), (0.25, 2, 10), (1, 0.003146, 365.25)]:
            with self.subTest(star=star, planet=planet, period=period):
                separation, radius, speed = rv.circular_orbit(star, planet, period)
                self.check_finite(separation, radius, speed)
                mu_star, mu_planet = star * rv.GM_SUN, planet * rv.GM_JUPITER
                np.testing.assert_allclose(mu_star * radius, mu_planet * (separation - radius))
                np.testing.assert_allclose(speed**2 / radius, mu_planet / separation**2)
                np.testing.assert_allclose(2*np.pi*radius/speed, period * 86400)
        _, _, speed = rv.circular_orbit(1, 1, 365.25)
        self.assertAlmostEqual(speed, 28.41439414)
        self.assertAlmostEqual(rv.circular_orbit(1, 1, 365.25/8)[2], 2*speed)

    def test_stellar_projection(self):
        _, radius, speed = rv.circular_orbit(1, 1, 365.25)
        for degrees, factor in [(0, 0), (30, 0.5), (60, np.sqrt(3)/2), (90, 1)]:
            with self.subTest(inclination=degrees):
                cycles, x, y, velocity, K = rv.project_orbit(radius, speed, degrees, 800)
                self.check_finite(cycles, x, y, velocity, K)
                self.assertAlmostEqual(K, speed * factor)
                self.assertAlmostEqual(np.ptp(x) / (2*radius), 1)
                self.assertAlmostEqual(np.ptp(y) / (2*radius), np.sqrt(1 - factor**2))
                self.assertAlmostEqual(np.ptp(velocity), 2*K)
                quarters = np.searchsorted(cycles, np.arange(9) / 4)
                np.testing.assert_allclose(velocity[quarters],
                                           [K, 0, -K, 0, K, 0, -K, 0, K], atol=1e-12)
                if degrees == 0:
                    np.testing.assert_array_equal(velocity, 0)

    def test_invalid_radial_velocity(self):
        for args in [(0, 1, 365), (-1, 1, 365), (1, 0, 10), (1, np.inf, 10),
                     (1, 1, -3), (1, 1, np.nan)]:
            with self.subTest(args=args), self.assertRaises(ValueError):
                rv.circular_orbit(*args)
        for angle, count in [(-1, 801), (91, 801), (np.nan, 801), (60, 8), (60, 11.5)]:
            with self.assertRaises(ValueError):
                rv.project_orbit(1, 1, angle, count)

    def test_scale_factor_reference(self):
        densities = (scale.Omega_r, scale.Omega_m, scale.Omega_lambda)
        self.assertEqual(densities, (lcdm.Omega_r, lcdm.Omega_m, lcdm.Omega_lambda))
        times, a, rate, transition = scale.scale_history(70, *densities, 0.1, 2, 100)
        self.check_finite(times, a, rate, transition)
        self.assertTrue(np.all(np.diff(times) > 0))
        self.assertTrue(np.all(np.diff(a) > 0))
        today = np.searchsorted(a, 1)
        self.assertEqual(a[today], 1)
        self.assertEqual(times[today], 0)
        self.assertAlmostEqual(rate[today], 1)
        self.assertAlmostEqual(a[np.argmin(rate)], 0.5986339953)
        self.assertEqual(a[np.argmin(rate)], transition)
        self.assertAlmostEqual(times[np.argmin(rate)], -6.13389, places=5)
        np.testing.assert_allclose(times[[0, -1]], [-12.92622107, 10.68233893])
        grid, E, _ = lcdm.expansion(*densities, 0.1, 2, 100)
        np.testing.assert_allclose(rate[np.searchsorted(a, grid)], grid * E)

    def test_single_component_clocks(self):
        # Obtain the Hubble time independently using SciPy's SI constants.
        hubble_time = (1e6 * parsec) / 70000 / (1e9 * Julian_year)
        models = [((1, 0, 0), lambda t: np.sqrt(1 + 2*t)),
                  ((0, 1, 0), lambda t: (1 + 1.5*t)**(2/3)),
                  ((0, 0, 1), np.exp)]
        for densities, solution in models:
            with self.subTest(densities=densities):
                times, a, rate, transition = scale.scale_history(70, *densities, 0.1, 2, 101)
                self.check_finite(times, a, rate)
                self.assertIsNone(transition)
                np.testing.assert_allclose(solution(times / hubble_time), a, rtol=2e-8, atol=0)

    def test_matter_lambda_clock(self):
        m, vacuum = 0.3, 0.7
        times, a, _, transition = scale.scale_history(70, 0, m, vacuum, 0.1, 3, 100)
        ratio = np.sqrt(vacuum / m)
        tau = 2/(3*np.sqrt(vacuum)) * (np.arcsinh(ratio * a**1.5) - np.arcsinh(ratio))
        hubble_time = scale.MPC_IN_KM / 70 / scale.SECONDS_PER_GYR
        np.testing.assert_allclose(times, hubble_time * tau, atol=1e-11, rtol=1e-11)
        self.assertAlmostEqual(transition, (m/(2*vacuum))**(1/3))

    def test_clock_origin_and_hubble_scaling(self):
        densities = (0.00009, 0.3, 0.69991)
        for start, stop, sign in [(0.1, 0.5, -1), (1.1, 2, 1)]:
            times, a, rate, transition = scale.scale_history(70, *densities, start, stop, 40)
            self.assertTrue(np.all(sign * times > 0))
            self.assertIsNone(transition)
            faster = scale.scale_history(140, *densities, start, stop, 40)
            np.testing.assert_allclose(times, 2*faster[0])
            fig = scale.plot_history(times, a, rate, transition)
            self.assertFalse(fig.legends)
            self.assertEqual(len(fig.axes[0].lines), 1)

    def test_invalid_scale_history(self):
        for args in [(0, 0, 1, 0, 0.1, 1, 50), (70, -1, 2, 0, 0.1, 1, 50),
                     (70, 0, np.nan, 0, 0.1, 1, 50), (70, 0, 0.3, 0.6, 0.1, 1, 50),
                     (70, 0, 1, 0, 0, 1, 50), (70, 0, 1, 0, 1, 1, 50),
                     (70, 0, 1, 0, 1, np.inf, 50), (70, 0, 1, 0, 0.1, 2, 1)]:
            with self.subTest(args=args), self.assertRaises(ValueError):
                scale.scale_history(*args)

    def test_optional_save_location(self):
        for module in (lcdm, hubble, planck, wien, rv, scale):
            with TemporaryDirectory() as tmp, patch.object(plt, "show"), redirect_stdout(io.StringIO()):
                path = Path(tmp) / Path(module.__file__).name
                with patch.object(module, "__file__", str(path)), patch.object(module, "save_figure", True):
                    module.main()
                self.assertTrue((path.parent / "output" / path.with_suffix(".png").name).is_file())
                self.assertFalse((path.parent / "images").exists())
