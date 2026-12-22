"""Reflex motion of a star with one planet in a circular orbit."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


# Change one setting at a time and run again.
star_mass_solar = 1.0
planet_mass_jupiter = 1.0
period_days = 365.25
inclination_deg = 60.0     # 0 = face-on, 90 = edge-on
n_points = 801            # Samples over two periods
save_figure = False

# IAU 2015 nominal mass parameters (G times mass), in m^3/s^2.
GM_SUN = 1.3271244e20
GM_JUPITER = 1.2668653e17
DAY = 86400.0


def circular_orbit(star_mass_solar, planet_mass_jupiter, period_days):
    """Return the separation, stellar orbital radius (m) and stellar speed (m/s)."""
    values = (star_mass_solar, planet_mass_jupiter, period_days)
    if not all(np.isfinite(v) and v > 0 for v in values):
        raise ValueError("Both masses and the orbital period must be positive and finite.")

    mu_star = GM_SUN * star_mass_solar
    mu_planet = GM_JUPITER * planet_mass_jupiter
    omega = 2 * np.pi / (period_days * DAY)
    # Kepler's third law for the relative orbit, then balance at the barycentre.
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        separation = np.cbrt(mu_star + mu_planet) / np.cbrt(omega)**2
        radius = separation * (mu_planet / (mu_star + mu_planet))
        speed = omega * radius
    if not all(np.isfinite(v) and v > 0 for v in (separation, radius, speed)):
        raise ValueError("Mass or period outside the numerical range.")
    return separation, radius, speed


def project_orbit(radius, speed, inclination_deg, n_points):
    """Project the star's circular orbit on the sky and along the line of sight."""
    if not np.isfinite(inclination_deg) or not 0 <= inclination_deg <= 90:
        raise ValueError("Use an inclination between 0 and 90 degrees.")
    if not isinstance(n_points, int) or n_points < 9:
        raise ValueError("Use an integer n_points of at least nine for two periods.")

    inclination = np.radians(inclination_deg)
    # Include the cardinal phases so the plotted curve reaches both extrema.
    cycles = np.union1d(np.linspace(0, 2, n_points), np.arange(9) / 4)
    phase = 2 * np.pi * cycles
    x = radius * np.cos(phase)
    y = radius * np.sin(phase) * np.cos(inclination)
    # Positive z points away from the observer. Differentiate
    # z = radius * sin(phase) * sin(inclination) to get the radial velocity.
    semi_amplitude = speed * np.sin(inclination)
    velocity = semi_amplitude * np.cos(phase)
    return cycles, x, y, velocity, semi_amplitude


def plot_signal(cycles, x, y, velocity, speed, period_days, inclination_deg):
    fig, (sky, signal) = plt.subplots(1, 2, figsize=(12, 5.6),
                                     gridspec_kw={"width_ratios": [1, 1.55]})
    fig.subplots_adjust(left=0.09, right=0.97, bottom=0.22, top=0.8, wspace=0.3)
    fig.suptitle(f"Stellar reflex motion   ·   P = {period_days:g} days   ·   i = {inclination_deg:g}°",
                 fontsize=15, y=0.96)

    # The coordinates are projected physical distances, in thousands of km.
    sky.plot(x / 1e6, y / 1e6, lw=2.2, color="#105785")
    sky.plot(0, 0, "+", ms=13, mew=2, color="#202738", label="Barycentre")
    extent = 1.16 * x[0] / 1e6
    sky.set(xlim=(-extent, extent), ylim=(-extent, extent), aspect="equal",
            title="Star on the sky", xlabel="x (10³ km)", ylabel="y (10³ km)")

    if inclination_deg < 90:
        signal.plot(cycles, speed * np.cos(2 * np.pi * cycles), "--",
                    color="#838c9c", lw=1.5, label="Edge-on reference")
    signal.axhline(0, color="#a8b1bc", lw=0.9)
    signal.plot(cycles, velocity, lw=2.3, color="#105785", label="Stellar radial velocity")
    # Mark the same two phases in both panels, at the two velocity extrema.
    if inclination_deg > 0:
        for phase, sign, color, label in [(0, 1, "#bd4932", "Receding"),
                                         (0.5, -1, "#00796b", "Approaching")]:
            sky.plot(sign * x[0] / 1e6, 0, "o", ms=8, color=color, label=label)
            signal.plot(phase, sign * velocity[0], "o", ms=8, color=color)
    signal.set(xlim=(-0.045, 2.045), ylim=(-1.16 * speed, 1.16 * speed),
               title="Velocity along the line of sight", xlabel="Time (orbital periods)",
               ylabel="Radial velocity (m/s)")
    for ax in (sky, signal):
        ax.grid(alpha=0.23)
    fig.legend(loc="lower center", ncol=5, frameon=False, borderaxespad=1.2)
    return fig


def main():
    separation, radius, speed = circular_orbit(star_mass_solar, planet_mass_jupiter, period_days)
    cycles, x, y, velocity, K = project_orbit(radius, speed, inclination_deg, n_points)
    print(f"Star–planet separation: {separation / 1000:,.0f} km")
    print(f"Stellar orbital radius: {radius / 1000:,.0f} km")
    print(f"Stellar orbital speed: {speed:.4f} m/s")
    print(f"Radial velocity semi-amplitude K: {K:.4f} m/s")
    print(f"Peak-to-peak change: {2*K:.4f} m/s")

    fig = plot_signal(cycles, x, y, velocity, speed, period_days, inclination_deg)
    if save_figure:
        output = Path(__file__).resolve().parent / "output" / "radial_velocity.png"
        output.parent.mkdir(exist_ok=True)
        fig.savefig(output, dpi=150, bbox_inches="tight")
        print(f"Figure saved as: {output}")
    plt.show()


if __name__ == "__main__":
    main()
