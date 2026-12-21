"""
Hubble's Law - Simple observational simulation
------------------------------------------------

This script simulates a set of galaxies following Hubble's law

    v = H0 * d

and adds random peculiar velocities to mimic real observations.

From the simulated data, the script estimates the Hubble constant H0
and calculates the corresponding Hubble radius and Hubble time.

The goal is to illustrate how the global expansion of the Universe
emerges from observational data despite local velocity deviations.
"""

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt


# ============================================================
# USER PARAMETERS
# ============================================================

H0 = 70.0                  # Hubble constant [km/s/Mpc]

n_galaxies = 50            # Number of simulated galaxies
min_distance = 5.0         # Minimum galaxy distance [Mpc]
max_distance = 200.0       # Maximum galaxy distance [Mpc]

peculiar_sigma = 250.0     # Typical peculiar velocity dispersion [km/s]

random_seed = 42           # Makes the simulation reproducible

save_figure = False


# ============================================================
# PHYSICAL CONSTANTS
# ============================================================

c = 299792.458              # Speed of light [km/s]

MPC_IN_KM = 3.085677581e19
SECONDS_PER_YEAR = 365.25 * 24 * 3600


def simulate(H0, n_galaxies, min_distance, max_distance, peculiar_sigma, random_seed):
    """Generate distances in Mpc and observed velocities in km/s."""
    if not np.isfinite(H0) or H0 <= 0:
        raise ValueError("H0 must be positive and finite.")
    if not isinstance(n_galaxies, int) or isinstance(n_galaxies, bool) or n_galaxies < 1:
        raise ValueError("n_galaxies must be a positive integer.")
    if not 0 <= min_distance < max_distance < np.inf:
        raise ValueError("Use finite distances with 0 <= min_distance < max_distance.")
    if not np.isfinite(peculiar_sigma) or peculiar_sigma < 0:
        raise ValueError("peculiar_sigma must be finite and non-negative.")
    if not isinstance(random_seed, int) or isinstance(random_seed, bool) or random_seed < 0:
        raise ValueError("random_seed must be a non-negative integer.")

    rng = np.random.default_rng(random_seed)
    distance = np.sort(rng.uniform(min_distance, max_distance, n_galaxies))
    peculiar_velocity = rng.normal(0.0, peculiar_sigma, n_galaxies)
    velocity_observed = H0 * distance + peculiar_velocity
    return distance, velocity_observed


def fit_hubble(distance, velocity_observed):
    """Least squares through the origin, for an expanding universe."""
    denominator = np.sum(distance**2)
    if not np.isfinite(denominator) or denominator <= 0:
        raise ValueError("The fit needs a finite, non-zero sum of squared distances.")
    H0_fit = np.sum(distance * velocity_observed) / denominator
    if not np.isfinite(H0_fit) or H0_fit <= 0:
        raise ValueError("The fitted slope must be positive and finite. "
                         "Try more galaxies or a smaller velocity dispersion.")
    return H0_fit


def hubble_scales(H0_fit):
    """Return c/H0 in Mpc and 1/H0 in billions of years."""
    if not np.isfinite(H0_fit) or H0_fit <= 0:
        raise ValueError("Hubble scales require a positive, finite slope.")
    hubble_radius_mpc = c / H0_fit
    hubble_time_billion_years = MPC_IN_KM / H0_fit / SECONDS_PER_YEAR / 1e9
    if not np.isfinite(hubble_radius_mpc) or not np.isfinite(hubble_time_billion_years):
        raise ValueError("The slope is too small to compute finite Hubble scales.")
    return hubble_radius_mpc, hubble_time_billion_years


def plot_hubble(distance, velocity_observed, H0, H0_fit, peculiar_sigma):
    velocity_fit = H0_fit * distance
    residuals = velocity_observed - velocity_fit
    fig, (diagram, scatter) = plt.subplots(1, 2, figsize=(12, 5.6), sharex=True)
    fig.subplots_adjust(left=0.085, right=0.97, bottom=0.22, top=0.81, wspace=0.27)
    fig.suptitle(f"Hubble’s law   ·   {len(distance)} simulated galaxies   ·   "
                 f"σ = {peculiar_sigma:g} km/s", fontsize=15, y=0.96)

    # Draw the lines from the origin even for a single galaxy.
    d = np.array([0, distance.max()])
    diagram.scatter(distance, velocity_observed, label="Galaxies", color="#105785", zorder=3)
    if peculiar_sigma > 0:
        diagram.plot(d, H0 * d, "--", color="#00796b", label=f"Input H₀ = {H0:.2f}")
        diagram.fill_between(d, H0_fit * d - peculiar_sigma, H0_fit * d + peculiar_sigma,
                             color="#105785", alpha=0.14, label="Fit ± σ")
        scatter.axhline(peculiar_sigma, ls=":", color="#105785")
        scatter.axhline(-peculiar_sigma, ls=":", color="#105785")
        label = f"Fitted H₀ = {H0_fit:.2f}"
    else:
        label = f"Input and fitted H₀ = {H0_fit:.2f}"
        # Keep floating-point roundoff from looking like velocity scatter.
        scatter.set_ylim(-1, 1)
    diagram.plot(d, H0_fit * d, color="#c35029", label=label)
    diagram.set(title="Recession velocity", ylabel="Velocity (km/s)")
    scatter.axhline(0, color="#c35029")
    scatter.scatter(distance, residuals, color="#105785", zorder=3)
    scatter.set(title="Residuals about the fitted line", ylabel="Observed − fitted (km/s)")
    for ax in (diagram, scatter):
        ax.set_xlabel("Distance (Mpc)")
        ax.grid(alpha=0.25)
    fig.legend(loc="lower center", ncol=4, frameon=False,
               title="H₀ in km/s/Mpc")
    return fig


def main():
    distance, velocity_observed = simulate(
        H0, n_galaxies, min_distance, max_distance, peculiar_sigma, random_seed
    )
    H0_fit = fit_hubble(distance, velocity_observed)
    radius, time = hubble_scales(H0_fit)
    difference_percent = 100 * (H0_fit - H0) / H0
    print("HUBBLE LAW SIMULATION")
    print(f"Input H0:             {H0:.2f} km/s/Mpc")
    print(f"Estimated H0:         {H0_fit:.2f} km/s/Mpc")
    print(f"Difference:           {difference_percent:+.2f} %")
    print(f"Hubble radius:        {radius:.0f} Mpc")
    print(f"Hubble radius:        {radius * 3.26156 / 1000:.2f} billion light-years")
    print(f"Hubble time:          {time:.2f} billion years")

    fig = plot_hubble(distance, velocity_observed, H0, H0_fit, peculiar_sigma)
    if save_figure:
        output = Path(__file__).resolve().parent / "output" / "hubble_law.png"
        output.parent.mkdir(exist_ok=True)
        fig.savefig(output, dpi=150, bbox_inches="tight")
        print(f"Figure saved as: {output}")
    plt.show()


if __name__ == "__main__":
    main()
