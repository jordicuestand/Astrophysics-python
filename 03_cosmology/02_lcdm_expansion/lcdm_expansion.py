"""
Expansion history of a Lambda-CDM Universe
------------------------------------------

This script explores how the expansion rate of the Universe changes
with the scale factor a in a simplified flat Lambda-CDM cosmology.

The model contains three components:

    radiation
    matter
    dark energy (cosmological constant)

The Friedmann equation is written as

    H(a)^2 / H0^2 =
        Omega_r / a^4
        + Omega_m / a^3
        + Omega_lambda

The script shows:

1. How H(a) changes as the Universe expands.
2. How the relative importance of radiation, matter and dark energy
   changes with the scale factor.

The present Universe corresponds to a = 1.
"""

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt


# ============================================================
# USER PARAMETERS
# ============================================================

H0 = 70.0                 # Present Hubble constant [km/s/Mpc]

Omega_r = 9.0e-5          # Radiation density parameter
Omega_m = 0.3             # Matter density parameter
Omega_lambda = 0.69991    # Dark-energy density parameter

a_min = 1.0e-6            # Earliest scale factor shown
a_max = 10.0              # Also show part of the future
n_points = 2000

save_figure = False


def expansion(Omega_r, Omega_m, Omega_lambda, a_min, a_max, n_points):
    """Return a, E(a) and the fractional contributions to H(a) squared."""
    densities = (Omega_r, Omega_m, Omega_lambda)
    if not all(np.isfinite(x) and x >= 0 for x in densities):
        raise ValueError("Density parameters must be finite and non-negative.")
    if abs(sum(densities) - 1) > 1e-10:
        raise ValueError("For a flat model the densities must sum to 1 within 1e-10. "
                         "Try Omega_lambda = 1 - Omega_r - Omega_m.")
    if not 0 < a_min < a_max < np.inf:
        raise ValueError("Use finite limits with 0 < a_min < a_max.")
    if not isinstance(n_points, int) or n_points < 2:
        raise ValueError("n_points must be an integer of at least two.")

    # Equal steps in log(a) sample both early and late epochs.
    a = np.geomspace(a_min, a_max, n_points)
    try:
        with np.errstate(over="raise", divide="raise", invalid="raise"):
            radiation_term = Omega_r / a**4
            matter_term = Omega_m / a**3
            lambda_term = Omega_lambda * np.ones_like(a)
            E_squared = radiation_term + matter_term + lambda_term
            E = np.sqrt(E_squared)
            fractions = np.array([radiation_term, matter_term, lambda_term]) / E_squared
    except FloatingPointError as error:
        raise ValueError("Scale factors exceed the numerical range. Narrow the interval.") from error
    return a, E, fractions


def equalities(Omega_r, Omega_m, Omega_lambda):
    """A missing component gives no equality with its neighbour."""
    a_rad_matter = Omega_r / Omega_m if Omega_r and Omega_m else None
    a_matter_lambda = (Omega_m / Omega_lambda)**(1/3) if Omega_m and Omega_lambda else None
    return a_rad_matter, a_matter_lambda


def plot_expansion(a, E, fractions, transitions):
    fig, (rate, relative) = plt.subplots(1, 2, figsize=(12, 5.6))
    fig.subplots_adjust(left=0.08, right=0.97, bottom=0.23, top=0.81, wspace=0.25)
    fig.suptitle("Expansion in a spatially flat universe", fontsize=15, y=0.96)

    rate.semilogx(a, E, lw=2.2, color="#105785")
    if E[0] == E[-1]:
        rate.set_ylim(0.9, 1.1)
        rate.set_title("Constant expansion rate  ·  H(a) = H₀")
    else:
        rate.set_yscale("log")
        rate.set_title("Expansion rate as a function of scale factor")
    rate.set_ylabel("H(a) / H₀")

    names = ("Radiation", "Matter", "Dark energy")
    colors = ("#c35029", "#105785", "#00796b")
    for name, color, fraction in zip(names, colors, fractions):
        if np.any(fraction):
            relative.semilogx(a, fraction, lw=2.2, label=name, color=color)
    relative.set(title="Contributions to H(a)²", ylabel="Fraction of total",
                 ylim=(-0.04, 1.04))

    # Only mark epochs inside the requested interval. A shared legend
    # leaves the data visible, including the single-component limits.
    epochs = [(1.0, "Today", "--"),
              (transitions[0], "Radiation = matter", ":"),
              (transitions[1], "Matter = dark energy", "-.")]
    for ax in (rate, relative):
        for epoch, label, style in epochs:
            if epoch is not None and a[0] <= epoch <= a[-1]:
                ax.axvline(epoch, color="#576572", ls=style, lw=1.3,
                           label=label if ax is rate else None, zorder=1)
        ax.set_xlim(a[0], a[-1])
        ax.set_xlabel("Scale factor a")
        ax.grid(alpha=0.25)
    fig.legend(loc="lower center", ncol=3, frameon=False)
    return fig


def main():
    if not np.isfinite(H0) or H0 <= 0:
        raise ValueError("H0 must be positive and finite.")
    a, E, fractions = expansion(Omega_r, Omega_m, Omega_lambda, a_min, a_max, n_points)
    transitions = equalities(Omega_r, Omega_m, Omega_lambda)
    Omega_total = Omega_r + Omega_m + Omega_lambda
    E_today = np.sqrt(Omega_total)

    print("LAMBDA-CDM EXPANSION")
    print(f"H0:                  {H0:.2f} km/s/Mpc")
    print(f"Omega_r:             {Omega_r:.5f}")
    print(f"Omega_m:             {Omega_m:.5f}")
    print(f"Omega_lambda:        {Omega_lambda:.5f}")
    print(f"Omega_total:         {Omega_total:.10f}")
    print(f"E(a=1):              {E_today:.10f}")
    print(f"H(a=1):              {H0 * E_today:.2f} km/s/Mpc")
    for label, epoch in zip(("Radiation-matter", "Matter-dark energy"), transitions):
        value = f"a = {epoch:.6g}" if epoch is not None else "absent"
        print(f"{label} equality: {value}")

    fig = plot_expansion(a, E, fractions, transitions)
    if save_figure:
        output = Path(__file__).resolve().parent / "output" / "lcdm_expansion.png"
        output.parent.mkdir(exist_ok=True)
        fig.savefig(output, dpi=150, bbox_inches="tight")
        print(f"Figure saved as: {output}")
    plt.show()


if __name__ == "__main__":
    main()
