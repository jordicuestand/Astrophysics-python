"""Wien's displacement law for the peak of spectral radiance per wavelength."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


# Edit the example temperatures in kelvin and run again.
cold_temperatures_k = (2.725, 3.0)          # CMB and the rounded example in A9.2
hot_temperatures_k = (3500, 5772, 9940, 12100)  # Betelgeuse, Sun, Sirius A, Rigel
save_figure = False

# CODATA wavelength displacement constant, rounded to ten significant digits.
B_WIEN = 2.897771955e-3  # m K


# Guide colours identify the examples. The curves are ideal blackbodies.
EXAMPLES = {
    3500: ("Betelgeuse", "#b44128"),
    5772: ("Sun", "#a06a00"),
    9940: ("Sirius A", "#007e80"),
    12100: ("Rigel", "#364ca0"),
    2.725: ("CMB", "#5a4297"),
    3.0: ("Reference", "#637587"),
}
VISIBLE_UM = (0.40, 0.70)


def example(temperature):
    """Match labels by temperature so reordering or editing examples is safe."""
    name, color = EXAMPLES.get(temperature, ("", None))
    label = f"{name} · {temperature:,g} K" if name else f"{temperature:,g} K"
    return label, color


def peak_wavelength_m(temperature_k):
    """Return the wavelength of maximum B_lambda in metres."""
    temperature_k = np.asarray(temperature_k, dtype=float)
    if not np.all(np.isfinite(temperature_k)) or np.any(temperature_k <= 0):
        raise ValueError("Temperatures must be positive and finite in kelvin.")
    try:
        with np.errstate(over="raise"):
            return B_WIEN / temperature_k
    except FloatingPointError as error:
        raise ValueError("Temperature too small to compute a finite peak.") from error


def plot_group(ax, temperatures_k, unit, factor, color):
    """Show the inverse law over an interval containing the chosen examples."""
    temperatures = np.asarray(temperatures_k, dtype=float)
    if temperatures.ndim != 1 or temperatures.size == 0:
        raise ValueError("Supply a list or tuple of temperatures for each panel.")
    peaks = peak_wavelength_m(temperatures) * factor
    grid = np.linspace(0.9 * temperatures.min(), 1.1 * temperatures.max(), 500)
    ax.plot(grid, peak_wavelength_m(grid) * factor, lw=2.2, color=color)
    if unit == "µm":
        low, high = VISIBLE_UM
        if peaks.min() < high and peaks.max() > low:
            ax.axhspan(low, high, color="#e2bb4d", alpha=0.22, zorder=0)
            # Put the label on the side furthest from the curve at mid-band.
            mid = (low + high) / 2
            left = mid < (peaks.min() + peaks.max()) / 2
            ax.text(0.04 if left else 0.96, mid, "Visible\n≈ 400–700 nm",
                    transform=ax.get_yaxis_transform(), ha="left" if left else "right",
                    va="center", color="#795511")
    for t, peak in zip(temperatures, peaks):
        label, marker_color = example(t)
        ax.scatter(t, peak, s=80, color=marker_color or color, edgecolors="white", zorder=3)
        if len(temperatures) <= 4:
            # Keep the rightmost label inside the axes and below the curve.
            rightmost = t == temperatures.max()
            ax.annotate(f"{label}\n{peak:.4f} {unit}", (t, peak),
                        xytext=(-8, -6) if rightmost else (9, 6), textcoords="offset points",
                        ha="right" if rightmost else "left", va="top" if rightmost else "bottom",
                        color=marker_color or color)
    ax.set_xlabel("Temperature (K)")
    ax.set_ylabel(rf"Peak wavelength of $B_\lambda$ ({unit})")
    ax.margins(x=0.12, y=0.12)
    ax.grid(alpha=0.2)


def plot_wien(cold_temperatures_k, hot_temperatures_k):
    fig, (hot, cold) = plt.subplots(1, 2, figsize=(13, 5.5),
                                    gridspec_kw={"width_ratios": [1.65, 1]})
    fig.subplots_adjust(left=0.07, right=0.97, bottom=0.15, top=0.79, wspace=0.28)
    fig.suptitle("Wien’s displacement law   ·   λₘₐₓ T = 2.89777 × 10⁻³ m K",
                 fontsize=16, y=0.96)
    hot.set_title("Stellar effective temperatures", pad=12)
    title = "Cosmic microwave background" if 2.725 in cold_temperatures_k else "Millimetre peaks"
    cold.set_title(title, pad=12)
    plot_group(hot, hot_temperatures_k, "µm", 1e6, "#364458")
    plot_group(cold, cold_temperatures_k, "mm", 1e3, "#364458")
    return fig


def main():
    fig = plot_wien(cold_temperatures_k, hot_temperatures_k)
    print("Wien peaks of Bλ")
    for temperatures, factor, unit in [(hot_temperatures_k, 1e6, "µm"),
                                       (cold_temperatures_k, 1e3, "mm")]:
        for t in temperatures:
            label, _ = example(t)
            print(f"{label}  {peak_wavelength_m(t) * factor:.6f} {unit}")
    if save_figure:
        output = Path(__file__).resolve().parent / "output" / "wien_law.png"
        output.parent.mkdir(exist_ok=True)
        fig.savefig(output, dpi=150, bbox_inches="tight")
        print(f"Figure saved as: {output}")
    plt.show()


if __name__ == "__main__":
    main()
