"""Planck spectra for four stellar temperatures and the cosmic microwave background."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


# Edit these settings and run the script again.
temperatures_k = (3500, 5772, 9940, 12100)  # Betelgeuse, Sun, Sirius A, Rigel
cold_temperatures_k = (2.725, 3.0)          # CMB and the rounded example in A9.2
min_um = 0.05
max_um = 3.0
n_points = 29501
show_classical = False    # Set True for the comparison in figure 109
save_figure = False

# Exact SI constants
H = 6.62607015e-34         # Planck constant (J s)
C = 299792458.0            # Speed of light (m/s)
K_B = 1.380649e-23         # Boltzmann constant (J/K)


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


def planck_lambda(wavelength_m, temperature_k):
    """Spectral radiance B_lambda in W m^-2 sr^-1 m^-1."""
    wavelength_m = np.asarray(wavelength_m, dtype=float)
    if not np.all(np.isfinite(wavelength_m)) or np.any(wavelength_m <= 0):
        raise ValueError("Wavelengths must be positive and finite.")
    if not np.isfinite(temperature_k) or temperature_k <= 0:
        raise ValueError("Temperature must be positive and finite in kelvin.")

    # 1/(exp(x) - 1) = exp(-x)/(1 - exp(-x)). This avoids overflow
    # at short wavelengths. expm1 retains precision when x is small.
    try:
        with np.errstate(over="raise", divide="raise", invalid="raise", under="ignore"):
            x = H * C / (wavelength_m * K_B * temperature_k)
            return (2 * H * C**2 / wavelength_m**5) * np.exp(-x) / (-np.expm1(-x))
    except FloatingPointError as error:
        raise ValueError("Wavelength or temperature outside numerical range.") from error


def spectra(temperatures_k, min_um, max_um, n_points):
    """Sample each spectrum on the same evenly spaced wavelength grid."""
    if not 0 < min_um < max_um < np.inf:
        raise ValueError("Use finite wavelengths with 0 < min_um < max_um.")
    if not isinstance(n_points, int) or n_points < 3:
        raise ValueError("Use an integer n_points of at least three.")
    if np.ndim(temperatures_k) != 1 or len(temperatures_k) == 0:
        raise ValueError("Supply at least one temperature.")

    wavelength_um = np.linspace(min_um, max_um, n_points)
    # Convert W per metre to kW per nanometre, retaining m^-2 sr^-1.
    radiance = np.array([planck_lambda(wavelength_um * 1e-6, t)
                         for t in temperatures_k]) * 1e-12
    if not np.any(radiance):
        raise ValueError("No measurable radiance in this interval. Try longer wavelengths.")
    return wavelength_um, radiance


def sampled_peak(wavelength_um, curve):
    """Only report a peak if there are samples on both sides."""
    i = np.argmax(curve)
    if i == 0 or i == len(curve) - 1:
        return None
    return wavelength_um[i], curve[i]


def plot_group(ax, wavelength, curves, temperatures, unit):
    for temperature, curve in zip(temperatures, curves):
        label, color = example(temperature)
        line, = ax.plot(wavelength, curve, color=color, lw=2.2, label=label)
        peak = sampled_peak(wavelength, curve)
        if peak is not None:
            ax.plot(*peak, "o", ms=8, color=line.get_color(), markeredgecolor="white", zorder=4)
            if len(temperatures) <= 4:
                ax.annotate(f"{peak[0]:.4f}", peak, xytext=(0, 9),
                            textcoords="offset points", ha="center", color=line.get_color())
    ax.set_xlim(wavelength[0], wavelength[-1])
    ax.set_xlabel(f"Wavelength ({unit})")
    ax.set_ylabel(r"Spectral radiance $B_\lambda$ (kW m⁻² sr⁻¹ nm⁻¹)")
    ax.grid(alpha=0.2)


def cold_spectra():
    """Sample the millimetre range on the same grid at 1,000 times the wavelength."""
    return spectra(cold_temperatures_k, 50, 3000, 29501)


def plot_spectra(wavelength_um, radiance, temperatures_k, show_classical, cold=None):
    if cold is None:
        cold = cold_spectra()
    cold_um, cold_radiance = cold
    fig, (stars, background) = plt.subplots(1, 2, figsize=(13, 6),
                                            gridspec_kw={"width_ratios": [1.65, 1]})
    fig.subplots_adjust(left=0.07, right=0.97, bottom=0.26, top=0.80, wspace=0.28)
    fig.suptitle("Planck spectra   ·   blackbody models", fontsize=16, y=0.96)

    stars.set_title("Stellar effective temperatures", pad=12)
    plot_group(stars, wavelength_um, radiance, temperatures_k, "µm")
    # Keep the radiance units. The hottest stellar peak is almost 500
    # times higher than the coolest one, so use log axes for a wide spread.
    heights = radiance.max(axis=1)
    if heights.min() > 0 and heights.max() > 50 * heights.min():
        stars.set_xscale("log")
        stars.set_yscale("log")
        stars.set_ylim(heights.min() / 10, heights.max() * 3)
        if wavelength_um[0] == 0.05 and wavelength_um[-1] == 3:
            ticks = [0.05, 0.1, 0.2, 0.4, 0.7, 1, 2, 3]
            stars.set_xticks(ticks, [str(t) for t in ticks])
    else:
        stars.set_ylim(0, 1.22 * heights.max())

    low, high = VISIBLE_UM
    if wavelength_um[0] < high and wavelength_um[-1] > low:
        stars.axvspan(low, high, color="#e2bb4d", alpha=0.22, zorder=0,
                      label="Visible ≈ 400–700 nm")

    if show_classical:
        hottest = max(temperatures_k)
        classical = 2 * C * K_B * hottest / (wavelength_um * 1e-6)**4 * 1e-12
        stars.plot(wavelength_um, classical, color="#535b69", lw=1.6, ls="--",
                   label=f"Rayleigh–Jeans at {hottest:,g} K")

    # Only the horizontal coordinate changes units. Both panels show Bλ per nm.
    title = "Cosmic microwave background" if 2.725 in cold_temperatures_k else "Millimetre spectra"
    background.set_title(title, pad=12)
    plot_group(background, cold_um / 1000, cold_radiance, cold_temperatures_k, "mm")
    background.set_ylim(0, 1.16 * cold_radiance.max())
    stars.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2, frameon=False)
    background.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), frameon=False)
    return fig


def main():
    wavelength_um, radiance = spectra(temperatures_k, min_um, max_um, n_points)
    cold_um, cold_radiance = cold_spectra()
    print("Sampled peaks of Bλ (kW m⁻² sr⁻¹ nm⁻¹)")
    for temperatures, wavelength, curves, unit in [
        (temperatures_k, wavelength_um, radiance, "µm"),
        (cold_temperatures_k, cold_um / 1000, cold_radiance, "mm"),
    ]:
        for temperature, curve in zip(temperatures, curves):
            label, _ = example(temperature)
            peak = sampled_peak(wavelength, curve)
            if peak is None:
                print(f"{label}  No interior peak. Widen the interval or refine the grid.")
            else:
                print(f"{label}  {peak[0]:.4f} {unit}  {peak[1]:.6g}")

    fig = plot_spectra(wavelength_um, radiance, temperatures_k, show_classical,
                       (cold_um, cold_radiance))
    if save_figure:
        output = Path(__file__).resolve().parent / "output" / "blackbody_spectrum.png"
        output.parent.mkdir(exist_ok=True)
        fig.savefig(output, dpi=150, bbox_inches="tight")
        print(f"Figure saved as: {output}")
    plt.show()


if __name__ == "__main__":
    main()
