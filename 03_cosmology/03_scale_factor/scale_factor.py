"""Scale factor versus time in a flat universe. Today is t = 0 and a = 1."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq


# Same reference densities as the H(a) experiment.
H0 = 70.0                   # km/s/Mpc
Omega_r = 0.00009
Omega_m = 0.30
Omega_lambda = 0.69991
a_min = 0.1
a_max = 2.0
n_points = 501
save_figure = False

MPC_IN_KM = 3.085677581e19
SECONDS_PER_GYR = 1e9 * 365.25 * 86400


def scale_history(H0, Omega_r, Omega_m, Omega_lambda, a_min, a_max, n_points):
    """Return t in Gyr relative to today, a, da/dt in H0 units and the transition."""
    if not np.isfinite(H0) or H0 <= 0:
        raise ValueError("H0 must be positive and finite.")
    densities = (Omega_r, Omega_m, Omega_lambda)
    if not all(np.isfinite(v) and v >= 0 for v in densities):
        raise ValueError("Density parameters must be finite and non-negative.")
    if abs(sum(densities) - 1) > 1e-10:
        raise ValueError("The densities of a flat model must sum to 1 within 1e-10.")
    if not 0 < a_min < a_max < np.inf:
        raise ValueError("Use finite limits with 0 < a_min < a_max.")
    if not isinstance(n_points, int) or n_points < 2:
        raise ValueError("n_points must be an integer of at least two.")

    # For u = ln(a), dt/du = 1/H(a). Integrating from u = 0 sets the
    # same time origin even if the plot covers only the past or future.
    hubble_time_gyr = MPC_IN_KM / H0 / SECONDS_PER_GYR

    def E(a):
        return np.sqrt(Omega_r / a**4 + Omega_m / a**3 + Omega_lambda)

    def time_gyr(a):
        integral, _ = quad(lambda u: 1 / E(np.exp(u)), 0, np.log(a),
                           epsabs=1e-12, epsrel=1e-11)
        return hubble_time_gyr * integral

    # The minimum of da/dt occurs at the change of sign of d²a/dt².
    def acceleration_sign(a):
        return 2 * Omega_lambda * a**4 - Omega_m * a - 2 * Omega_r

    a = np.geomspace(a_min, a_max, n_points)
    if a_min <= 1 <= a_max:
        a = np.union1d(a, [1.0])
    transition = None
    if acceleration_sign(a_min) < 0 < acceleration_sign(a_max):
        transition = brentq(acceleration_sign, a_min, a_max)
        a = np.union1d(a, [transition])

    # The expanding branch is monotonic. Each pair (t, a) gives a point
    # on a(t) directly, without interpolating across the early universe.
    times = np.array([time_gyr(value) for value in a])
    rate = a * E(a)
    if not (np.all(np.isfinite(times)) and np.all(np.isfinite(rate))
            and np.all(np.diff(times) > 0)):
        raise ValueError("The time grid cannot resolve this interval. Narrow the scale range.")
    return times, a, rate, transition


def plot_history(times, a, rate, transition):
    fig, (scale, change) = plt.subplots(1, 2, figsize=(12, 5.6), sharex=True)
    fig.subplots_adjust(left=0.075, right=0.97, bottom=0.22, top=0.81, wspace=0.25)
    fig.suptitle("Expansion through time   ·   a(0) = 1", fontsize=15, y=0.96)
    scale.set(title="Scale factor", ylabel="a(t)")
    change.set(title="Rate of change of the scale factor", ylabel=r"$\dot{a} / H_0$")
    for ax, values, color in [(scale, a, "#105785"), (change, rate, "#00796b")]:
        ax.plot(times, values, lw=2.5, color=color)
        if times[0] <= 0 <= times[-1]:
            ax.axvline(0, ls="--", color="#596574", lw=1.4,
                       label="Today" if ax is scale else None)
        if transition is not None:
            i = np.searchsorted(a, transition)
            ax.plot(times[i], values[i], "o", ms=9, color="#bd4932", markeredgecolor="white",
                    label="Onset of acceleration" if ax is scale else None)
        ax.set_xlabel("Time relative to today (Gyr)")
        ax.grid(alpha=0.25)
    if scale.get_legend_handles_labels()[0]:
        fig.legend(loc="lower center", ncol=2, frameon=False, borderaxespad=1.2)
    return fig


def main():
    times, a, rate, transition = scale_history(
        H0, Omega_r, Omega_m, Omega_lambda, a_min, a_max, n_points
    )
    print("Time relative to today (a = 1, t = 0)")
    print(f"a = {a[0]:g} at t = {times[0]:+.5f} Gyr")
    print(f"a = {a[-1]:g} at t = {times[-1]:+.5f} Gyr")
    if transition is not None:
        i = np.searchsorted(a, transition)
        print(f"Acceleration begins at a = {transition:.6f}, t = {times[i]:+.5f} Gyr")
    else:
        print("No change of acceleration sign inside this interval.")

    fig = plot_history(times, a, rate, transition)
    if save_figure:
        output = Path(__file__).resolve().parent / "output" / "scale_factor.png"
        output.parent.mkdir(exist_ok=True)
        fig.savefig(output, dpi=150, bbox_inches="tight")
        print(f"Figure saved as: {output}")
    plt.show()


if __name__ == "__main__":
    main()
