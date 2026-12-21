"""Annual parallax of a fixed star seen from a circular Earth orbit."""

import matplotlib.pyplot as plt
import numpy as np


distance_pc = 10.0        # Distance to the star in parsecs
beta_deg = 45.0           # Ecliptic latitude in degrees
n_points = 500            # Samples per year, including the four quarter phases

RAD_TO_ARCSEC = 180 * 3600 / np.pi


def parallax(distance_pc, beta_deg, n_points):
    """Return orbital phases and sky offsets in arcseconds."""
    if not np.isfinite(distance_pc) or distance_pc <= 0:
        raise ValueError("Distance in parsecs must be positive and finite.")
    if not np.isfinite(beta_deg) or not -90 <= beta_deg <= 90:
        raise ValueError("Ecliptic latitude must be between -90 and 90 degrees.")
    if not isinstance(n_points, int) or n_points < 4:
        raise ValueError("Use at least four samples and an integer n_points.")

    # Sample each quarter separately so even an odd count includes the
    # four cardinal positions. Do not count the start of the next year.
    quarters = np.array_split(np.arange(n_points), 4)
    phase = np.concatenate([
        np.linspace(i, i + 1, len(q), endpoint=False)
        for i, q in enumerate(quarters)
    ]) * (np.pi / 2)
    beta = np.radians(beta_deg)

    # In AU the Sun-star distance is d(pc) times the arcseconds per radian.
    # Choose stellar longitude zero. Project the Earth-star vector onto
    # the east, north and radial directions at the Sun's view of the star.
    east = -np.sin(phase)
    north = np.cos(phase) * np.sin(beta)
    radial = distance_pc * RAD_TO_ARCSEC - np.cos(phase) * np.cos(beta)
    length = np.hypot(np.hypot(east, north), radial)
    if np.any(length == 0) or not np.all(np.isfinite(length)):
        raise ValueError("Choose a stellar distance with a finite line of sight.")

    # For small angles the transverse direction cosines are angles in radians.
    xi = east / length * RAD_TO_ARCSEC
    eta = north / length * RAD_TO_ARCSEC
    return phase, xi, eta


def plot_parallax(phase, xi, eta, distance_pc, beta_deg):
    fig, (geometry, sky) = plt.subplots(1, 2, figsize=(11, 5.6))
    fig.subplots_adjust(bottom=0.21, top=0.81, wspace=0.32, left=0.08, right=0.97)
    fig.suptitle(f"Annual parallax   ·   {distance_pc:g} pc   ·   β = {beta_deg:g}°",
                 fontsize=15, y=0.96)

    # Project onto a single plane spanned by the east and radial directions.
    # The diagram compresses the star distance, keeping the baseline at 2 AU.
    t = np.append(phase, 2 * np.pi)
    geometry.plot(np.sin(t), np.cos(t) * np.cos(np.radians(beta_deg)),
                  color="#64879c", label="Earth’s orbit")
    geometry.plot(0, 0, "o", color="#e5a115", ms=10, label="Sun")
    geometry.plot(0, 3, "*", color="#233955", ms=16, label="Star")
    geometry.set(xlim=(-2.3, 2.3), ylim=(-1.25, 3.35),
                 title="Projected orbit  ·  star distance compressed",
                 xlabel="East (AU)", ylabel="Towards the star (schematic)")
    geometry.set_yticks([])

    # Close the curve for display only.
    sky.plot(np.append(xi, xi[0]), np.append(eta, eta[0]), color="#105785", lw=2)
    limit = 1.22 * max(abs(xi))
    sky.set(xlim=(-limit, limit), ylim=(-limit, limit), title="Apparent position",
            xlabel="East offset (arcsec)", ylabel="North offset (arcsec)")
    for angle, color, marker in [(90, "#00796b", "o"), (270, "#af3754", "s")]:
        i = np.argmin(abs(phase - np.radians(angle)))
        x = np.sin(phase[i])
        geometry.plot([x, 0], [0, 3], "--", color=color, lw=1.3)
        geometry.plot(x, 0, marker, color=color, ms=8, label=f"Earth at {angle}°")
        sky.plot(xi[i], eta[i], marker, color=color, ms=8)
    for ax in (geometry, sky):
        ax.set_aspect("equal", adjustable="box")
        ax.grid(alpha=0.22)
    fig.legend(loc="lower center", ncol=5, frameon=False)
    return fig


def main():
    phase, xi, eta = parallax(distance_pc, beta_deg, n_points)
    print("Distance to the star (pc):", distance_pc)
    print("Ecliptic latitude beta (deg):", beta_deg)
    print("Theoretical parallax (arcsec):", 1.0 / distance_pc)
    print("Horizontal semi-axis (arcsec):", np.ptp(xi) / 2)
    print("Vertical semi-axis (arcsec):", np.ptp(eta) / 2)
    plot_parallax(phase, xi, eta, distance_pc, beta_deg)
    plt.show()


if __name__ == "__main__":
    main()
