# Detecting a planet through its star’s radial velocity

A planet and a star both orbit their common centre of mass. Even if the
planet is too faint to see, a periodic shift in the star's spectral lines
can reveal its motion. How would the signal change if we could view the
same orbit from a different angle?

This experiment applies the Doppler effect from §2.4.1 (printed page 71,
PDF page 70) to the barycentre in §3.2 and figure 31 (printed pages 88–90,
PDF pages 86–88). It extends the [two-body experiment](../01_two_body_problem/README.md)
by allowing the heavier body to move.

## Run the experiment

Use Python 3, NumPy and Matplotlib. Follow the [setup instructions](../../README.md)
and run this command from the repository root.

```text
python 03_newtonian_mechanics/02_radial_velocity/radial_velocity.py
```

Inside the experiment folder, run `python radial_velocity.py`.
The [script](radial_velocity.py) starts with these settings.

```python
star_mass_solar = 1.0
planet_mass_jupiter = 1.0
period_days = 365.25
inclination_deg = 60.0
n_points = 801
save_figure = False
```

This is a hypothetical Jupiter-mass planet in a one-year circular orbit
around a solar-mass star. The bodies are about 149.64 million km apart.
The **star** moves on a circle of radius 142,713 km at 28.4144 m/s.

![Projected stellar orbit and the corresponding radial velocity over two periods](images/radial_velocity_example.png)

The left panel shows the star’s centre projected onto the sky. Each
coordinate unit represents 1,000 km. The cross marks the barycentre.
The planet would lie far outside this view.

On the right, one time unit is one orbital period. At time zero the star
is receding fastest (red point). Half a period later it is approaching
fastest (green point). At the quarter periods its motion is transverse
and the radial velocity crosses zero. The dashed curve shows how the
same system would look edge-on.

## From the orbit to the signal

Let $P$ be the period in seconds, $M_*$ the stellar mass and $M_p$ the
planet mass. Kepler's third law gives the separation $a$. The balance
of masses about the barycentre gives the stellar orbital radius $a_*$.

$$
a^3=\frac{G(M_*+M_p)P^2}{4\pi^2},
\qquad a_* = a\frac{M_p}{M_*+M_p}.
$$

The calculation uses the [IAU nominal solar and Jovian mass parameters](https://arxiv.org/pdf/1510.07674#page=3)
directly. The inclination $i$ is the angle between the orbit's normal
and the line of sight. With positive velocity directed away from us,

$$
v_r(t)=K\cos(2\pi t/P),
\qquad K=\frac{2\pi a_*}{P}\sin i.
$$

The **semi-amplitude** $K$ measures the largest departure from the mean.
The full change from minimum to maximum is $2K$, or **49.2152 m/s**
in the initial example. See also the [NASA Exoplanet Archive calculation](https://exoplanetarchive.ipac.caltech.edu/docs/poet_calculations.html).

## Try three viewing angles

Keep the masses and period fixed. Change only `inclination_deg`.

| Inclination | Apparent orbit | Semi-amplitude K |
|---:|---|---:|
| 0° | Circle, face-on | 0 m/s |
| 30° | Ellipse | 14.2072 m/s |
| 60° | Ellipse | 24.6076 m/s |
| 90° | Segment, edge-on | 28.4144 m/s |

1. At 0°, why does the orbit appear circular while the radial velocity
   vanishes? At 90°, the solid signal coincides with the edge-on reference.
2. Keep the system edge-on and divide the period by eight. The separation
   falls to a quarter of the original value and the speed doubles.
3. Return to the initial period and compare a lighter planet with a
   smaller inclination. When the planet is much lighter than its star,
   the amplitude is approximately proportional to $M_p\sin i$. Radial
   velocities alone leave a mass–inclination ambiguity.

Use positive finite masses and period, an inclination from 0° to 90° and
at least nine samples. The code includes quarter periods in the sampling.
The system has one planet, a circular orbit and zero systemic velocity.
The simulation omits stellar activity, measurement noise and other companions.

Set `save_figure = True` to save `output/radial_velocity.png` in this
experiment's folder. Each save replaces that copy. The example in
`images/` stays unchanged.
