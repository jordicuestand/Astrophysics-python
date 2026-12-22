# Two-body problem (Newtonian gravity)

How fast must a spacecraft travel to stay in orbit? Start with a spacecraft
moving parallel to Earth's surface. Change its speed and see whether it
hits Earth, remains in orbit or escapes.

This experiment accompanies Chapter 3, *Gravedad Newtoniana y Órbitas*, of
*Astrofísica – La física del origen, evolución y destino del Universo*.
See §§3.2 and 3.4 and the energy and escape example on printed pages
85–91 and 96–105 (PDF pages 83–89 and 94–103). The 400 km example
uses the altitude of the satellite on printed page 99.

## Run the experiment

Use Python 3 with NumPy, SciPy and Matplotlib. If needed, install the packages
in your Python environment with

```text
python -m pip install numpy scipy matplotlib
```

From the repository root (`Astrophysics-python/`), run

```text
python 03_newtonian_mechanics/01_two_body_problem/two_body_problem.py
```

If you are already in `03_newtonian_mechanics/01_two_body_problem/`, run

```text
python two_body_problem.py
```

The program prints the initial conditions, orbital properties and minimum
and maximum distances from Earth's centre during the calculation. It opens
a plot with distances in kilometres. Use the plot window's save button to
keep a copy.

## First run

These are the **default values** near the top of `two_body_problem.py`.

```python
orbit_type = "custom"
h = 100e3
custom_speed_factor = 0.9
```

The altitude `h` is in metres and must be positive. The spacecraft starts at
100 km with 90% of the circular speed at that altitude. Its path curves
towards Earth and reaches the surface after about **333.54 s**. The orange
dot marks the start and the red cross marks the impact. The distance from
Earth's centre at that instant is 6,371 km.

![Custom trajectory from 100 km to the surface](images/01_Custom_Earth_rocket.png)

The program also prints `bound`. A bound trajectory can still intersect
Earth. The surface cuts this ellipse short before the spacecraft can
complete a revolution.

## Reproduce the other three figures

Change `orbit_type` and set `h = 400e3` for each example below. Run the
script again after each change. Only `"custom"` uses `custom_speed_factor`.

| `orbit_type` | Initial speed | Eccentricity | What to look for |
| --- | --- | ---: | --- |
| `"circular"` | Circular speed | 0 | Constant radius of 6,771 km |
| `"elliptical"` | 1.2 × circular speed | 0.44 | Earth at one focus of the ellipse |
| `"escape"` | 1.05 × escape speed | 1.205 | An open, hyperbolic path |

### Circular orbit

At 400 km the circular speed is **7.673 km/s** and the escape speed is
**10.851 km/s**. Compare these with the rounded values of 7.67 and
10.9 km/s in the book. The spacecraft follows the same circle three times.

![Circular orbit at 400 km](images/01_Circular_Earth_rocket.png)

### Elliptical orbit

The initial speed is higher than the circular speed. The starting point
is now the closest point to Earth. The spacecraft slows down as it moves
outward and speeds up as it returns.

![Elliptical orbit starting at 400 km](images/01_Elliptic_Earth_rocket.png)

### Escape trajectory

The spacecraft starts 5% above the escape speed. The plotted curve ends
when the integration interval ends. The spacecraft continues moving away.

![Escape trajectory starting at 400 km](images/01_Escape_Earth_rocket.png)

## Physics behind the calculation

Earth is a fixed sphere of radius 6,371 km. The spacecraft has negligible
mass compared with Earth. The motion is planar and gravity is the only
force. We ignore atmospheric drag, thrust and the attraction of other bodies.
Even a circular orbit just one metre above the surface is possible in this
ideal model.

Let μ = GM = 3.986004418 × 10¹⁴ m³/s² and let r be the distance from
Earth's centre. The starting radius is Earth's radius plus `h`. The two
reference speeds at that radius are

- circular speed, v_c = √(μ/r)
- escape speed, v_esc = √(2μ/r)

The state vector is `[x, y, vx, vy]` in metres and metres per second.
Newton's law gives the following rates of change.

```text
dx/dt  = vx             dy/dt  = vy
dvx/dt = −μx/r³         dvy/dt = −μy/r³
```

### Two quantities that stay constant

**Specific mechanical energy** is the sum of kinetic and potential energy
per unit mass, ε = v²/2 − μ/r, in J/kg. As the spacecraft climbs, kinetic
energy decreases and potential energy increases by the same amount.
The sign of ε tells us whether escape is possible.

| Specific energy | Path under gravity alone |
| --- | --- |
| ε < 0 | Bound ellipse, including a circle |
| ε = 0 | Parabola at the escape threshold |
| ε > 0 | Hyperbola |

**Specific angular momentum** in this plane is x·vy − y·vx, in m²/s.
Gravity points towards Earth's centre, so it exerts no torque about that
centre. Angular momentum stays constant. This is why the line from Earth
to the spacecraft sweeps out equal areas in equal times.

To check both quantities, compare the initial and final values using the
arrays inside `run_orbit`. Insert the following lines just after the calculation
of `v_m` to see the range of each quantity over the trajectory, including
the point of impact if there is one.

```python
energy = 0.5 * v_m**2 - mu / r_m
angular_momentum = x_m * vy_m - y_m * vx_m
print(energy.min(), energy.max())
print(angular_momentum.min(), angular_momentum.max())
```

Small differences arise from numerical integration. Try the elliptical
example, where speed and distance both change considerably.

### How the program follows the trajectory

Because the initial velocity is tangential, the eccentricity simplifies
to `abs((speed / v_circular)**2 - 1)`. This gives zero directly in the
circular case.

SciPy's `solve_ivp` chooses its own time steps. The 3,000 requested output
times control the sampling of the curve. The usual interval is three
circular periods at the initial radius, or 1.5 for the escape example.

For a slower-than-circular start the spacecraft begins at the farthest
point of its ellipse. If the closest point would lie inside Earth, the
program searches for contact only up to that point, half an orbital period
later. This helps detect shallow crossings. The solver stops at the first
inward crossing of the surface. The program includes that point even if it
falls between two output times. An exactly tangent path may touch the
surface without crossing it.

## Try changing one parameter at a time

1. Set `orbit_type = "custom"` and `h = 400e3`. Try speed factors of
   0.7, 1.0, 1.3 and 1.6. Predict the sign of the energy before each run.
2. Keep the factor at 1.0 and try `h = 100e3`, `1000e3` and `10000e3`.
   How does the circular speed change? Compare the minimum and maximum
   distances in each run.
3. Return to the defaults. Why does the spacecraft hit Earth even though
   its specific energy is negative?

## Follow the motion of the heavier body

The [stellar radial velocity experiment](../02_radial_velocity/README.md)
keeps both masses in the calculation. A planet makes its host star move
about their common centre of mass. How much of that motion can we detect
along the line of sight?
