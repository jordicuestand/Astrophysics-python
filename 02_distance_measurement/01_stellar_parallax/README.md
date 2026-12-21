# Stellar parallax

How far away is a star that appears to shift by 0.2 arcseconds between
opposite ends of Earth's orbit? If these are the two extremes of the
annual motion, the parallax is **half the shift**, or 0.1 arcseconds.
That gives a distance of **10 parsecs**.

See Chapter 2, §2.3.1, printed pages 55–58 (PDF pages 54–57),
especially note 20 and figure 19.

## Run the experiment

Use Python 3, NumPy and Matplotlib. Follow the [setup instructions](../../README.md)
and run this command from the repository root.

```text
python 02_distance_measurement/01_stellar_parallax/stellar_parallax.py
```

The [script](stellar_parallax.py) starts with these settings.

```python
distance_pc = 10.0
beta_deg = 45.0
n_points = 500
```

![Earth at opposite orbital phases and the two corresponding ends of the apparent ellipse](images/02_stellar_parallax.png)

The **left panel** projects Earth's orbit and the star onto one plane.
Its axes point east and along the Sun–star direction. The two Earth
positions are 2 AU apart, at orbital phases 90° and 270°. The star is
drawn much closer than it really is so that the sight lines are visible.
The [original sketch with Spanish labels](images/paralaxi.png) shows
the same baseline and the parallax angle.

The **right panel** shows angular offsets on the sky. Match the green
circle and red square across the panels. When Earth moves east, the
star appears farther west. The two markers are six months apart and lie
at opposite ends of the horizontal axis. For a circle any diameter works.

## Predict the shape

For a distance $d$ in parsecs, the small-angle parallax is $p = 1/d$
in arcseconds. The horizontal and vertical semiaxes are $p$ and
$p|\sin\beta|$, where $\beta$ is ecliptic latitude. The program measures
each semiaxis as half the range of its computed offsets.

| Latitude at 10 pc | Shape on the sky | Horizontal | Vertical |
|---:|---|---:|---:|
| 0° | Segment | 0.100000″ | 0″ |
| 45° | Ellipse | 0.100000″ | 0.070711″ |
| ±90° | Circle | 0.100000″ | 0.100000″ |

Try doubling the distance. Both semiaxes halve. Then change 45° to
−45° and follow the direction of motion over a year. The shape stays
the same and the direction reverses.

Use a positive stellar distance, a latitude from −90° to 90° and an
integer sample count of at least four. Four samples capture the cardinal
phases. Use several hundred for a smooth curve. The program closes the
drawn curve without sampling the start of the next year twice.

The model assumes a fixed star at ecliptic longitude zero and a circular
Earth orbit. It uses the small-angle approximation at stellar distances.
It omits proper motion and measurement errors. To save your own plot,
use the window's save button and choose a new filename.
