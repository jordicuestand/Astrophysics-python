Stellar parallax (Chapter 2, section 2.3.1)

This script shows how a nearby star appears to move against the background
as Earth orbits the Sun. It requires Python 3, NumPy and Matplotlib.

From the Astrophysics-python repository root, run

    python 02_distance_measurement/01_stellar_parallax/stellar_parallax.py

The default settings in stellar_parallax.py are

    distance_pc = 10.0    # Distance in parsecs
    beta_deg = 45.0       # Ecliptic latitude in degrees
    n_points = 500        # Samples along Earth's orbit

At 10 parsecs, the theoretical parallax is 0.1 arcseconds. The program
prints the result and displays the apparent path of the star.

See images/02_stellar_parallax.png in this folder for an example.
