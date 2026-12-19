# What the delays would imply

[Morning notes](../MORNING.md) · [Calculation](../src/eclipsetiming/physical.py) · [Numbers](../results/light-time.csv)

If the changing arrival time is principally the changing distance to the
eclipsing pair, **a planet cannot supply the inferred motion**. We can
make that statement without guessing the masses of either eclipsing star.
The weaker link is the assumption that a Keplerian light travel time
accounts for the signal. A separate velocity measurement of the pair’s
centre of mass would be valuable.

## From seconds to distance

TESS measures a sequence of offsets. We fit a period, a reference time and
a single signed multiplier A of the shape from Gaia. The fitted amplitude
is the quantity that sets the distance scale. Gaia sees the centre of light
of the entire unresolved system. Its own orbit would give a different
distance if used directly.

| Quantity | TIC 360951739 | TIC 289095474 |
|---|---:|---:|
| Gaia centre-of-light semimajor axis, AU | 0.390 | 0.777 |
| Signed multiplier A from timings | +2.364 | −1.417 |
| Pair’s inferred semimajor axis, AU | 0.921 | 1.102 |
| Projected semimajor axis x, AU | 0.919 | 1.081 |
| Model delay, half of the full range | 434 s | 537 s |
| Pair’s predicted wide velocity semi-amplitude | 11.83 km/s | 16.88 km/s |
| Outer mass function, solar masses | 0.129 | 0.304 |
| Central 95% of the conditional draws | 0.120–0.139 | 0.253–0.383 |

An AU is about the distance between Earth and the Sun. Divide the
astrometric semimajor axis by the parallax, both in milliarcseconds,
multiply by |A| and then by sin i to get x. For eccentric orbits the
delay semi-amplitude is (x/c) √(1 − e² cos² ω). The timing offsets in
an individual season include the fitted reference time and period and
can exceed that value. The [draws](../results/sampling.csv) propagate
Gaia’s covariance and timing scatter under a particular noise model.
They leave uncertainties about the physical interpretation outside the interval.

For outer period P, pair mass M and companion mass m, Kepler’s law gives

    f = 4π² x³ / (G P²) = m³ sin³ i / (M + m)²

With M positive and sin i at most one, **m must exceed f**. This gives
the lower bounds above. If the outer companion is itself a close pair,
m is its combined mass. See [Borkovits (2022), equations 4–7](https://www.mdpi.com/2075-4434/10/1/9)
for the light-time relation and the dynamical estimates below. The code
uses the nominal solar mass parameter from Astropy and periods in seconds.

## How wide is the remaining uncertainty?

A later [calculation with two fitted velocities](inner.md) asks what
would follow if the two line patterns traced specific stars. Neither
of the two short-orbit tests establishes that assignment.

As an example only, take a total mass of two Suns for the eclipsing pair
and use Gaia’s outer inclination. The implied companion masses are 1.07
and 1.61 Suns. The characteristic times for direct gravitational perturbations
of the pair are about 11 and 7 seconds, or 2.7 and 1.9 seconds in the
coplanar approximation. Those estimates provide a scale. They do not
bound the perturbations, measure the mutual inclination or account for
spots, changing eclipse shapes or clock errors. The characteristic times
are small compared with the inferred delays, and relevant at the precision
of the residuals.

The [examples for one, two and three solar masses](../results/mass-examples.csv)
also give the light fractions required by the observed photocentre. Let
B = m / (M + m) and let β be the fraction of the G light from the outer
companion. Treat the eclipsing pair as a point and assume constant light
fractions. Relative to the system barycentre the pair sits at −B times
the separation vector, and the centre of light at (β − B) times that
vector. Thus |1 − β/B| = 1/|A|. The unknown direction of the node leaves
two branches. With the two-Sun example, β would be 20% or 50% for
TIC 360951739 and 13% or 76% for TIC 289095474. Neither branch follows
from timing alone. See the [Gaia astrometric binary model](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_overview.html).

## Does spectroscopy give the same answer?

A later [fit with two moving profiles](spectra.md) recovers the direction
of the timing variation in both fields. The second result depends on three
particularly broad spectra. The earlier calculations here test how
much can be learned from one velocity per transit.

There is a problem with reading one velocity from several stars. If all
their spectral lines carried exactly the same weights as their G-band
light, the velocity centroid would track the derivative of Gaia’s
centre-of-light orbit, allowing either sign. A velocity tracing the pair
itself should instead carry the factor A. I tried this explanation after
seeing the measurements. It is a diagnostic with a simplifying assumption.

Below are RMS prediction errors in km/s on six contiguous blocks of Gaia
spectral dates. Each fit has a mean and a sine and cosine at the short
period, with the same phase correction throughout. The columns change
the assumed outer velocity coefficient. The two velocity estimators share
the same spectra.

| Star and estimator | Zero | +1 | −1 | Pair’s A | Fitted |
|---|---:|---:|---:|---:|---:|
| 360951739 archive | 7.06 | 5.48 | 9.73 | 6.56 | 5.64 |
| 360951739 calcium cores | 5.02 | 3.71 | 7.85 | 6.19 | 4.27 |
| 289095474 archive | 10.84 | 9.10 | 17.81 | 21.19 | 8.94 |
| 289095474 calcium cores | 13.93 | 9.75 | 21.39 | 24.83 | 10.38 |

The +1 column predicts better than zero or the timing coefficient in
all four rows. A blended velocity is plausible. The agreement is
insufficient to identify which stars make the lines. In particular,
**the single velocities of TIC 289095474 go the wrong way for the pair**.
The more flexible fits and the independent RAVE spectrum have their
own limitations, discussed in the [methods](methods.md#motions-along-the-line-of-sight).
The [full comparison](../results/velocity-test.csv) includes the numbers
of blocks with lower error.
