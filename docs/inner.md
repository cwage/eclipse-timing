# Can the short orbit be seen separately?

[Morning notes](../MORNING.md) · [Spectroscopy](spectra.md) · [Light travel in the wide orbit](physical.md) · [Test order](decisions.md#short-period-motion-on-the-sky)

The changes of several minutes in the eclipse times repeat across
reductions. Two smaller effects might help identify which stars
supply the absorption lines. **Neither check gives a secure detection.**
Gaia’s positions have little sensitivity to the expected short motion.
The time of the shallow dip relative to the two deep ones depends on
the extraction and on the assumed eclipse shape.

## A deliberately restrictive hypothesis

Suppose the fast profile follows the star covered at the deeper eclipse,
and the slow profile belongs to the outer companion. Assume constant
relative light outside eclipse, an edge-on circular inner orbit,
and a two-body approximation for the wide orbit. The table gives
the results of those assumptions. It is **not a measurement of three
stellar masses**. Relaxing the assignment of the lines can invalidate
the entire calculation.

| Conditional quantity | TIC 360951739 | TIC 289095474 |
|---|---:|---:|
| Relative semimajor axis of the wide orbit, AU | 2.715 | 2.469 |
| Total mass in Suns | 3.33 | 3.62 |
| Fast star, other inner star, outer object in Suns | 1.62, 0.45, 1.26 | 1.20, 0.68, 1.75 |
| Outer object’s fraction of Gaia G light, two possible nodes | 24% or 52% | 80% or 17% |
| Fitted fast speed K₁, km/s | 53.8 | 99.7 |
| Implied opposite short speed K₂, km/s | 194.0 | 176.6 |
| Reference short motion of the centre of light, µas | 24 or 15 | 3 or 13 |
| Extra time to the shallow eclipse, seconds | 16.9 | 6.0 |

One microarcsecond (µas) is one millionth of an arcsecond.
A and B are the signed wide-velocity coefficients from the [spectral
fit](spectra.md#what-came-from-each-telescope). Let a₀ be the apparent
semimajor axis of the centre of light in AU. Both coefficients refer
to that same orbit. If the profiles trace two bodies on opposite sides
of the barycentre, A and B must have opposite signs.

    relative wide semimajor axis = |A − B| a₀
    outer mass fraction = A / (A − B)
    outer light fraction β = (A − s) / (A − B), with s = +1 or −1

The last expression follows by setting (1 − β) A + β B equal to
the signed motion of the centre of light. The two signs represent
the unknown ascending node. A light fraction outside [0, 1] rules
out that choice. The mass follows from the relative orbit and Kepler’s
law. See the Gaia descriptions of [photocentre motion](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_overview.html)
and [masses from measured orbits](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_masses/ssec_cu4nss_masses_intro.html).

The fast star’s inner orbital radius is a₁ = P K₁ / (2π).
Divide it by the relative inner orbital size from Kepler’s law
to get the other inner star’s mass fraction. Multiply a₁ in AU by
the parallax and by (1 − β) to get a reference angular motion assuming
the other inner star is faint. If it contributes appreciable light,
the motion can change in both size and direction.

Omitting one of the six spectral date blocks at a time gives total
masses from 3.04 to 3.94 and from 2.62 to 5.97 Suns. These intervals
only show sensitivity to omitted data. Removing the three broad
outliers from the valid-width sample of TIC 289095474 gives **A = +0.69
and B = +0.72**. This cannot describe opposite sides of the same
orbital motion. It also predicts the eclipse times poorly.
[All assumptions and omissions](../results/inner-scale.csv) · [Calculation](../src/eclipsetiming/inner_scale.py)

## Short motion on the sky

An edge-on circular pair projects to a line on the sky. At conjunction,
the projected separation is zero. Use the TESS clock with the fitted
wide delay to compute short phase φ in cycles. Fit two coefficients
of sin(2πφ), one east and one north, projected onto Gaia’s scan
directions. Exclude scans within two reference widths of either
conjunction to reduce the effect of the changing light fractions.

Start with position, proper motion, parallax and four linear orbital
coefficients. Fix the catalogue wide period, eccentricity and
periastron date. Divide the scan times into six equal time intervals.
Omit each interval in turn, refit all linear coefficients, and predict
its scans. Compare squared errors for this baseline with those after
adding short motion. The catalogue solution underlying both models
uses some of the same data.

| Check outside eclipse | TIC 360951739 | TIC 289095474 |
|---|---:|---:|
| Scans used | 72 | 67 |
| Held-out position RMS, µas | 51.8 → 50.4 | 49.3 → 50.4 |
| Reduction in total squared error | 5.2% | −4.4% |
| Blocks improved | 4/6 | 3/6 |
| Fit the cosine instead | −8.0% | −2.0% |
| Refit wide elements as well | 5.0% | −1.6% |
| Nearby frequencies at least as good | 13/400 | 174/400 |

The comparison shifts the short frequency by ±2 through ±201 cycles
over the entire retained span, keeping the phase at its midpoint.
The sampling and reference mask stay fixed. Frequency trials are
correlated. Tightening the mask to three widths in the first field
gives 9.1% for the sine and 8.1% for the cosine. With the wide orbit
also refitted the gain becomes 32%. The result is sensitive to
which scans constrain the long orbit.

For a second comparison take the residuals of the wide fit alone,
divide by the square root of one minus the linear leverage and give
each group of scans a random common sign. A gap of more than a day
starts a new group. Repeat 4,096 times. The fraction of trials at
least as good as the observed gain is 9.7% and 44.5%, respectively.
These residuals can include unmodelled signals and correlated noise.

Inject a short motion at a random sky angle in the same trials.
Use the 95th percentile of the zero-injection gains as a reference
threshold. At the two reference sizes in the first field, 17% and
10% of trials exceed it. In the second, 6% and 15% do. For 80 µas
the fractions are 96% and over 99%. Failure to recover the smaller
motions is unsurprising. Neither the observed amplitudes nor these
simulations measure an inclination or a probability of discovery.

[Scan predictions](../results/inner-scans.csv) · [Models](../results/inner-motion.csv)
· [Refits](../results/inner-refits.csv) · [Frequencies](../results/inner-frequencies.csv)
· [Simulations](../results/inner-injections.csv) · [Code](../src/eclipsetiming/inner_motion.py)

## Does the shallow eclipse come halfway between two deep ones?

For unequal masses light from opposite parts of the close orbit
has different distances to travel. A small inner eccentricity can
shift the time too. For a short period P in seconds and velocities
in the same units as the speed of light c, [Orosz et al. (2012),
equations 3–4](https://doi.org/10.1088/0004-637X/761/2/157) give

    circular light travel contribution = P (K₂ − K₁) / (π c)
    first-order eccentricity contribution = 2 P e cos ω / π

Subtract the midpoint of immediately adjacent deep times from the
shallow time. All three eclipses must be in one visit with no fit
against its time limit. The difference cancels an error in period
or epoch. The contribution from curvature of the fitted long delay
is below 0.007 seconds in every accepted triplet. There are 116 and
217 complete triplets, respectively. Take a median within each visit
and then a median across visits.

| Shallow offset in seconds, positive means late | TIC 360951739 | TIC 289095474 |
|---|---:|---:|
| Simple circular prediction | +16.9 | +6.0 |
| Original TESS aperture | −22.9 | 0.0 |
| Reverse triplets with deep in the middle, same sign convention | −6.4 | −3.4 |
| TESS-SPOC SAP, corrected QLP where needed | +6.7 | +17.1 |
| TESS-SPOC PDCSAP, corrected QLP where needed | +23.2 | +13.9 |
| Pooled trapezoid with quadratic baseline | −22.3 | −20.2 |
| Noiseless synthetic data, zero delay inserted | +0.1 | −0.2 |
| Noiseless synthetic data, circular prediction inserted | +17.0 | +5.8 |

The pooled fit subtracts the wide timing model and fits one symmetric
trapezoid for each type of dip in each sector. Replacing the quadratic
baseline with a cubic gives −16.5 and +18.0 seconds. Removing the
[24-hour signal](variation.md) before timing the second star gives
−0.5 or +0.6 seconds with the original aperture.

The synthetic check puts the fitted quadratic-case trapezoids on
the actual sample times and refits each event with the original
Gaussian. The aggregate recovery is accurate to within 0.3 s. Some
individual sectors miss by tens of seconds even without noise.
In the observations, alternate extractions can change the answer by
more than the predicted effect. We cannot assign a unique inner
light travel time, mass ratio or eccentricity from these offsets.

[Triplets](../results/inner-lag-triplets.csv) · [Sectors](../results/inner-lag-sectors.csv)
· [Pooled fits](../results/inner-lag-pooled.csv) · [Sensitivity](../results/inner-lag.csv)
· [Model examples](../results/inner-lag-examples.csv) · [Code](../src/eclipsetiming/inner_delay.py)
