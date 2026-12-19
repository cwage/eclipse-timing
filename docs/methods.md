# How to audit the timing result

[Morning notes](../MORNING.md) · [Reproduction guide](reproduce.md) · [Analysis log](decisions.md) · [Data sources](sources.md)

## What is being tested?

The question is whether a **specific independently measured orbital shape**
helps predict when an eclipsing pair goes dim. The stars were chosen after
looking at the archive. The results describe four fields. Neither a
population fraction nor a discovery claim follows. A separate comparison
sample is documented in [the survey note](survey.md).

| TIC | Gaia source ID | Sector count | Deep / shallow windows | Reference period, days |
|---:|---:|---:|---:|---:|
| 360951739 | 5789193535043024256 | 8 | 136 / 136 | 1.312591981 |
| 289095474 | 560038622728260864 | 11 | 250 / 251 | 0.857357383 |
| 350100733 | 3883240976408010624 | 3 | 47 / 46 | 1.371458987 |
| 135422623 | 6146711624986284928 | 4 | 61 / 63 | 1.450022539 |

The [reference clocks](../data/reference/targets.csv) are empirical
bookkeeping devices for counting cycles. The [original notebook](../data/reference/README.md)
describes the search using TARS periods and the seven-epoch forecast.
Three sectors are sufficient to solve exactly for three coefficients.
That is why we do not score the wider clock for TIC 350100733. HD 108526
has four sectors but just three separated visits.

## Pixel reduction and times

The [visit list](../data/derived/visits.csv) includes all 27 cutouts
examined. All have 13 × 13 pixels. In HD 108526 sector 37 the target
falls off the active detector. The other 26 give 158,352 retained
aperture measurements from 192,189 total exposures in all cutouts.

- Start from [MAST TESScut](https://mast.stsci.edu/tesscut/) calibrated
  fluxes. Project the target coordinates using each file’s WCS. Keep
  quality zero, finite times and active pixels. Subtract the median
  beyond 4.7 pixels frame by frame. Sum pixel centres within 2.5 pixels.
  Exclude sky at least 80 electrons/s/pixel above its median, nonfinite
  aperture sums and excursions at least 25% from the median.
- Times are BTJD, or BJD on the TDB scale minus 2,457,000. Undo the
  file’s TIMECORR. Interpolate [Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html)
  barycentric ICRF positions of spacecraft −95 every three hours, dot
  with the direction of the target, divide by the speed of light and
  add to the spacecraft time. Use the exposure midpoint. An early
  quick-look number from QLP was superseded following the
  [reported problem in sectors 99–104](https://archive.stsci.edu/hlsp/qlp).
- Use integer cycle numbers n for deep dips and half-integers for shallow
  ones. In ±0.10 cycle, fit a quadratic baseline and a Gaussian of fixed
  width averaged over the empirical median cadence. Fit signed depth
  and centre within ±0.02 cycle. Require seven samples, one within
  0.021 cycle of the nominal centre, and samples at least 0.045 cycle
  to either side. [Code](../src/eclipsetiming/tess.py) and
  [all 990 windows](../data/derived/events.csv). Positive offsets are
  late. Local flux scatter is distinct from a timing uncertainty.
- At the fitted centre, apply the same linear depth coefficients to
  every pixel. Take a median image over the eclipses in each sector.
  Start at the strongest pixel anywhere on the stamp and centroid
  positive values in a 3 × 3 box. All 52 deep and shallow maps peak
  within the aperture. The [centroids](../data/derived/localization.csv)
  lie within 7.1 arcsec of the targets. The [images](../figures/fields.png)
  show single sky-subtracted exposures and fitted maps on separate
  intensity scales. The [field table](../data/derived/field.csv)
  limits how deep the eclipse of a *single* known neighbour could be
  in Gaia G if it vanished. Within 30 arcsec those limits are 0.47%
  and 0.12% for the two main targets. The aperture extends farther.
  TESS has a different passband and a broad pixel response. Unresolved
  stars remain possible.
- A complete extraction reproduces the old [window list](../data/reference/timings.csv)
  and all offsets within 0.00012 s. This measures numerical agreement
  between two reductions using the same recipe. It says nothing about
  astrophysical accuracy.

### The old sector 100 prediction

The first seven [TARS epochs](../data/reference/tars.csv) of TIC 360951739
give a forecast of 681.27 s early for cycle 1886 relative to the original
straight line. The 17 accepted primaries in sector 100 have a median
of 723.82 s early. The difference of about 43 s compares an individual
forecast with a sector summary. Their [event-by-event comparison](../results/forecast-replay.csv)
has median absolute error 47 s. The forecast cycle itself missed the sky
cut. Including its [113 bright-sky samples](../data/reference/s100-bright-sky.csv)
separately puts it 738.90 s early, a 58 s miss. Sector 100 was already
archived when the prediction was made. The recorded order survives
only as a local note. [The separate QLP check](clock.md) measures
the clock error and compares two apertures on the same exposures.

## The two clocks

For reference time T₀ and period P₀ the measured offset is

    y(n) = 86,400 × [observed BTJD − (T₀ + n P₀)]

The simple model is b₀ + b₁ n. The second is b₀ + b₁ n + A Z(n).
Both refit a time and a period in every training set. A is dimensionless.
Z is the depth coordinate of the Gaia photocentre in light seconds.
[Gaia DR4’s Orbital solution](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html)
sets the shape. Use a = angular semimajor axis divided by parallax
in AU, inclination i, eccentricity e and argument of periastron ω.
Convert the nominal eclipse time to TCB days from J2017.5 and solve
Kepler’s equation for eccentric anomaly E using the catalogue period
and time of periastron.

    Z = (a AU / c) sin i [sin ω (cos E − e) + cos ω √(1 − e²) sin E]

The [orbit code](../src/eclipsetiming/orbit.py) also computes the
recession velocity c dZ/dt. Reversing the unknown node on the sky
reverses the line-of-sight sign. The photocentre and the pair’s mass
centre may lie on different sides of the barycentre. A can have either
sign. See the [physical implications](physical.md).

## Which clock predicts better?

Use one median offset and median cycle per sector. Split sectors into
seasons at gaps larger than 85 days. Train on all but one season and
predict its sectors. Repeat for every season. Score the root mean
square (RMS) of the sector errors with equal weight per sector.
This is retrospective. The candidate list, templates and cycle counts
were available from the outset. All sectors in the omitted season are
excluded from the fit of b₀, b₁ and A. Adjacent events share noise.

| Prediction error in seconds | 360951739 | 289095474 |
|---|---:|---:|
| Constant period | 371 | 226 |
| Quadratic ephemeris | 863 | 287 |
| Substitute the other star’s Gaia orbit | 1,166 | 279 |
| Use the correct Gaia orbit | **18** | **21** |
| Fit the sector’s primary shape as a trapezoid | 13 | 13 |
| Predict shallow times from the deep fit, constant period | 383 | 246 |
| Predict shallow times from the deep fit, with Gaia | 29 | 52 |

All 19 [held-out sectors](../results/sectors.csv) and the nine
[earlier-data-only tests](../results/chronological.csv) improve relative
to a constant period. The latter start after three training seasons.
The shallow transfer allows a constant phase offset estimated from
the training seasons alone. Fitting shallow times independently also
gives the same signs. [Main table](../results/timing.csv) and
[alternate extractions](../results/timing-sensitivity.csv).

The orbit shape matters. Moving periastron around the orbit in 720 steps
gives 7 and 9 [shifts](../results/phase-scan.csv) as good as the published
phase or better, including the unshifted one. These points are correlated
and the sample was selected. Their fractions are **not false-alarm
probabilities**.

### Checks on the timing procedure

- [Coverage](../results/coverage.csv) flags one shallow window of
  TIC 289095474 in sector 78 at the centre bound and a primary of HD
  108526 in sector 100 with no sample within one Gaussian width of
  the fitted centre. Neither drives the main
  comparisons. [Sensitivity table](../results/within.csv).
- Allowing every sector its own intercept deliberately throws away the
  differences between seasons. The slopes within the sectors still
  give A = +1.86 and −1.71, with the sign retained when any one sector
  is omitted. The improvement in scatter is much smaller here.
- [Artificial eclipses](../results/injections.csv) at both quadratures
  use the real sampling, symmetric exposure-averaged trapezoids and the
  original Gaussian measurement. All four zero-delay tests return
  |A| below 0.026 and prefer the simple clock. All eight injections
  in the two directions recover the injected sign. The same noise
  recurs across the simulations. These tests cannot expose a clock
  error shared by simulation and fit or a changing eclipsed surface.
- [TESS-SPOC](https://archive.stsci.edu/hlsp/tess-spoc) supplied 22
  full-frame light curves. Use their TIME, zero quality and a 25% cut
  without the custom sky rejection. For TIC 289095474, SAP and PDCSAP
  give grouped errors of about 9–12 s on all 11 sectors. For TIC 360951739
  the six early PDCSAP sectors predict the custom reductions of sectors
  93 and 100 to 46 and 17 s. [Pipeline fits](../results/pipeline.csv)
  and [transfer tests](../results/pipeline-transfer.csv). The reductions
  share photons. Subtracting the [additional 24.31-hour signal](variation.md)
  in TIC 289095474 also leaves the main timing result intact.
- Each of 2,048 [conditional draws](../results/sampling.csv) per forecast
  target samples the Gaia covariance and resamples adjacent pairs of
  deep timing residuals within each sector. The central 95% intervals for
  A are [2.30, 2.43] and [−1.53, −1.34]. The draws condition on the
  selected targets, template, cycle counts and model. Unmodelled systematics
  and future evolution can lie outside these intervals.

## Motion on the sky

We can check the Gaia solution using the individual measurements behind
it. Combine CCD measurements marked used by AGIS and require at least
four per transit. Average the along-scan positions, times and directions.
Apply the recorded barycentric time correction. There are [295 accepted
transits](../data/derived/astrometry.csv) altogether.

Fit two position terms, two proper motions and a parallax projected
onto the scan direction. Then add four coefficients multiplying the
two directions and the two orbital coordinates. The [search](../src/eclipsetiming/astrometry.py)
starts with circular orbits from 60 to 5,000 days, uniformly spaced
in frequency. Start six robust nonlinear fits at different phases,
allowing the period to range from 0.65 to 1.45 times the best initial
period and eccentricity up to 0.92. Every transit has one vote.
No catalogue orbit is passed to the optimizer.

| TIC | Transits | Published period, days | Refit, days | RMS without → with orbit, mas |
|---|---:|---:|---:|---:|
| 360951739 | 80 | 895.09 | 892.51 | 0.928 → 0.043 |
| 289095474 | 78 | 744.44 | 745.06 | 0.777 → 0.037 |
| 350100733 | 71 | 1,665.90 | 1,674.98 | 1.209 → 0.043 |
| 135422623 | 66 | 984.30 | 984.78 | 3.151 → 0.057 |

Removing the first or last year, redoing the search and predicting
the missing scans gives errors below 0.09 milliarcsec in every case.
Reconstructing the missing depth coordinate up to reflection gives
held-out TESS timing errors of 6.9 and 16.5 seconds in the main fields.
These [refits](../results/astrometry.csv) recover the same motion using
the same photons. We kept the **published** elements for the primary
results and all forecasts.

A loss of light can also move the centre of light during an eclipse.
Match by Gaia transit ID, hide scans within two widths of the primary
and compare the residuals there with shifts calculated under each
choice of the orbital node. There are just two such transits per main
field. Their [residuals](../results/photocentre.csv) do not identify the
eclipsing component securely. The predicted shifts assume steady light
fractions outside eclipse and negligible separation within the inner pair.

## Motions along the line of sight

The first checks below fit one velocity, two Gaussian functions or a
flexible spectrum over the entire band. A later [comparison using only
the calcium regions](spectra.md) recovers the timing direction in both
fields. [The width checks](widths.md) show its sensitivity to a few dates.

We matched a valid single-star velocity to an uncontaminated Gaia RVS
spectrum by transit ID. Each has 961 wavelength samples from 846 to
870 nm at 0.025 nm intervals. As an alternate velocity estimator,
resample the absorption near 850.035, 854.444 and 866.452 nm on a
2 km/s grid. Average the calcium profiles, smooth at 55 km/s and find
the minimum within ±250 km/s. This broad estimate can shift with a blend.

A Lomb–Scargle search at 0.1–10 cycles/day on the archive velocities
gives 1.312573, 0.857351, 1.371458 and 1.450117 days in the table’s
order, from 29, 39, 31 and 16 spectra. The [calcium estimates](../results/spectral-velocity.csv)
also recover the short periods. This period search has no TESS prior,
although target selection used Gaia and TESS. See [the velocity figure](../figures/spectra.png)
and [the sign problem](physical.md).

To test a blend, predict whole line profiles in six contiguous blocks
of observation dates. Fit the spectra of the remaining dates each time.
A second component moving on the long orbit reduces the held-out sum
of squared errors of a two-width calcium model by 3.34% in the first
field and 2.16% in the second. Four and six blocks, respectively, prefer
it. A more flexible Fourier description of the spectra does worse with
the extra component in both fields. The small gains depend on the
model. No separate spectrum of a third star is established.
[Models](../results/spectral-models.csv) · [Individual blocks](../results/spectral-folds.csv) · [Sensitivity](../results/spectral-sensitivity.csv).

For **TIC 360951739** the older [RAVE DR6](https://doi.org/10.3847/1538-3881/ab9ab9)
observation 20120527_1259m74_069 gives +51.39 ± 1.63 km/s heliocentric.
The [three optical predictions](../results/rave-predictions.csv)
were +47.35 for a short orbit, +56.77 with a free long drift and +61.58
for full timing motion. They average over the reported start to end,
without individual integration times. The single short orbit comes
closest. Registration and line weighting differ between instruments.
A separate [shape comparison](../results/rave-shapes.csv) allowed
a free wavelength shift, depth and continuum. Across ±225 km/s the
weighted residual sum is 48.4 for one centre and 72.7 for two with
the separation fixed from Gaia. All three lines favour the former.
One older observation cannot identify the components.

## Earlier light from the ground

Use both TESS clocks without updating them from the archival data.
Convert heliocentric dates to barycentric TDB where required, centre
each camera or field, and fit a baseline, two harmonics and two eclipse
depths. Resample 3,000 sets of 14-day blocks. The depth intervals
refit the shapes. For the difference in squared errors, resample the
two fixed sets of residuals. These intervals describe sensitivity to
which dates were observed.

- ASAS-3 and ASAS-SN show the expected deep eclipse in TIC 360951739.
  ASAS-SN also sees it in TIC 289095474. Their [timing comparisons](../results/ground.csv)
  include no improvement within the 95% block ranges. Coverage and
  single-exposure precision limit the test.
- For **HD 108526**, the prespecified SuperWASP corrected aperture
  favours the wider clock by 1.48% in squared error. The raw series
  gives 0.22% with zero inside the interval. A later exploratory
  comparison allows nightly offsets and slopes. The 21-night
  corrected sample favours a shift of +15 minutes relative to the
  linear clock or −0.5 relative to the wider clock. On exactly the
  same exposures the raw curve gives +14.5 and −0.5 minutes. With
  all 23 qualifying raw nights, the answer moves to +11 and −4 minutes.
  Dropping a TESS sector can change the extrapolation sharply.
  [Plot](../figures/wasp.png) · [Settings and years](../results/wasp-sensitivity.csv)
  · [Omitted sectors](../results/influence.csv).
- For **TIC 350100733**, see the [1989 velocity comparison](fleming.md).
  Three TESS medians do not determine the predictive value of an
  extra coefficient.

## New observations

The [forecast file](../results/predictions-2027.csv) contains every
predicted deep minimum in 2027 for the two main stars and the exploratory
HD 108526 test. The time columns use BTJD. UTC is an approximate planning
aid. Only a subset falls in [planned TESS fields](../results/pointings.csv).
The uncertainties use the same conditional draws explained above.

[Scoring](../src/eclipsetiming/score.py) verifies the frozen file,
uses the original measurement recipe, and joins by target and cycle.
It reports individual signed errors, the median absolute error and
the absolute value of the median signed error. The last is the
prespecified comparison, conditional on at least five accepted deep
eclipses that sector. The [decision log](decisions.md) records the
order and local file digests. It supplies no independently certified
time stamp. See [the run instructions](reproduce.md).
