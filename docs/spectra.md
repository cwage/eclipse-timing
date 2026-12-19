# Using spectra to predict eclipse times

[Morning notes](../MORNING.md) · [Width checks](widths.md) · [The clocks from single velocities](intervals.md) · [Order of the tests](decisions.md#can-gaias-spectra-set-the-delay-without-using-a-tess-period)

The [early-seasons comparison](early.md) fixes its clocks before
evaluating the later visits. This note uses a different test, setting
aside each season in turn.

**The short orbit and the size and sign of the changing delay can be
estimated with Gaia data alone.** Letting two spectra move separately
predicts the early and late swings in both fields. In TIC 289095474 the
result depends on three unusually broad measurements. In TIC 360951739
an older RAVE spectrum favours a single profile. Both caveats matter.

![Spectral width measurements and TESS timing predictions for the two main pairs](../figures/transfer.png)

Each dot on the right is one visit by TESS. A dot below zero means the
eclipse arrived early for a clock with a constant period. Fitting one
moving spectrum to TIC 289095474 puts the crosses on the wrong side of
zero. Letting two profiles move separately puts the circles close to
the measurements.

## What came from each telescope?

1. **Gaia astrometry** supplies a path of the centre of light. Let z(t)
   be its displacement along the line of sight in light seconds and
   v(t) its velocity in km/s, positive away from the observer. The
   node convention in the catalogue fixes the reference signs.
2. **Gaia spectroscopy** supplies the data for a model of the absorption
   lines. Search Gaia’s single velocities between 0.1 and 10 cycles/day.
   Start at the strongest peak. Fit its local frequency, phase and
   the spectral shapes to the actual samples around the three calcium
   lines. Write u as a unit sine wave evaluated at a time shifted by
   −A z(t). The fast profile moves at K u + A v. In the two-profile
   model, another moves at B v. The fast profile’s expected delay
   from the longer orbit is A z(t) seconds. A and B have free signs.
3. **TESS** supplies the dates of eclipses. With A fixed, set aside
   one observing season. Subtract the predicted delay from the other
   sector medians, fit a period and an epoch, then predict the held-out
   times including the delay. A single season can contain multiple
   sectors. We repeat with each season omitted. Some training seasons
   come later than the test season. The original event windows and
   cycle counts are kept.

The coefficients below use **all valid velocities with matching spectra**
that passed the original contamination check. Results are RMS errors
in seconds over sector medians. The comparison with a constant period
uses the same observations and the same omissions.

| Data setting the delay | TIC 360951739 deep / shallow | TIC 289095474 deep / shallow |
|---|---:|---:|
| Constant period | 371 / 383 | 226 / 254 |
| Gaia archive velocity, one number per transit | 131 / 146 | 330 / 358 |
| Fit one moving spectral profile | 171 / 186 | 377 / 404 |
| Fit one fast and one slow profile | **44 / 41** | **25 / 49** |
| Fit A to TESS training seasons | 18 / 36 | 21 / 58 |

All eight deep and eight shallow visits improve over a constant period
for the first star with the two-profile model. For the second, all
eleven deep and nine of eleven shallow visits improve. The difference
between the archive and one-profile rows reflects different methods
of estimating a speed from blended light.

| Fit | TIC 360951739 | TIC 289095474 |
|---|---:|---:|
| Gaia spectra | 29 | 39 |
| Fast period from two profiles, days | 1.3125784 | 0.8573635 |
| K, km/s | 53.8 | 99.7 |
| A from one profile | +1.28 | +0.96 |
| A from two profiles | +2.64 | −1.54 |
| B from two profiles | −4.33 | +1.64 |
| A from all deep TESS times | +2.36 | −1.42 |
| A from two profiles omitting date blocks | +2.47 to +2.86 | −2.01 to −1.21 |
| Corresponding range of deep TESS RMS, s | 21–79 | 19–95 |

The spectroscopy calculation reads Gaia orbital elements, spectra,
velocities and validity flags. It takes no TESS flux, period, phase
or fitted delay as numerical input. The target selection and choice
of model were informed by both telescopes. The [saved coefficients](../results/gaia-profiles.csv)
and [speeds](../results/gaia-profile-visits.csv) were hashed before
running this transfer. See [all comparisons](../results/profile-timing.csv),
[sector residuals](../results/profile-sectors.csv), [influence](../results/profile-influence.csv)
and [the earlier single-velocity test](intervals.md).

### How close does Gaia get without any TESS calibration?

An absolute prediction has to count many hundreds of cycles from
the dates of the spectra. Take the decreasing velocity zero crossing
of the fast sine as the deep eclipse and the increasing crossing as
the shallow one. Use the fitted spectroscopic period, phase and
variable light travel time throughout. Compare the closest crossing
of the designated type with each actual eclipse. The difference in
the cycle labels stays constant. No phase alignment is fitted.

Deep eclipses arrive from 14 to 35 minutes later than predicted in
TIC 360951739, and from 15 minutes early to 3 minutes late in
TIC 289095474, by sector. The resulting RMS errors are **24.8 and
9.6 minutes**. The one-profile absolute clock actually does better,
at about 9.9 and 6.1 minutes. Errors in the short period and phase
matter a great deal here. The seconds in the table above describe
the changing part after TESS sets a new period and epoch.
[All zero crossings](../results/profile-crossings.csv)

## The three visits that matter most

![What changes when the broadest observations are omitted](../figures/three-visits.png)

Gaia marks 30 of the 39 broadening measurements valid for TIC 289095474.
Three are [statistical outliers in width](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html),
code 2. The archive flags the *values* as extreme in this star’s time
series. The archive accepts the individual measurements. The other
nine have invalid broadening because of deblending or reblending.

| Spectrum date, TDB | Gaia broadening, km/s | Detectors combined | Speed-gap rank, block omitted | Rank with all three omitted |
|---|---:|---:|---:|---:|
| 25 Sep 2015 | 157 ± 19 | 2 | 1 | 6 |
| 1 Jul 2016 | 159 ± 14 | 3 | 3 | 3 |
| 24 Oct 2019 | 196 ± 14 | 3 | 2 | 1 |

Rank 1 means the largest predicted absolute difference of component
velocities. Each of the first three predictions still has the other
two unusual visits in its training set. Omitting all three together
makes the fitted A **+0.69**, changing its sign, and raises the deep
timing error from 20 s on the 30 valid-width spectra to **335 s**.
With the broadest two removed the error is **101 s**. For TIC 360951739
removing the top two gives 46 s. The archive designates no broadening
outlier in that first field.

This is an important ambiguity. Removing the broadest lines can remove
the signal of two sets of lines pulling apart. We checked the dates
against a separate calculation using TESS times and Gaia astrometry.
Treat the short orbit as circular and edge-on. Use a total inner mass
of 1, 2 or 3 Suns and an inner mass ratio from 0.1 to 1 in steps of 0.1.
Compute the speed of the member covered at primary eclipse from Kepler’s
law. Combine it with the relative speed of the wider orbit using
[the timing mass function](physical.md). Each of the 30 examples places
the three dates in the top five. Eighteen put them in the top three.
The opposite wide direction puts none of them in the top three.
The short motion by itself puts two there. The left plot uses two
Suns and a ratio of 0.5. These are sensitivity checks devised after
seeing the ranks. They provide no discovery probability or mass estimate.

[Flag table](../data/derived/width-quality.csv) · [Dates and ranks](../results/broad-ranks.csv)
· [Geometry](../results/broad-geometry.csv) · [Dropping two](../results/trimmed-profiles.csv)
· [Dropping three](../results/broad-fits.csv) · [Resulting timings](../results/broad-timing.csv)

## What can settle it?

The late 2027 visit has a large predicted difference. The separate
[forecast file](../results/predictions-profiles.csv) and [scoring rules](decisions.md#supplementary-predictions-stored-locally)
keep the original TESS predictions unchanged. All times below are
median differences in seconds relative to the same constant clock.
Negative is early.

| Target | Sector | One profile | Fast plus slow | Delay fitted to TESS |
|---|---:|---:|---:|---:|
| TIC 360951739 | 114 | −132 | −274 | −245 |
| HD 108526 | 114 | −6 | −10 | −10 |
| TIC 289095474 | 124 | −320 | +513 | +474 |

The first and second spectral predictions for the last field differ by
almost 14 minutes. A new timing observation can test the predicted swing.
Independent spectra obtained when the predicted speed difference is large
and small would be useful for identifying what makes the lines broaden.
The two-profile fit alone does not resolve individual stars.

[Gaia fit](../src/eclipsetiming/gaia_profiles.py) · [Timing comparison](../src/eclipsetiming/profile_timing.py)
· [Omissions](../src/eclipsetiming/profile_influence.py) · [Broadest visits](../src/eclipsetiming/broad_visits.py)
· [Forecast calculation](../src/eclipsetiming/profile_predictions.py) · [Profile tests and controls](widths.md)
