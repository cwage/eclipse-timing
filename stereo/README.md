# Looking for the eclipses in STEREO

[All 26 usable visits](results.md) · [First image and field](first-four.md) · [Kepler](k2.md) · [Spectra](lamost.md) · [Morning notes](../MORNING.md)

## Coverage and test order

This is an extension of the [1985–87 velocity check](../docs/fleming.md)
for TIC 350100733. The first study and its original portable copy are
retained. The target is 1.14° from the ecliptic. On 8 July 2008 the
celestial WCS in the first STEREO-A HI-1 summed image places the
field near the centre of the detector. The earlier checks used
ASAS-3 and ASAS-SN, with no secure timing measurement before Gaia.

The first step is to check whether the source can be measured, using
a few days in July 2008 as development data. Find and register nearby
catalogue stars. Examine flux, sampling, artifacts, timing and unrelated
control stars before assigning a phase to any dip. Use other dates to
test predictions built from independent data. A positive result on
the initial sample alone would be weak evidence.

The [NRL archive](https://secchi.nrl.navy.mil/get_data) supplies
individual Level 0 files with alternative celestial coordinates in
their headers. Use the 1024 × 1024 s4 images. The recorded frame is
the sum of thirty exposures on the normal science cadence. DATE-AVG
is a UTC midpoint. Recover barycentric times with the position of
the spacecraft itself. Flux in this branch is differential instrumental
photometry. The [HI calibration description](https://stereo-ssc.nascom.nasa.gov/publications/CMAD/secchi/STEREO_SECCHI_HI_CMAD_20211206.pdf)
describes corrections needed for calibrated surface brightness.

### First positions

The first 105 STEREO-A images, 6–8 July 2008, have a median discrepancy
of 8.1 pixels in the second coordinate before local registration.
The median scatter after the affine fit to other stars is 0.13 pixel.
The target has G = 10.43. Neighbours at 3.46 and 4.88 pixels have
G = 7.26 and 8.06. Use the rest of the 2008 crossing to characterize
the field and the detector response. Reserve other years for checks.
The target’s phase relative to these exposures has not been consulted.
Test alternate source extraction, nearby control stars, local sky and
position-related effects before applying a timing test.

## Timing test plan

Recorded before examining an HI phase plot or testing the flux against any
clock. The [15 windows](../data/reference/hi-windows.csv) are centred on
the approximate times when the field crossed the detector in 2007–14.
They use spacecraft ephemerides from [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/).
The [NASA SSC archive](https://stereo-ssc.nascom.nasa.gov/data/ins_data/secchi/L0/b/img/hi_1/)
also has the B images. A08 is for development. Report the other 14 windows
separately, then split them by spacecraft.

1. Primary test at the original TESS epoch and period for TIC 350100733.
   Also test the linear and wide refits to the TESS observations, and a
   constant clock connecting the TESS epoch to the median date of the
   [1985–87 velocities](../docs/fleming.md). The last clock takes the
   +0.10686 cycle delay at the old epoch literally. Carry its ±1 cycle
   alternatives too. The predictions in 2008 range from zero to about
   +81 minutes for the four main clocks. The 2008 A images have already
   been used for checking the field geometry, photometric precision and
   appropriate weighting, with no reference to eclipse times.
2. Use the TESS Gaussian width (0.01412 cycle) averaged over the
   roughly 30-minute window of each summed measurement. Measure a positive
   missing-light coefficient for the primary. An independently fixed
   depth of 3.5% is a useful second test. Allow for broad changes in
   brightness, harmonics of the position within a pixel and changes in
   precision along the detector. Fit those terms within each crossing,
   projecting them out of both light and eclipse templates. Reject
   flagged frames and extreme outliers without using orbital phase.
3. Compare the profile fit with a small circular aperture and compare
   with other stars, especially the two bright neighbours. Check other
   phases through the whole cycle. Randomly shift the time origin of each
   visit and repeat selection among all six clocks. A drop at a freely
   chosen phase in a single crossing has little weight.
4. Check how sensitive the result is to each visit and whether artificial
   eclipses can be recovered. A time shift estimated after looking at
   these data will be an exploratory measurement. It cannot establish
   an unbroken count of orbits back to the 1980s on its own.

### Registration amendment

After testing the development sample and before testing any other eclipse
time, I inspected the astrometry across A07–A09. At 08:09 UTC on 17 June
2009, during a large change in pointing, a chance fit with six matches and
a 3% change of pixel area passed the initial RMS check. Require 12 or more
anchors and a local area ratio within 2% of unity in addition to the
0.3 pixel RMS check. The pilot sample is unchanged.

### Later check

A07, A08, A09 and A10 all peak near +33 minutes relative to the
original reference on the 360-step grid. The wider fit and a shorter
constant period can both bring the ephemeris closer to those times.
Before using any post-2014 HI photometry, add the A16–A26 windows to
the study. These are a separate check using the same procedure. In 2023
the change of spacecraft orientation gave only a partial crossing.
The sampled dates in early 2015 had no standard summed frames. The
[HI calibration document](https://stereo-ssc.nascom.nasa.gov/publications/CMAD/secchi/STEREO_SECCHI_HI_CMAD_20211206.pdf)
describes the different orientations. The celestial solution is read
from each header and the registration is local in either orientation.

Also project a single period fixed at the reference TESS epoch and
fit only to the A07–A10 primary profiles in a range of ±1.5 seconds
about the reference period. Test the new period on the other windows
and the three TESS visits. A timing trend that can be eliminated with
one small period correction is weak evidence of a wide orbit. Quote
the size of the resulting errors before inferring a cause.

### External flags and nearby sources

Cross-match the [UKSSDC lists](https://www.ukssdc.ac.uk/solar/stereo/info/)
by the full source filename. The [A list](https://www.ukssdc.ac.uk/solar/stereo/info/hi1a_bad.txt)
and [B list](https://www.ukssdc.ac.uk/solar/stereo/info/hi1b_bad.txt) include
missing blocks and movement during an observation. Their dates end in
2023 and 2012 respectively. Absence from the lists gives no assurance
of quality. Four listed A07–A10 measurements already failed the initial
cuts. Apply a veto to [all listed frames](../data/derived/hi-flags.csv)
at timing selection, after measuring flux and local scatter. Retain the
initial extraction for reproducibility. Do not rescue a visit with fewer
than 100 accepted target observations. The 2023 A visit is particularly
affected by spacecraft roll.

The [Wraight et al. STEREO study](https://arxiv.org/abs/1103.0911)
included [263 eclipsing systems](https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=J/MNRAS/416/2477/tablea1).
I compared all their published positions with this field. The
[closest](../data/derived/hi-wraight.csv) is TX Leo, 3.43° away.
A limited cross-match cannot settle who first identified the variability.

### More checks on the clocks

After examining A07–A13 and before measuring A14, B or later A eclipses,
add comparisons with the single-star pipeline and calcium estimates
already in [the velocity table](../results/velocity-coefficients.csv).
Use the rows with no extra harmonic. Each velocity fit sets the signed
scale of the longer orbit. Fit only the period and a time origin to
the three TESS medians, with equal weights by visit. Compare all
versions with fixed 3.5% depth as well as the estimated depth. The
extra comparisons do not enter the originally specified six-clock test.

For a clock with a fixed period, use all three TESS visit medians and
vary a bound on how much each may be missed. Check whether the range
of allowed predictions for the earlier observations includes the
measured delay. Carry the three alternative TESS reductions through
the same test. These checks are retrospective.

### Source tests

Inject artificial eclipses on three different phases of the reference
clock before applying photometry. Use a 3.5% dip on the target at 0.25,
a 2% dip on star A at 0.66 and one of 2% on B at 0.84. Use the observed
median fluxes. First test an empirical field-star profile. Then use an
independent Gaussian core with 10% of the light deliberately spread
into a broader halo of width 1.5 pixels. Compare the changes in both
measurement methods at all three phases, using both a fixed selection
and a complete refit. Test the change to the temporal sky subtraction
on full detector regions in a subset. These are sensitivity checks on
the reduction. They reuse the same exposures.

### A separate historical test

Prompted by A07–A18b. No B eclipse or post-2018 HI phase measurement has
been examined yet. A curve through the TESS epochs and the early STEREO
lags could also be concave upward. Compare a quadratic schedule with
the previously fixed schedules. Construct it solely from TESS and the
early velocities. First use the measured velocity phase at the median
1985–87 date as a provisional conjunction anchor and include its alternatives
one turn either way. Test the predictions in the gap, then check how they
vary with the assumed contributions of Gaia’s longer orbit and with the
old night omitted. Check the reverse direction using the early HI and
TESS times to predict the old velocities. This comparison is exploratory.
Agreement could also come from a longer oscillation or biased measurements.
The choice of a quadratic was motivated by seeing the early HI results.

### Independent K2 observing run

The LAMOST DR7 low-resolution record 618308086 gives the EPIC number
248817572 in its observing comment. The [K2 light curve](https://stpubdata.s3.amazonaws.com/k2/public/lightcurves/c14/248800000/17000/ktwo248817572-c14_llc.fits)
header gives the same sky position and 3,901 rows. Campaign 14 ran
from 1 June to 19 August 2017. The [release notes](https://keplergo.github.io/KeplerScienceWebsite/k2-data-release-notes.html)
warn about a six-hour roll signal. The specific problem with smear
on channel 74 does not apply to this star on channel 81.

Before examining the K2 photometry, I saved [15 predictions for each of 58
primary cycles](../results/hi-k2-predictions.csv) using only the header
bounds and the previous schedules. File SHA-256
`5d808f342e16e9e789a048c0660b95b719bdad4c4650b2071f239bfcbb8697d4`.
This is a local record of order, without an external timestamp.
At mid-campaign the TESS straight line predicts about +99 seconds
relative to the reference, the historical quadratic +358, the Gaia
velocity scale +531, the TESS wide fit +548, and the shorter constant
period +659. The two quadratics from HI and TESS alone predict +340
and +366 seconds. Report all 15. The choice of the quadratic used
earlier HI measurements. K2 has been withheld from all these fits.

Use quality-zero, finite SAP flux and mid-exposure TDB, adding 2,454,833
to TIME to obtain BJD. Use the existing TESS windows, local quadratic
baseline and integrated Gaussian per primary. Report median offset,
dispersion, and differences from each prediction on the same events,
including the two halves of the campaign. Also compare residual sums of
squares for the fixed centres on the original exposures with depth free
and with the same 3.5% used in HI. This comparison includes shifts beyond
the ±0.02 cycle bound of the individual timing fit. Retain window and
boundary counts. Check corrected flux, the [pixel data](https://stpubdata.s3.amazonaws.com/k2/public/target_pixel_files/c14/248800000/17000/ktwo248817572-c14_lpd-targ.fits.gz),
roll, other apertures, eclipse shape and nearby phases. Include a
resampling check with multi-day blocks. The different reductions use
the same exposures. Their disagreement is a warning about systematic
errors, even when the resampling uncertainty is small.

### A separate 2017 velocity

Before inspecting the reported redshift or spectrum, I read the observing
time of [LAMOST 618308086](https://www.lamost.org/dr7/v2.0/spectrum/fits/618308086).
The header gives 2017-12-18 21:26 UTC and a 3.95 arcsecond fibre offset.
At BTJD 1106.39607 the catalogue-velocity schedule and the sine fit to
Gaia predict +97.05 km/s. The reference and straight-line schedules
give +95.53 and +95.61. The calcium-scale version gives +97.67. Use
this as a broad check on velocity sign and scale. A single low-resolution
spectrum with that fibre offset has little power to separate these
schedules. The [DR7 documentation](https://www.lamost.org/dr7/v2.0/doc/lr-data-production-description)
defines DATE-OBS as UTC at the middle of the exposures. Using Earth's
centre for light travel here changes the time by at most about 22 ms
relative to a point on its surface.

### Forecast from three observing seasons

At this stage I have examined every usable A season and the K2 measurements.
No STEREO-B photometry has been extracted. Keep the original comparisons.
Also test four schedules built just from the median deep times and median
cycle numbers in K2, TESS 45 and 46 together, and TESS 72. Give these three
dates equal weight. Compare a straight line, a line plus Gaia’s delay
with scale from the catalogue velocities, a line plus the same delay with
a freely fitted scale, and a quadratic. The last two interpolate the three
dates. The quadratic extrapolates most differently in 2007–10, running
about 59 minutes late in 2007 where the model with a free Gaia scale
predicts 25 minutes. Compare their predictions with the actual HI fluxes
at the fixed 3.5% depth, and then with depth fitted, in both extractions.
Use the B windows as the separate check. Report the A results too.
The same observing period can be shared by different telescopes, so this
does not give a new sample of stellar behaviour in those years.

The [fitted schedules](../results/hi-transfer-models.csv) and [expected
delays](../results/hi-transfer-expected.csv) at the approximate midpoints
of all planned windows were recorded before extracting B fluxes. SHA-256
digests in that order are
`a5431b8af9103b7d9edd95093425777af04f54fe0d8a20954b0dd7d4cd36982f` and
`2ea1521faf9c9ebaba4fca708dec73e1734c6e85f79f8cf219cecea35181960e`.
The comparison uses actual barycentric exposure times.

### Infrared check for the four original TESS fields

Recorded before reading WISE magnitudes. Use single exposures in W1 and
W2 from [AllWISE](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec3_1a.html)
and [NEOWISE](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_1a.html).
Search within five arcseconds, require a source within two, and keep
one match per frame. Use valid, unflagged profile magnitudes with
reported uncertainties below 0.1 mag on high quality frames outside
the Moon mask and South Atlantic Anomaly. Check more permissive cuts
and the effect of saturation. Use each survey’s times, approximately
corrected to barycentric TDB. Group exposures into visits at gaps of
ten days. Photometric calibration can change between visits.

For the two primary systems, use the original [early forecasts](../results/early-clocks.csv),
with aperture and trapezoid selected. The two-spectrum model is the
first choice on timing evidence. For TIC 350100733 use the [three-date
predictions](../results/hi-transfer-models.csv), with the velocity model
as the first choice. For HD 108526 use the TESS sector-median
ephemerides with and without a free multiple of Gaia's orbit. Use
the wider model as the first choice. Treat a comparison with constant
period as secondary. Do not fit an IR period or centre.

Test a primary dip at that phase with a free depth, with W1 and W2
reported separately. Use a free baseline per visit and sine and cosine
at the short period and its first harmonic. Allow for a shallow dip
half a turn away. Repeat with a linear trend per visit, and examine
the sensitivity to each visit. Check the two bands together using
visit-level shifts of the eclipse phase, retaining the cadence and the
relationship between W1 and W2. Count all four targets in judging
the strongest result. Infrared depths may differ from optical depths.
A depth measurement does not by itself distinguish two clocks.

### First B visit inspected

B08 was processed before the other six B windows. Of 601 images, 598
had a usable target and sky. The median registration error was 0.16
pixel. The maximum difference between the light travel time derived
from the headers and the one computed from JPL was 0.033 second.
After quality cuts there were 572 profile measurements and 554 with
the circular aperture.

The profile fit gave a peak delay of +26 minutes (15 to 37 at a drop
of one in the profile statistic). The aperture gave +26½ (17 to 36½).
Both used the same data. At the TESS wide prediction the fitted depths
were 3.27% and 3.63%, covering the centres of 12 primary cycles.
In the aperture the two bright neighbours measured −0.02% and −0.04%
with formal errors of 0.32 and 0.38 percentage points. In the full
image test, refitting after adding a 3.5% eclipse with an extended
halo gave changes of 3.09 and 3.49 percentage points. The largest
absolute response in the target to either simulated 2% neighbour
eclipse was 0.16 percentage point in that test.

The three-season clocks predicted +21.3 minutes (constant), +25.6
(velocity), +25.3 (photometry) and +52.0 (quadratic). The first three
are too close to separate with B08. Include B08 exactly once in the B
sample. In particular a good match to +25.6 here is insufficient to
decide between the constant and velocity models.

### Infrared timing and robustness

With the original selection I found a primary dip at the predicted
phase in both infrared bands for the first three targets. For HD 108526
the combined test was inconclusive and W1 contains many saturated
measurements. Several large outliers pass the original cuts even in the
fainter fields. In the two main fields, both bands give smaller fitted
errors with the two-profile forecast than with a constant period.
The gain decreases if the earliest WISE observations are removed.

To assess whether that difference transfers between visits, leave a
whole visit out and train only the depths and harmonics on the rest.
In the held visit estimate a local zero point for each model. Compare
the prediction errors at the pre-existing dates and report how much
one visit can change the result. Repeat shifting just the primary and
holding the half-cycle phase to the preferred schedule in all models.
Use the same measurements for all models within a given test. Include
the following sensitivity checks.

- Keep the original selection, relax it, and use the NEOWISE
  measurements with zero saturation fraction alone.
- Make a stricter cut with profile fit statistic below 3, quoted error
  below 0.05 mag, one component, no recorded saturation and deviations
  below 0.08 mag from the visit median. AllWISE lacks the individual
  saturation field in these data. Include its measurements here.
- Fit a visit slope, and separately change both widths by ±20%.
- Use the same visit indices in both bands for a sensitivity calculation
  that resamples visit scores. Keep the score for the oldest visits
  explicit. Inspect how far apart the predictions are on actual exposures.

These tests followed inspection of the infrared depth results and
are exploratory. The depth test and the model comparison reuse the
measurements. Keep them separate.

### Is the 2017 timing drift related to the changing light curve?

The first half of K2 gives deeper-eclipse times around +529 seconds
and the second half +432. Over the last 28 the time rises strongly.
The archive pointing and the eclipse depth also change. In an initial
inspection of roll-corrected K2 flux, a three-harmonic slope estimate
and the deep time had a rank correlation of −0.82. That first estimate
used times 0.06–0.44 cycle on either side. Some points overlapped the
0.1-cycle half-window of the timing fit. The slope calculation was
exploratory and followed inspection of the K2 timings.

Repeat with fully disjoint points. Measure the broad wave on both sides,
0.11–0.39 cycle from the original epoch, suppressing outliers.
Use three harmonics, with two, four and the direct brightness difference
as checks. Require coverage on both sides. Compare the measured times
with the slope and test whether a relation learned on some orbits helps
predict others. Keep ordered sections of the light curve together.
Measure how much the fitted smooth wave could move ideal eclipses
at the observed cadence. Compare different treatments of the wave,
the telescope motion and the eclipse shape. Include controls in other
parts of the orbit and the TESS light curves. Record any effect on
the three-season result. This does not identify a particular starspot.

The idea of relating apparent timing shifts to surface features has
precedent in [Tran et al.](https://arxiv.org/abs/1305.4639) and
[the Kepler analysis of spot longitudes](https://arxiv.org/abs/1412.8101).
Those studies focus on other systems, including contact binaries.

### What else could predict a late centre?

The disjoint, three-harmonic slope has rank correlation −0.80 with
the K2 primary timing error. A fitted line reduces six-block prediction
error from 150 to 102 seconds (raw SAP). Adding the fitted broad
wave to a symmetric simulation moved its times by much less than the
observed scatter. Sector 72 also has a negative correlation but time
itself is strongly correlated with both quantities. Sectors 45 and
46 do not support a useful relation.

As a follow-up, compare the gain with and without a trend in time,
the two coordinates of spacecraft roll, and the phase of the nearest
measurement within the integration cycle. Exclude two more orbits
on each side of a held group. Test the first half against the second.
Compare the flux on the original exposures at the predicted centres
with only a local baseline and depth fitted. Check pairs of consecutive
timings and test transfer of the K2 slope to the TESS visits, including
an intercept-free comparison of changes within each run. Inspect the
location of the changing light as well. Retain the original timing
comparison throughout.

### A brightening on 5 July 2017

While checking the timing changes I noticed the highest K2 flux in
the run. There is a brightening centred on cadence 146705, well
away from eclipse. The following several exposures fade. Several
pixels are involved, in both raw counts and reduced flux. Selected
the four nearest Campaign 14 long-cadence targets and the sixteen
nearest with Kepler magnitude from 9 to 14.5. All used channel 81.
An initial check of the first four bright exposures showed no
comparable rise in the brighter controls. Some much fainter stars
vary strongly with the spacecraft roll.

Compare the rise to changes in the full campaign and the local sky.
Estimate the smooth level from adjacent orbits at the same short
phase and with different fits to the flanking measurements. Check
where the light appears and whether it moves from frame to frame.
Report the measured fractional excess and equivalent duration. Avoid
a total energy or a claim about which component emitted the light.
Any search of TESS or the rest of K2 for similar changes comes after
this selected event.

### Check for more rapid brightening

The 2017 excess lasts several K2 frames. To check whether comparable
events are present elsewhere, examine all three TESS visits to this
target and the rest of K2. Skip the predicted eclipse cores. Compare
mean flux over roughly 30 minutes with the preceding hour, requiring
consecutive good observations and checking the next half-hour too.
For a broad screen require a gain of at least one percentage point
of the run median with another half point in the following half-hour,
after extrapolating the preceding local linear trend. Also look for
the opposite sign. Retain the scores and compare the strongest changes
with the adjacent orbits, the background and the actual images. This
screen tests a particular duration and amplitude and misses many kinds
of flare. I inspected K2 when deciding on the test. I have previously
examined TESS eclipses and used the full flux arrays.

### Following up the individual TESS exposures

The positive screen selected one event in sector 72. Its highest
individual measurement was at index 3082 in the retained exposures.
Inspecting the opposite sign showed further short rises before the
apparent drops. Include the three smaller TESS peaks too, at indices
1430, 1777 and 5087 in sectors 45, 46 and 72 respectively. These were
chosen by looking at the data. Keep their status separate.

Use identical exposures on the same detector for six stars from the
Gaia table, chosen by distance, magnitude and isolation before checking
their light curves. Compare a local trend between the preceding and
following intervals with estimates at the same orbital phase on other
orbits. Locate the excess relative to the mean image and the light
that disappears in primary eclipse. Test against other sets of actual
exposures with similar sampling. Use the actual pixels and preserve
the sky estimates. Check known moving objects from each spacecraft
for the main events as well as selected smaller ones. This test is
limited to objects with a magnitude estimate in JPL’s catalogue.

### One TESS exposure flagged by the pipeline

At 19:40 UTC on 21 November the TESS-SPOC light curve flags an
impulsive outlier (512, cadence 882516). The surrounding measurements
also show a rise in a first inspection. Use only unflagged exposures
for the cross-check. Match the pipeline time stamps to the original
measurements. Count disagreements and gaps. Repeat the fixed linear
fit for each extraction, and omit the flagged frames from our own
curve as well. Use the spacecraft corrections and nearby exposures to
estimate how large a flux change would be expected with that amount
of motion. These are different reductions of the same exposures.

### Could the date alone predict the changes in 2017?

The K2 wave improves predictions over a fitted offset and a straight
trend. The eclipse times and the slope of the light curve both
change slowly. A straight trend can be a poor competitor. Using the
[earlier tests](#what-else-could-predict-a-late-centre) as context,
compare with interpolation between the closest training dates and
a smooth prediction from training times alone. Keep edge groups
separate from groups bracketed by training data.

Use six chronological blocks, omitting an extra two orbits on either
side as before. Interpolate with a constant continuation at the ends.
For the smooth predictor use a Matérn 3/2 covariance with the same
training dates for both models. Fit the mean on the training set
by generalized least squares, first as a constant, then as a constant
plus the measured slope outside eclipse. Use seven orbits as the main
correlation length and noise half the scale of the variations. Also
show 3, 14 and 28 orbits and ratios of 0.25 and 1. Retain every
choice. Check one eclipse at a time, with and without a buffer. Repeat
the principal test after dropping all eclipses whose 0.39-cycle
neighbourhood intersects one hour before through four hours after
one of the five selected K2 peaks. Report the direct brightness
comparison too. This is a follow-up after inspecting the run.

### A moving band in the orbital map

The K2 [map](../figures/hi-orbits.png) shows a bright band which
moves from after primary eclipse to before it. Check how much of
that motion is consistent with one coherent sinusoid. The direction
of motion is already visible. Timing tests have also used these same
light curves.

Exclude the eclipse regions. Measure the phase of the first harmonic
in individual turns with robust fits. Fit the brightness measurements
directly as a second test, using a frequency within 8% of the orbital
frequency. Compare a single sinusoid with the same sinusoid locked
to the orbit. Allow for twice and three times the orbital frequency,
a low frequency trend and a constant in both. Test a model that also
allows a constant wave at the orbital frequency. Inspect the leverage
of the first and last dates, and the influence of the July brightening.
Compare the two halves, and try predicting one half from the other.
Keep their frequencies free only during training.

Repeat for each TESS visit and test the K2 frequency on those runs.
Fit independent phases and amplitudes in each TESS run, and compare
with a wave locked to the orbit. Inject a strictly periodic signal
sampled at the same times and assess the effect of missing measurements.
With a changing light curve a single fitted frequency need not be a
rotation rate or the period of any stable physical clock.

### Do deep and shallow eclipses move together during a visit?

A changing light path would shift both kinds of eclipse together.
Surface structure can change the apparent times in different directions,
as in other short-period binaries studied by
[Tran et al.](https://arxiv.org/abs/1305.4639) and
[Balaji et al.](https://arxiv.org/abs/1412.8101). Those are examples
from other systems. Kepler’s shallower eclipses here are only about
0.4% deep. Their times scatter by about eleven minutes, so this test
has limited sensitivity.

Pair each deeper time with the shallow ones immediately before
and after it. Retain those with both neighbours and compare the
time errors for the deeper eclipse and the average of the two
shallower ones. Also compare each side separately, and use the same
pairs after subtracting the local smooth wave. Use rank correlation,
a linear slope and consecutive differences. Check how often cyclic
shifts of one series give correlations of similar size, preserving
the order within each list. Include controls from the simulated
dips on the measured broad waves. Compare all visits. These are
checks for fast changes within a visit, separate from the longer
light-time test.

### Newer LAMOST coverage

A 21.6 arcsecond search of the [LAMOST DR12](https://www.lamost.org/dr12/)
medium-resolution service returns 38 rows in five visits for the exact
Gaia identifier of TIC 350100733. The DR7 search was empty. Two
November 2023 visits have high signal and overlap the date range
of TESS sector 72. The others include some low signal measurements.
I inspected the observation IDs, dates, coordinates, signal to noise
and quality fields. The first catalogue preview included placeholder
values of −9999. No measured medium-resolution velocities or spectra
were used to set these tests. The older low-resolution velocity was
already known.

Use the individual exposures, avoiding double counts across bands
and combined spectra. Derive the midpoints from the FITS headers,
cross-check local modified Julian minutes against the UTC calendar
and check the nominal time on TESS. Publish locally the velocity
predictions from the existing models before comparing with measured
velocities. Give primary weight to the Gaia catalogue velocity model
and the constant clock, with no new fit to these spectra. Use
the calibrated two-band velocity when available and the individual
bands as checks. Flag low signal (< 10 in either band), any quality
issues, both velocity errors and any known corrections. Compare
independent visits first. Spectra in one visit are related and
velocities may have systematic errors well above the quoted fit
uncertainties. Check the original profiles for displaced features,
including the H-alpha region. The same target was followed in
[X-rays and optical velocities](../docs/fleming.md) in the 1980s.

### LAMOST medium resolution predictions saved 2026-12-19 15:28 UTC

I saved [all predictions](../results/hi-mrs-predictions.csv) before
examining any velocity or profile from these five visits. SHA-256
`7ea0414d0c13d9a1df0616f25eba45c18038a8eb70c17a0820e48d4834794eb4`.
This records the local order of operations. There is no independent
timestamp. The earlier low resolution spectrum and other data in
this project were already known. I used the shared exposure ID
as [documented by LAMOST](https://dr6.lamost.org/v2/doc/faq)
plus half the exposure because the header dates can disagree by
over an hour between arms. The file also gives both header alternatives.

Expected heliocentric velocities in km/s, in time order within each visit

| Night UTC | Gaia velocity model | Constant period |
| --- | --- | --- |
| 2023 Nov 24 | +80.59, +77.34 | +81.88, +78.62 |
| 2023 Nov 30 | −40.32, −40.72, −40.81 | −39.25, −39.66, −39.75 |
| 2024 Apr 24 | −1.32, +3.18, +7.80 | +0.42, +4.92, +9.54 |

All three high signal visits have a WHOPPER warning in the primary
header. Only the last two exposures on Apr 24 have zero fibre
mask in both catalogue arms. The other two visits are below the
signal cut. Expect a useful check of the sign, size and change within
the night. Distinguishing the clocks from differences of 1–2 km/s
looks unlikely given the scatter of the Gaia fit.

### After opening the DR12 velocities

Fit one displacement between each pair of individual spectra using
only their fluxes and wavelength axes. Search −250 to +250 km/s on
both sides of zero. Use blue 4950–5350 Å and red 6380–6530, 6600–6750 Å
in vacuum, excluding H-alpha and the edges. Show scatter among 50 Å
sections. Compare the first and last exposure of each visit, and the
average displacement between visits, to the existing predictions.
Check the sign with a synthetic shift. The two velocity columns
already suggest a red versus blue discrepancy.

For an exploratory second pass compare these spectra with stellar
models from the [Göttingen library](https://phoenix.astro.physik.uni-goettingen.de/).
Look for absorption features that move in the opposite direction to
the bright star and for lines at a nearly constant velocity. Test
with artificial companions. Treat line width, temperature and flux
fractions as template-dependent. We have only three short intervals
on one fibre, so spots and blends are serious alternatives.

### First search in the medium resolution spectra

The bright-star fit to a 5700 K model gave a projected line width
near 60 km/s in each arm. Align to that fit, group with equal
weight per night, subtract the common spectrum and remove changes
that can be represented by slightly moving or broadening it.
The shared velocity predicted by the previously saved Gaia model
is 28–29 km/s during these three visits. Look for a second spectrum
moving with it plus K times the sine of the short-orbit phase.
The bright component has K near −70 in that sign convention.
Positive K would be a companion moving the other way.

First choice, before looking at the residuals, is 3800 K and
20 km/s projected rotation for a putative faint cool star.
Scan both signs, including zero, and use 80–260 km/s for the main
positive range. Inspect both arms separately and omit one visit
at a time. Check warmer and cooler alternatives and different
line widths. A signal only in one wavelength region, a signal
centred on the bright star or a search result sensitive to one
visit would be poor evidence. Try adding synthetic lines before
estimating the sensitivity. Use recovery as an operational check,
without interpreting it as a bound on the companion mass.

### Gaia check after looking at LAMOST

The combined residual search peaks at +155 km/s. The blue arm
gives the same result. The red arm on its own gives a weak match.
Using just the first and second nights gives +155 in blue and
+170 in red. Omitting night 2 loses the peak. These numbers are
a lead. The correlation score is not calibrated as a significance.

Use the previously analysed Gaia RVS observations for a test of
a specific predicted track. They supplied the bright-star orbit.
They have been used to study line shape before. No prior test
here used this particular secondary velocity from LAMOST.
Use K = +155 km/s relative to the predicted barycentre of the
eclipsing binary and the same 3800 K, 20 km/s template. Adopt
the original Gaia velocity clock including the wide orbit. Test
846.5 to 869.5 nm before restricting to calcium, examining other
temperatures or looking at the peak over all K. Align to Gaia
velocities for the bright star. Inspect the effect of modest
alignment errors, paired lines, time subsets, wavelength subsets
and injected signals. Near the bright star, a shift of only a
few km/s can mimic a small residual. Correlated samples and
spectral mismatch mean the score alone is not evidence of detection.

### Checking the residual scores

Gaia gave a positive score at 155, with a broad double maximum near
100 and 170, and a peak at 155 outside the calcium windows. The
latter is a follow-up subset. Check how often the full-range score
is matched with the wrong assignment of dates to aligned residual
spectra. Use all 31 dates, both the specified K and the maximum
from 80 to 260, and a second control changing residual signs
together within observing nights. Repeat for the calcium regions
and their complement. Include a sensitivity test for the order in
which we remove the common spectrum and for omitting individual
nights. Some correlations with wavelength, velocity, spots or
orbital phase could survive. None of these controls can exclude
such effects. For LAMOST there are only three nights, so use
wavelength-block controls and injections as diagnostics.

### H-alpha after the first absorption search

The broad H-alpha line was excluded from the paired displacement
and secondary absorption searches. An initial look at intensity
every 50 km/s showed slightly shallower absorption in the wings
near the predicted position of the faint star. No core rises
above the local continuum. This is a prompted follow-up using
the 155 km/s track. It is not a blind detection test.

Work on the bright-star rest grid with individual LASP velocities.
Scale to a straight line across 700–1200 km/s on either side of the
[6564.614 Å vacuum wavelength](https://www.sdss4.org/dr16/spectro/spectro_basics/).
Subtract a common empirical spectrum and allow changes in baseline
and in a smooth central core. Test an excess with Gaussian width
35 km/s at the forecast track, then scan the velocity amplitude.
Measure free centres in each night by comparing it to the other two
nights. Repeat after a correction using the other fibres, after
moving the line test to neighbouring wavelengths, with different
profile assumptions and with the same test in other stars. Look
at the April exposures individually to see whether any feature
moves toward the blue while the bright star moves toward the red.

### Separate 2017 observation

Test the same excess on a different night. The archived low
resolution spectrum of 18 Dec 2017 has already been examined for
calcium absorption and for its published velocity. Its H-alpha
region has not been part of these fits. The predicted short-orbit
phase is 0.8038, with the bright star receding at about +97 km/s.
Using K = +155 km/s for the opposite component puts it about
212 km/s to the blue of the bright star. Predict the form of
the line from the later spectra, allowing for resolution, and
compare the two models (constant primary, primary plus excess)
at this position. Report the free peak as well, vary the width,
and include uncertainty in the primary shift and shape. Use the
published velocity to align the bright star in the main check.
If there is no useful difference, report that too. The 2017 file
is a combination of three integrations and had an off-centre fibre.

### Predicting one H-alpha profile from the other two

The 2017 low-resolution shape was inconclusive. The later spectra
gave a peak near 148 km/s before and after the field correction.
Try predicting one night from two. Estimate the common profile
and one amplitude on the training pair only. Test the excess at
the already chosen 155, and reselect K in 80–260 on the pair.
Compare a stationary line in the heliocentric frame, a terrestrial
line and a feature confined to the photosphere of a rotating star
with a projected edge speed of 65 km/s. Allow a free rotational
phase for the last case. Report the full-profile error after
baseline and central-depth adjustments, with and without freedom
for the slope and width of the core. This is internal consistency
on three nights, with choices informed by the spectra.

### Conditional size check

If the bright absorption lines and the moving hydrogen residual
really trace the two centres of mass, the short period and two speed
amplitudes determine the projected separation. Test this interpretation
with the existing TESS and K2 shapes. Use spherical stars, circular
motion and a range of limb darkening, light from additional stars
and apparent rotation. Compare the projected size with the observed
fluxes and the parallax from the orbital solution. Try a range of
temperatures, extinctions and companion light. Check the flux scale
directly against the PHOENIX luminosity convention. Radius, inclination
and mass would be model examples. Never treat agreement within such
a grid as an independent dynamical mass measurement.

### Combining the visits

All primary HI fits, including B14, have now been examined. To
illustrate what the two spacecraft measured, group the visits into
2007–10, 2011–14, 2016–19, 2020–22 and 2024–26. Use the start year
for crossings near New Year. Omit A08 from these grouped measurements,
keep B14 and use the original reference clock for all plotted points.
Show both the fitted shifts and the individual flux bins and check
the effect of dropping each visit. This grouping is descriptive.

For the separate three-season predictions, compare models in the
seven B visits after flipping whole-visit gain differences in sign in
all 128 combinations. This is a sensitivity check for a small sample
under symmetry. The two extractions share the same detector images.

The shallow HI eclipse has no separate measurement here yet. Test
at phase 0.5 of the TESS wide prediction with its fixed TESS width,
including a fitted primary and projecting out its template separately
in each visit. Preserve the 14 validation visits as the main group.
Also report the other visits, both extraction methods, the two
neighbours and the effect of changing the phase origin of each
residual series after removing the primary. This is an exploratory
secondary check. Prior sweeps covered all phases.
