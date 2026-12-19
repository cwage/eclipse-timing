# Analysis log

## 2026-12-19 · starting point

The original screen and its four selected systems came from the local TESS project.
The CSVs and earlier lab note are frozen in `data/reference`. The wide orbits, the
unusual timing in sector 100, and the two strongest timing matches were already
known to the analyst. Tests performed here are retrospective. The historical
prediction used TARS epochs measured before analysing sector 100, which was
already in the archive. No independently time-stamped prediction survives.

Keep all four TICs. Evaluate timing prediction only for the two with five or more
separated visits grouped at gaps over 85 days. Keep the sparse systems as checks
on the short periods. Do not use them to estimate a detection fraction.

## 2026-12-19 · pixel reconstruction

Re-fetched the TESS 13 × 13 cutouts and Horizons positions. All 990 windows match.
The first reconstruction used the FITS nominal cadence for integration, producing
a maximum timing difference of 0.135 s. Using the empirical median cadence as
in the original fit reduces the maximum discrepancy to 0.00012 s. In a first
sensitivity run the small aperture retained the default 0.10-cycle window by
mistake. Restoring the documented 0.09-cycle window reproduced the original table.

## 2026-12-19 · spectra, before fitting line profiles

A single velocity per transit, after fitting the short orbit, gives a smaller
wide-orbit coefficient than the eclipse times for TIC 360951739. For TIC 289095474
even the sign differs. Possible causes include line blending, non-Keplerian timing,
an incorrect source assignment, and shortcomings of the simplified velocity model.

An exploratory fit of freely varying Fourier templates (one spectral shape per
component shared across dates) produced plausible component velocities. In a
six-block test it predicted held-out spectra worse than a one-template fit. The
initial slow-component coefficient reached a bound at −4, so a wider range was
tried. Results depend on the spectral frequencies retained. Preserve this test.

The next check limits flexibility by fitting only the three Ca II lines with
a common velocity law across them. Use symmetric profiles, independent depths
and local baselines per line. Compare a single moving centre with a broad and
a narrow component, a stationary additional centre, opposite motions on the
short orbit, and a second centre moving on the wide orbit alone. Fit both signs
of wide velocity without forcing the eclipse amplitude. Start with ±225 km/s
around each line. Repeat with different widths and individual lines removed.
Evaluate by transferring the fitted profiles to the same six contiguous time
blocks, refitting on the complement each time. Keep results that conflict with
the timing interpretation. This test was motivated by the first results on the
same spectra. Its error estimates are descriptive.

## 2026-12-19 · historical forecasts before inspecting the flux series

The NASA Exoplanet Archive TAP metadata list three SuperWASP points for the closest
match to TIC 360951739, none for 289095474 or 350100733, and 6,356 for HD 108526
(TIC 135422623, 1SWASP J122814.84−413932.9). No matching KELT light curves found.
The ASAS-3 metadata query for TIC 360951739 lists source 124628−7642.4 in a field
with 580 records including nearby detections. This was checked for coverage,
identifiers and mean magnitudes. No comparison of the old fluxes to the predictions
was made before fixing the following test.

Freeze `results/historical-predictions.csv` with SHA-256
`0bdeead1f8f19c6813f4681eb5e2b5efb1ed61c9cf46b35c20e021666dd9848a`.
This is a local record of analysis order, without external time certification.
For HD 108526 the TESS primary medians alone give a wide-motion multiplier of
−1.4433 with only four sectors, three groups and three fitted coefficients.
That makes the extrapolation particularly risky. The two model predictions
are almost identical in May 2006 and differ by about 19 minutes on 2007 June 1.

Test the frozen TESS-only linear ephemeris and the TESS+Gaia ephemeris on
the WASP detrended second aperture if present and the ASAS-3 exact source,
grades A and B, aperture 1. Convert heliocentric UTC to barycentric TDB.
Use the previously fixed widths and a freely fitted photometric baseline,
two harmonics of the inner period, and deep and shallow eclipse depths per
survey. Centre each camera or field on its own median. Remove errors over
0.04 mag and points over 0.18 mag from the relevant median, invalid fluxes
and uncertainty values. Compare unweighted squared residuals and resample
whole nights or longer blocks. Do not train the clock on these ground data.
Report an inconclusive or negative outcome regardless of exploratory refits.

## 2026-12-19 · after the first SuperWASP comparison

The preregistered-in-this-notebook corrected series favours the wide model.
The raw sensitivity comparison includes zero. ASAS-3 finds the deep eclipse of
TIC 360951739 but does not separate the two clocks reliably. A follow-up fit
allowing separate nightly zero points and optional slopes suggests that the
HD 108526 discrepancy concentrates in 2007 and 2008. The nightly test and
subsequent robustness checks were developed after looking at the light curve.

Before examining ASAS-SN for the two sparse cases, use the same linear and
wide fits to the original TESS primary medians, the saved inner widths, the
Sky Patrol quality cuts used for the other two stars, and the same g/V two-
harmonic comparison. TIC 350100733 has just three sectors, which the three-
coefficient wide model fits exactly. Any such extrapolation is speculative.

## 2026-12-19 · tests defined before new observations

TESS has yet to take the data for sectors 114 and 124. The [pointing tool](https://github.com/tessgi/tess-point)
places TIC 360951739 and HD 108526 in 114, and TIC 289095474 in 124. The
predictions use only the archived TESS primary times and the published Gaia
`Orbital` solution. No choice between extraction variants or new fits to the
scan data is allowed for these predictions. For HD 108526 the prediction is
exploratory. Its SuperWASP points are excluded from training as well.

For each new sector, reduce quality-zero TESScut pixels with the original
selection, apertures, cycle assignments, templates and clock. Use every
accepted primary. Subtract the predicted time for that same cycle. Use the
absolute value of the median signed residual for each model within that
sector, and report both, the median absolute residual and the full table
of residuals. Require at least five accepted primary eclipses for a sector
comparison. Include poor or incomplete coverage in the log. Score actual
data even if the planned start or stop date changes. Keep the original
model fit fixed for both sectors. No change to these predictions after
seeing any of the new photometry.

Within the historical data, flag time fits on a bound or with no sample
within one template standard deviation of the fitted centre. Repeat the
fits excluding those events. Test the slope within each sector by giving
each sector a free intercept, which discards the offsets between visits.
For a separate sensitivity analysis, draw orbital elements from the reported
covariance and resample adjacent pairs of primary timing residuals within
each sector. The resulting intervals measure spread under these assumptions.
They cannot cover all future astrophysical or instrumental changes.

The saved table `results/predictions-2027.csv` has SHA-256
`2ccef79fccb3a58df1b1a2c1da0b64e477b16c737246c52a7beffc66cb7a9d1e`.
This is a local integrity check. The file is neither public nor externally time-stamped.
Its two primary tests have median offsets from the refitted linear ephemerides
of −245 s and +474 s over the expected windows. The sparse HD 108526 forecast
crosses zero within its window and is a weak discriminator. This statement uses
the schedule known on 2026-12-19.

## 2026-12-19 · brightness and position in the same Gaia transits

Some Gaia G photometry has already been folded at the TESS periods. The
following check was devised before comparing the astrometric residuals at
those times. Identify transits within two template standard deviations of
each predicted primary. Fit the along-scan orbit outside the primary windows.
Measure the residuals inside those windows relative to the predicted scan
displacement from the barycentre. If a fraction d of all G flux disappears
from the pair at position r_pair, simple flux weighting predicts a shift
d/(1−d) × (r_light − r_pair). Neglect the separation within the eclipsing pair.
The timing amplitude allows r_pair/r_light = ±|A| because of the astrometric
reflection ambiguity. Compare both signs and zero, retaining the per-transit data.
Check actual overlap and whether the predicted shift is large compared with
out-of-eclipse scatter. Treat any result as exploratory. Test on all four
targets and keep the sparse extrapolations clearly labelled.

## 2026-12-19 · before inspecting the RAVE velocity

The SIMBAD bibliography on TYC 9413-2539-1 points to RAVE DR6.
The [observation log](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=III%2F283%2Fravedr6&ObsID=20120527_1259m74_069&-out=ObsID,Obs.date,Obs.st,Obs.end,Exp)
gives 09:44:54 to 11:01:45 UTC on 2012 May 27 with 3170 s total integration.
VizieR column metadata and observing times were inspected before comparing
a velocity. Integrating uniformly over that interval, the Gaia catalogue
single-velocity fits predict +47.35 km/s for the short clock alone,
+56.77 for the fitted wide drift and +61.58 if the fast line follows the
full timing amplitude. Compare the archived RAVE velocity to those three.
The two-centre profile model predicts separate components near +67 and +8.
A scalar velocity is sensitive to which component dominates in each pipeline.
One point is a check on gross phase and velocity, with limited power to
distinguish orbits. Table `results/rave-predictions.csv` has SHA-256
`7cf544e2bcef760751fd887e9072ec8a62339e9f62a82d22c60c6e5ad85eef84`.

RAVE reports +51.39 ± 1.63 km/s heliocentric. Of the three primary
comparators, the short orbit alone is closest. The velocity is below
the fit with Gaia's wide trend by 5.38 km/s, similar to the scatter about
that fit. RAVE and Gaia do not necessarily weight blended lines equally.

The public spectrum has 984 points, with the strongest lines near the laboratory
air wavelengths. The tabulated wavelength solution alone does not specify
the absolute velocity frame clearly. A follow-up check will transfer the
Gaia co-moving and slow-component shapes into the three RAVE calcium lines,
allowing a common wavelength registration, a continuum slope and offset,
and a positive scale per line. Keep the predicted velocity separation fixed.
Compare ±225 km/s, with ±180 and ±270 as checks. The instrumental smoothing
is approximate. This is a post hoc shape test on a single exposure.
The absolute catalogue velocity is a separate check.

## 2026-12-19 · injection controls

All 990 archived eclipse windows reproduced on a second raw reduction.
To check for artificial timing structure, add symmetric trapezoids in the
real out-of-eclipse samples centred a quarter cycle before and after each
primary. Use sector-median primary depth and the fixed Gaussian full width at
half maximum, with a flat half-width of 0.004 cycle. Average the injected
shape over the empirical exposure interval. Test zero displacement and the
fitted Gaia law in both directions. Preserve the actual observing times,
gaps and flux fluctuations. Fit the standard Gaussian and local quadratic
about each artificial clock. Compare the recovered signed scale and the
timing error relative to the known injected centre. This tests the window,
sampling, shape mismatch and baseline. It cannot test an absolute time
calibration used both for generating and measuring an eclipse, or changes in
the actual eclipsed stellar surface.

## 2026-12-19 · separate TESS reductions

Injections at both quadratures returned |A| below 0.026 for constant
ephemerides. On those four comparisons the constant-period model predicted
better than the wide model. The eight tests with ± the fitted delay
recovered the sign each time. All simulations use the same measured noise
at each quadrature across the three scenarios.

Next, check the archive TESS-SPOC full-frame and two-minute TESS pipeline
light curves, wherever available, for the same visits. Use their TIME
values, quality zero, both SAP and PDCSAP, reject excursions above 25% of
the median and retain the original Gaussian templates and windows. Use no
new background cut. Compare sector medians, the grouped errors on matched
visits, and sector 100 in particular. These products share the detector
and observing times. Differences can expose extraction or timing errors.

## 2026-12-19 · 1E 1022.6+1121

[SIMBAD](https://simbad.cfa.harvard.edu/simbad/sim-id?Ident=TYC%20841-1368-1)
associates TIC 350100733, TYC 841-1368-1 and 1E 1022.6+1121. Fleming, Gioia
and Maccacaro (1989, AJ 98, 692) already classified the source as a
binary and RS CVn candidate. The 15 HJD and velocity rows in
`data/literature/fleming1989.csv` were checked visually against
[Table III on p. 696](https://articles.adsabs.harvard.edu/pdf/1989AJ.....98..692F#page=5).
HJD has only two decimal places. Take the times as UTC for an approximate
conversion. Before fitting, compare the original TESS reference clock and
the linear and Gaia-shaped TESS fits on the historical velocities. First
fit the sinusoid, mean and optional slow velocity to Gaia alone, then
transfer with no adjustment to the earlier data. Separately check for a
phase offset using free sine and cosine terms on the early velocities.
The short clock and extrapolated motion can both drift. The sparse model
has no residual degrees of freedom on its TESS medians.

## 2026-12-19 · catalogue frequency check

The [Kliapets et al. g-mode candidate rows](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FA%2BA%2F703%2FA240%2Ftable3&GaiaDR3=560038622728260864)
give 2.32973 to 2.33220 cycles/day in sectors 18, 19 and 25 of TIC 289095474.
The TESS clock gives 2/P = 2.33275 cycles/day. Each difference is smaller
than 1 divided by the corresponding series duration, and larger than the
reported formal frequency error. Test how much of the modulation is tied to
the shape of the binary light curve. Measure the second harmonic at fixed
phase using a per-sector quadratic and sine and cosine terms at f and 2f.
Repeat after masking ±3 Gaussian widths around each conjunction. Check
masks of 2.5 and 3.5 widths too. Repeat on the independently extracted
SPOC fluxes. Check all eleven sectors for an additional non-orbital signal
after removing phase-locked variations. A missing peak does not exclude
weaker or unresolved pulsations.

The first pass gave a second harmonic near 0.63% in full light and
0.28% outside ±3 widths, with the latter near minimum at conjunction.
After excluding both eclipses and fitting four orbital harmonics and a
quadratic, every sector had its strongest remaining 0.3–5/day peak
between 0.974 and 0.992/day, excluding ±2/T around each orbital harmonic.
This interval was found by examining all the custom aperture sectors.

For follow-up retain that initial result. Check both SPOC series, the
raw sky estimates, nearby pixels and the complex amplitude on the chip.
Also fit full light curves with more orbital harmonics and no phase mask,
so the mask cannot create the extra period. Test whether a common phase
and amplitude predict a withheld season. Inspect the frequency spectrum
over the full baseline for beating or sampling aliases. Any apparent
repeatability still shares the same TESS imaging. No identification as
a pulsation or assignment to an individual component follows from this.

Without a phase mask, fitting 25 harmonics in each visit and searching
0.1–12/day gives the strongest full-baseline peak near 0.987075/day.
Neighbouring peaks near 0.9816 and 0.9926 are spaced by about two cycles
per year. The first three visits actually prefer the lower of these peaks.
Check omission of whole seasons and the spectral window. Use the highest
peak of the full-sample periodogram, locally refined, for pixel checks.
Ground photometry previously used for eclipse tests has not been examined
at this frequency here. Transfer the shape and phase of the fitted full
TESS sinusoid to each ASAS-SN band with one free signed scale, masking
three template widths and subtracting four inner harmonics. Resample
14-day blocks and retain both bands and the nearby aliases regardless of
the outcome. This is a targeted sensitivity check, with oscillation
stability and ground-based daily sampling as important limitations.

## 2026-12-19 · a timing control and earlier Gaia G light

After accounting for pointing and background, ten of eleven visits put
the modulation peak inside the aperture. In sector 18 a pixel by a corner
outshines the strongest aperture pixel by under 1%. Keep this exception.
The phase transfer to ASAS-SN gives weak positive fits, marginal in g and
unclear in V. Repeat the targeted check using all positive earlier Gaia G
fluxes already used for the eclipse search. Use the fixed phase and rate
for the first three TESS peaks. Mask three template widths and use four
orbital harmonics as for ASAS-SN, with 2.5 and 3.5 widths for sensitivity.
Retain the fixed predictions and fit a signed scale. Resample whole 14-day
blocks and refit the orbital terms. The Gaia light curve has been examined
at the orbital phase. No test at the new frequency has yet been performed
here on those data.

Independently check whether subtracting just the best non-orbital sinusoid
in each TESS sector moves the centres of the two eclipses. Fit its amplitude
and phase jointly with 25 orbital harmonics and a quadratic. Repeat with
the fixed global sine and cosine coefficients. Keep the original eclipse
templates, samples and reference clock. This uses the full series so it is
a sensitivity check, separate from scoring the frozen predictions.

The original deep timing RMS of 20.86 s changes to 21.02 s with the
global oscillation removed and 20.97 s with local amplitude and phase
removed. Sector medians change by less than a second. The fixed 24.314 h
prediction reduces squared residuals by about 6% in the 67 retained
Gaia G points. The fitted scale is 0.69 times the TESS amplitude.
With only 48 populated blocks and years of backward extrapolation, the
phase is sensitive to the training sample. Check predictions from the
masked, SAP and PDCSAP periods and all seven omitted seasons. Record
effects in each earlier series separately. Also compare the phase and
power of a pure solar-day or sidereal-day signal, and of a single sine
observed on the TESS cadence. Avoid assigning formal discovery significance
to these comparisons.

## 2026-12-19 · implications conditional on light travel

The omitted-last-season TESS sinusoid predicts the remaining TESS season,
but slightly increases the residuals in the older Gaia G photometry. All
four complete TESS reductions improve the G fit. Keep both facts.

For both systems with repeated visits, translate the eclipse-based
displacement to the standard light-time mass function. Use the Gaia
inclination for example inner mass sums of 1, 2 and 3 solar masses.
These are illustrations. Do not use a line model as an input to the
timing calculation. Check the characteristic dynamical scale from
[Borkovits (2022), Eqs. 4–7](https://www.mdpi.com/2075-4434/10/1/9).
Report both possible directions of the centre-of-light motion.

The archive and calcium-core velocities mostly give wide coefficients
near +1. A flux-centroid velocity would follow the centre of light up
to the unknown sign if the spectral and astrometric flux fractions
matched. Test fixed +1 and −1 against zero, the timing law and a free
coefficient on the six spectral date blocks already used. This hypothesis
was motivated by these very velocities. Line strengths and blending
make a correspondence between the two passbands uncertain.

## 2026-12-19 · a new comparison sample

The original screen was described as 368 TARS series of 138 targets.
The earlier TESS project's separate peer search survives with its
catalogue and code, but its cached 20-target download differs from that
138-target screen. Do not reconstruct the missing sample by adjusting cuts.

Use the documented peer-search cuts in scripts/blinker-peers.py before
requiring period agreement or absence of an eclipse flag. Starting from
the local snapshot of TESS sources with G < 12, published short period
below 1.5 days and wide period over 100 days, retain radial-velocity
standard deviation at least 20 km/s, at least 12 selected velocities and
a standard deviation at least three times the RMS error. This yields
159 distinct Gaia DR4 sources in 163 rows. Keep all of them, including
known eclipsing sources, for an independently defined comparison. Link
by Gaia DR3 identifier to TARS and obtain the available light curves.
Use only one unambiguous Gaia astrometric Orbital solution for projecting
a wide motion. Record sources unable to contribute. No blind claim
follows for stars whose results we already know.

Both published TARS crosswalks together give 155 matches. For the
remaining four the TIC entries agree with the quoted Gaia identifiers
and are within 0.3 arcsec, but the TARS query by those TICs also returns
nothing. The other 155 have 893 sectors. There are 158 unique Orbital
solutions. Most of these stars have few independent TESS seasons.

Before inspecting individual velocity periodograms in the comparison
sample, search the 0.1–10/day range used for the four examples. Use
the highest single-frequency peak of the valid Gaia catalogue velocities
for each star. Require at least 12 valid measurements, explained variance
at least 0.60, and agreement to 2% with any of 0.5, 1 or 2 times a short
catalogue period for a targeted eclipse search. These loose cuts are
a triage rule. They will lose some real systems, particularly where
a single velocity is a poor description. Keep losses by flag. Determine
the short period and measure the primary times before looking at a
star's wide orbit for the timing comparison.

For the comparison use one strong, narrow dip per TARS sector as a screen.
Fold each sector at the independently fitted Gaia spectroscopic period.
Scan a 256-bin circular median light curve, removing a local quadratic
and testing Gaussian widths 0.012, 0.020 and 0.030 cycles within 0.12
cycle of each trial centre. Refine the strongest dip on the unbinned
fluxes with exposure averaging and a local baseline. Retain sectors with
depth 1–60%, centre inside the local search, fitted width 0.006–0.040
cycle, residual scatter under 35% of the depth and a second feature
at the opposite phase shallower than 80% of the main one. This favours
detached systems with unequal minima. It should lose contact binaries
and equal-depth pairs. Keep the rejected sector fits too.

For timing require at least 75% of a target’s sectors to pass. Use the
narrowest circular arc containing all measured primary phases and require
it to span less than 0.20 cycle at the Gaia short period. Do not unwrap
additional cycles to optimize the timing statistic. Check the centre at
mid-run is within 0.15 cycle of a systemic velocity crossing. Use at least
five season groups for the main comparison. Report four groups separately.
Compare the same models and group gap as for the original four. The new
period choice, cuts and population are exploratory and deliberately
conservative. Preserve the initial version regardless of what passes.

## 2026-12-19 · after scoring TARS, before newer TESScut photometry

The first version yielded 97 stars for the dip search, seven timing fits,
and just four with at least five seasons. TIC 289095474 and TIC 302133881
improve in every sector. HP Aur is in the four-season set and has a
published outer orbit. The two earliest sectors of TIC 360951739 fail
the minimum phase-bin count. Keep that loss. This different screen is
informative about selection but does not replicate the original search.

The table results/cohort-forecast.csv has SHA-256
`a5718b6001e9eadf7a54a2c53ccda743a01d12068338ed35649aa20a37bad581`.
It records the TARS-only linear clock, and the change to the wide model
including the phase template, for all seven stars. Both use the Gaia RV
period for assigning cycles. The other six fields beyond TIC 289095474
have not yet been reduced from their individual pixels here. Apply the
original 2.5-pixel quality, sky, time, coverage, window and Gaussian cuts.
Set the width from the retained TARS dips. Score the absolute value of
the median signed primary residual in each later sector containing at least
five qualifying primaries. Count only sectors after 96 with no TARS data
as the later comparison. Record sectors before 97 outside TARS separately.
Also compare raw-pixel primary and secondary timing, localization and the
signed velocity trend. Evaluate all seven targets, including weak matches.
These are archival tests after selecting on earlier TESS and Gaia data.
The local hashes have no independent timestamp.

The two extra TESScut entries for TIC 302133881 fall off the active
chip. The 12 shared visits give 189 deep and 196 shallow windows. The
two scales are +1.10 and +1.13. Only TIC 364112579 contributes sectors
later than 96. The prewritten wide clock beats the linear clock in three
of four. The signed errors remain systematically early. Preserve the
failure in sector 101 and distinguish later scoring from re-fitting all
the pixel data.

## 2026-12-19 · after reviewing the rejections

TIC 30407196 has 39 sectors, with 20 rejected for scatter and 19
accepted. Its dips look repeatable by the tabulated phases, widths and
depths even in rejected sectors. TIC 360951739 lost its early sectors
at the folded bin-count cut. For a sensitivity run on all 97 RV matches
accept at least 48 occupied phase bins, allow per-point scatter up to
the primary depth, keep the other rules fixed, and tabulate both gains
and losses. These changes are motivated by specific rejected systems.
Keep this separate from the initial survey.

In addition to the rejected TIC 30407196, check TIC 374017545 which
passed all six dip checks across only three seasons. Neither has the
Gaia eclipse flag used for this comparison. Expect intrinsic changes
or blends, and the known ambiguity in timing with few epochs. Use raw
pixels and individual eclipse fits to check the cause of the scatter.

SIMBAD links TIC 30407196 to HD 268852 and the APOGEE catalogue.
VizieR lists multiple DR17 visits for 2M04582505−6908262. The identifier,
dates and position were inspected before extracting any of the velocities.
Predict the archival radial velocities from Gaia and the TESS periods
alone. Freeze a mean plus an inner sine and cosine, without and with a
wide contribution fitted to Gaia, and also the outer velocity expected
if the pair follows the full inferred time delay. Preserve comparisons
without adjustment and with a fitted constant offset between instruments.
Use JD as UTC and report sensitivity to an already barycentric time.
Use all finite catalogue velocities and inspect the quality indicators.
An archive match can test the physical interpretation even if the
primary is variable. No discovery claim follows.

The revised selection on the 97 stars adds TIC 360951739 (two
undersampled sectors regained) and TIC 30407196 (all 39 sectors
retained). No other stars move into or out of the timing list. In
particular the seven main results remain unchanged. Across four groups
of TIC 30407196 the wide fit has 45 s RMS versus 85 s for the simple
clock. The fitted coefficient is −1.30. Save both clocks in
results/extra-forecast.csv before fetching the individual images.
SHA-256 is `2ec8345572d96f956558a2314b0aa791e2835615db165337d6bea62aab09849c`.
For TIC 374017545 there are only three groups, so any extrapolation
is exploratory. Use the same later scoring and record all missed and
failed sectors. The additional fields were chosen after the survey.

Of the 12 distinct locations checked, only TIC 30407196 has DR17
visits within five arcseconds. Twelve dates for one source lie 0.071
arcsec from the catalogue position. Adopt the JD column, which SDSS
[describes as the visit midpoint](https://www.sdss4.org/dr17/irspec/use-radial-velocities/).
For each timestamp, results/infrared-predictions.csv contains all three
models. SHA-256 is
`3577e9604ddf2faae464ab06fd180cf14ccfe842e20032b1778dd0766e217b8d`.
All use the TARS timing correction for the short phase and Gaia’s valid
single-line velocities. Compare to VHelio, which SDSS documents as
barycentric. Retain multiple-component and flagged visits. Check
absolute RMS, median absolute residual and scatter after fitting a
constant. These visits cannot themselves validate the adopted cycle
counts over years. They offer an independent instrument and passband.

The 12 APOGEE velocities are close to the predicted fast motion. The
short-only model has a smaller RMS (4.28 km/s) than the full timing
model (5.22 km/s) or free Gaia wide velocity (7.00 km/s). Seven carry
the APOGEE RV_SUSPECT flag and all carry SUSPECT_ROTATION. For the
five without RV_SUSPECT the corresponding RMS values are 3.90, 6.66,
8.85 km/s. The added terms have no independent confirmation here.

For TIC 30407196 the new primary timing wins in sector 97 and loses in
sector 98. Re-fitting all 41 useful pixel series gives a primary scale of
−1.02 but much less clear shallow timing. In an initial 11-sector look
outside eclipses, the dominant variation has periods near 0.86 day and
amplitudes up to several percent. The catalogue period of 0.85963 day is
longer than the eclipsing period (0.85038 day). Test for variation in
phase by segment, check the position of that signal on the chip and
repeat the timing after removing a time-variable baseline learned outside
the eclipse windows. Retain raw fits regardless of change. Avoid inferring
a physical rotation rate from any one peak.

HD 268852 is projected on a crowded field. Gaia lists 507 other
detections inside 55 arcseconds. Check nearest positive Gaia G transit
fluxes against retained TESS samples within half a nominal cadence.
Compare all and out-of-eclipse correlations before making any spatial
attribution. Keep isolated visits and duplicated Gaia timestamps
visible. Do not infer independent control counts from repeated TESS
exposures. For a separate map, fit sine and cosine near the strongest
out-of-eclipse signal on 0.95–1.40 cycles/day, allowing a quadratic
trend, sky and twice the orbital frequency. Use a four-width mask.
Compare to a frequency locked to the orbit and check narrower and
wider masks. For the timing check, estimate local changes in broad
variability using a harmonic model with a changing amplitude over a
few orbits and compare the same individual events.

## 2026-12-19 · an agreement worth checking

The strongest agreement with the single velocities among the new
comparisons is for TYC 8938-1456-1 (TIC 302133881). The spectroscopic
coefficient is +1.141, compared with +1.131 in TARS and +1.101 in the
detector measurements. Re-extract calcium-line velocities from the
same spectra, fit contiguous blocks, omit one block at a time, compare
a second harmonic and repeat without a phase correction for light travel.
Also estimate the astrometric orbit from individual scans. Test a
search for an additional velocity period between 60 and 2,000 days
while fitting the short sine and cosine jointly, without including
Gaia's wide orbital elements in that search. Repeat on the rest of
the nine comparison and additional stars. These are sensitivity tests
on already selected systems. The catalogue velocities informed which
systems and short periods to try.

A separate query of Gaia DR4 nss_multiple_orbits changes the priority
assessment for TIC 302133881. Of these twelve targets, only this one
has a row. It is already an SB1SB1 solution from the same 32 Gaia
velocities. The inner period is 1.408149 days and the outer spectroscopic
period 298.90 ± 2.01 days. Bypass the locally fitted velocity coefficient
entirely. Convert the published outer velocity semi-amplitude,
eccentricity, periastron angle, epoch and period to a delay in seconds
using a sin i = KP √(1 − e²) / (2π). Use this signed delay as given
for both eclipses. Refit only a linear clock on training visits, and
compare against zero, reversing the sign, and the original astrometric
shape fit. Do not tune a time shift or velocity amplitude to TESS.
Reconstruct the sum of the two catalogue velocity curves at the exact
Gaia epochs as a convention check. Gaia documentation calls the second
periastron argument an angle but the column heading shows a velocity unit.
Use degrees and check against the observed velocities. Treat this as a
post-selection diagnostic on a known system.

## 2026-12-19 · comparing velocities to eclipse times

The two catalogue orbits reproduce the same 32 velocities at 2.63 km/s RMS.
The signed outer delay changes the held-out deep eclipse error from 189.0 to
34.7 s, improving 12 of 12 sectors. Flipping its sign gives 369.6 s. The
shallow error changes from 198.3 to 60.2 s. This test uses a known system
selected after noting its agreement with the velocities. A separate
calcium-line estimate favours the timing term in all six date blocks for
this system and TIC 364112579, and in none for TIC 289095474. A limited
catalogue comparison is recorded in the two prior tables. Exact ID checks
and position matches have different failure modes.

## 2026-12-19 · does the broad wave persist?

The phase map of HD 268852 shows a vertical eclipse with diagonal bands
most consistently in sectors 27–39. A typical sector has a wave about
13 minutes slower than the orbit. Test for one common phase and amplitude
by holding out each of the four observing seasons, including the gaps.
On the training data only, search the same 0.95–1.4 cycles/day band.
Refit the strongest distinct peaks with a shared sine and cosine after
projecting out separate sector trends, sky and twice the orbital frequency.
Give each sector equal weight and fit only these nuisance terms on the
omitted data. Compare the fixed prediction to omitting the wave. Repeat at
3, 4 and 5 eclipse widths. Check transfer from each sector to the next
one within 45 days as a shorter test, distinguishing a local fit from
an ephemeris. These choices follow inspection of all four seasons.

The first three seasons versus one omitted season test was poor in all
four rotations. The prediction made every one of the 41 held-out sectors
worse. A single sector helped its next neighbour only 14 times out of 31.
Check that the sampling and period search can recover a stable signal.
Use the TARS v1 period of 0.859632719681 days and a fixed 2% sine with two
starting phases a quarter-cycle apart. Retain the real times and real
residuals after fitting each sector its own strongest wave. Use the
four-width mask. This is a controlled recovery test. It cannot rule out
signals with different shapes, competing frequencies or poorer coherence.

## 2026-12-19 · a clock from before TESS

HP Aur in the comparison table is a known eclipsing triple. The usual
25% flux cut can remove the very bottom of both eclipses. This makes a
useful test of timing systematics. Lacy et al. published a complete
joint spectroscopic and timing solution in 2013/14, before TESS flew.
The four TESS sector timings and the poor shallow fit in the comparison
sample were already seen. The published ephemeris itself predates TESS.

Use [their Table 3](https://arxiv.org/pdf/1310.3856#page=45) as written,
with Min I as HJD UTC, and the Irwin convention for timing, which
centres the ellipse with the constant e sin ω term. Ten unstarred primary
times from their Table 1 support that convention. The alternative is a
uniform 69.3 s shift. Report absolute timing errors and errors after
removing only one common mean over all four sectors for each series.
Compare the same short clock, without outer delay and with the opposite
delay. Keep the published epoch and period fixed, and use half cycles
for the secondary. Preserve the main survey reduction unchanged.
Re-extract those four sectors keeping the low fluxes down to 20% of
the median. Keep all other cuts fixed. Fit the same Gaussian and compare
matched events with the originals. To check if template symmetry affects
the result, also time each event by comparing interpolated flux at opposite
phase offsets, without using the paper's ephemeris to pick the centre.
Report any discrepancy between primary and secondary times. This is
a check on clocks and extraction, and has no bearing on priority.

## 2026-12-19 · the QLP clock

[MAST](https://archive.stsci.edu/hlsp/qlp) flags the affected sector
100–103 light curves used here as awaiting redelivery. Do not assume
a filename or a 200 s cadence proves the correction. For the four initial
fields and TIC 364112579 look at the modern 200 s observations from
sector 56 onward, including unaffected sectors. Match available QLP
files to the same detector by camera, CCD and sector. Require the same
number of exposures and verify every gap in the sequence against the
TESScut spacecraft times. A cutout can have CADENCENO = 0 throughout.
Keep the original public timestamps side by side with the independently
computed spacecraft and source-directed times. Use the same good fluxes
on each axis and quantify both the timestamp differences and the timing
shifts measured in matching eclipse windows. Separately compare the
re-timed QLP event times to our aperture on the same exposures. The
early QLP issue for TIC 360951739 was already known. These tests are
post hoc diagnostics. No frozen clocks or principal estimates are updated.

Sector 102 contains 10,379 QLP rows versus 10,441 TESScut rows for
TIC 364112579. The first-to-last baseline in units of 200 s and the
full set of QLP relative cadence numbers have a unique match. Relax
the row count check for a strict subset. Require the two endpoints,
strict monotonicity and exact integer correspondence of the retained
cadences with the detector sequence. Record the unmatched number. This
decision followed inspection of headers, timestamps and gap locations,
before fitting QLP eclipses in this comparison.

## 2026-12-19 · comparison with Roberts v2

The local astronomy archive contains [Roberts's 13 December catalogue](https://zenodo.org/records/25149326)
and its reproducibility archive. The 520-selected table contains
TIC 302133881 and TIC 461772368. The 1,839-tested table also contains
TIC 364112579 and V2031 Cyg, neither selected. The two primary targets
do not appear in either table by Gaia DR4 ID. Compare the full table
and source lists before drawing any conclusion about priority. The
method of using Gaia's shape in eclipse timing already exists.

The sector table for TIC 364112579 labels sectors 13, 27, 39, 66 and
67 as TESS-SPOC and 93, 94, 100, 101, 102 and 103 as QLP. For the six
QLP files, the finite quality-zero SAP row counts and original mean
times agree with those archived. Our timing comparison and the large
QLP clock discrepancies were already known. The underlying TESS visits
are shared. These are not blind tests or a new candidate search.

Reconstruct the original sector timing recipe independently from the
reported methods and released code, without executing the latter.
First compare sample sizes, mean times, offsets, formal errors and
the fixed and free-phase statistics with published values on the
native files. Compare directly using the published sector table as
well. Fix the initial inner period and nominal Gaia elements throughout.
Repeat the same per-cadence measurement changing only QLP times in
sectors 100–103, then changing all six QLP clocks. Rebuild the empirical
template and three period refinements in both cases. Report amplitude,
best phase, formal and cross-validated fit measures, and all cuts, even
if the result gets worse or fails to match. Include a test dropping the
four later sectors. Look for dependence on points or flux columns, and
compare the original per-eclipse reduction. Count catalogue overlap with
the affected sector labels as exposure only. A label cannot diagnose
the timestamps used in every file or establish any change in status.

## After reproducing the 11 sectors

The native solution for TIC 364112579 reproduced all offsets and errors
to a microsecond. Changing just the four later clocks brought the
coefficient from 103.98 to 67.01 s and the rescaled improvement from
10.46 to 15.84. It still fails selection. This is a follow-up to a
known result. Compare the same light curves using the original,
fixed-width individual-event measurement. Separate deep and shallow
events. Keep all finite quality-zero fluxes in the Roberts comparison,
use matched event IDs on both clocks, and report edge fits. Also try the
detrended QLP column. Compare the existing aperture and all the original
interpolated-template sector values. Use both the unweighted season
test and a direct forecast with the scale measured from Gaia instead of
TESS. With the existing local-event requirements sector 13 cannot pass.

For a target-independent comparison, use the same Gaia-only recipe
on **every one of the 12 fields**, including the two unpromising
control cases and both sparse original targets. Use the strongest
velocity period from the existing unconstrained 0.1–10 cycles/day
Lomb–Scargle search. Allow its frequency to move at most half a Fourier
resolution element either way. Fit one sinusoid for the fast velocity
plus a constant and the time derivative of the published astrometric
orbit. Do this first with no light-time adjustment of the velocities,
then iterate the adjustment using only the velocity fit. Compare with
calcium velocities, a second short harmonic and omissions of each
sixth of the baseline. Keep the scale signed. Use the resulting
pipeline velocity coefficient, after iteration, **unchanged** in the
full-season test. Only intercept and linear drift are fitted to TESS,
separately for each eclipse. Use the original four timing datasets
where they overlap the survey. Report every field regardless of period
agreement or outcome, mark fewer than four seasons as too few, and
report any orbit where the fast and slow signals might be confused.
This test is retrospective. The star list and earlier analyses used
these data, and the velocity estimates are from blended light.

## Before examining slopes within a TESS sector

For TIC 364112579, the separate deep and shallow results are much
better than a single pooled shift. We already know the signed velocity
prediction helps both in our own aperture. Can the individual eclipses
trace changing speed *within* each visit, after discarding every sector’s
mean time? Use a median of all pairwise slopes in each sector with at
least eight non-boundary events spanning ten days for the same kind of
eclipse. Use predicted times from the original ephemeris on the horizontal
axis and apply the same estimator to the model delays on those dates.
Fit only a constant offset to the slopes for the fixed Gaia scale, as
the reference inner period can be slightly off. Compare against a constant
slope and against a signed scale derived from the other seasons' timing
medians. Keep whole seasons out. Compare both kinds of eclipse for all
twelve stars with enough data. Repeat for TIC 364112579 on the same
archived light curves with original and recalculated timestamps. Include
ordinary slopes for sensitivity. This is an exploratory test of a different
feature of existing light curves, not an independent observing campaign.

## An outlier in the four-visit plot

The shallow eclipse at cycle 1589.5 of TIC 364112579 stood out by
eye in the plot. It is about 225 s early in S100 QLP after retiming,
and the detector aperture has a similar offset. The 53-sample window
has no gaps. A first comparison with the same phase on surrounding
orbits showed extra light mainly in the first 40 minutes after
the early-data prediction. The event and the window were chosen
after looking. Keep it in the measurements. Repeat without that one
event to show its leverage. Characterize the apparent excess with
local comparisons, a detector difference and time-shift tests.
Look for similarly strong deviations elsewhere on this star at
200 s cadence. Compare both signs and report bad data as well as
interesting events. A score relative to the scatter of a smoothed
series is for ranking and cannot give a false-alarm probability.
A feature during egress could be a timing displacement, changing
surface brightness, a burst of light or a defect in the data.

## After scanning the eight visits for short deviations

The strongest positive seven-sample departures (local scatter units)
are in sectors 66, 100, 103. The S100 negative score is 73 minutes
before its positive feature, inside the background window. Avoid
counting its opposite-sign side lobes as independent events. Keep
the largest positive and negative peak in every sector. At each
positive peak, record pixel differences from the same phase on
other cycles, sky, QLP and direct flux, proximity to eclipse,
and the effect of fitting a time displacement. Treat these as
exploratory diagnostics. Look at the real pixels before drawing
any source-association conclusions.

## A separate prospective test for TIC 364112579

The pinned pointing model predicts S114 on camera 4, CCD 3, at row
1994 for a nominal active height of 2048. [MIT's schedule](https://tess.mit.edu/observations/sector-114/)
lists 13 February through 14 March 2027. This is after the timing and
velocity comparisons in this notebook. We have not examined a forecast
for this star in S114 yet. Archive every 2027 deep and shallow minimum.

Use the direct pixel sector medians, ten sectors for each eclipse.
Compare a constant period against the Gaia shape with the signed
multiplier set by our Gaia-only pipeline velocity fit. Both models fit
only the zero point and period to TESS. Also store a freely scaled
version, a diagnostic. Keep deep and shallow events separate. Repeat
with each earlier season omitted to gauge sensitivity. Score by the
absolute median signed error on all accepted deep events if there are
at least five, as with the first two forecasts. The secondary test
uses the same rule for shallow events. Track whether the two signs
agree. A small model difference will make the test uninformative.
The original forecast file and scoring priorities remain unchanged.

The [2027 table](../results/predictions-364112579.csv) has SHA-256
`7d0da6ede29fc6cfddc388a944e6888c4c114dfca4886dcb814fbb6b4cc2c8d3`.
The [pointing](../results/pointing-364112579.csv) uses an inclusive
start and an exclusive end for counting events, following the earlier
forecasts. With nominal dates, 47 possible deep eclipses have median
velocity minus constant of −65.5 s, ranging from −77.6 to −39.5 s.
The 48 possible shallow eclipses have median −64.6 s, ranging from
−76.8 to −37.9 s. Every omitted-season version is negative for every
one of those 95 events. This counts opportunities, not delivered data.
Score all accepted events by cycle in the actual sector, even when they
fall just outside the nominal dates. A digest checks file identity
but does not certify the date of this local prediction.

## Measuring the 24-hour wave in eclipse

The 0.987080876 cycle/day wave in TIC 289095474 survives removing
both eclipse regions and appears in all eleven sectors. Its phase and
amplitude drift. If it comes from an eclipsed surface with nearly
uniform fractional variation, the **absolute** amplitude in aperture
flux should diminish when that surface is hidden. An unresolved
companion could supply flux throughout. Nonradial modes and spots
need not satisfy that simple visibility model.

Before fitting changes as a function of eclipse phase, fix the frequency
at the earlier full-data peak. Use flux in percent of each sector median.
Measure each sector’s sine and cosine outside three eclipse widths with
quadratic trends and four orbital harmonics. Project a copy of the wave
and a 90-degree quadrature copy through a unit-height profile at each
eclipse. A positive coefficient on the negative in-phase term means
suppression. Fit changes for both eclipses at once, projecting out
quadratic trends, 25 orbital harmonics, sine, cosine, and linear changes
in these two wave coefficients in each sector. Give each sector equal
total weight, resample seasons, omit each season, and score transfer
with the extra terms fixed in the omitted season. The local nuisance
model can still use that season. Include the two corresponding
out-of-eclipse phases a quarter cycle later as controls. Repeat in
both TESS-SPOC columns. Check integration, profile width, local timing,
and artificial waves of known suppression. This is a selected signal.
A fit needs consistency across reductions and better behaviour than
the controls before drawing any inference about a component.

Inject off-frequency waves at 0.727, 0.803, 0.876, 1.054, 1.281,
1.442, 1.574 and 1.783 cycles per day into the custom fluxes after
subtracting the estimated 24-hour wave. Hold the injected
semi-amplitude at 0.125 percent, advance the input phase by 0.7
radian per trial, and compare no suppression against a 20% reduction
at only one eclipse, in turn. These arbitrary frequencies were chosen
away from the main peak and the binary frequency. The real sampling,
noise and any genuine residual modulation are retained. The injected
shape uses a trapezoid with approximately matched FWHM. The fit
uses the integrated Gaussian.

## After the whole-curve modulation test

Estimated deep suppression was 19%, 27% and 30% for the three
reductions. The joint model hurt the withheld custom fluxes overall
and a null injection reached 48%. Estimating the reference amplitude
only from outside the eclipses of the tested sector can also create a
correlation with its noise. The initial result does not identify a star.

Try a more local, post hoc test. Predict the phase and size of the
wave in each visit from the earlier sinusoid search omitting its
whole season. Fix the centres on the ephemeris including Gaia. Use a
symmetric exposure-averaged depth projection, a timing derivative
and local linear background within 0.1 cycle. Apply this same linear
measurement to the flux residual, the reference wave and hypothetical
eclipse suppression. Subtract the 25-harmonic mean binary pattern from
each with the same projection. Compare deep and shallow events with
windows at 0.25 and 0.75, retain all sectors, repeat allowing local
curvature and dropping 30-minute visits, and use actual injected waves
of both signs. This analysis was motivated by looking at the first
results. Test for a trend, avoid claiming physical identification.

## Checking the shape after the local-depth test

In custom flux the local depth scales as +0.19 times the predicted
24-hour wave for a linear baseline, +0.05 for a quadratic. TESS-SPOC
SAP gives +0.24 and +0.16, PDCSAP +0.25 and +0.18. Control phases
and secondary eclipses show little comparable change with the
linear background. A flexible phase scan could distinguish a dip
near zero from broader changes in apparent wave amplitude.

Use the same wave predicted by other seasons. Estimate changes in 48
equally spaced bins of the whole short orbit. Average the bin membership
over the exposure interval. Each TESS sector has its own trend, binary
harmonics, free amplitude, phase and two linear drifts of the 24-hour
wave. Set the mean of the 48 changes to zero for identifiability.
Project out all nuisance terms before combining sectors with equal
total weight. Do not constrain location, sign or shape. Keep both
SPOC series and the 30-minute exclusion. Compare the three central
bins against symmetric shoulders at distances of 3–5 bins at all
48 phases. Inspect the highest, the two eclipses and both quadratures.
Omit whole seasons from this last estimation, conditional on the stored
wave predictions. Examine the specificity by rotating the reference wave
phase by a common random amount within each season. No formal detection
probability follows from this post hoc procedure.

## Can the width or timing explain the change near primary eclipse?

The preceding phase scan puts the largest three-bin contrast at the
primary in all three reductions (18%, 19%, 24%). The custom bin right
at mid-eclipse is close to zero and the following one is 32%. A look
at the median SAP profile in sectors 58–86 gives about 2.5% depth and
contacts near ±0.053 cycle. This motivates a compact symmetric template
with those contacts and an exponent of 1.5. It is an empirical
approximation. It is not a model of the surface of either star.

Use three basis functions for independent changes in depth, centre and
width. Integrate them over every cadence. Fit against the 24-hour wave
from the other seasons, treating each eclipse separately. Compare
depth alone, a free width or shift, all three, and the same model with
a free quadrature phase. Evaluate the wave at event centre and repeat
at exposure centre. Try a version with smoothly changing wave modulation
around the orbit as a nuisance. Examine sector-normalized changes in
squared error holding out seasons, recheck on fast cadences, and inject
one component at a time into the real sampling. Keep the possible
identifications conditional on the modelling choices. These checks
are exploratory and use previously seen data.

## A line-width test that discards absolute velocity

The two-width calcium fit prefers an additional moving component in
both main fields. Allowing arbitrary spectra in the Fourier fit does
worse on held-out visits. Try a measurement that discards translation
of a spectrum. This uses the same 29 and 39 RVS spectra and the TESS
short clock. A look at the noise and the missing bins showed that all
samples of the two stronger lines are present within ±300 km/s. Six
samples of the weak line are missing for the second star.

Set u to minus the sine of the short phase and v to the velocity
corresponding to Gaia's reference orbit. For a visible member of the
eclipsing pair and a distant companion whose components move in opposite
directions, the relative velocity is K u + D v. K is positive for the
assumed member, D has the sign of the timing multiplier A. Pure
translation should leave the power in a spatial frequency unchanged.
Use the real cross product of the first Fourier coefficients in two
separate lines to avoid a noise self-product. Average all three
line pairs when available, require both stronger lines in a repeat.
Use ±300 km/s, repeat at ±225 and ±375 km/s and with twice the
Fourier frequency. Record all variants. Lower cross power should
track larger separation for small shifts. Fit an equivalent Gaussian
width independently as a comparison.

For the sign test, fit a constant plus u² and v², then add uv. Compare
held-out squared errors on the same six time blocks. The expected
coefficient of uv in negative line power or squared width has the
sign of A. Check linear u and v terms, restricting to spectra outside
eclipses, and models with all separation parameters held at illustrative
values. Use the calcium K at the timing scale and D from the two-solar-mass
example, fit only offset and nonnegative amplitude in the cosine model.
The chosen K used these spectra. This is a consistency test. Check equal
translations with synthetic lines and both mixtures, on the actual pixel
grid and phases. No new claim from the choice of the most favorable window.

## Follow-up after measuring the line widths

The ±300 km/s Gaussian width gives a signed ratio of +0.133 and
−0.039 (km/s)⁻¹, close to +0.138 and −0.032 in the illustrative mass
model. Adding the cross term improves withheld squared-width errors
by 80% and 52%. The first Fourier component fails the corresponding
prediction test on the first star. The ±225 km/s width fails on the
second star. One width hits the upper fitting bound there.

Stress tests to follow, selected after these results.

- Repeat widths independently for each line and each pair. Centre the
  integration window on the archive velocity of that transit, as well
  as on the fixed rest wavelength. Check 225, 300 and 375 km/s. Keep
  failures, widths near a limit, and the original masks. Try ordinary
  width and log width, and remove the broadest exposure as a sensitivity
  test. Do the leave-one-block-out comparison on the same dates.
- Fit a nonnegative slope times (u + r v)² and an intercept. Keep the
  sign of r free. Compare a constant shape, short motion only, the
  two-solar-mass example, its reversal and r estimated from the other
  date blocks. Check order using ranks. The illustrative scale uses a
  previous fit of these spectra. The free r fit need not use it.
- Match pairs of visits using orbital phases alone. Require |u| ≥ 0.45
  with a difference at most 0.085 on the same side, and a difference
  of at least half the observed range in v. Require reversing the wide
  motion to reverse the order of the two separations. Select disjoint
  pairs greedily, largest expected difference in absolute separation
  first. Compare Gaussian widths and Fourier power in these pairs.
  Keep a record of the selected exposures. Inspect the spectra in
  the largest predicted contrast for each star.
- For the simulations use the existing two-component calcium fits
  and detector noise, compare the co-moving and oppositely moving
  cases, and record what happens with a reversed outer sign. Check a
  translated asymmetric template on the same grid as well.
  Use these to evaluate leakage and estimator bias. They cannot
  establish the identity of a component.

## Do spectra with less restricted line shapes support the timing direction?

The widths improve when the wide motion is included. A single template
shifted by the observed velocities does not create those width changes,
even with simulated detector noise. The fitted Gaussian components give
the correct sign but a much smaller effect than the measured one.
The free width ratio is +0.144 and −0.038 (km/s)⁻¹ for the two stars.
A more flexible profile gives the sign hypothesis another test. This
is prompted by the data and the earlier fits.

Use the native three calcium regions, first ±300 km/s. Represent each
component of each line by a fixed sum of Gaussian functions spaced
30 km/s, with sigma 30 km/s and centres from −180 to +180 km/s.
Allow a constant and slope per line per transit in every model,
including the test dates. Compare only the remaining shapes. Use
a ridge penalty of one unit per squared coefficient, sensitivity
at 0.1 and 10. Shifts include no fitted common zero. A constant centre
offset is absorbed into each shape. Give the faster component a
positive K on minus the sine of short phase. Test a single moving
shape, a second at rest, a second on the short orbit in the opposite
direction, and an additional shape following the slow motion.
In the latter case fit the wide coefficient A of the faster star
freely, fix it to the TESS timing value and fix it to the reversed
value. The wide coefficient of the other shape remains free. Compare
held-out residuals in six time blocks as before. Repeat the central
tests with a linear TESS short clock and narrower / wider windows.
Check velocities obtained without a TESS amplitude prior and whether
the more flexible model reproduces the observed broadening.
A line template is a numerical model, and any excess flexibility on
its own can absorb noise.

## Before comparing to Gaia's own line-broadening measurements

There are no further RVS transits in either spectral file. The epoch
parameter column names include vbroad, error and validity. I have not
checked the values or their coverage for this test. This would be a
different measurement of the same exposures. Keep only valid finite
broadening parameters in the primary test. Apply the same six blocks,
same u and v and same +0.138 / −0.032 illustrative separation ratios.
Primary test on squared vbroad, comparing the short speed alone with
the fixed two-solar-mass example, the opposite sign and a free ratio.
Repeat on vbroad itself and report the correlation with our fitted
widths. Match transits by exact ID. Retain all invalid flags and count
how many of the seven pairs are usable. Record whether Gaia's own
parameter is larger for the wider predicted spectrum. Investigate
constraints and flags in the archive documentation before interpreting it.

## Can Gaia's spectra set the delay without using a TESS period?

Gaia marks 27 and 30 vbroad measurements valid. The two-mass example
improves squared broadening predictions in all twelve withheld blocks,
with gains of 89% and 65%. Only five of the seven matched epoch pairs
have two valid Gaia measurements. All five agree in order.
This is a separate reduction of the same spectra. With those 57
epochs, the flexible two-component model improves prediction of the
line profiles by 4.55% and 0.25%, only three of six blocks for
TIC 289095474. The model strongly understates some of its widths.

Next separate the inputs. Estimate all velocities, the fast frequency,
phase and the outer multipliers from **only** Gaia astrometry, spectra
and archive velocities. Fix the target identifiers. Start with the
strongest peak in the same 0.1–10 cycles/day search of the archive
velocities. Use the velocity sine pointing in the observed direction.
The two spectral components move as K u + A v and B v. Fit K, A, B,
short phase and frequency in the smooth ±300 km/s native line model.
Allow the same signed A to correct the phase for the varying path
length. Check a single component and an uncorrected phase. Try all
visits with accepted radial velocities, then repeat on only the
vbroad-valid spectra. Compare omitting blocks, also conditioning on
the identified short-frequency peak. Calculate the line-width
prediction from those velocity differences and check Gaia vbroad
against it. Treat the two models as exploratory.

Freeze that calculation before transferring any result to TESS.
Use A for the moving short component as the delay coefficient for
TESS. Compare the same withheld seasonal error in times of deep
and shallow eclipses as in the velocity test. The linear epoch
and period in this comparison are fitted on the TESS training
seasons. Separately extrapolate the actual short spectroscopic
clock. Check whether its decreasing zero crossing lies near the
primary eclipse without fitting an epoch, period or scale to TESS.
If absolute phase drifts, do not change the cycle or select a
different peak to obtain agreement. The measurements are previously
seen and the choices were informed by studying both telescopes.

## Gaia-only fit stored before scoring TESS

Full fits with the two-component model give A = +2.6394 and −1.5354.
Conditioning on the periodogram peak from all Gaia archive velocities,
no omitted date block flips the sign. The period search on the valid
subset is separate. The TESS data are already known. The following
local digests lock the numerical input to the transfer, without
independent time certification.

| Gaia data product | SHA-256 |
|---|---|
| [Fitted clocks](../results/gaia-profiles.csv) | `911e15a82a9812470d4bb7f4ec066312c118ca5f009f596d097ee712e2f250e4` |
| [Fitted and withheld speeds](../results/gaia-profile-visits.csv) | `506e0d61d31e4a257619e46b373151928d7dbb8f2450cd2ccc1c7883d8514c71` |

For the width check using only Gaia, use the orbital velocities predicted
on omitted Gaia dates and fit the squared-width relation on the other
Gaia dates with valid vbroad. The outer and fast predictions must come
from the same fit for all dates in a given fold. This makes no use of
either TESS timing or an assumed mass. The chosen periodogram peak
and the two-component model are still conditioned on earlier work.

## Comparison fields for the spectral model

In the two main systems a free two-shape fit to Gaia alone improves
prediction of the calcium spectra by 4.41% and 1.51%. Its signed
delay scale, applied to TESS clocks refitted on the other seasons,
improves deep timing relative to one profile in each system. Test the
same model in the **ten other fields** with extracted spectra, without
reselecting on agreement. They are comparison targets already selected
for interesting behaviour. They do not form a random sample.

Keep the same native wavelengths, basis, penalty, search, initial
points, limits, time blocks and all transits with valid velocities.
Use the Gaia orbital elements for each field. Report the gains of the
outer and uncorrected-phase models over one shape, boundary fits,
signs and consistency when a block is omitted. In the fields with
four separated TESS seasons or more, also compare deep arrival
times. Use the original eligibility rule. Apply the same test to
valid Gaia broadening measurements where there are at least eight
across at least three date blocks and at least four training points
in each fold. Report how many stars improve. Fitting another component
can consume noise. Negative results matter here.

## Older observations after the new spectral fits

The HD 108526 comparison shows a two-shape estimate near −1.52.
Use its one- and two-shape A values fixed in the TESS ephemeris
fit. Compare with the original linear and free timing solutions on
the same SuperWASP slope-adjusted eclipse windows. Keep both raw
samples. This tests the relative delay after tying the short period
and epoch to TESS, with three seasons of timings. Repeat omitting
each of the four sectors. Report shifts even where agreement fails.

The original RAVE comparison in TIC 360951739 gave a poor transfer
of the two Gaussian profiles. Transfer the new Gaia-only spectra at
their fitted periods and speeds, average uniformly over the RAVE
interval, and compare the same three line windows. Allow an affine
continuum and one positive depth multiplier per line and a global
wavelength registration. Use the previous resolution assumptions.
Fit no extra velocity separation or shape to RAVE.

One spectrum of TIC 14207118 has no usable points in the first line.
Its remaining two line regions enter the comparison. The code assigns
zero weight to any line region with at most two usable points, because
a constant and slope already consume both degrees of freedom.

## Does the companion's spectrum move on the short orbit?

Four of the ten comparison fields improve in the one-fast plus
one-slow fit. The HP Aur model gives a rapid speed near 119 km/s.
[Lacy et al., Table 3](https://arxiv.org/pdf/1310.3856#page=45)
measured both rapid speeds, 104.87 and 123.66 km/s. This gives a
direct check on the assumption that a second spectral shape is
moving only on the long orbit. The comparison also found a 5.65%
gain in the spectra of HD 108526. Its Gaia scale and the short clock
fitted to TESS predict the 21-night SuperWASP sample within about
one minute but leave a five-minute discrepancy in the 23-night series.

Compare the same Gaia-only model for a single moving component and
for one fast and one slow component with two additional hypotheses.
One has two visible members of the eclipsing pair, sharing a common
wide velocity. The other adds a third profile moving only on the
wide orbit. Use all 12 fields, retain the original search peaks and
blocks, allow a short frequency correction, and compare held-out
shape loss. Do not use the published amplitude parameters in the
fit. Compare the unordered fast speeds in HP Aur with those measurements
afterward. Record limits and unstable solutions. The best model here
is a descriptive check on what the spectra constrain. Do not select a
new timing coefficient based on agreement with TESS.

## After comparing fast and slow components

Two fast profiles give HP Aur's strongest predictive result. Their
speeds are 102.8 and 117.8 km/s. In the two main fields the combination
of a fast profile and a slower one does better than two fast profiles
or three visible profiles. Try two conservative checks on the Gaia-only
transfer before closing the comparison. Exclude the two largest valid
Gaia broadening values from each star along with the invalid values.
Keep the original period peak and date blocks, re-estimate the short
frequency locally, refit the spectra, and score the remaining valid
broadening and the timing transfer. This deliberately removes the
points carrying the most leverage. It is a sensitivity test on observed
values, not a new estimate. Also carry each of the six spectroscopic
date-block omissions through to the withheld TESS timings to quantify
the influence of the Gaia dates.

## Supplementary clocks for 2027

Save an additional forecast based on the full Gaia-only fits before
any new observations. Keep the first two primary predictions and the
TIC 364112579 test unchanged. Use the two main fields and HD 108526.
Set the size and sign of the variable delay from the single moving
spectrum and the fast member of the fast-plus-slow model respectively,
then anchor both with the short period and epoch from the existing
TESS sector medians. Carry all six (or five) Gaia omissions separately.
Match deep events by the same cycle as the original comparison. With
at least five accepted deep events in a planned sector, compare the
absolute median signed timing errors on identical events. This is an
additional comparison between the two spectral models. No change to
the scoring rule for the original forecast.

## What the width flags mean for TIC 289095474

Removing the two broadest valid spectra reduces |A| to 0.79 and
hurts the width prediction. Inspecting the quality flags then showed
that **three** Gaia-valid transits have outlier status 2, the
time-series broadening flag. The dates are in different blocks and
they are the three highest predicted speed gaps among the 30 valid
visits when each block is omitted individually. The [Gaia table](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html)
assigns 2 for broadening alone and 8 for a maximum cross-correlation
outlier alone.

Next hold all three out simultaneously, rerun the spectral comparison
without them, and measure where the predicted gaps rank. Separately
rank the exposures using the TESS short clock, the signed TESS timing
scale, and Gaia's astrometric orbit. Assuming a circular edge-on inner
pair of total mass M, set the inner speed to (2πGM/P)^(1/3) q/(1+q)
where q is the mass of the other close star divided by the mass of the
star behind at primary eclipse. Use M of 1, 2, 3 solar masses and q
from 0.1 to 1.0 by 0.1. The slow relative velocity coefficient is
A divided by the outer companion mass fraction. Check the actual and
reversed wide signs and short motion alone. These choices came after
noticing the top three ranks. This is a diagnostic. No tail
probability follows. Preserve the flags for all spectra.

### Supplementary predictions stored locally

[2027 spectral forecasts](../results/predictions-profiles.csv) have
SHA-256 `81da300009d1cc84a2d2dedb2954ff71c4ed5c65a34b7f3305886fa3c1a937fe`.
Files use BTJD for the event times and seconds for the differences.
The same [scoring program](../src/eclipsetiming/score.py) verifies
this file and uses the same measurements, writing a separate pair of
tables. Relative to the original constant clock in sector 124, the
one-spectrum model predicts TIC 289095474 about **320 s early**
and the fast plus slow model **513 s late**. The TESS timing fit gives
474 s late. These are medians over the expected observing window.
Use identical usable cycles when comparing the models. The ± signs
refer to the two fitted models. The three unusually broad visits in
the second field dominate the interpretation of its Gaia spectra.

## Short-period motion on the sky

Before testing short-period motion in the archived position data, use
the two spectral coefficients as a conditional physical hypothesis.
If the fast and slow profiles trace the inner pair and the outer body,
respectively, their long velocities must have opposite signs. Use
Kepler’s law to infer the corresponding mass and both possible outer
light fractions. Use the fast velocity and an edge-on circular orbit
to set a reference angular scale with a dark secondary. Retain the
earlier alternatives for spectrum selection and omitted time blocks.

Use the two main targets. For the main test, remove transits within
two reference widths of either conjunction. Predict the short phase
from the original TESS clock with its long delay. Fit two new sky
coefficients multiplying the sine of that phase, projecting east and
north onto each scan. Use the catalogue long period, eccentricity and
periastron date and refit the four apparent orbit coefficients together
with position, proper motion and parallax. Measure gain in squared error
on the six contiguous time blocks used elsewhere, with all linear
coefficients refitted in each training set. Compare with a cosine and
nearby trial frequencies. Assess sensitivity to the eclipse cut, a
refitted long orbit and simulated small motions on the same dates.
Orbit selection and phase prediction have already used some of these
data. This is an exploratory check of detectability.

## Time between the eclipses

The motion on the sky was inconclusive. A second consequence of the
same physical hypothesis is the light travel time across the short
orbit. Use [Orosz et al. (2012), equations 3–4](https://doi.org/10.1088/0004-637X/761/2/157)
for the circular prediction and the combination with a small inner
eccentricity. Assume the fast profile belongs to the star covered at
the deeper eclipse. This predicts a shallow eclipse about 17 and 6
seconds after the midpoint between neighbouring deep eclipses,
respectively, from the full two-profile fits.

Test each central shallow eclipse with both immediate deep neighbours in
the same sector, dropping any fit at its timing bound. Use the median
of these differences in each sector, then the median of the sector
results. Reverse the triplets as a check. Compare the two independent
flux reductions on the same photons, the TESS wave subtraction in the
second field and a separate symmetric trapezoid fitted to the combined
flux in each sector. Check cadence and imperfect profiles with synthetic
light curves. Small departures from circular motion, surface brightness
changes and shifts in fitted centres can all affect this test. A constant
offset alone cannot distinguish them.

Recheck the original comparison with predictions set by the two
spectral fits in chronological order as well. Use three or more earlier
seasons to set the short clock, following the existing timing-only
comparison. Retain the previously chosen targets, windows, cycle counts,
delays and all nine later visits.

## Rebuilding the clocks with early photometry only

The chronological comparison using the original timing windows favoured
two profiles in all nine later deep visits. The short period, window and
shape used to extract the old timings came from the archive as a whole.
Try a stricter retrospective test with a fresh reduction from the aperture
fluxes. Use TIC 360951739 sectors 11, 12, 38, 39, 65 and 66 as training,
then test 93 and 100. For TIC 289095474 use 18, 19, 25 and 52 to train,
then test 58, 59, 73, 78, 79, 85 and 86. No updating with later visits.
The targets and the aperture quality rules are already known.

Take the original Gaia velocity periodogram peak as a rough folding
period. Find the deep eclipse from the lowest median phase bin in the
first sector. Estimate a common symmetric trapezoid from the early
sectors alone. Keep the same sampling and nuisance parameters across
the forecasts. Fit a time and period from the early sector medians
with the delay fixed to zero, the one-profile estimate or the two-profile
estimate. Include a freely fitted timing coefficient for comparison.
Score observed minus predicted times and directly compare the residual
sum of squares of the later flux samples with the time fixed to each
forecast, allowing a quadratic background and depth per eclipse. Keep
the same windows for every prediction. Check a Gaussian of the same
full width at half depth, an independent extraction of the same exposures
and omission of the three unusual spectra in the second field. The new
timing code should never have to read the existing TESS ephemerides,
eclipse templates or times. This is still a reuse of examined data.

## How dependent is the comparison on the training dates?

Counting individual deep eclipses after the nine-visit comparison gave
181/181 in the original aperture and 196/196 in a second reduction
closer to the two-profile clock than to a fixed period. These are
highly correlated observations. This count was noticed after scoring.
Check it with all possible fixed training endpoints starting after
the third season and predict all remaining seasons each time. Keep
the same early template, extraction and preselected windows. Also
test updating after every new season. Preserve all outcomes.

Keep equal weight per sector as the main estimate. Check equal weights
per season, equal weights per event and using only the latest two
seasons to set the local period. Compare the two-profile delay with
a constant period using the same training and weighting in every case.
Assess a delay fitted to the training photometry when there are at
least three seasons. Count each late event only once in the updating
comparison. Report both visit and individual results without treating
overlapping samples as additional experiments.

## 2026-12-19 · Search without an input sky orbit

I wrote the [timing plan](free-period-plan.md) after the earlier studies
and before searching either TESS series for a free long period. The file
has SHA-256 `a2294be1318c7c545d2db93a0419b08559347ba3880ce38e3393a86d064f44a2`.
The primary estimate is the best sine wave. I kept the elliptical fit,
the competing periods and all omitted seasons in the [results](free-period.md).
The [reduction and archive checks](free-period-checks.md) came later.

After comparing with Gaia’s motion on the sky, I specified the
[fixed-speed test](free-period-spectra-plan.md) against previously
examined spectra. After seeing those scores I added the
[free speed multipliers](free-period-speed-check.md). The
[examples in the figure](free-period-spectra.md) show the extremes
and median of the observed comparison. These local records describe
the order of the work without establishing an external timestamp.
