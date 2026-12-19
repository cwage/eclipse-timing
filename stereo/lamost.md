# Watch one star reverse direction

[Morning notes](../MORNING.md) · [Timing test](three.md) · [Predictions saved before comparison](README.md#lamost-medium-resolution-predictions-saved-2026-12-19-1528-utc)

**The bright star in TIC 350100733 was moving away from the Sun
at 78 km/s. Six nights later it was coming toward the Sun at
42 km/s.** That change of about 120 km/s matches the orbit inferred
from Gaia and TESS. This is a direct check on the short orbit.
A constant 1.37-day clock also predicts almost the same speeds.

![The magnesium triplet on 24 and 30 November 2023 and the increase in April](../figures/hi-mrs.png)

The dashed marks show roughly where the three lines would fall
for a source at rest with respect to the Sun. Pick the deepest
trough at the right. It moves from one side of the mark to the
other. The lines come from a small part of the spectrum around
the [magnesium triplet](https://lup.lub.lu.se/search/files/4822728/2368864.pdf).
Each curve is the first 20-minute spectrum of the night on the
archive’s wavelength scale. No shift was applied to draw them.

## What was predicted

After finding the five visits, I extracted only the observing
times, identifiers, signal levels and quality information. I used
the TESS phase and the existing fit to 31 Gaia velocities to
[predict the velocities](../results/hi-mrs-predictions.csv) before
looking at those in the archive. The competing constant-period
model uses its own fit to the same Gaia velocities. I averaged 40
points during each exposure and applied a small adjustment for
the motion of the Sun relative to the Solar System barycentre.
No offset, phase, amplitude or period was fitted to LAMOST.

| UTC night | Exposures | Predicted | Constant clock | Measured | Last minus first, predicted | Last minus first, measured |
|---|---:|---:|---:|---:|---:|---:|
| 2023 Nov 24 | 2 | +78.96 | +80.25 | +77.94 | −3.26 | −4.02 |
| 2023 Nov 30 | 3 | −40.62 | −39.55 | −41.92 | −0.49 | +0.02 |
| 2024 Apr 24 | 3 | +3.22 | +4.96 | +5.69 | +9.12 | +7.87 |

Units are km/s. The first three velocity columns are averages
over the exposures on that night. The last two give the change
over 21, 43 and 44 minutes respectively. The measured column uses
the catalogue’s calibrated two-band cross-correlation, `rv_br1`.
The LASP reduction gives changes of −3.58, −1.05 and +8.81 km/s.
These reductions share the same light.

Across three nights the two-band root mean square error is
1.72 km/s with the outer orbit and 1.96 km/s with a constant
period. Red alone favours the constant period, 2.70 against 3.95.
Blue alone gives 3.02 and 2.35 respectively. **There is no reliable
choice of long-term clock here.** The useful agreement is the
large velocity reversal and the more rapid change during April.

## Measuring the shift without a template

For every pair of exposures I used their flux and published
wavelength arrays directly. Divide by a smoothed local spectrum
and correlate each pair over shifts from −250 to +250 km/s.
Measure the blue band from 4950 to 5350 Å and the red from 6380
to 6530 and 6600 to 6750 Å. This leaves out H-alpha. I removed
marked pixels and split the wavelengths into 50 Å stretches to
check whether just one feature dominated. The computer searched
both directions without being told the predicted speeds.

| Average change in km/s | Predicted | Catalogue | Blue | Red |
|---|---:|---:|---:|---:|
| Nov 24 to Nov 30 | −119.58 | −119.86 | −121.26 | −121.25 |
| Nov 24 to Apr 24 | −75.75 | −72.25 | −75.55 | −77.40 |
| Nov 30 to Apr 24 | +43.83 | +47.61 | +45.82 | +43.73 |
| First to last exposure on Apr 24 | +9.12 | +7.87 | +8.20 | +6.69 |

The first row averages six comparisons made from five exposures.
The same spectra enter the other rows. The last two decimal
places record the calculation. The precision is much poorer.
Using median shifts across the 50 Å stretches gives −121.42
and −121.54 km/s in the first row.

## Quality and timing limits

- Five [LAMOST DR12 v2.0](https://www.lamost.org/dr12/v2.0/doc/mr-data-production-description)
  visits match Gaia source 3883240976408010624. Out of 38 catalogue
  rows there are 14 individual exposures in two bands and five
  combined spectra in two bands. The March 2023 and January 2024
  visits have signal to noise below 2 in the individual bands and no
  published velocities. The eight remaining exposures have at least
  60 in blue and 88 in red. I used each exposure once.
- All three high-signal visits have fibre mask 64 (WHOPPER) in
  the primary file header. The flag appears on both catalogue
  arms on Nov 24, red only on Nov 30, and red only on the first
  exposure of Apr 24. Only the last two exposures have both
  catalogue arms clear. The three velocity flags are zero on
  all eight. The archive's two-band errors are 0.86–1.10 km/s.
  The two arms can disagree by 8.41 km/s. The instrument correction
  does not cover variations between individual fibres and exposures.
- The local modified Julian minute is the shared start identifier
  [specified by LAMOST](https://dr6.lamost.org/v2/doc/faq).
  I subtracted eight hours and added ten minutes for the exposure
  midpoint. The first red header on Apr 24 gives a time almost an
  hour earlier, which alone changes the predicted velocity by
  11.5 km/s. Each alternative time and its predictions are preserved.
  A geocentre approximation to the barycentric time is adequate
  beside these differences.
- TESS recorded six exposures during each Nov 24 spectrum by
  the shared clock. All 12 have quality zero but sky levels
  of 1,899–1,949 electrons per second per pixel, above our limit
  of 307. None were admitted to the timing study. There were no
  exposures during the Nov 30 spectra. The November brightening
  in [the image viewer](../docs/reproduce.md#offline-viewers) was three days earlier.

## Neighbouring stars and the second spectrum

The 12 other fibres with the highest minimum signal across all
eight exposures in a 0.70° search on spectrograph 11 give
first-to-last median changes of +0.60, −0.51 and −0.24 km/s
in the two-band measurements. On the April night the comparison
stars range from −2.69 to +1.92 km/s and our target changed by
+7.87. The LASP estimates for the comparison stars on that night
range from −0.28 to +0.24, against +8.81 for the target.
A shared change in the instrument appears too small to explain
the April motion. These checks cannot correct individual fibres.

The [tentative H-alpha feature](hydrogen.md) appears to move
opposite the bright spectrum. The [weaker absorption match](faint-lines.md)
helps explain how we chose its predicted position.

[Field sample](../data/derived/hi-mrs-field.csv) ·
[Within-night changes](../results/hi-mrs-field-change.csv) ·
[Exposure medians](../results/hi-mrs-field-zero.csv)

## Data and calculation

[Exposure times and flags](../data/derived/hi-mrs-times.csv) ·
[TESS overlap](../data/derived/hi-mrs-overlap.csv) ·
[Both arms and formal errors](../data/derived/hi-mrs-data.csv) ·
[High signal measurements](../results/hi-mrs-exposures.csv) ·
[All clock and time choices](../results/hi-mrs-visits.csv) ·
[Direct shifts](../results/hi-mrs-shifts.csv) ·
[Individual pairs](../results/hi-mrs-pairs.csv) ·
[Wavelength blocks](../results/hi-mrs-blocks.csv)

[Original Nov 24 file](https://www.lamost.org/dr12/v2.0/medspectrum/fits/1163011173) ·
[Nov 30](https://www.lamost.org/dr12/v2.0/medspectrum/fits/1166511173) ·
[Apr 24](https://www.lamost.org/dr12/v2.0/medspectrum/fits/1233611173) ·
[Forecast](../src/eclipsetiming/hi_mrs.py) ·
[Measurements](../src/eclipsetiming/hi_mrs_data.py) ·
[Relative shifts](../src/eclipsetiming/hi_mrs_relative.py)
