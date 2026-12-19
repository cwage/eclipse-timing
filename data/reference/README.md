# Eclipse times in four TESS fields

Local research notes, 2026-12-19. Run from the TESS project root.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B scripts/blinker_delays.py
```

This repeats the numerical tests from the CSVs and fits the 17 sector 100 eclipses again
from their individual exposure counts. The saved plot is `data/render/blinker-delays.png`.
To draw another copy, give the script `--plot` followed by a fresh PNG name.

## What was tested

TIC 360951739 and TIC 289095474 are different from TIC 33445288 in the posted movie.
The measurements support fast eclipsing pairs in all four new fields. Two have enough
well-spaced observing runs to test whether the eclipses move in time with the much longer
orbit that Gaia measured on the sky. This is a selected sample. No discovery priority
or population fraction follows.

| TIC | Short period from TESS | Gaia orbit in days | Deep and shallow windows | Deep timing prediction error, seconds |
|---|---:|---:|---:|---:|
| [360951739](https://archive.stsci.edu/hlsps/tess-spoc/s0065/target/0000/0003/6095/1739/hlsp_tess-spoc_tess_phot_0000000360951739-s0065-s0065_tess_v1_dvs-01.pdf) | 1.312592 d | 895.1 | 136 and 136 | 371 fixed, 18 with Gaia |
| [289095474](https://archive.stsci.edu/hlsps/tess-spoc/s0086/target/0000/0002/8909/5474/hlsp_tess-spoc_tess_phot_0000000289095474-s0086-s0086_tess_v1_dvs-01.pdf) | 0.857357 d | 744.4 | 250 and 251 | 226 fixed, 21 with Gaia |
| [350100733](https://archive.stsci.edu/hlsps/tess-spoc/s0045/target/0000/0003/5010/0733/hlsp_tess-spoc_tess_phot_0000000350100733-s0045-s0045_tess_v1_dvs-01.pdf) | 1.371459 d | 1666 | 47 and 46 | Sparse coverage |
| [135422623](https://archive.stsci.edu/hlsps/tess-spoc/s0064/target/0000/0001/3542/2623/hlsp_tess-spoc_tess_phot_0000000135422623-s0064-s0064_tess_v1_dvs-01.pdf) | 1.450023 d | 984.3 | 61 and 63 | Sparse coverage |

### Prediction made before timing sector 100

The straight-line TESS clock for TIC 360951739 was BTJD 1611.014572626 + 1.312591980681 × cycle.
The original forecast used seven [TARS](https://archive.stsci.edu/hlsp/tars) deep eclipse epochs
in sectors 11, 12, 38, 39, 65, 66 and 93. Adding Gaia's orbital shape to that fit predicted the
midsector eclipse at cycle 1886 would arrive **681.27 seconds early**. Sector 100 was already
in the archive. We made the prediction before measuring its light curve.

The 17 deep eclipses that passed the sky cut had a median offset of **−723.82 s** against
the original straight line. A line through those offsets at cycle 1886 gives essentially
the same result. The 43 s difference compares the forecast to a sector summary.

The forecast cycle itself fell in high background. The median sky there was 545 electrons/s
per pixel, above the cut of 265. As a separate sensitivity check, fitting those 113 exposures
without the sky cut gives **−738.90 s** for cycle 1886, about 58 s earlier than forecast.
Dropping the sky cut across the entire run gives 20 timed eclipses and a median of −729 s.
The extra windows stay outside the primary analysis. The counts for cycle 1886 are in
`s100-bright-sky.csv`.

The initial quick-look estimate near −780 s was affected by the [documented QLP timing problem
in sectors 99–104](https://archive.stsci.edu/hlsp/qlp). For 11,174 common sector 100 cadences the
QLP v01 time difference for 360951739 and 135422623 was constant at −196.825 s. JPL gives a
change of 50.33 s over that interval. For a second pair, 360951739 and 298390447, the changes
were 0 vs 51.82 s in sector 100 and 10.485 vs 10.482 s in sector 93. All final timings use
the calibrated TESS pixels and JPL positions.

### Tests after timing sector 100

For each system take one median per sector and group nearby sectors together, splitting at
gaps over 85 days. Hold out one group at a time and predict every sector in the group from
all other groups, including later observations where available. There are five groups for
360951739 and seven for 289095474. The table reports the root mean square of the errors
across sectors, with each sector weighted equally. This retrospective comparison uses uniform
extraction and includes sector 100. It is separate from the original prediction. The observation
windows, templates and cycle assignments are fixed throughout.

Both models fit a reference time and a period. The second adds one signed multiplier for
the line-of-sight displacement of the [Gaia DR4 photocentre orbit](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html)
in light seconds. Period, eccentricity, orientation and time of periastron come from the
astrometry. Gaia measures the combined light and the node has a 180° ambiguity, so the
multiplier can have either sign and need not equal one. The full deep fits give +2.36 and
−1.42 respectively. The same test fitted independently to the shallow eclipses gives +2.47
and −1.51, with timing errors of 383 to 36 s and 254 to 58 s. Changing aperture, window
and baseline still gives deep timing errors below 31 s with Gaia for both systems.

This pattern is consistent with light taking longer to reach us when an eclipsing pair is
farther away in a wider orbit. It is evidence for a third component. A joint fit for stellar
masses, light fractions, dynamical perturbations and the velocities of separate components
is still missing. Blended spectral lines, starspots and noisy secondary eclipses can bias
individual measurements. The short clocks here are empirical linear references.

## Inputs and methods

- `targets.csv` gives the TIC and Gaia DR4 IDs, sky position in degrees, TESS clock and
  template width in cycles. The remaining orbital elements are from `gaiadr4.nss_two_body_orbit`
  with `solution_type = 'Orbital'`. Times are in days from J2017.5 TCB for periastron,
  angles in degrees, parallax and semimajor axis in mas. BTJD means BJD TDB minus 2457000.
- `tars.csv` holds the sector fits used for the initial timing screen. The survey began with
  368 light curves of 138 targets drawn from the [rotation and astrometric orbit table](https://zenodo.org/records/25397634),
  including known comparison stars. We selected promising periodic dips for spectroscopic
  checks. Sector epochs came from a local quadratic plus a Gaussian dip. The four rows in
  the summary are a follow-up selection.
- `timings.csv` holds 990 timed windows. Integer cycles mark deep eclipses, half-integers
  mark shallow windows. Depth is a local aperture measurement. `rms_pct` is flux scatter.
  Offsets are seconds from each target's linear clock. [TESScut](https://mast.stsci.edu/tesscut/)
  supplied 13 × 13 calibrated pixels at the target coordinates for each listed sector.
  Use quality zero, subtract each exposure's median sky beyond 4.7 pixels, exclude overscan,
  sum within 2.5 pixels, reject frames with sky above the median by 80 electrons/s or flux
  farther than 25% from its median. Undo TIMECORR and project JPL Horizons' position of TESS
  relative to the solar system barycentre along the star direction as in `blinker-cadence.py`.
  Fit a separate quadratic baseline and exposure-integrated Gaussian within 0.1 cycle.
  Fit the center within ±0.02 cycle and a signed amplitude. Require at least seven points
  and coverage within 0.021 cycle of center and beyond 0.045 cycle on both sides.
  `s100.csv` preserves the counts for every qualifying sector 100 primary window of 360951739.
- `apertures.csv` holds the median offsets with alternate settings. Tight uses radius 1.65
  and window 0.09, wide uses radius 3.3, window 0.12 and a 10% wider Gaussian, cubic uses
  radius 2.5 and window 0.115. Clock correction is relative to the native CCD times.
- `spectra.csv` holds 115 valid [Gaia RVS visits](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu6spe/sec_cu6spe_intro/ssec_cu6spe_epochdataprod.html).
  Each is measured twice, once by Gaia and once by the calcium line cores as in
  `blinker_lines.py`. The two analyses share the same observations. The blind period search
  covers 0.1 to 10 cycles/day. The fixed-phase test fits a mean and one sine coefficient.
- `asassn-*.csv` stores one differential magnitude per visit from
  [ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/citation.html), release
  `85548276addd484b`, serve ID `59a069d24cd114b7`. Credit Shappee et al. (in preparation),
  [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9) and
  [Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48). Unique DR4 matches
  120943015 and 10277017. Use `blinker_ground.sky_visits` with default cuts. The fit fixes
  the TESS timing and widths, with two smooth harmonics and two eclipse depths in each band.
  Resampling 14-day blocks 2,000 times gives approximate central 95% ranges for g-band
  primary depths of 3.74–4.25% and 1.68–2.34%. Both g and V show the deep eclipse. In each
  band, resampled squared-error differences between the two timing fits include zero.
  The ground data alone do not resolve this delay.

## Credit

[Bashi and Tokovinin (2024)](https://arxiv.org/abs/2411.17819) flagged 360951739 as a possible
triple. Its [table row](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FA%2BA%2F692%2FA247%2Ftable1&GaiaDR3=5789193535043024256&-out.all=1)
gives 4.95 km/s from the wide orbit and 44.89 km/s from the velocity range.
[ExoMiner++](https://zenodo.org/records/17707413) and the linked NASA reports already record
the short signals. [Qiang et al.](https://doi.org/10.3847/1538-4357/adc2fc) predicted rotation
for 360951739 and eclipses for 289095474 and 135422623. Gaia already has a short
single-lined spectroscopic solution for 289095474. [Kostov et al., unvetted table](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FApJS%2F279%2F50%2Ftable2&TIC=360951739%2C289095474%2C135422623%2C350100733&-out.all=1&-out.max=30)
lists 360951739, 350100733 and 135422623.

[Zhou's compilation](https://zenodo.org/records/25402338) already lists HD 108526, TIC 135422623,
as EA+ELL. [Gilang Adam's Project VULTUR report](https://skydex.org/vultur-kostov-eb-candidates)
localizes its dip and asks for spectroscopy. At the published 1.450022 d and our TESS epoch,
all 16 valid Gaia velocities lie on the predicted side of the fitted mean. The fitted
semi-amplitude is about 50 km/s. This is archival support for the eclipsing interpretation.
