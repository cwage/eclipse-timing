# What happened when we tried more stars?

[Morning notes](../MORNING.md) · [Original four](methods.md) · [Activity in HD 268852](hd268852.md) · [Sources](sources.md)

**The most useful comparison is a known triple.** It lets us take the
motion in a published spectrum, convert it to seconds of extra light
travel, and predict eclipse delays measured by a different telescope.
The search also turned up a good example of how much apparent agreement
can depend on which eclipse or reduction we use.

[Roberts (2026)](https://doi.org/10.5281/zenodo.25149326) already selected
TIC 302133881 and HD 80003 in a Gaia and TESS timing search. His wider
sample also tested TIC 364112579 and V2031 Cyg. The [repetition of that
test](roberts.md) uses all eleven published sectors for TIC 364112579.
The [velocity comparison](intervals.md) sets the timing scale without
using TESS and measures the changing intervals within each sector.

## A check with the speed measured by Gaia

![Sector 64 TESS field and eclipse loss maps above the measured Gaia velocities and TESS timing delays](../figures/published.png)

**TYC 8938-1456-1** is TIC 302133881, also WISE J085006.0−662654.
[VSX](https://www.aavso.org/vsx/index.php?view=detail.top&oid=629569)
already lists an eclipsing binary. Gaia’s
[multiple-orbit table](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_multiple_orbits.html)
gives an SB1SB1 solution. One set of spectral lines has a short motion
every 1.408149 days and a slow motion every 298.90 ± 2.01 days. The
independent type of measurement, Gaia astrometry, gives 296.48 ± 0.32 days.
The [32 measured velocities](../results/published-velocities.csv) differ
from the sum of the two published orbits by 2.63 km/s RMS. These are
the same observations that went into the solution.

The outer velocity semi-amplitude K is 11.06 ± 1.07 km/s.
Insert the published period P in seconds and eccentricity e into

    a sin i / c = K P √(1 − e²) / (2π c)

The result is about 148 light seconds along the line of sight, before
the periastron projection. Use the published argument and time of
periastron in [the same Kepler calculation](../src/eclipsetiming/catalogue_orbit.py)
as the [timing model](methods.md). No fitted delay amplitude, phase or
choice of sign. Keep the TESS cycle counts. For each type of eclipse
fit just the epoch and period to the other four seasons.

| Model | Deep error, s | Shallow error, s | Better sectors, deep / shallow |
|---|---:|---:|---:|
| One period | 189.0 | 198.3 | Reference |
| Fixed spectral orbit | **34.7** | **60.2** | 12 / 10 |
| Reverse its sign | 369.6 | 377.7 | 0 / 0 |
| Astrometric orbit with fitted scale | 21.2 | 69.5 | 12 / 9 |

Each column uses 12 sector medians. TESS supplied 189 deep and 196
shallow windows. Their fitted losses are 10.63% and 0.97% and their
centroids all fall within 4.8 arcsec of the target. These are typical
local Gaussian depths. The sector 64 picture shows the **measured flux
relative to its sector median**, so its plotted depth can differ.
The bottom right dots have one linear trend removed on all sectors.
The table above uses held-out errors. The table compares central orbital
values and does not propagate the full spectral covariance.

[Sector values](../results/published-sectors.csv) · [Scores](../results/published-transfer.csv) · [Gaia elements](../data/derived/spectroscopic-orbit.csv)

We examined this system because the velocities already looked convincing.
The light-time calculation correctly predicts the sign and approximate
amplitude for a known system. This gives a check on the method. Discovery
priority and the chance of obtaining a good result in a large search
are different questions.

## How the sample was chosen

This comparison repeats the separate peer search in the TESS
project. [Pinsonneault et al.](https://zenodo.org/records/25397634)
provide the starting table with 112,661 rows. The [rebuild](../src/eclipsetiming/parents.py)
joins Gaia velocity statistics and eclipse flags in ten batches.
The resulting [local snapshot](../data/derived/cohort-catalogue.csv)
contains 3,182 rows for 3,111 distinct Gaia sources with a TESS
rotation period under 1.5 days, Gaia G brighter than 12 and an outer
period over 100 days. The earlier 138-target exploratory screen is
documented in the [original notes](../data/reference/README.md).
Its complete input selection is unavailable here. The two searches
overlap, including the four stars already under investigation.

The [TARS identifier list](../data/derived/cohort-crosswalk.csv) was
rebuilt from the [March](https://zenodo.org/records/18342591) and
[May](https://zenodo.org/records/19917941) Table 2 files using Gaia
DR3 identifiers. These two passes recovered 155 and 148 sources.
Both the sample and identifier list agree byte for byte with the
earlier snapshot at the stored precision.

| Step | Remaining | What was required |
|---|---:|---|
| Velocity variation | 159 | At least 12 selected velocities, scatter ≥20 km/s and ≥3 times the RMS error |
| TARS light curves | 155 | [893 sector products](../data/derived/cohort-index.csv) with 5,190,554 finite fluxes |
| Strong short period and light curve | 97 | At least 12 valid velocities, peak power ≥0.60, within 2% of half, once or twice a catalogue period |
| Four or more seasons of useful dips | 7 | 4 with at least five seasons and 3 with only four |

The velocity screen retained 79 sources with an existing Gaia eclipse
indicator and 80 without. There are 5,081 valid velocity measurements
for 158 stars. Another check found 158 with one usable Gaia astrometric
Orbital solution. The [four TARS misses](../data/derived/cohort-unmatched.csv)
also had no TARS light curves under their matched TICs.

The [short-period scan](../src/eclipsetiming/cohort.py) used Gaia
velocities alone from 0.1 to 10 cycles per day. Of the 97 that qualified,
51 already had the Gaia eclipse indicator. Of the seven that survived
the remaining cuts, only TIC 289095474 lacked it. The indicator comes
from Gaia variability classification or an eclipse frequency in the
parent search. Its absence is **not** evidence that a star is unknown.

We [folded](../src/eclipsetiming/cohort_dips.py) each TARS sector into
256 phase bins, requiring 128 occupied bins. A quadratic plus a Gaussian
located the strongest narrow dip. The fit to individual measurements
averaged over the cadence. Retain depths 1–60%, Gaussian widths
0.006–0.040 cycles, residual scatter below 35% of depth and a dip at
the opposite phase less than 80% as deep. At least 75% of a target’s
sectors must pass. Keep the primary phases within an arc of 0.20 cycle
and the midpoint within 0.15 cycle of a velocity crossing. Separate
seasons at gaps over 85 days. No extra cycles were added to improve the fit.

The screen favours narrow, unequal eclipses, large line shifts, bright
stars and frequent coverage. It even lost TIC 360951739 because its
first two sectors had too few occupied phase bins. A later trial with
48 bins and a scatter limit of one full depth added TIC 360951739 and
HD 268852. Those cuts were changed after reviewing the rejected stars.
The counts cannot estimate the proportion of triples among fast variables.

[All 159](../results/cohort-stars.csv) · [Every dip decision](../results/cohort-dips.csv) · [97 targets](../results/cohort-selection.csv) · [Relaxed selection](../results/cohort-relaxed-selection.csv)

## The seven comparisons

The later [comparison with ten other fields](widths.md#what-happened-in-other-fields)
asks which Gaia spectra benefit from fitting a second moving profile.

The numbers below are RMS errors in seconds for sector medians when an
entire season is left out. Each arrow compares a constant period to the
Gaia astrometric shape with one fitted multiplier. The TARS and detector
measurements share exposures, and their sector counts sometimes differ.
Each column is fitted separately.

| TIC | Name | Outer days | TARS deep | Pixel deep | Pixel shallow |
|---:|---|---:|---:|---:|---:|
| 289095474 | TYC 4494-1534-1 | 744 | 249 → 19 | 226 → 21 | 254 → 59 |
| 302133881 | TYC 8938-1456-1 | 296 | 199 → 27 | 189 → 21 | 198 → 70 |
| 364112579 | TYC 9458-557-1 | 134 | 82 → 64 | 59 → 8 | 59 → 23 |
| 12799122 | CzeV968 | 333 | 33 → 37 | 16 → 9 | 39 → 32 |
| 367106469 | HP Aur | 1,597 | 416 → 9 | 382 → 37 | 367 → 335 |
| 461772368 | HD 80003 | 805 | 78 → 20 | 81 → 13 | 139 → 139 |
| 14207118 | V2031 Cyg | 2,862 | 133 → 1,158 | 81 → 13 | 103 → 529 |

The first four have at least five groups. The last three have four.
With four separate sectors in four groups, omitting one leaves exactly
three points for a three-parameter model. HP Aur is an established
triple. [Lacy and colleagues](https://arxiv.org/abs/1310.3856) measured
a 4.332-year outer orbit. Its very deep eclipses are also a poor match
to our 25% flux cut. [A separate check with their published clock](hpaur.md)
keeps the bottoms of the eclipses and removes the need to fit a TESS period.

**V2031 Cyg is the warning.** Its deep pixel result looks as good as
some favourites. The shallow eclipses require the opposite sign and
get worse in every sector. TARS also gets worse, and the observed span
covers just 0.65 of the wide orbit. The single best column would give
a misleading story.

[TARS timing](../results/cohort-timing.csv) · [Individual detector fits](../results/cohort-pixel-fits.csv) · [Sector errors](../results/cohort-pixel-scores.csv) · [Visits, including missing data](../data/derived/cohort-visits.csv)

## Later observations and another check on the motion

I saved the [seven TARS clocks](../results/cohort-forecast.csv) before
reducing the other fields from TESScut. Only **TIC 364112579** supplied
usable later sectors in that group. It was already catalogued as
[ASAS J191544−7623.4](https://www.aavso.org/vsx/index.php?view=detail.top&oid=114801).
Its 14 h 42 min orbit is fast enough that the 30-minute data of sector
13 cannot put seven samples inside a 0.20-cycle window. That sector
appears in TARS but has no accepted individual eclipse here.

| Sector | Deep events | Signed error, constant | Signed error, with Gaia |
|---|---:|---:|---:|
| 100 | 34 | −65 s | −47 s |
| 101 | 34 | −1 s | −23 s |
| 102 | 35 | −47 s | −33 s |
| 103 | 35 | −118 s | −64 s |

The [fixed predictions](../results/cohort-predictions.csv) do better
in three sectors, but all four arrived earlier than predicted and all
four belong to one season. The 8 s result above comes from **refitting**
the full pixel dataset by season. It is a different test.

Refitting [Gaia’s scans](../results/survey-astrometry.csv) gives 133.84
days. A search for a second sinusoid in the velocities from 60 to
2,000 days, including the short sine and cosine but no wide orbit,
gives 134.16 days with the archive velocities and 133.12 using the
calcium lines. The corresponding periods for TIC 302133881 are 298.22
and 294.11 days. They give additional checks using the same photons.

The [velocity tests](../results/survey-spectra.csv) also predict
six contiguous blocks of dates in turn. The TARS timing coefficient,
applied to the derivative of the Gaia orbit, helps in all six blocks
with both velocity estimates for TIC 302133881 and TIC 364112579. It
hurts in every block for TIC 289095474. A second short harmonic and
dropping the light-time phase correction are recorded in the same
table. The fast period and target choices used the velocities, so
none of the block tests are completely blind.

## Two extra fields

- [HD 268852](hd268852.md) has the clearest changing light. The
  later sectors split on which timing model predicts better.
- TIC 374017545 gives deep and shallow losses of 5.36% and 2.88%
  every 1.43506 days with 98 and 103 measured events. It passed all
  six sector checks but has only three seasons. Its [timing score](../results/extra-pixel-fits.csv)
  is intentionally blank. It is in Bashi and Tokovinin’s
  [accelerated-source list](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FA%2BA%2F692%2FA247%2Ftable4&GaiaDR3=5191246362729843712).

The [catalogue matches](../data/derived/prior-matches.csv) and
[full list of queries including misses](../data/derived/prior-counts.csv)
cover twelve unique fields. A position match within 10 arcsec in VSX
can include a neighbour, particularly near HD 80003. The search is
limited and makes no assertion of first discovery.
