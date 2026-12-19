# A timing correction for TIC 364112579

[Morning notes](../MORNING.md) · [Clock calibration](clock.md) · [Velocities and eclipse spacing](intervals.md) · [Decision record](decisions.md)

**We can predict much of the early and late arrival of this pair’s
eclipses from the way it moves.** This is the known binary
[ASAS J191544−7623.4](https://www.aavso.org/vsx/index.php?view=detail.top&oid=114801),
also TYC 9458-557-1. The deep dip repeats every 14 hours 42 minutes, with a
second, shallower dip about halfway through. Gaia DR4 has an astrometric
orbit of 133.86 days. A prior eclipse timing study tested this exact star.

![Original and retimed QLP observations compared with the same prediction for four TESS sectors](../figures/recheck.png)

The dark dots are deeper eclipses. The orange squares are shallower
ones. The upper panel uses the public QLP timestamps we downloaded.
The lower panel uses the **same fluxes** with arrival times recomputed
from spacecraft positions and sky direction. The green line is identical.
The breaks between sectors are gaps in coverage.

### Why these two plots matter

A [MAST advisory](https://archive.stsci.edu/hlsp/qlp) flagged a problem
with timestamps in this release. It has a large effect compared with
the signal we care about. We matched exposures without relying on the
questionable clock. The [diagnostic](clock.md) details the checks against
earlier products. We used the v01 files available on 19 December 2026.
Check the [snapshot hashes](../data/downloads.csv) before drawing any
conclusion about another release.

[Andrew Roberts (2026), v2](https://doi.org/10.5281/zenodo.25149326)
published a test of Gaia orbits against TESS eclipse timings. His sample
includes this star in the 1,839 tested and leaves it out of the 520
selected. We repeated the test using the published inputs and recipe.
The earlier study deserves credit for the method and the comparison.
Its [overlap with these 12 fields](../data/derived/roberts-overlap.csv)
also includes the following cases.

- TIC 302133881 and HD 80003 (TIC 461772368) were selected.
- V2031 Cyg (TIC 14207118) was tested and left out.
- Neither of our two main targets appears in those two tables under
  its Gaia DR4 identifier. Absence from a table cannot establish priority.

### Reproducing the original result

We joined the [table of sectors](../data/derived/roberts-input.csv) on Gaia
DR4 source 6365537223717142912. We read the released methods, code and
data and wrote a separate [implementation](../src/eclipsetiming/roberts.py).
The public files are TESS-SPOC PDCSAP in sectors 13, 27, 39, 66, 67 and QLP
SAP in sectors 93, 94, 100, 101, 102, 103. Require zero quality flags and
finite times and fluxes. The MAST and AWS copies of all five TESS-SPOC files
were byte-identical. All 15 FITS units passed a direct checksum test.
The files lack DATASUM cards. Astropy's higher-level checksum reader
warned about the extensions, prompting the separate calculation.

1. Divide each sector by its median flux. Start with the published
   0.6121990358360063-day period and the first observation as epoch.
   Fold all the points, build a 200-bin median template and interpolate
   it across phase zero. Find one shift per visit on a 401-point grid
   spanning ±0.02 cycle. Refine the minimum with a parabola and use local
   curvature and residual variance for the formal uncertainty.
2. Refit the epoch and period by weighted least squares three times,
   rebuilding the template each time. Measure once more. The counts match
   in all 11 sectors. The mean times agree to within 0.0001 seconds,
   and all shifts and formal errors to within one microsecond.
   That precision describes agreement between calculations only.
3. Transform mean dates from TDB to TCB for the Gaia comparison.
   Fit a straight line, then add a signed coefficient of the projected
   orbital shape. Evaluate 40 equally spaced shifts of the wide orbit.
   Keep the Gaia phase for the reported coefficient. Divide the
   chi-square improvement by the larger of one and the smallest reduced
   chi-square in the scan, using N − 3 degrees of freedom. Rescale the
   coefficient uncertainty accordingly.
4. Omit each sector once and explicitly refit both models. PRESS here
   is the ratio of sums of squared prediction errors divided by their
   variances, orbit over linear. These tests reuse the pooled template.

| Input | Coefficient, s | Scaled Δχ² | Best shift, cycles | PRESS ratio |
|---|---:|---:|---:|---:|
| Published sector timings | 104.0 ± 32.2 | 10.46 | 0 | 0.841 |
| Repeated from public light curves | 104.0 ± 32.2 | 10.46 | 0 | 0.841 |
| Change only the clocks of S100–103 | **67.0 ± 16.8** | **15.84** | +0.025 | 0.544 |
| Recalculate all six QLP clocks | 66.5 ± 16.8 | 15.59 | +0.025 | 0.548 |
| Leave out S100–103 | 25.7 ± 7.7 | 11.05 | −0.450 | 0.525 |
| Recalculate QLP and use its DET flux | 85.6 ± 20.3 | 17.77 | 0 | 0.513 |
| Use one median correction per affected visit | 66.1 ± 16.8 | 15.53 | +0.025 | 0.545 |

The Gaia reference coefficient is 64.07 seconds. This measures projected
semimajor axis in light seconds. The actual range also depends on
eccentricity and orientation. The ± values follow the published recipe.
They exclude uncertainty in the outer orbit and in the choice of flux
or template. Even the four-clock fit still needs a variance multiplier
of 34.7. Its residuals are large relative to the formal errors.

**None of these versions qualifies for the catalogue.** The primary
cuts require scaled Δχ² above 25, best phase within 0.1 cycle of the
Gaia phase and absolute amplitude ratio between 0.3 and 2. A stricter
group also requires a clean solution, at least eight sectors spanning
a full orbit, PRESS ratio at most 0.5, unchanged sign and no coefficient
change above 50% on omitting a sector. The largest change here falls
from 61% to 30% after replacing the four clocks.

[All fit statistics](../results/roberts-replay.csv) · [Every sector and deletion](../results/roberts-points.csv) · [Exact comparison inputs](../data/derived/roberts-input.csv)

### Another way to test the prediction

The two panels above use our [individual-eclipse measurements](methods.md).
We kept the original TARS width and period for locating each dip. A local
quadratic plus an exposure-integrated dip gives each centre. The formal
template includes both eclipse types in one sector shift in the previous
test. Here we time each kind separately, reducing sensitivity to the
shape of the light curve outside eclipse. Sector 13's 30-minute exposures
cannot pass our seven-sample rule. That leaves ten visits in five seasons.

Gaia’s 55 velocities and astrometric elements set the sign, shape and size
of the green curve. [Here is the fit](intervals.md). To draw the prediction,
fit only an epoch and period to the six usable sectors **before** S100,
separately for deep and shallow dips. Subtract that line in both panels.
The errors of the four latest deep sector medians are −5.7, −1.9, −11.8
and −13.2 s on the corrected times. The earlier [TARS-only test](survey.md)
used a different clock and had larger errors. Both records are retained.

The following RMS values leave out each whole season in turn. Each
entry compares a constant period with the signed prediction from Gaia.
All results use the same telescope exposures where the reductions overlap.

| Light curves | Deep events | Deep RMS, s | Shallow events | Shallow RMS, s |
|---|---:|---:|---:|---:|
| Original TESS-SPOC and QLP clocks | 342 | 123.0 → 92.3 | 349 | 130.4 → 96.6 |
| Only four clocks changed | 342 | **60.9 → 7.0** | 349 | **63.4 → 11.1** |
| Recalculated times on all QLP | 342 | 60.2 → 5.9 | 349 | 62.7 → 10.6 |
| Recalculated times, QLP DET | 342 | 65.1 → 13.0 | 349 | 60.1 → 10.2 |
| Direct aperture from TESScut | 347 | 58.9 → 6.5 | 350 | 58.5 → 16.7 |

Restricting all five measurements to the same 335 deep and 341 shallow
event IDs gives 6.8 and 10.8 s on the four corrected clocks. All local
fits stay away from the search limits. On the pooled sector shifts,
changing the four clocks reduces the unweighted season prediction RMS
with the same Gaia coefficient from 92.8 to 36.5 s. That comparison
includes a sixth season, S13. Different estimators answer different
questions. No inference about selection in the earlier catalogue should
be based on these alternative tests.

[Comparisons and shared subsets](../results/crosscheck.csv) · [Per-sector forecasts](../results/crosscheck-sectors.csv) · [All individual timings](../results/crosscheck-events.csv) · [What happened to the outlier](excess.md)

### Scope

We ran this counterfactual on **one star**, after seeing the TESS and Gaia
data. In the earlier [catalogue’s archived product labels](../data/derived/roberts-exposure.csv),
84 of 520 selected sources have at least one QLP row in sectors 100–104.
There are 122 including sector 99, which is only partly affected.
These are counts of labels. They cannot say how many other timestamps
were affected or whether any other classification would change. The
clock problem was already documented by the archive. No correction to
any external file or table was made here.
