# Two spacecraft saw the same eclipsing pair

[Morning notes](../MORNING.md) · [Full figure](../figures/hi-history.png) · [One of the images](first-four.md) · [Test order](README.md)

**The eclipses of TIC 350100733 are in the STEREO archive.** For
2007–10, the dips fall **32½ minutes late** from one spacecraft and
**33½ minutes late** from the other. That comparison leaves out the
2008 visit used to develop the measurement. In 2024–26 the dips fall
about **15 minutes early**. All three numbers use the same reference
period, 1.371458987 days, and the same reference TESS eclipse.

![Three average eclipses and the times of five groups of visits](../figures/hi-history.png)

Read the orange lines as zero. The cameras took a measurement roughly
every 40 minutes. The dots combine different eclipses into 16-minute
bins. The fitted times use the original measurements. The last two
curves show why the drift itself tells us little about its cause.
**A fixed period just 0.57 seconds shorter** can account for most of
it. An orbit carrying the pair toward and away from us can also fit.

The [Kepler and TESS times](three.md) give a more sensitive comparison.
The simple shorter period misses those precise times. The STEREO
measurements help establish the earlier history of this known system.
They cannot separate the two explanations on their own.

## What changed over the years?

| Start years | Visits | Frames | Profile fit | Small aperture | Leave one visit out, profile fit |
|---|---:|---:|---:|---:|---:|
| 2007–10 | 7 | 4,026 | +33.0 | +33.5 | +32.0 to +34.0 |
| 2011–14 | 7 | 3,905 | +17.0 | +12.0 | +14.5 to +18.5 |
| 2016–19 | 5 | 2,948 | +4.5 | +6.0 | +1.5 to +6.5 |
| 2020–22 | 3 | 1,789 | +7.0 | 0.0 | +4.5 to +11.5 |
| 2024–26 | 3 | 1,714 | −14.5 | −15.5 | −17.5 to −11.5 |

Minutes relative to the reference. Positive means late. The two
columns use the same images, first fitting the stars together and
then summing light in a small circle. Counts refer to the first
method. The ranges show the effect of leaving out one whole visit
at a time. They omit shared errors. The year groups were chosen
after seeing the individual measurements.

**Where this gets shaky.** The last three B visits alone give
+43½ minutes by one method and +10½ by the other. B14, in February
2014, has no convincing dip at the predicted time. Its strongest
feature is hundreds of minutes away, in different directions in the
two reductions. It stays in the comparison. Some other individual
visits also peak elsewhere when searched over an entire orbit. Check
[all the peaks](../results/hi-delays.csv) before trusting any one time.

## The test at predicted times

I started with **15,976 images** from two heliospheric
cameras. Of 27 crossings, the partial 2023 visit failed the minimum
coverage rule after external image flags. The first method kept
14,984 measurements from the other 26. I set one crossing, A08,
aside for development. The 14 remaining 2007–14 visits were the
original test. I added the later visits after inspecting the first
four A results. [What was fixed when](README.md#timing-test-plan).

Here the TESS times and Gaia orbit shape set the expected centre. The
depth is fitted at that centre, with no adjustment to the time in
STEREO. Each error below assumes the fitted noise and eclipse shape.

| Sample | Visits | Frames | Deep eclipses sampled near centre | Depth in profile fit | Depth in small aperture |
|---|---:|---:|---:|---:|---:|
| A, original test | 7 | 4,071 | 86 | 3.48 ± 0.31% | 3.59 ± 0.36% |
| B, original test | 7 | 3,860 | 75 | 3.07 ± 0.49% | 3.15 ± 0.43% |
| Original test together | 14 | 7,931 | 161 | 3.36 ± 0.26% | 3.41 ± 0.27% |
| A, later visits | 11 | 6,451 | 134 | 2.70 ± 0.28% | 3.16 ± 0.31% |

“Near centre” means within 0.01412 orbit, about 28 minutes.
The original TESS clock alone still recovers a 2.40 ± 0.26% dip in
the original test. A wrong period can put the window partly off the
dip. A change in fitted depth across rows need not mean the eclipses
have changed.

I shifted the orbital phase of each visit independently 100,000 times.
For each draw all six original clocks shifted together within a visit.
None of the six gave as strong a match as the unshifted wide model
in the original test, or for A and B tested separately. This checks
for a dip at a predicted phase. It does **not** measure the odds that
the wider orbit is correct. The field and period were known in advance.
No assumption that the 161 eclipses were independent is required.

### Does the dip belong to this star?

The two bright neighbours gave +0.03 ± 0.14% and −0.06 ± 0.12% in
the profile fit. Changing how I remove detector position and slow
brightness changes moves the target result from 3.36% to 3.32–3.65%.
[TESS also locates the missing light](first-four.md#where-does-the-light-go)
within a few arcseconds of the target.

I added artificial eclipses to the images, at three other phases,
and repeated the photometry. With a deliberately broader artificial
star, the median recovery of an input 3.5% dip was 3.36% in profile
fits and 3.43% in apertures. The median spurious dips on the target
from 2% dips in the neighbours were all below 0.1 percentage point
in absolute value after a full refit. The exceptions matter. At B14,
a 3.5% dip on the target came back as 2.28% in the profile fit. In
B09, refitting the aperture data after injection changed the estimate
at a neighbour’s phase by 1.07 points. Recomputing the sky on four
whole image sequences still recovered median target dips of 3.23%
and 3.46%. [Injection results](../results/hi-injection.csv) ·
[Full sky check](../data/derived/hi-sky-injection.csv).

### The faint dip halfway round

After fitting out the deep dip separately in every visit, a second
dip appears at half a turn. In the original test it measures only
**0.47 ± 0.27%** or **0.39 ± 0.28%**. The later visits give
0.63 ± 0.28% and 0.36 ± 0.31%. Combining every visit, including A08,
gives 0.53 ± 0.19% and 0.38 ± 0.20%. Half a turn gives the strongest
remaining signal in the first method and ranks tenth in the second.

In the original test, 3,806 and 10,975 of 100,000 phase shifts did
as well or better. I sampled phases 0.1–0.9 after removing the
primary, keeping the predicted phase fixed in the real comparison.
This check followed an inspection of all phases for the primary.
I’d call the secondary **tentative in STEREO**. It’s much easier to
see in [TESS and Kepler](size.md).

## Can we tell which clock is right?

The original test used six fixed predictions. The first three used
the original TESS clock, a new constant period from TESS, and a
delay shaped by Gaia’s wider orbit with its amplitude fitted to
the three TESS visits. The other three connected the reference
TESS eclipse to the 1980s velocities using a fixed period, with
the estimated cycle count and one turn either way.

At a fixed 3.5% depth the wide model beats the reference in 14 of 14
visits by the first extraction and the refitted TESS line in 11.
A seventh comparison, the shorter period estimated on A07–10,
is almost tied with the wide prediction. The latter wins 8 of 14
by either method. Several of the original visits helped choose that
shorter period. In the 11 later visits the wide model wins only
3 or 4, and resampling whole visits gives differences of both signs.
The shorter clock misses the three TESS visit medians by **143 s RMS**.

### B as a separate test

After examining A, I saved four [further predictions](README.md#forecast-from-three-observing-seasons)
before extracting B. They use the 2017 Kepler timing and two TESS
seasons. Here both the line and the wide model use those same three
dates, so the constant period is better constrained. For B07 the
straight line predicts +23 minutes, Gaia’s velocity scale gives +25
and the quadratic through the three dates gives +60.

| Prediction compared with the new straight line | Visits better, profile | Gain, profile | Visits better, aperture | Gain, aperture |
|---|---:|---:|---:|---:|
| Gaia velocity scale | 6/7 | +4.23 | 4/7 | +2.59 |
| Scale fitted to the three times | 6/7 | +3.95 | 4/7 | +2.43 |
| Quadratic through the three times | 3/7 | −2.77 | 2/7 | −14.47 |

Gain is the decrease in weighted squared residuals across all
measurements at a fixed 3.5% depth, allowing for nuisance terms.
The Gaia model’s total advantage survives omitting any one visit,
but it is small. Flip the signs of the seven differences in all
128 ways. **10** choices for the profile fit and **26** for the
aperture give at least as large an absolute total. With a separate
nonnegative depth in each visit those counts become 36 and 60.
This check assumes symmetric independent differences. Correlated
errors and the small sample limit it. I would keep this as modest
support. The two reductions share the images.

### Back to the 1980s

The old [Fleming velocities](../docs/fleming.md) suggest a shift of
+0.107 orbit. A quadratic through that shift and the three TESS visits
fits the STEREO data reasonably well. This is a different quadratic
from the one in the B table. The two alternatives one turn away
predict dips in the wrong places. At a fixed 3.5% depth they both
do worse than putting in no dips at all.

Working in the other direction, a quadratic estimated from the first
four A visits and TESS predicts +0.097 or +0.106 turn at the old
epoch. It’s tempting to read a period derivative into that agreement.
But the curve was suggested by the early A data. Include the Gaia
velocity delay as well, and the reverse predictions move to +0.056
and +0.067. The independent [2017 K2 comparison](k2.md) also prefers
the Gaia velocity prediction over the simple historical quadratic.
**I would leave the 1980s cycle count and any steady change in period
open.** A quadratic can approximate part of a longer variation.

Two older catalogue leads gave no usable timing here. The
[NSVS entry](../data/derived/hi-old-surveys.csv) has 99 good points
listed, but the export returned zero. The Tycho entry lists 77
measurements with large scatter and no indicated photometry annex.
These are gaps in the retrieved data.

## Reproduction

The [archive and test log](README.md) records the observing windows,
phase choices, exclusions and the order of analysis. The largest
difference between the spacecraft positions projected from the headers
and from JPL is 0.037 seconds rounded up. The midpoint differs from
the average of start and stop by at most 0.0005 seconds. These are
internal comparisons of time conventions. They do not validate
absolute timing to a millisecond.

* [Coverage](../results/hi-coverage.csv), [measurements by clock](../results/hi-fixed.csv),
  [profiles](../results/hi-epoch-bins.csv) and [grouped times](../results/hi-epochs.csv)
* [Depths](../results/hi-aggregate.csv), [random phases](../results/hi-null.csv),
  [whole-visit comparisons](../results/hi-paired.csv) and [secondary](../results/hi-secondary.csv)
* [Reserved visits](../results/hi-transfer-visits.csv), [totals](../results/hi-transfer-results.csv)
  and [paired signs](../results/hi-transfer-contrasts.csv)
* [Quadratic schedules](../results/hi-history-clocks.csv), [sensitivity](../results/hi-history-sensitivity.csv),
  [flux comparison](../results/hi-history-test.csv) and [velocities](../results/hi-history-velocities.csv)
* [Photometry](../src/eclipsetiming/hi_phot.py), [phase tests](../src/eclipsetiming/hi_compare.py),
  [grouping](../src/eclipsetiming/hi_epochs.py), [secondary](../src/eclipsetiming/hi_secondary.py)
  and [figure](../src/eclipsetiming/hi_history_figure.py)
