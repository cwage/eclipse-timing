# One usable exposure of TIC 289095474

[Morning notes](../MORNING.md) · [Gaia test](absorption.md) · [Choices made in advance](north-plan.md) · [LAMOST spectrum](https://www.lamost.org/dr12/v2.0/medspectrum/fits/783810003)

**The extra night cannot decide which clock to trust.** Only the last
of three 20-minute exposures on 1 January 2020 gave a usable signal in
both colours. In blue, fitting a single broadened 7,600 K spectrum
puts it near +24 km/s, close to the prediction of +22. Two stars
moving at +78 and +6 can look almost the same when their light blends.

![Individual samples around H-alpha with both predictions and the temperature test](../figures/hi-north.png)

In the central ±655 km/s of the hydrogen line the largest gap between
the fitted predictions is **1.14%** of the median light in the window. The median
uncertainty of a sample is **7.45%**. Many samples can help resolve a
small difference. Here the answer depends on assumptions about the
stars too.

## How this visit turned up

The [archive search](../data/derived/hi-archive-matches.csv) covers the
four original targets. We checked LAMOST DR12 v2.0 within 21.6 arcsec,
[GAVO ObsCore](https://dc.g-vo.org/tap) within 36 arcsec, and pointing
centres in [GALAH DR4](https://www.galah-survey.org/dr4/the_catalogues/)
and [ESO](https://archive.eso.org/tap_obs/) in boxes extending 0.06°
in right ascension and 0.012° in declination. The counts labelled
`rows_36as` are restricted to the returned search areas. A blank row
says little about serendipitous sources on a wide detector. LAMOST
783810003 matches within 0.06 arcsec and has the same Gaia identifier.
The three [midpoints](../data/derived/hi-north-times.csv) from the
catalogue were within 60 seconds of those from the file.

| UTC, approx. | Signal to noise, blue / red | Catalogue, blue / red, km/s | Both arms, km/s |
|---|---|---|---|
| 11:19 | 3.4 / 4.3 | +610 / +201 | +269 |
| 11:42 | 4.4 / 5.0 | +293 / +171 | +240 |
| 12:05 | 12.5 / 12.4 | +342 / +30 | +30.5 ± 2.8 |

The catalogue gives +1.1 km/s from the combined exposures.
The wildly different velocities preclude treating that as a reliable
measurement. The [individual spectra](../data/derived/hi-north-spectra.csv)
for fibre 3 have no fibre flag. The combined mask 128 means
[near a very bright spectrum](https://www.lamost.org/dr12/v2.0/doc/mr-data-production-description).
Fibre 2 is bright. Its spectrum has some features in common with
the target. That alone cannot identify contamination.

## What the spectra say

Before using the fluxes and reported velocities, I recorded the
[velocities](../results/hi-north-predictions.csv) and the [line
shapes](../results/hi-north-shapes.csv) predicted from Gaia. The
primary test uses native detector samples in 50 Å blocks covering
4950–5350, 6380–6530 and 6600–6750 Å. It excludes H-alpha. Each
block gets its own constant and slope. The two arms each get one
nonnegative scale for all line depths. Both predictions use the
same weights from the inverse variances and a smoothed continuum.
The pair has about 20% of its predicted blue line contribution in
the faster component and 23% in red. These are model choices.

A positive entry below means the pair reduced the weighted sum of
squared residuals compared with the single profile. No conversion
to a detection significance is warranted.

| Data | Both arms | Main sensitivity |
|---|---:|---|
| Best exposure, archive masks | −0.98 | Blue −1.01 and red +0.02 before rounding |
| All three, archive masks | −5.28 | Includes the two very noisy exposures |
| Best, extra spike mask | −3.35 | Blue −3.37 and red +0.02 |
| All three, extra spike mask | −6.37 | Changes to −0.95 with equal weights |

I added the second mask after finding [unflagged narrow spikes](../results/hi-north-spikes.csv),
including one at 5277.64 Å about 41 quoted errors above its surroundings.
It discards samples more than six errors above a 31-sample median and
four samples to either side. This removes 35 blue and 3 red samples
from the comparison in the best exposure. Thresholds of five or
eight give almost the same answer there.

* [Same detector](../results/hi-north-offsets.csv). Among 12 selected
  controls, the median direct velocity minus the catalogue value was
  −0.96 km/s in blue and +0.16 in red for the 11 and 10 well-correlated
  spectra in that exposure. Applying those offsets gives −3.41.
  Adding the [neighbour’s spectrum](../results/hi-north-neighbours.csv)
  as an extra term gives −3.86.
* [Atmosphere and line choices](../results/hi-north-test.csv).
  Dropping the magnesium region gives −1.41. Varying the two
  temperatures at solar composition can **reverse the preference**.
  A single profile with [free velocity and width](../results/hi-north-velocity.csv)
  gives +23.5 and +25.1 km/s in blue before and after spike masking.
  The weaker red lines alone do little to constrain the velocity.
* [Separating the effects](../results/hi-north-shifts.csv). Two Gaia
  fits predict separations of 72 and 63 km/s. Their difference in
  score is 16.93 in favour of the first when both sets of shapes
  are calibrated on all 39 dates. Changing only the separation
  accounts for 2.50. Calibrating the alternative on the same 27
  dates used for its orbit reduces the original 16.93 to 4.00.
  Allow a common velocity shift and change the blend and only 0.05
  remains. With those freedoms the gap between one and two profiles
  is 0.07, despite the extra flexibility for two.
* [Noise tests](../results/hi-north-simulation.csv). I added back
  residuals with random signs per 20 Å interval to each fixed
  template in turn. In 20,000 draws per assumption the original
  masks picked the injected single profile 61% of the time and
  the pair 64%. With spike masking this rose to 86% and 83%.
  The calculations assume a correct template and wavelength
  calibration. Those rates describe the simulation only.

## A line kept separate

For [H-alpha](../results/hi-north-hydrogen.csv) I took the PHOENIX
shape around vacuum 6564.614 Å out to ±1,300 km/s. Each model gets
a quadratic baseline and a fitted depth. The best exposure reduces
the weighted squared error from the smooth baseline by 432.73 for
one profile and 430.57 for two. Letting the forecasts slide together
gives optimal offsets of −8 and −4 km/s respectively. Both prefer
zero offset when the entire night is used. Omitting the central sky
region leaves the comparison inconclusive. See the [control fibres](../results/hi-north-hydrogen-control.csv).

The eclipse timing swing in TESS stands on its own. A spectrum at
this one phase cannot tell us whether the much longer change in
distance has the sign inferred from [three broad Gaia visits](../docs/widths.md).
The [2027 predictions](../results/predictions-profiles.csv) stay as written.
