# The same eclipses in infrared

[Morning notes](../MORNING.md) · [Timing predictions](../docs/early.md) · [Test order](README.md#infrared-check-for-the-four-original-tess-fields)

**WISE saw less infrared light at the predicted times in three fields.**
TIC 289095474 has the clearest coverage. The spacecraft caught 19
different deep eclipses near their centres over 17 visits. The two
bands give a dip of about 3% and 2%. The period, phase and duration
here came from optical data.

![Individual WISE fluxes and prediction differences with each infrared visit set aside](../figures/hi-wise.png)

The first two columns show individual observations close to the
predicted deep eclipse. The curves have the optical shapes and a
depth fitted in each infrared band. Each visit has its own zero
point. The orbital waves and the other dip are estimated on the other
visits when plotting the dots. Triangles mark off-scale points. The
right column tests how much better the changing clock does than a
constant period at predicting the brightness. A dot below zero favours
the constant period.

## How many points fall in the dip?

W1 and W2 are centred near 3.4 and 4.6 microns. A point is near the
centre if the prediction has reached half its maximum depth. Entries
in each pair of columns are W1 and W2. The quoted errors use residuals
grouped by visit. They omit uncertainty in shape, calibration and
timing.

| TIC | Usable exposures | Near centre | W1 loss | W2 loss | Stricter cuts, W1 and W2 |
|---|---:|---:|---:|---:|---:|
| 360951739 | 359 / 359 | 15 / 15 | 1.53 ± 0.81% | 3.70 ± 0.58% | 2.69 / 3.56% |
| 289095474 | 334 / 335 | 19 / 19 | 3.07 ± 0.62% | 2.17 ± 0.34% | 2.76 / 2.19% |
| 350100733 | 164 / 159 | 4 / 3 | 4.68 ± 0.82% | 6.18 ± 1.09% | 5.10 / 5.55% |
| 135422623, HD 108526 | 207 / 208 | 9 / 9 | −0.13 ± 2.68% | 2.20 ± 0.95% | too few / 1.89% |

**The colour differences are uncertain.** Removing suspect measurements
almost doubles the W1 depth in TIC 360951739. TIC 350100733 has very
few points at minimum. One visit accounts for 32% of the W2 information
in its original depth fit. For HD 108526, 192 of the 207 W1 measurements
have at least one saturated pixel. W2 gives a hint by itself.

For each star I shifted the primary eclipse to a random phase in each
visit, keeping the W1 and W2 shifts together, and rescored it 20,000
times. The combined score at the predicted phase exceeded every shifted
trial for each of the first three fields. The fourth had 4,163 trials
at least as high. With a plus-one correction and a factor of four for
the targets, the first three reach the resolution of this comparison
(0.00020 each). This test checks alignment against phase shifts under
the assumed nuisance model. It keeps the half-cycle term fixed.
It gives no probability for any particular physical interpretation.

[Depth fits](../results/hi-wise-test.csv) · [Stricter selection](../results/hi-wise-strict.csv) · [Individual visit contributions and omissions](../results/hi-wise-visits.csv) · [Shift tests](../results/hi-wise-null.csv)

## Can WISE distinguish the clocks?

Only weakly. In this later comparison, I set aside each visit. I used
the others to fit nonnegative depths and two harmonics of the short
orbit. The test observations supplied only a local zero point for each
model and band. The predictions use the same measurements. Positive
gain means a smaller sum of squared residuals divided by the reported
fractional variances. The last column is the central 95% of 20,000
resamples of visit gains, keeping both bands together.

| TIC | Visits with lower error | Change in total weighted error | Gain | Resampled gain |
|---|---:|---:|---:|---:|
| 360951739 | 17 / 22 | 1.73% lower | +25.09 | −2.94 to +53.93 |
| 289095474 | 14 / 23 | 1.32% lower | +10.36 | −1.43 to +24.34 |
| 350100733 | 12 / 22 | 0.06% lower | +0.33 | −2.51 to +3.28 |
| 135422623 | 9 / 18 | 0.37% higher | −17.48 | −63.91 to +22.90 |

For TIC 289095474, two early visits supply 7.80 of the gain of 10.36.
Keeping the secondary at the same dates for both clocks leaves 5.27.
The two-profile prediction also beats the single-profile prediction
by 20.53, or 8.00 on unsaturated NEOWISE alone. For TIC 360951739 the
gain over a single profile changes from +8.37 to −1.62 on the stricter
selection. The model comparison was added after the first depth fits.
The held visits share training data and the resampling treats their
scores as fixed. I would rely on TESS for the timing.

[Results by selection, model and band](../results/hi-wise-scores.csv) · [Held visits](../results/hi-wise-held.csv) · [Points in the figure](../results/hi-wise-points.csv)

## Inputs

- [AllWISE single exposures](https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec3_1a.html) and [NEOWISE detections](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_1a.html) via NASA/IPAC IRSA. I used the frame MJD as UTC. For NEOWISE I subtracted 1.57 seconds before MJD 57196.47882488 and 0.57 second thereafter. I converted to TDB and added the projected barycentric light time of Earth's centre. That approximation drops the much smaller displacement of the satellite around Earth.
- [Search and quality masks](../src/eclipsetiming/hi_wise.py) · [Source counts](../data/derived/hi-wise-coverage.csv) · [Single-exposure measurements](../data/derived/hi-wise.csv). Search radius 5 arcseconds. Keep the closest match within 2 arcseconds per frame. Require a finite magnitude, positive error below 0.10 mag, positive image quality and separation from the South Atlantic Anomaly. The standard sample also requires the highest image quality factor, clear artifact and Moon flags and at least five usable measurements in that visit and band. A gap of ten days starts a new visit. The stricter cut is detailed in the [analysis record](README.md#infrared-timing-and-robustness).
- [Depth and phase calculations](../src/eclipsetiming/hi_wise_test.py) · [Clock comparisons](../src/eclipsetiming/hi_wise_clocks.py). The first two fields use the [early TESS and Gaia forecasts](../results/early-clocks.csv) with two spectral profiles. TIC 350100733 uses the velocity scale and [three dates](three.md). For HD 108526 the wide model comes from four TESS sectors. The comparison holds each alternative clock fixed throughout.
