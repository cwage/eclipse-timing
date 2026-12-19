# The 24.31-hour variation in TIC 289095474

[Morning notes](../MORNING.md) · [Full figure](../figures/variation.png) · [Analysis order](decisions.md#2026-12-19--catalogue-frequency-check)

**A rise and fall of about 0.25% peak to peak persists after the binary’s
20.58-hour light curve is removed.** It repeats in the TESS aperture.
A pulsation, rotating surface features or another unresolved source could
produce extra variation. We cannot name a mode, identify a particular star
or establish discovery priority.

A [later check during the eclipses](visibility.md) found a change near
the deeper one. Its size depends on the background and eclipse shape.

![The light variation, spectral window and corresponding pixel fits in 11 TESS sectors](../figures/variation.png)

## How it came up

[Kliapets et al. (2025)](https://arxiv.org/abs/2511.20908) listed the
source as a g-mode candidate. The [three catalogue measurements](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FA%2BA%2F703%2FA240%2Ftable3&GaiaDR3=560038622728260864)
in sectors 18, 19 and 25 give **2.32973–2.33220 cycles per day**.
Twice the binary frequency is 2.33275 cycles per day. The differences
exceed the quoted formal errors, yet span only 0.013–0.077 of the
inverse observing duration of a single visit. That scale alone cannot
decide whether two physical signals exist.

The orbital light curve naturally produces power at twice its frequency
because there are two dips. I fitted a quadratic trend and the first two
orbital harmonics in each sector. The median semi-amplitude of the second
harmonic falls from 0.640% to 0.286% when samples within three fitted
Gaussian widths of either eclipse are omitted. Its remaining minima are
within 0.008 cycle of conjunction. Distortion of the stars could contribute.
The [mask and pipeline checks](../results/variation-visits.csv) therefore
leave a possible binary contribution to the published peak.
The extra frequency below is **a separate signal**.

## What TESS measures

1. With the eclipse windows omitted and four orbital harmonics removed, the
   strongest remaining peak was at 0.974–0.992 cycles per day in **each of
   eleven sectors**. This initial search covered 0.3–5 cycles per day,
   excluding frequencies closer than 2 divided by the sector duration
   to an orbital harmonic.
2. Using all 64,145 accepted samples without an eclipse mask, I fitted
   a quadratic and 25 orbital harmonics separately to each sector. The
   phases include the TESS + Gaia timing correction. Searching the
   residuals over 0.1–12 cycles per day gave **0.987081 cycles per day**,
   or about 24 h 19 min. The fitted semi-amplitude is 0.125%. It varies
   among visits. The period at the maximum is a useful working value.
   Its printed digits do not measure the accuracy of a stellar clock.
3. Masking both eclipses again, or using [TESS-SPOC](https://archive.stsci.edu/hlsp/tess-spoc)
   SAP and PDCSAP instead of the custom aperture, puts the strongest peak
   at 24.3140–24.3145 hours. All reductions share the images.
4. Searching again without one of seven seasons at a time returned
   24.3129–24.3146 hours. Predicting that season with the fitted sine wave
   from the other seasons reduced residual sum of squares by 3.0–22.3%.
   The search interval was 0.3–5 cycles per day. The binary template and
   trend were fitted within each visit, including the omitted visits,
   and the signal was noticed using all the data. This tests repeatability.
   There is no blind discovery probability here.

[Catalogue comparison](../results/variation-catalogue.csv) · [Search peaks](../results/variation-peaks.csv) · [Omitted seasons](../results/variation-validation.csv) · [Phases](../results/variation-phase.csv)

## What could fool us?

**Aliases.** The observations contain long gaps. A single sine wave
sampled at the actual times produces side peaks at 0.98159 and 0.99257
cycles per day with about 72% of the central power. The data show 69%
and 74%. We should count these three peaks as one candidate. The
normalized power is 0.175 at the main peak, 0.025 at one solar day
and 0.002 at one sidereal day. This test does not exclude more closely
spaced modes or changing phase. [Window](../results/variation-window.csv)
and [candidate periods](../results/variation-clocks.csv).

**Pointing and sky.** I fitted the sine and cosine to every pixel,
together with the binary template and trend. I then projected both onto
the phase of the signal measured in the aperture. Without further controls
all 11 peaks lie inside the aperture, but the centre can shift nearly a
pixel relative to the eclipse. For the second pass I matched quality-zero
SPOC exposures within ten seconds. I added the two pointing corrections,
their squares and product, and both background estimates to the fit.
The eclipse maps use the same retained exposures. The in-phase peak is
now inside the aperture in 10 of 11 sectors. In those ten, the centroid
is within 0.134 pixel of the eclipse centroid. In sector 18 the largest
amplitude occurs near a corner, 1.958 versus 1.943 electrons/s in the
aperture. Changing the cuts and adding pointing terms both affect the
second pass. The fitted signal still peaks close to the target in
multiple orientations. A TESS pixel spans about 21 arcseconds. Close
blends are unresolved. [First maps](../results/variation-location.csv)
and [controlled maps](../results/variation-controlled.csv).

**Biasing the eclipse times.** Subtract a sine wave either globally
or with coefficients fitted separately in every sector, then remeasure
all 501 windows. The largest shift in a sector’s median deep time is
0.81 s. The grouped timing error with the orbit included changes from
20.86 s to 21.02 or 20.97 s. The new signal does little to explain the
large timing swings. [Summary](../results/variation-impact.csv) and
[per-window results](../results/variation-retimed.csv).

## Other telescopes

I projected the TESS sinusoid onto each external series, holding its
phase and frequency fixed. Both the trial wave and the fluxes had a
constant and four orbital harmonics removed after masking three template
widths around both dips. Positive gain means that subtracting the fixed
TESS prediction reduces squared errors. The last column instead allows
one signed amplitude multiplier and shows central 95% ranges from
3,000 resamples of 14-day blocks.

| Series | Retained points | Fixed gain | Fitted scale and range |
|---|---:|---:|---:|
| Gaia G | 67 | 5.99% | 0.69 [0.15, 1.26] |
| ASAS-SN V | 316 | 0.88% | 0.76 [−0.22, 1.81] |
| ASAS-SN g | 1,081 | 0.84% | 1.38 [0.04, 2.69] |

The [Gaia test](../results/variation-gaia.csv) refits the orbital harmonics
inside each draw. The [ASAS-SN test](../results/variation-asassn.csv) holds
the initial subtraction fixed. The intervals condition on the TESS fit
and the chosen treatment of other variability. Gaia G improves for all
four full TESS reductions and for six of seven fits omitting one season.
Leaving out sectors 85 and 86 changes the Gaia gain to **−0.46%**.
All seven omitted-season fits give small positive gains in both ground
bands. One nearby alias does better in V alone. The instruments have
different passbands, time sampling and sources of noise. This is
supporting evidence, with no secure independent period measurement yet.
[All transfers, including failures](../results/variation-transfer.csv).

The [analysis](../src/eclipsetiming/oscillation.py) uses BTJD and a sine
phase origin at BTJD 3000. Its working prediction in percent is
0.0337344 sin θ + 0.120571 cos θ, with θ = 2π × 0.987080876 × (BTJD − 3000).
The [pixel calculation](../src/eclipsetiming/variation_maps.py),
[remeasurement](../src/eclipsetiming/variation_tests.py) and
[phase transfers](../src/eclipsetiming/variation_transfer.py) preserve
the choices in this note.
