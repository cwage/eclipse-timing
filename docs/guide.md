# Reading guide

[Overview](../README.md) · [Plot index](#plot-index) · [Illustrated notes](../MORNING.md) · [Reproduce the analysis](reproduce.md)

## Which star?

The TESS Input Catalog number (TIC) is the key used in the files.
A sector is an observing run. Several consecutive sectors can form one season.

| TIC | Main question | Where to start |
|---|---|---|
| 33445288 · TYC 6431-1534-1 | What makes the star in the clip blink? | [Original measurements](original.md) |
| 360951739 | Do the eclipse times follow a wider orbit? Are the dips getting wider? | [Timing](early.md) · [Spectra](../stereo/slow.md) · [Shape](depth.md) |
| 289095474 | Why are the eclipses minutes away from a constant clock? | [December 2023](early.md) · [Which spectrum belongs to which star?](../stereo/north.md) |
| 350100733 · 1E 1022.6+1121 | How far back can the signal be followed? | [Historical spectra](fleming.md) · [STEREO](../stereo/results.md) · [Brightenings](../stereo/flash.md) |
| 135422623 · HD 108526 | What can three seasons tell us? | [Coverage](methods.md) · [Planned test](../MORNING.md#a-test-with-new-light) |
| 364112579 · ASAS J191544−7623.4 | How much does the telescope's clock matter? | [Retiming archived data](roberts.md) |

## Evidence by question

| Question | Evidence |
|---|---|
| What was the star in the clip? | [TIC 33445288](original.md) and [its light and motion](../figures/tic-33445288.png) |
| Could an early clock predict the rest of the archive? | [First three seasons only](early.md), [the figure](../figures/early.png) and [181 individual eclipses](reproduce.md#offline-viewers) |
| Can the eclipse times tell us how long the wider orbit takes? | [TESS alone](free-period.md), [the interactive comparison](reproduce.md#offline-viewers) and [a test using spectra](free-period-spectra.md) |
| Why did a shorter period appear after dropping the first season? | [What one point per run leaves out](free-period.md#what-one-point-per-run-leaves-out) |
| How much of the short orbit can we measure? | [Size, motion on the sky and the midpoint test](inner.md) |
| What did TESS actually see? | [Images and eclipse depths](../figures/fields.png) and [how the measurements work](methods.md) |
| Which clock predicts better? | [The two main stars](../figures/timing.png), [what the masses would mean](physical.md) and [the velocity disagreement](intervals.md) |
| Is the slow star visible outside calcium? | [The iron line](../figures/hi-iron.png), [29 separate measurements](../stereo/absorption.md), [period search](../stereo/slow.md) and [a LAMOST visit to the other field](../stereo/north.md) |
| Can the spectra predict the timing? | [Gaia-only fits](spectra.md), [the three influential dates](../figures/three-visits.png) and [line widths in other fields](widths.md) |
| Was there a timing problem in the archive? | [Calibration](clock.md) and [repeating a published test](roberts.md) |
| What made one eclipse look early? | [Real exposures and extra light](excess.md) |
| What else varies in these fields? | [A 24-hour signal](variation.md), [a change during eclipse](visibility.md) and [a moving wave](hd268852.md) |
| Did the eclipse itself change? | [Changes in width and depth](depth.md), [models and limitations](depth.md#what-the-models-can-explain) and [colour checks](depth.md#colour-and-distance) |
| What happened in the wider search? | [The 159-star comparison](survey.md) and [a pre-TESS prediction](hpaur.md) |
| How far back do the observations go? | [1980s spectroscopy](fleming.md) and [2006–08 SuperWASP](../figures/wasp.png) |
| Can other telescopes see the same dips? | [WISE infrared observations](../stereo/infrared.md), [Kepler in 2017](../stereo/k2.md) and [STEREO since 2007](../stereo/results.md) |
| Can we see the other star in a spectrum? | [LAMOST velocities](../stereo/lamost.md), [hydrogen](../stereo/hydrogen.md) and [possible sizes](../stereo/size.md) |
| Can we separate the long orbit from a wrong period? | [One picture using three dates](../stereo/three.md) and the [record of the checks](../stereo/README.md) |
| Which tests were decided in advance? | [Analysis order and file digests](decisions.md) and [2027 forecasts](../results/predictions-2027.csv) |

## Plot index

Each link opens the full PNG. The light curves, field images and
spectra come from observations. Smooth curves and paths show models.

| Target or comparison | Figures |
|---|---|
| 33445288 · star in the clip | [One orbit in brightness and velocity](../figures/tic-33445288.png) |
| Two timing targets | [Nine later visits](../figures/early.png) · [All 19 visits](../figures/timing.png) · [Spectral predictions](../figures/transfer.png) |
| Periods from TESS alone | [Search both stars](../figures/free-period-scan.png) · [Six medians and 105 eclipses](../figures/free-period-medians.png) · [Compare with Gaia](../figures/free-period-orbit.png) · [Check 29 spectra](../figures/free-period-spectra.png) |
| 360951739 | [Moving iron line](../figures/hi-iron.png) · [RAVE observation](../figures/hi-rave.png) · [Sector 100 clock](../figures/clock.png) |
| 289095474 | [Three influential spectra](../figures/three-visits.png) · [Hydrogen line](../figures/hi-north.png) · [24-hour variation](../figures/variation.png) · [Variation through eclipse](../figures/visibility.png) |
| 350100733 · timing | [1980s spectra](../figures/fleming.png) · [19 years of STEREO](../figures/hi-history.png) · [First four visits](../figures/hi-first.png) · [Neighbouring stars](../figures/hi-where.png) |
| 350100733 · Kepler and TESS | [Kepler pixels](../figures/hi-k2.png) · [Three dates](../figures/hi-three.png) · [Brightenings](../figures/hi-flash.png) · [Drifting wave](../figures/hi-orbits.png) · [Timing bias](../figures/hi-wave.png) |
| 350100733 · components | [Magnesium](../figures/hi-mrs.png) · [Hydrogen](../figures/hi-halpha.png) · [Two possible eclipse geometries](../figures/hi-shape.png) |
| 135422623 · HD 108526 | [SuperWASP observations](../figures/wasp.png) |
| 364112579 | [Effect of correcting the clock](../figures/recheck.png) · [Light during an unusual eclipse](../figures/excess.png) |
| Additional fields | [302133881](../figures/published.png) · [HP Aur](../figures/hpaur.png) · [HD 268852](../figures/activity.png) |
| Across systems | [TESS fields](../figures/fields.png) · [Spectra](../figures/spectra.png) · [Line widths](../figures/width.png) · [Intervals between eclipses](../figures/intervals.png) · [Infrared eclipses](../figures/hi-wise.png) |

## How to trace a result

The [original four fields](../data/reference/README.md) led to the
[main investigation](decisions.md). The [STEREO notebook](../stereo/README.md)
records the follow-up searches in roughly the order they happened.
The [sources](sources.md) give archive names and prior work.

The [fitted results](../results/) and [input measurements](../data/derived/)
are CSV files. BTJD means barycentric Julian date on the TDB time scale
minus 2,457,000. Signed timing errors are observed minus predicted. A
positive value means the eclipse arrived later than predicted.
