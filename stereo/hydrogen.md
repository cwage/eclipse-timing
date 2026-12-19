# Is the faint star visible in hydrogen?

[Morning notes](../MORNING.md) · [The bright star’s speed](lamost.md) · [Where the prediction came from](faint-lines.md)

**Possibly.** In three visits to TIC 350100733, a little extra light
appears inside a broad dark line. It changes position in the direction
expected for the fainter star in the eclipsing pair. The extra light
has a better claim to being real than we have to knowing its source.

![H-alpha line profiles and the differences between nights](../figures/hi-halpha.png)

Look at the right column. The orange marks come from a search **outside
this hydrogen line**. Then I let each night put a feature wherever it
fit best. The green triangles mark those positions. The line never rises
above the surrounding spectrum. Here, “extra” means only that less
light is missing than on the other two nights.

[See how different sizes fit the same eclipse](size.md) and what the
proposed velocities would imply for the stars.

## What we see

Both columns hold the bright star at zero. Each row is one night.
The horizontal scale is a Doppler velocity, with positive numbers
for longer wavelengths. The last column repeats the measurement
after removing spectral changes shared with ten comparison stars.

| UTC night | Spectra | Expected | Best match | After field correction |
|---|---:|---:|---:|---:|
| 2023 Nov 24 | 2 | −160 | −135 | −153 |
| 2023 Nov 30 | 3 | +227 | +230 | +220 |
| 2024 Apr 24 | 3 | +80 | +90 | +88 |

All speeds in the table are in km/s **relative to the bright star**.
A single feature spans many tens of km/s. The fitted centres are
approximate. The velocities in the [other figure](../figures/hi-mrs.png)
are relative to the Sun.

The individual exposures are informative. In April, while the bright
star moved 8.8 km/s farther into the red in the LASP measurements,
the excess shifted from about +96 to +88 km/s relative to the Sun.
The forecast was +93 to +73. The direction agrees. The size is
uncertain. In November the middle exposure on the 30th gives a
better match near the bright star than at the predicted location.
There are three independent nights at most.

## Where the orange marks came from

I found a weak match to cool stellar absorption lines in the
blue spectrum. I used its orbital speed amplitude of **155 km/s**
to calculate a velocity at each exposure. It uses the TESS clock
and the Gaia velocity model, with the short orbital velocity
reversed relative to the bright star. The blue match is sensitive
to field correction. Gaia has a weak match over a broad speed range.
[That search and its failure cases](faint-lines.md) are separate from
the measurements here.

The paired and template searches left out H-alpha. After inspecting
a few samples across its profile, I tested the proposed track and
searched both directions. The best amplitude is about **148 km/s**
with or without correcting for the field. Changing the width of the
trial feature, the correction for the line core, or the velocity used
to align the bright star gives **143–153 km/s** across those versions.
Leaving out one night at a time widens the range to **123–168**.
These ranges describe sensitivity to analysis choices. They are
not confidence intervals.

## A two-night prediction

Use two nights to estimate a common line shape and the strength
of a travelling excess. Predict the third without fitting the size
of that excess again. Each model gets the same freedom in continuum
slope, baseline and central absorption depth on the test night.
Smaller errors are better. Units are percentage points of the
surrounding intensity, root mean square across the profile.

| Night left out | Common profile | Excess at 155 km/s | Speed fitted on two nights |
|---|---:|---:|---:|
| Nov 24 | 1.22 | **0.78** | 0.87 |
| Nov 30 | 1.21 | **1.08** | 1.30 |
| Apr 24 | 1.54 | **1.16** | 1.16 |

The prediction with the speed fixed improves all three nights, including
after field correction and when allowing the line core to tilt or change
width. Letting the other two nights set the speed again hurts Nov 30
in the original extraction. This is an internal check. The speed was
suggested by other wavelengths in these same exposures.

## Other explanations checked

- **Atmosphere or fixed line.** A fixed wavelength in the Sun’s
  frame, or one following the Earth’s approximate velocity, gives
  a poorer fit. In a two-night prediction with just a central-depth
  change allowed, neither improved any of the three nights. A
  single feature following a rotating surface at 65 km/s improved
  one. More complicated variations of the bright star remain possible.
- **Other stars.** In ten other fibres observed simultaneously, none
  gave as strong a positive match at the predicted velocities. One
  control has a larger peak if allowed to choose its own speed. Two
  of the original 12 comparisons were excluded from this line check
  because they had over 100 marked samples in at least one spectrum.
- **Other wavelengths.** Move the same test along the red spectrum
  from about 6335 to 6775 Å in 0.25 Å steps, staying at least 20 Å
  from H-alpha. At fixed speed, none of 1,602 positions matched
  the hydrogen score. With free speed, five had higher unscaled
  scores, 16 after field correction. None had a larger normalized
  correlation in either version. These windows heavily overlap
  and sample other lines of different strength. These counts
  cannot give a false-alarm probability.
- **A different date.** In the 18 December 2017 low-resolution
  spectrum, the forecast places a feature 211 km/s to the blue of
  the primary. Including it improves residuals from 0.91% to 0.79%
  at nominal resolution. A free search puts the excess only
  80 km/s to the blue. Letting the central shape tilt gives
  0.46% without and 0.50% with the feature. Only 13 red samples
  fall in this fitting window. **2017 is inconclusive.**

## What it might be

In active binaries, light from hot gas can partly fill
absorption lines. [Montes and colleagues](https://arxiv.org/abs/astro-ph/9702127)
discuss how they measured such excesses. Gas associated with either
star, changing surface features, variable line blends, atmospheric
absorption or imperfect subtraction could affect this comparison.
The original authors already considered this an
[active binary candidate](../docs/fleming.md) in 1989. The broad
line, the short brightenings and the eclipse timing each need their
own evidence. None tells us which star produced the other two.

**Most useful observation.** Another pair of high-resolution spectra
near opposite velocity extremes, with both H-alpha and photospheric
lines, would test the prediction. If the extra light belongs to the
faint star, its motion should repeat along with absorption features
that track that star. The present measurements do not give secure
masses or establish an origin for the longer timing changes.

## Measurement details

I used the [vacuum wavelength 6564.614 Å](https://www.sdss4.org/dr16/spectro/spectro_basics/)
and the individual LASP velocities. Each exposure is divided by a
straight line fitted to both sides at 700–1200 km/s. The fit uses
±450 km/s. Each difference on the right of the figure compares one
night to the average of the other two. I removed a constant, slope
and a change of depth in a central Gaussian of width σ = 60 km/s.
The search applies the same projection to the trial feature
(σ = 35 km/s). At the specified velocity the fitted amplitude is
3.15% of the surrounding light, or 2.79% with field correction.
The nominal red resolving power is about 7,500, equivalent to
40 km/s per resolution element. The 5 km/s plotting grid
oversamples the data. Each high-signal visit has a fibre warning.

The separate [2017 observation](../data/derived/hi-lamost.csv)
has [nominal resolving power 1,800](https://lamost.org/dr7/v1/doc/lr-data-production-description).
I subtracted the fitted feature from the later mean profile to
estimate the baseline, broadened to the lower resolution and added
the proposed feature at the earlier predicted velocity. The check
varies resolution, alignment, central shape and the baseline choice.

[Analysis order](README.md#h-alpha-after-the-first-absorption-search) ·
[Profiles](../results/hi-halpha-native.csv) ·
[Centres](../results/hi-halpha-locations.csv) ·
[Methods varied](../results/hi-halpha-sensitivity.csv) ·
[Other fibres and omissions](../results/hi-halpha-checks.csv) ·
[Nearby wavelengths](../results/hi-halpha-wavelengths.csv) ·
[Stationary alternatives](../results/hi-halpha-alternatives.csv) ·
[Two-night predictions](../results/hi-halpha-transfer.csv) ·
[2017 fit](../results/hi-halpha-lrs.csv) ·
[Code](../src/eclipsetiming/hi_halpha.py)
