# The HP Aur clock was published before TESS flew

[Morning notes](../MORNING.md) · [Comparison survey](survey.md)

HP Aurigae is a known triple, TIC 367106469. [Lacy et al.](https://arxiv.org/abs/1310.3856)
published the inner and outer elements in 2013, years before the first
TESS measurements. Their clock predicts a shift of roughly three and a
half minutes late in December 2019 and two minutes early in late 2022.
The TESS times follow that swing, with a nearly constant offset.

In a [separate check with the Gaia spectra](widths.md#what-happened-in-other-fields),
the best of four models picked up both rapidly moving stars. The fitted
velocity amplitudes were within 6 km/s of the two historical values.

![Actual TESS sector 19 fluxes, including the clipped measurements, and the published clock against four later sectors](../figures/hpaur.png)

The paper supplied the epoch, period, sign, amplitude and phase.
Neither Gaia nor a fitted TESS timing coefficient enters this curve.
Here is the comparison to **sector medians**, giving each of the four
sectors one vote. The main calculation treats published HJD as UTC.

| Eclipse type | Events | Single period RMS | Published double orbit RMS | Reversed RMS | Mean error of double orbit | RMS about its mean |
|---|---:|---:|---:|---:|---:|---:|
| Deep | 50 | 145.7 s | 52.4 s | 314.6 s | −51.3 s | 10.8 s |
| Shallow | 47 | 151.1 s | 59.2 s | 320.2 s | −52.0 s | 28.2 s |

The last column removes a fitted constant after inspecting these data.
**The absolute timing error is the third numeric column.** The other
two clocks are evaluated against the same fixed short period. Removing
their means as well gives 132 and 261 s of scatter for deep eclipses.
The [sector results](../results/hpaur-sectors.csv) give signed residuals.
The [clock table](../results/hpaur-clocks.csv) includes all three reductions.

## Why the zero point matters

The [published Table 3](https://arxiv.org/pdf/1310.3856#page=45) gives
Min I = HJD 2453519.977385, period 1.422819805 days, outer period
1,582.1 days, periastron HJD 2450403, eccentricity 0.471, argument
318.3 degrees and projected travel time 0.00256 days. I used these
[values](../data/literature/hpaur.csv) and half cycles for the
secondary eclipses.

Solve Kepler’s equation at the nominal minimum and add the
ellipse-centred Irwin delay

    Δt = 0.00256 [cos E sin ω + √(1 − e²) sin E cos ω] days.

Compared with the focus convention in the [other timing tests](methods.md)
this includes a constant term of −69.3 seconds. A free epoch absorbs it
in those tests. The epoch here is fixed. For a convention check,
[ten unstarred primary dates](../data/literature/hpaur-minima.csv)
from Table 1 give 30 s RMS with this choice and 69 s with the other
[zero point](../results/hpaur-convention.csv). These historical times
help define the paper’s fit. They give no independent test of the orbit.

A **separate** issue is which time scale the historical HJD values
use. Convert HJD UTC to BTJD TDB with the leap-second and relativistic
corrections and the Sun’s displacement from the solar-system barycentre.
Treating the HJD as already TDB would raise all the signed errors by
about 69.2 seconds, bringing the deep mean to +18 seconds. We retain the
UTC assumption and show both. In a [one-element-at-a-time check](../results/hpaur-sensitivity.csv)
the reported four-day outer period uncertainty alone changes some
predictions by up to 32 seconds. The inner period uncertainty contributes
up to 17 seconds. Those changes need not be independent. I would not
interpret the offset as evidence of a new body or a period change.

## What the photometry cuts cost

The usual aperture cut rejects excursions of at least 25%. HP Aur’s
primary dips go more than 40% deep. In a separate extraction I kept the
same aperture, sky, exposure times and coverage criteria but let the
flux fall to 20% of the median. That recovered 15 deep events, including
13 in sector 19. The main survey tables are unchanged.

- On the [matched events](../results/hpaur-pairs.csv), restoring the
  bottom shifts the deep times by a median absolute 4.4 s and the
  shallow ones by 1.6 s.
- As a further check, subtract a straight baseline, then slide the
  centre until the opposite slopes of the same eclipse match. Require
  coverage on both sides without a cadence gap. The [47 deep times](../results/hpaur-events.csv)
  measurable by both approaches differ by a median absolute 1.5 s.
  Their RMS with the published orbit is 53.5 s.
- The largest discrepancy for shallow times is in sector 86, about
  97 seconds early. Real changes to the brightness pattern can bias
  symmetric timings. Four sectors leave little room to distinguish them.

[Extraction and calculations](../src/eclipsetiming/hpaur.py) · [Retained fluxes](../data/derived/hpaur-light.csv)

The paper predates TESS. The choice to try it here followed inspection
of the original comparison. It is a historical test of a known system.
