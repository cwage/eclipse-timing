# Does an eclipse hide the 24-hour wave?

[Morning notes](../MORNING.md) · [The separate frequency](variation.md) · [Order of the tests](decisions.md#checking-the-shape-after-the-local-depth-test)

**There is a hint at the deeper eclipse of TIC 289095474.** The wave is
less apparent near that eclipse than it is an hour or two to either
side. The result depends on how we estimate the local background and
the shape of the eclipse. We cannot identify which star produces the wave.

![The deeper eclipse coincides with a maximum in three measurements of the change in the wave](../figures/visibility.png)

The short orbit lasts 20 h 35 min, so successive eclipses sample different
parts of the 24 h 19 min variation. If an eclipse covers some of the
varying light, then the eclipse should look deeper when that light
is bright. Here brightness is measured relative to a constant median for
each sector. Dividing by the dimmer flux *during* eclipse could itself
change a wave’s fractional amplitude.

A 20% effect here means a fifth of a wave with a semi-amplitude of
0.125% of the combined light. That works out to **0.025% of the total
light**, or 250 parts per million, at wave maximum. The eclipse itself
is far larger. A pulsating surface can also change the phase and shape
of a signal during an eclipse. [Johnston et al. on U Gru](https://arxiv.org/abs/2210.06491)
give an example on a different star. Nothing here establishes a pulsation.

## Where in the orbit does it change?

The bottom left plot scans all 48 possible centres. It does not require
a maximum at an eclipse. Each point measures the average decrease in
the response to the reference wave over three bins (77 minutes), relative
to bins 3–5 steps to either side. Neighbouring points share samples.
Positive is weaker. The top panel shows the actual median light from
seven 200-second sectors, with the middle 68% of samples shaded. The
green bands mark the approximate extent of each eclipse.

| Reduction | At the deep eclipse | At the shallow eclipse | Deep, excluding 30-minute visits |
|---|---:|---:|---:|
| Our aperture | +17.7% | −2.3% | +20.6% |
| SPOC SAP | +19.4% | +2.0% | +18.8% |
| SPOC PDCSAP | +23.9% | +3.6% | +24.7% |

For each season use the [wave from the other six](../results/variation-validation.csv).
Fit changes in the response to that fixed phase in 48 bins, setting
the mean change to zero. Integrate the bin coverage over each exposure.
Remove a separate quadratic, 25 harmonics of the binary, both phases
of the daily wave and their linear drifts in each sector. Weight each
sector equally. The largest contrast lands at phase zero in all three
reductions, which share the same images.

There is structure inside this peak. The single central bin in our
aperture differs by only 1% of the wave from the orbital mean. The next
bin differs by 32%. The contrast with the two shoulders stays positive
when any one season is omitted (15–21% in our aperture). In 4,096
repetitions with the reference phase rotated independently in each
season, 61 had as large a positive contrast *somewhere* in the orbit
for our aperture. The two SPOC series had zero such trials. The
reference phases, test and smoothing width came from inspecting these
data. This exercise shows phase sensitivity. It does not give a false
alarm probability. [Phase scan](../results/visibility-shape.csv) ·
[Code](../src/eclipsetiming/visibility_shape.py)

## Can a different measurement change the answer?

Yes. The right panel fits local eclipse depths within ±0.10 cycle,
allowing a small shift, after subtracting the predicted wave and a
mean binary profile. The same projection is applied to the hypothesized
suppression. The 250 deep events in our aperture give a slope of
**+19% with a straight background, +5% with a curved one**. The gain
in predicting the local depth variation in omitted seasons falls from
+5.76% to −0.21%. Both SPOC series retain positive slopes (16% and 18%)
with curvature. At eight other frequencies, the null slopes in our
aperture range from −15% to +6%. Adding a 20% effect changes the fitted
slope by about 20 percentage points. [Individual events](../results/visibility-local-events.csv)
· [Fits and controls](../results/visibility-local.csv) · [Injections](../results/visibility-local-control.csv)
· [Code](../src/eclipsetiming/visibility_local.py)

A separate fit lets the eclipse shift or broaden. Set x to phase from
centre divided by 0.053 and P to the positive part of (1 − x²) raised
to 1.5. Average P, −P′ and −xP′ over each cadence. The latter two
describe small changes in centre and width. Fit their coefficients
against the predicted wave at event centre. Allow the binary depth
and timing to drift within the visit.

| Reduction | Depth alone | Depth with centre and width free | Seasons improved out of 7 | Gain over full residual series |
|---|---:|---:|---:|---:|
| Our aperture | +18.8% | +13.4% | 4 | 0.031% |
| SPOC SAP | +22.7% | +18.7% | 4 | 0.043% |
| SPOC PDCSAP | +28.2% | +24.0% | 5 | 0.086% |

An in-phase shift alone worsens predictions in each reduction.
A synthetic change of 0.20 in the **width coefficient** mimics a depth
term of 0.091 when only depth can vary. Fitting all three terms brings
that spurious depth below 0.001. An injected depth of 0.20 returns
0.199 in our aperture. This controls for one family of profile changes.
Other shapes and time-correlated noise remain possible.
[Results and variants](../results/visibility-profile.csv) ·
[Injected components](../results/visibility-profile-control.csv) ·
[Model](../src/eclipsetiming/visibility_profile.py)

The gains refer to squared errors with the indicated measurement and
fixed reference waves. Holding out a season tests the response slope
conditional on the stored wave fits and common ephemeris. Some reference
waves for training seasons used the test season. A fresh observing
season would be a cleaner check.

## What failed first

The [initial fit](../results/visibility.csv) estimated the wave outside
the eclipses in each sector and allowed two phases of suppression at
both eclipses. Its joint prediction slightly worsened the withheld
custom flux. An [artificial wave](../results/visibility-injections.csv)
with zero suppression at 0.803 cycles/day returned +48%. This motivated
the other-season and local tests. The first fit, including its failures,
is preserved in the [per-sector results](../results/visibility-sectors.csv),
[omissions](../results/visibility-folds.csv) and [code](../src/eclipsetiming/visibility.py).
