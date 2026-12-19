# Did the eclipse get wider?

[Guide by star](guide.md) · [Timing comparison](early.md) · [Measurement plan](../stereo/depth-plan.md)

**TIC 360951739** takes about 31½ hours to go around once. Across
eight TESS visits the deep dip grew wider and deeper. To measure
the width, find the halfway point down the dip and time how long it
takes to get back to that brightness on the way up.

| Average of two visits | First two, 2019 | Last two, 2025–26 |
|---|---:|---:|
| Light lost at the deepest point | 3.62% | 3.85% |
| Width at half depth | 72.74 min | 73.99 min |
| Equivalent seconds of all the light missing | 154.69 s | 168.16 s |

The last row adds up the missing light throughout each eclipse.
An eclipse 5% deep for 100 seconds would remove the equivalent of
5 seconds of all the light. Each visit contributes the median of its
complete eclipses to that row.

These are exploratory fits to the same visits used for the timing
study. They use a local brightness trend, a 2.5-pixel aperture and an
eclipse shape learned from the best sampled visits. Depth depends on
how the background and the shape are fitted. Compare the same
estimator across dates. [Measurements by visit](../results/hi-depth-series.csv)
· [Shape fit](../src/eclipsetiming/hi_depth_shape.py) · [Changes](../results/hi-depth-change.csv)

## What could mimic it?

- **Longer early exposures.** The early exposures were 30 minutes,
  almost exactly one 63rd of an orbit. Averaging the faster data into
  [30-minute samples](../results/hi-depth-rebin.csv) leaves a width
  difference of 76 seconds, close to the original 75. A fixed dip
  on a flat background sampled at the real times recovers its width.
  [Injecting it into varying backgrounds](../results/hi-depth-inject.csv)
  can bias the width by tens of seconds.
- **An error in the centre.** Using the same orbital clock, the dip
  reached half depth about 51 seconds earlier and returned about
  35 seconds later. Both slopes keep their sign when we leave out
  any one season. These [separate fits](../results/hi-wings-change.csv)
  need only agree approximately with the symmetric fit above.
- **Light from nearby stars.** In sector 100 the archive's small,
  standard and large apertures give 86, 151 and 172 equivalent seconds
  on the same 11 deep eclipses. Summing 1 × 1, 3 × 3 and 5 × 5 squares
  directly gives 167, 167 and 169 seconds. The reason for that
  [discrepancy](../results/hi-depth-matched.csv) remains open.
  [Archive apertures](../data/derived/hi-depth-qlp.csv) · [Pixel sums](../src/eclipsetiming/hi_depth_qlp.py)

Using only the four visits with 200-second exposures, a linear trend
in depth predicts just one visit better than a constant. The width
slope remains positive. For the comparison star **TIC 289095474**,
the width slope changes sign when different seasons are omitted.

## What the models can explain

A change in viewing angle can take the stars across a longer path in
front of each other. We fitted [two spherical stars](../stereo/chord-plan.md)
and compared a steady inclination change with a steady change in the
fraction of light from the pair. We left one season out at a time.
For the shape comparison we adjusted the amplitude of each omitted
dip profile to its observed depth.

Assuming 24% of the TESS light comes from outside the pair, the
changing-angle model fits the shape of the deep dip better in seven
of eight visits. Its typical error is 265 parts per million against
292 for the changing light fraction. This is a small advantage.
[Omitted visits](../results/hi-chord-omissions.csv) · [Assumption checks](../results/hi-chord-checks.csv)

The proposed 895-day orbit could change the inclination by about
0.035° per year at most on the actual dates under the assumed
[mass and velocity assignments](inner.md). With fixed light fractions
the 24% example needs about 0.035° per year. The 52% example needs
0.044°. Letting each depth vary separately lowers those estimates to
0.029° and 0.035°. The data do not establish orbital precession.

The [calculation](../src/eclipsetiming/hi_torque.py) averages over a circular
inner orbit and keeps the changing distance and direction of the outer
object. It holds the inner ring fixed while computing the first-order
effect. The full-period check recovers the orbit-averaged rate.
[Plan](../stereo/torque-plan.md) · [Results](../results/hi-torque.csv) ·
[Single averaging](https://arxiv.org/abs/1601.04345) ·
[Eclipse depth variations](https://academic.oup.com/mnras/article/515/3/3773/6648821)

## Colour and distance

The [colour comparison](../stereo/colour-plan.md) is incomplete. The
[combined-light fits](../results/hi-colours.csv) treat each system as
one source. They cannot assign a temperature to each component.
The two possible [Gaia light fractions](../results/inner-scale.csv)
are in a different passband from TESS.

For TIC 360951739 the [3D dust map](https://zenodo.org/records/8187943)
integrated from 69 pc to the orbital distance of 204 pc gives
E = 0.450 on the [Zhang, Green and Rix scale](https://academic.oup.com/mnras/article/524/2/1855/7209172).
The median of nine field stars at comparable distances is 0.278.
A steep gradient and shared inputs limit this comparison.
[Map and field samples](../results/hi-dust.csv)

Gaia caught only four useful primary dips in TIC 360951739 and three
in TIC 289095474. The latter have a shared blending flag. Removing
one visit reduces the apparent excess depth in red light from 0.56
to 0.22 percentage points. These data leave the light split unresolved.
[Blue and red measurements](../results/hi-colour-depths.csv) · [Crowding](../data/derived/hi-crowding.csv)

The [grid of light fractions](../results/hi-dilution.csv) and
[additional stellar models](../src/eclipsetiming/hi_outer_grid.py)
are inputs for a future joint fit. No such fit is included here.
The original [timing predictions](../results/predictions-2027.csv) are unchanged.
