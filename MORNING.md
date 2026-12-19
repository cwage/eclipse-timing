# Two pairs of stars run early and late

**19 December 2026** · [Overview](README.md) · [Find a star](docs/guide.md) · [One figure](figures/early.png) · [Reproduce the analysis](docs/reproduce.md)

**For the [19-hour clip](docs/original.md)** · [Full-size follow-up figure](figures/tic-33445288.png).
TIC 33445288 has two eclipses per orbit. A search of Gaia's speeds alone
recovers the same 19 h 10 min. The two systems below are different stars.

**The eclipses are real. Their timing moves by minutes.** One example
is TIC 289095474 in December 2023. Across 16 deep eclipses, a clock
with a constant period ran about **11 minutes early**. Letting the
distance to the pair change as suggested by Gaia’s spectra brought
the median error down to **9 seconds**.

**What held up.** I used the first three TESS seasons to set the
clock for each pair, then left it alone. The model with two moving
spectra beat a constant period in **all nine later visits**. The
same was true when comparing the brightness measurements directly.
The stars were selected after we’d seen the archive. Both already
appear in catalogues. Discovery priority remains open.

**[You can see a line move](figures/hi-iron.png).** In TIC 360951739
three strong lines in the starlight predicted that a weaker iron
feature would shift by 34.3 km/s between two sets of dates. It shifted
by 33.5. Fitting a simple wave to the weak features gives a period
near 890 days. Gaia measured 895 days from the motion on the sky.
This strengthens the case for a star on the wider orbit.
[Kovalev (2026)](https://doi.org/10.3847/1538-4365/aebf86) also
flagged this star as double-lined in [a 2012 RAVE spectrum](figures/hi-rave.png).
The published speeds are closer together than we predicted.
[Why that matters](stereo/rave.md).
[What the spectra show](stereo/absorption.md) · [What could fool us](stereo/slow.md)

**[The eclipse also changed shape](docs/depth.md).** In TIC 360951739
the average width at half depth grew by about 75 seconds between the
first two visits and the last two. The viewing angle could be changing.
The amount of light from the other stars is still uncertain.

**What’s uncertain.** Three unusually broad spectra can change the
interpretation for TIC 289095474. Its timing swing remains clear.
[An outside check with LAMOST](stereo/north.md) leaves the identity of the stars behind those lines open.

![Two individual eclipses and all nine later visits compared with the three clocks](figures/early.png)

The [local viewer](docs/reproduce.md#offline-viewers) opens on the right-hand eclipse.
Click a dot to see its TESS exposure. Switch between “One spectrum”
and “Two spectra” to see which side of zero each prediction lands on.
The black triangle in the figure marks the fitted centre. The dots
come about 200 seconds apart. The 9 seconds above refer to a median
over a visit. They give no precision guarantee for any one eclipse.

Counting individual eclipses gives 181 out of 181 closer with two
spectra in this test. Updating the clocks after each new season gives
170 out of 181. Eclipses in the same visit share much of the same
shift. [The comparison and its exceptions](docs/early.md) explain why
the nine visits are more informative than a count of 181.

**Another telescope saw the dips.** In [WISE infrared measurements](figures/hi-wise.png),
the light fell at the predicted times in both of these fields and in
TIC 350100733. WISE caught 19 different deep eclipses of TIC 289095474
near their centres. The infrared measurements are much less decisive
about which clock works best. [See the comparison](stereo/infrared.md).

**[Nineteen years in one picture](figures/hi-history.png).** Two cameras
watching the space around the Sun picked up the eclipses of that third
pair, TIC 350100733. In 2007–10 both put the dip about **33 minutes
late** relative to the original TESS clock. In 2024–26 the remaining
camera put it about **15 minutes early**. A period shorter by 0.57
seconds fits most of that drift. [The timing tests and the misses](stereo/results.md)
show how little the older images can tell us about its cause.

**Something else in the same data.** On 5 July 2017 Kepler measured
a **6% jump** between eclipses of TIC 350100733. TESS caught a
smaller rise in 2023. Both look like flares. The component stars
are unresolved. [Step through the images](docs/reproduce.md#offline-viewers) ·
[See the two events](figures/hi-flash.png) · [What survived the checks](stereo/flash.md)

**[Watch the lines move](figures/hi-mrs.png).** In the same third
system, TIC 350100733, the bright star went from receding at
78 km/s to approaching at 42 km/s six nights later. The prediction
was a change of 120 km/s. Measuring the spectra directly gives 121.
Both timing models predict about the same change.
[The eight LAMOST spectra and their limits](stereo/lamost.md)

**A tentative lead in the same spectra.** A small feature in the
[hydrogen line](figures/hi-halpha.png) moves the opposite way.
It could come from the fainter star. There are just three useful
nights, and the earlier spectrum gives no clear answer.
[How the test worked](stereo/hydrogen.md) ·
[Two sizes that give the same eclipse](stereo/size.md)

## Using every season in turn

There is a second timing test with more observations. Hold back one
whole season at a time and let the remaining seasons, including later
ones, set the clock. All 19 visits improve for the deeper eclipses.

**Read [the bottom right panel](figures/transfer.png) first.**
Each black dot is a TESS measurement. A fit with one moving spectrum
(orange crosses) usually puts TIC 289095474 on the wrong side of zero.
With two (green circles), the predictions follow the measurements.
On the left, Gaia’s absorption lines tend to be broader when the model
puts the two speeds farther apart.

**What could change the interpretation?** Three of the 30 valid Gaia
widths for TIC 289095474 are unusually large. They occur on different
dates when we would expect a large speed difference. Fit only the other
27 spectra and the predicted delay flips sign. The timing error rises
to 335 seconds. The timing pattern survives in TESS, but which star
makes which line is still open. TIC 360951739 holds up better.
[See the three dates](figures/three-visits.png) · [How the test works](docs/spectra.md)

![Gaia line widths and TESS eclipse times compared with predictions from the spectra](figures/transfer.png)

### The two main fields

| | TIC 360951739 | TIC 289095474 |
|---|---:|---:|
| One turn of the eclipsing pair | 31 h 30 min | 20 h 35 min |
| Deep dip in the TESS aperture | 4.01% | 2.85% |
| Longer orbit from Gaia | 895 days | 744 days |
| TESS observing seasons | 5 | 7 |
| Typical timing error with one constant period | 6 min 11 s | 3 min 46 s |
| One moving spectrum sets the delay | 171 s | 377 s |
| Two moving spectra set the delay | **44 s** | **25 s** |
| Fit the size of the delay to TESS itself | 18 s | 21 s |

These errors are root mean squares for *sector medians*. For each test
we set aside a whole observing season. The other TESS seasons, including
later ones, set the short period and a starting time. The two spectral
models set the change in light travel time using Gaia data alone.
The last row lets TESS choose that change. Individual eclipses scatter more.
Predicting the entire schedule from Gaia alone misses by about 25 and
10 minutes, respectively. We chose the stars and devised the tests after
seeing data from both telescopes. This is a retrospective comparison.

![Eclipse times and the prediction errors for all 19 TESS sectors](figures/timing.png)

**The physical idea** is that two stars partially cover each other from our
point of view as they orbit. We see the combined light dip. If the pair also
travels around a third body, the distance to us changes.
When the pair is farther away, its light has farther to travel. Both the deeper
eclipse and the shallower one should arrive late together. That is what the
data suggest. Gaia sees the combined light, so we fit one multiplier to turn
its motion into the pair’s delay. This leaves room for blending, changing
starspots and real changes in the pair’s motion.

**Could it be a planet?** If changing light travel time accounts for the
measured swings, the estimated lower limits on the outer masses are about
**0.13** and **0.30 times the Sun’s mass**, respectively. Even those
conservative values are stellar. [How the mass limits work](docs/physical.md).

**Can we see the short orbit on the sky?** The positions are too noisy
to tell. I also checked whether the shallow eclipse is displaced by
the few seconds light takes to cross the close pair. Different ways
of measuring the same exposures give different answers. [Both checks](docs/inner.md).

## How much to claim

- The short periods turn up in the motions of the stars as well as their
  brightness. A search of Gaia’s spectra without the TESS periods as inputs
  finds all four. [View the pixels and both eclipses in each field](figures/fields.png).
- The wide-orbit clock did better in all 19 sectors. For TIC 360951739,
  fitting just six early [TESS-SPOC](https://archive.stsci.edu/hlsp/tess-spoc)
  light curves predicted two later visits with errors of 46 and 17 seconds. For
  TIC 289095474, that separate reduction of the same images gave a 9-second
  error. [Tests with artificial eclipses](results/injections.csv) returned
  nearly zero delay when none was inserted.
- An [archive timestamp error](docs/clock.md) exaggerated the early
  eclipses in sector 100. On 14 shared events the same flux gives
  766 seconds early before correction and 720 seconds early after it,
  relative to the original short-period clock. Our own aperture gives
  727 seconds early. [Compare each eclipse](figures/clock.png).
- The strongest evidence concerns the times. The mass, light and identity
  of each component remain uncertain. For TIC 289095474 the single
  velocity measured from blended lines goes the opposite way from the
  predicted motion of the eclipsing pair. Two profiles help, though the
  gain in predicting the actual spectra is only 1.5% in squared error.
  For TIC 360951739, an older [RAVE spectrum](figures/spectra.png)
  fits a single moving centre better than the two centres estimated from Gaia.
  [Actual calcium lines](figures/width.png) · [Comparison with ten other fields](docs/widths.md#what-happened-in-other-fields)
- These are separate from TIC 33445288 in the comet video. Several earlier
  catalogues already contain these stars or their short signals. Bashi and
  Tokovinin [flagged TIC 360951739](https://arxiv.org/abs/2411.17819) as a possible triple in 2024.
  [Zhou’s July 2024 table](https://zenodo.org/records/13145789)
  already calls TIC 289095474 an eclipsing binary and HD 108526
  an eclipsing system with ellipsoidal variation. [Both identifiers match](data/derived/zhou-2024.csv).
  The useful result here is the timing test. Discovery priority is unresolved.

## What the wider search added

**[The four-visit comparison](figures/recheck.png)** uses another star,
TIC 364112579. The eclipses look like a staircase on the archived clock.
Recalculate the exposure times and they follow the curve predicted from
Gaia and earlier visits. The green line stays put. The
[archive had flagged the problem](docs/clock.md). The pair was already
known. The [repeated catalogue test](docs/roberts.md) still falls short
of that study’s selection threshold.

**TIC 364112579 gives the clearest agreement between speed and timing.**
Using 55 Gaia velocities to set the size and direction of the delay,
the deep-eclipse prediction error in our TESS aperture falls from
59 to **6.5 seconds** over ten visits. The shallow eclipses improve too.
The same procedure makes TIC 289095474 worse in all 11 deep-eclipse
visits. Even within a single month its [gaps between eclipses](figures/intervals.png)
change in the direction predicted by the timing model, opposite the
blended velocity. [How to read the two rows](docs/intervals.md).

One oddly early eclipse led to [three brief excesses of light
near eclipse](figures/excess.png). Sector 66 is the most interesting.
The extra light survives a check on pointing. [A flare is one possibility](docs/excess.md).

Of [159 fast variables](docs/survey.md), seven passed the first timing
cuts. A particularly useful check came from **TIC 302133881**, a known
triple. Gaia measured the pair’s changing speed. Converting that motion
to extra light travel time, with the amplitude and phase fixed by Gaia,
cut the TESS prediction error from **189 to 35 seconds**. The deeper
eclipse prediction improved in all 12 sectors. [See it happen](figures/published.png).

[Andrew Roberts’s earlier catalogue](https://doi.org/10.5281/zenodo.25149326)
selected this triple and HD 80003. It also tested TIC 364112579 and
V2031 Cyg. Neither of the two main fields appears in its tested table.
This is a check against one catalogue.

**[HP Aur](docs/hpaur.md)** gives an older check. A 2013 paper predicted
the swings before TESS flew. Its clock misses the deep eclipses by about
51 seconds in the same direction on average. The remaining scatter among
the four sector medians is 11 seconds. [See the original prediction](figures/hpaur.png).

**[HD 268852](docs/hd268852.md)** turned up after relaxing the cuts.
On [the map](figures/activity.png), the narrow vertical stripe is an
eclipse every 20 h 25 min. The other bands drift past it. They repeat
about 13 minutes more slowly in a typical sector, but lose step between seasons.
An artificial steady wave survived the same gaps. Starspots are one
possible explanation. The two later sectors split on the wider orbit.

## Another rhythm in TIC 289095474

After removing the pattern of the two eclipses, the light still rises and
falls about **every 24 hours 19 minutes**. The swing from low to high is
about a quarter of a percent. The pattern predicts part of the variation
in every season left out in turn. It could be pulsation or rotation.
We cannot tell which star is doing it. Subtracting it moves each sector’s
median deep eclipse by less than a second.

[See the wave and where it lands on the detector](figures/variation.png)
or [read the checks with earlier Gaia and ground data](docs/variation.md).

**A hint about the source.** The wave looks [weaker around the deeper
eclipse](figures/visibility.png). That would make sense if the star
being covered supplies some of the varying light. In our aperture a
change in the background model takes the estimated effect from a fifth
of the wave to a twentieth. [How much to trust this](docs/visibility.md).

## Two other fields

**[HD 108526 (TIC 135422623)](figures/wasp.png)** has just four usable TESS sectors. I saved two
predictions for older eclipses before measuring the 2006–08 SuperWASP fluxes.
On 21 nights, a later exploratory fit puts the eclipse about 15 minutes
after the constant-period prediction, within a minute of the wider-orbit
prediction. The same exposures in the raw light curve agree. Keeping more
raw data weakens that result, and dropping a whole TESS sector can change the
forecast dramatically. This is a lead.

The new Gaia spectral fit predicts the corrected sample within one
minute too. It does worse on all 23 qualifying nights of raw data.
[Both versions](results/profile-wasp.csv).

**TIC 350100733 has a paper trail back to 1989.** Under the name
[1E 1022.6+1121](https://simbad.cfa.harvard.edu/simbad/sim-id?Ident=TYC%20841-1368-1),
[Fleming and colleagues](https://ntrs.nasa.gov/citations/19890060999)
identified a likely active binary. Their paper mentioned the missing light
curve. We can see the eclipses in TESS today.

**[The star in a 2008 image](stereo/first-four.md).** Two bright
neighbours sit close by. Both stay nearly level while the target dims.
In [the full STEREO test](stereo/results.md), the 14 early visits held
apart from development give a 3.36% dip at the expected phase.
Measurements from 161 different deep eclipses fall within half an
hour of the predicted centres.

**[Kepler caught 56 deep eclipses in 2017](stereo/k2.md).** A constant
period fitted to TESS missed the individual centres by a median of
401 seconds. Accounting for the change in light travel time inferred
from Gaia’s catalogue velocities brought that to 82 seconds. The
centres drift by several minutes within the Kepler run. [Planet Hunters](https://talk.planethunters.org/boards/BPH0000007/discussions/DPH0001l5s/)
already listed this star as a 1.37-day eclipsing candidate in 2017.

[The Kepler map](figures/hi-orbits.png) shows a broad bright band
sliding past the eclipse. When the light is rising, the dip tends to
look early. [The relation holds up better in Kepler than in TESS](stereo/wave.md).
The broad wave has no single reliable period across visits.

[The same timing change in one picture](figures/hi-three.png) ·
[What could shift it](stereo/three.md). The 2021 season came two minutes
early relative to a line between 2017 and 2023. The Gaia prediction
agrees within 11 seconds with all velocities. It changes sign without
the six velocities from 2019.

The 15 velocities from 1985–87 alone give a best period of 1.37187 days,
close to the 1.37146 days from TESS. Running the modern clock backward
misses the old velocities by about a tenth of a turn. A smooth change
in period could help, but the answer [depends on which part of the
delay we assign to the wider orbit](stereo/results.md#back-to-the-1980s).
The count of orbits back to the 1980s remains uncertain.

![The 15 measurements from Table III alongside Gaia and the TESS light curve](figures/fleming.png)

## A test with new light

I saved the [2027 predictions](results/predictions-2027.csv) and
[scoring rules](docs/decisions.md) before TESS took those data. Relative to
a constant period fitted to the same observations, the expected median
differences during the planned visits are

| Expected TESS visit | Prediction for deep eclipses |
|---|---|
| [13 February – 14 March, sector 114](https://tess.mit.edu/observations/sector-114/) | TIC 360951739 about **4 min 5 s early** |
| [Same February visit, camera 4](results/predictions-364112579.csv) | TIC 364112579 about **1 min 5 s early** |
| [15 November – 14 December, sector 124](https://heasarc.gsfc.nasa.gov/docs/tess/sector124_summary.html) | TIC 289095474 about **7 min 54 s late** |

The visits depend on the observing schedule and usable pixels. In the first
window the two models for HD 108526 nearly coincide. It is a weaker test.
The [separate forecast for TIC 364112579](docs/decisions.md#a-separate-prospective-test-for-tic-364112579)
uses the size and sign of the delay from Gaia velocities. Both eclipse
types should be early. The star is about 54 pixels from the nominal edge.

**The sharpest disagreement is in sector 124.** In a separate test
for TIC 289095474, one moving spectrum gives **5 min 20 s early**.
The two-profile model gives **8 min 33 s late**. That leaves nearly
14 minutes between them. [The extra predictions](results/predictions-profiles.csv)
use the same constant clock. They leave the earlier tests unchanged.

[Methods](docs/methods.md) · [Data sources and prior work](docs/sources.md)
· [Reproduction guide](docs/reproduce.md). The files are local. No claim was submitted.
