# A six percent jump between eclipses

[Step through the images](../docs/reproduce.md#offline-viewers) · [Morning notes](../MORNING.md) · [Kepler timings](k2.md) · [Search order](README.md#a-brightening-on-5-july-2017)

**On 5 July 2017 the light jumped between two consecutive measurements
29 minutes apart, then faded over several hours.** Kepler measured about 6% more light than usual
from the direction of TIC 350100733. TESS saw a smaller, similar
event on 21 November 2023. A flare is a good explanation for each.
The extra light appears where the eclipses happen. We cannot tell
which star supplied it. The gap of six years has no special meaning.

![Measured light and two real exposures, with the excess at right](../figures/hi-flash.png)

Each orange dot is the measurement pictured beside it. The other
coloured lines show the star one orbit earlier and one orbit later,
interpolated at the observed phases. The rightmost images subtract
an estimate of the usual light. The ring marks the centre of the light
lost during the deeper eclipse. Its drawn size has no statistical meaning.
The two cameras have very different pixel scales. Neither resolves the
component stars.

## What Kepler recorded

| Midpoint at the spacecraft, 5 July UTC | Electrons per second | Above the neighbouring orbits |
|---|---:|---:|
| 02:56 | 928,472 | 0.28% |
| 03:26 | 982,976 | **6.06%** |
| 03:55 | 970,800 | 4.72% |
| 04:24 | 948,287 | 2.31% |
| 04:54 | 941,806 | 1.67% |

Kepler averaged over 29.4 minutes per point. The instantaneous peak
and the exact rise time are unknown. The reference level at the top
is 926,841 electrons per second. Eight estimates of that level, using
nearby orbits, local polynomials and the broad wave, give rises from
**5.94% to 6.25%**. Correcting for spacecraft roll gives 6.06%.
Summing all 156 available pixels instead of the central 81 gives 6.04%.

- **Raw counts.** The original detector sum also rises. The extra
  784,000 counts relative to the neighbouring orbits include the
  effects of detector calibration. In calibrated units the expected
  sky contribution changes by about 81 electrons per second and the
  measured star by 56,135.
- **Other stars.** From the previous exposure to the peak, the star
  brightens by 5.87%. Sixteen other stars on channel 81 with Kepler
  magnitude between 9 and 14.5 change by −0.20% to +0.03%.
  Four fainter, closer targets give much noisier comparisons.
- **Longer step.** Average the peak and next exposure and subtract
  the mean two and three frames earlier. This is the largest of 2,542
  such increases in the usable Kepler run. The sky ranks 1,479th.
  Of the 15 brighter controls with all four measurements, the largest
  rise is 0.08% of the local median. One control lacks a required
  unflagged measurement. The event was selected after seeing the peak.
  These ranks describe this run.
- **Light distribution.** Thirteen pixels each contribute more than
  1% of the peak excess. The largest contributes 34%. I estimated the
  normal image from 60 frames matched in pointing, more than a day
  away, fitted a plane in the two pointing coordinates for each
  normalized pixel and scaled to the usual brightness. The first two
  excess images are centred 0.22 and 0.31 pixel from the bright image.
  Artificial rises placed on 610 other frames at the same amplitudes
  give typical location errors of 0.28 and 0.36 pixel. The weaker
  images locate the extra light much less precisely.
- **How much light?** Summing the fractional excess times the
  integration length over those five exposures gives 265 seconds.
  That is the amount of light the whole system usually supplies in
  265 seconds in Kepler's band. The eight estimates span 245–278 seconds.
  Extend the sum through the tenth bright exposure and the range widens
  to 256–370 seconds. The uncertain tail matters. Converting this
  [equivalent duration](https://link.springer.com/article/10.1007/s41116-024-00039-4)
  into a total energy would require further assumptions.

## A second camera

**TESS sector 72, 21 November 2023 near 19:30 UTC.** The first bright
measurements come 200 seconds apart. At the marked point the excess
over the two adjacent orbits is 1.99%. A straight line between local
measurements gives 1.60%, a quadratic 1.43%. The later comparison
window includes part of the fade, which can raise the estimated
baseline. Even after an hour the light is about 1% above the neighbouring
orbits. Integrating from the marked point for one hour gives 36 seconds
relative to the local line and 57 seconds relative to neighbouring orbits.

One exposure **ten minutes later** has
[a TESS-SPOC flag of 512](https://outerspace.stsci.edu/spaces/TESS/pages/14563420/2.0%2B-%2BData%2BProduct%2BOverview),
an impulsive outlier identified during processing. Remove that
exposure from our measurements and the mean rise across the central ten
points changes from 1.10% to 1.04%. The local rise at the marked point
is 1.38–1.64% across six reductions, including both
[TESS-SPOC](https://archive.stsci.edu/hlsp/tess-spoc) fluxes, both
[QLP](https://archive.stsci.edu/hlsp/qlp) fluxes, [TARS](https://archive.stsci.edu/hlsp/tars)
and our own aperture. All use the same exposures.

The larger of the two pointing steps into this measurement is 0.0036
pixel. In 5,808 quiet steps in this visit about a third are larger.
Modelling the flux response to changes in pointing, using those steps
away from eclipses and both brightenings, changes the local result from
1.597% to 1.592%. The sky change across our aperture is about −8
electrons per second against +261 from the star.

| TESS midpoint UTC | Local rise | Largest rise among six controls | Separation from eclipse, pixels |
|---|---:|---:|---:|
| 18 Nov 2021 10:34 | 1.08% | 0.10% | 0.12 |
| 19 Dec 2021 13:34 | 1.31% | 0.23% | 0.13 |
| 21 Nov 2023 19:30 | **1.60%** | **0.12%** | **0.08** |
| 29 Nov 2023 09:40 | 1.28% | 0.06% | 0.10 |

Each rise is for the marked exposure relative to a line fitted from
60 to 20 minutes before and 70 to 110 minutes after it. Controls are
the nearest eligible stars more than three arcminutes away on the
same chip, with Gaia G magnitude 9 to 11.5 and no other entry
brighter than G = 15 within 45 arcseconds. The original frame names
match for every comparison. The positions use the mean extra light
from 10 minutes before to 20 minutes after, measured against the
light lost in primary eclipse. In sector 72 the average excess
on 21 November is 0.08 pixel from the eclipse. Adding the eclipse
pattern at the measured strength to 104 off-event windows gave
seven offsets at least that large. This is consistent with a common
location at TESS resolution. A quadratic baseline moves the weakest
29 November estimate to 0.25 pixel.

## How these events were selected

I noticed the brightest Kepler measurement while studying the eclipse
times. Then I looked for a rise of at least one percentage point of
the visit median over about 30 minutes, with another half point
above trend in the next half hour. The trend extrapolates the previous
two half-hour means. All four windows must avoid eclipse centres by
0.065 cycle. A break longer than 1.2 sample intervals disqualifies a
window. Consecutive hits of the same sign within two hours are grouped.

There were 10,611 overlapping tests, three groups of positive hits and
eight of negative hits. The positive groups were **5 July 2017,
8 June 2017 and 21 November 2023**. The June rise is smaller. Two
negative groups caught the fade of positive events. Inspecting the
others produced three more short rises in TESS and three less secure
Kepler cases. On 19 August 2017 one point interrupts a falling trend
and the next orbit is missing. All nine selections are in the viewer.
The screen was designed after seeing one of the events. It provides
neither a flare rate nor a probability of a false alarm.

I used [JPL's small-body search](https://ssd-api.jpl.nasa.gov/doc/sb_ident.html)
with the spacecraft position and speed at each of the nine dates,
a field extending 0.7 degrees either way and a visual magnitude
limit of 19.5. None of the returned objects was within one arcminute
of the target at the marked time. The nearest for July 2017 was
37493 at 105.6 arcseconds and V = 19.4. For 21 November 2023 the
nearest was 1,062 arcseconds away. The check omits objects without
magnitude estimates, unlisted objects, spacecraft and detector effects.

The star was already known as an [X-ray source and candidate active binary](../docs/fleming.md).
A rapid rise and slower decay are common in
[stellar flares](https://doi.org/10.3847/1538-3881/ac6fe6). That makes
flares plausible here. These broad-band measurements cannot identify
a stellar component, establish a physical connection to the timing
changes, or establish discovery priority.

## Records

- [Kepler times](../results/hi-flash-clock.csv) · [Light curve and baselines](../results/hi-flash-history.csv) · [Flux and integrals](../results/hi-flash-flux.csv) · [Step ranks](../results/hi-flash-steps.csv) · [Other stars](../results/hi-flash-controls.csv)
- [Kepler image values](../results/hi-flash-images.csv) · [Positions](../results/hi-flash-positions.csv) · [Artificial events](../results/hi-flash-recover.csv)
- [TESS events](../results/hi-flash-tess-events.csv) · [Individual frames](../results/hi-flash-tess-flux.csv) · [Pixels](../results/hi-flash-tess-pixels.csv) · [Controls](../results/hi-flash-tess-controls.csv) · [Artificial events](../results/hi-flash-tess-recover.csv)
- [TESS reductions](../results/hi-flash-tess-reductions.csv) · [Pointing](../results/hi-flash-tess-pointing.csv) · [Cadences and flags](../results/hi-flash-tess-frames.csv)
- [Search counts](../results/hi-flash-search.csv) · [Groups](../results/hi-flash-candidates.csv) · [All tests](../results/hi-flash-trials.csv) · [JPL results](../data/derived/hi-moving-objects.csv) · [Later checks](../data/derived/hi-moving-extra-objects.csv)
- Cadence 146705 has BJD 2457939.6451977 TDB. Subtracting the archived time correction gives a UTC stamp consistent with the Kepler header dates. Including the readout correction for slice 2 and independently projecting the spacecraft position reproduces the correction to within 0.02 second. This checks the time convention. It does not improve Kepler's time resolution. [Archive manual](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/k2/_documents/MAST_Kepler_Archive_Manual_2020.pdf) · [Readout timing](https://archive.stsci.edu/kepler/release_notes/release_notes4/Data_Release_04_2010041511.pdf#page=43) · [Control selection](https://exoplanetarchive.ipac.caltech.edu/docs/API_k2_columns.html)
