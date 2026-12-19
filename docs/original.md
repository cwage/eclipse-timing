# The star in the 19-hour clip

[Post](https://x.com/cwage/status/2134188664259293228) · [Full-size figure](../figures/tic-33445288.png) · [Check order](../stereo/original-plan.md) · [Other targets](../MORNING.md)

**TIC 33445288** is TYC 6431-1534-1, Gaia DR4 5037281478908669184.
The interval between deep dips is **19 h 10 min**. A shallower dip
occurs about **9 h 35 min** after each deep one. The deep dips are
about **65–72 minutes wide at half depth**. The whole eclipse lasts
longer. These are measurements of changes in the combined light of
unresolved stars.

![TESS brightness and radial velocity measured by Gaia](../figures/tic-33445288.png)

## What the clip shows

The source sequence covers 39 hours in September 2025. It contains
702 consecutive, quality-zero TESS exposures, one every 200 seconds.
The upper panel above shows 435 samples around two deep
eclipses. Its zero is the median light of the observing run. The
movie subtracts 96% of the steady field in the **image** and stretches
the contrast. The graph uses aperture measurements before that display
step. The star never disappears in the measurements.

The light also rises and falls gradually. Measured relative to the
local trend, the two deep dips in the clip remove **3.49% and 3.56%**
of the light. The shallow ones remove 0.61% and 0.51%. The low points
near −5% on the graph include the broader variation. A 3.5% loss of
combined light does not directly give the size of the object in front.

| Local fits in five TESS observing runs | Windows | Median loss |
|---|---:|---:|
| Deep | 145 | 3.44% |
| A quarter orbit later | 144 | −0.15% |
| Shallow | 146 | 0.65% |
| Three quarters of an orbit later | 147 | −0.12% |

A negative value means slightly brighter than the fitted background.
These off-eclipse measurements show the uncertainty in fitting that
background. Counts refer to windows that passed the coverage cuts.
[Individual measurements](../data/derived/original-dips.csv) ·
[Width by sector](../data/derived/original-widths.csv) ·
[Summary](../results/original-depths.csv) ·
[Light from the clip](../data/derived/original-light.csv)

## A check with a different spacecraft

Gaia took 44 spectra between 2014 and 2019. All 44 single-source
velocities pass the archive validity flag and have outlier status
zero. I checked the transit IDs and times individually. The spectra
measure the component of motion along our line of sight. The stronger
eclipse occurs close to when the bright star turns from receding to
approaching. Half an orbit later it turns the other way.

I searched the speeds from 0.1 to 10 cycles per day without supplying
the TESS period. The strongest period was 0.7985855 days. Measurements
of three calcium lines from the same spectra give 0.7985869 days.
The TESS reference is 0.7985752 days. The difference of about one
second is between estimates, with a larger uncertainty possible.
All three round to **19 h 10 min**. The white curve in the figure is
a separate illustration, a sinusoid with the TESS period held fixed.

In six repeats I removed each sixth of the time span in turn. The
largest removed group had 13 spectra. The strongest peak always
returned within 1.5 seconds of the TESS period in both extractions.
These are checks on a known signal. The calcium and published velocities
come from the same photons. [Speeds](../data/derived/original-speeds.csv) ·
[Periods and fits](../results/original-motion.csv) ·
[Competing peaks and omissions](../results/original-blocks.csv)

| Predicting velocities on omitted dates | RMS miss, km/s |
|---|---:|
| Constant | 44.0 |
| Half the period | 47.4 |
| Twice the period | 45.6 |
| TESS period and phase | 17.9 |
| TESS period with phase fitted | 16.7 |

These predictions use the TESS clock. The predicted velocities for
the omitted dates use coefficients fitted to the remaining dates.
The phase fixed by TESS assumes a circular orbit with the brighter
star behind at the deeper eclipse. Allowing the phase to move, the
mean-speed crossing comes **24 minutes late** in the published
velocities and **14 minutes late** from calcium. The discrepancy
remains unexplained. [All predictions](../results/original-forecasts.csv)

**The evidence favours an eclipsing pair.** A planetary orbit this
short is possible in general. [55 Cancri e orbits in about 18 hours](https://science.nasa.gov/exoplanets/super-earth/).
Here the velocity swing has a fitted half-amplitude near 64 km/s.
Together with two unequal eclipses it points strongly to a stellar
companion. The figure does not resolve the two stars.

## Where the evidence runs out

A second moving set of calcium lines did not help on omitted dates.
When I let the spectral fit find its own period near the Gaia velocity
peak, the second set increased the summed weighted squared error by
0.89%. Its slow velocity coefficient was close to a search limit. At
the fixed TESS clock, adding a component moving opposite the primary
in the short orbit increased the error by 0.53%. A stationary set
increased it by 0.64% and a slowly moving one by 0.80%. None of the
three calcium lines, held out of velocity estimation in turn, changed
that conclusion. The line depths for a held line were learned only
from the training dates. A faint companion could be missed.
[Profile fits](../results/original-profiles.csv) ·
[Individual dates](../results/original-profile-visits.csv) ·
[Fixed clock](../results/original-fixed.csv) ·
[Losses](../results/original-fixed-visits.csv)

Gaia's [sky orbit](../data/derived/cohort-orbits.csv) is about 687 days.
All five TESS visits sample the same side of the predicted delay.
Assigning that orbit's light travel time directly to the eclipsing
pair reduces the median absolute error on an omitted visit from 50 to
32 seconds for the deep eclipses. This assumes the moving centre of
light tracks the pair. The velocity scale of the slow motion changes
sign in one omission. **A third star is plausible. Its link to the
short orbit is less secure than the eclipses.**
[Timing by visit](../results/original-clock.csv)

## Priority and provenance

[Qiang et al. (2025)](https://doi.org/10.3847/1538-4357/adc2fc)
already listed TIC 33445288 as an eclipsing binary candidate. I
checked row 732578 of the [machine-readable table](https://content.cld.iop.org/journals/0004-637X/984/1/49/revision1/apjadc2fct1_mrt.txt).
Its class code 0 is a prediction. The table gives no orbital period.
[Bashi & Tokovinin](https://arxiv.org/abs/2411.17819) flagged possible
multiplicity. The [TARS rotation catalogue](https://zenodo.org/records/18342591)
and Gaia's rotation table also have the short rhythm.
A claim of first discovery would be unsupported.

Upstream files and the movie recipe live in the adjacent TESS project,
under `notes/blinker-followup.md` and `data/blinkers/`. The import
uses the 2.6 pixel aperture, sector and pair files from
`scripts/blinker-cadence.py` and `scripts/blinker-pair.py`, the
calcium measurements from `scripts/blinker_lines.py` and the
original [Gaia DR4 spectra](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_spectrum.html).
The local replay works from the copied measurements. To repeat that
import on the original machine, from the eclipse-timing directory, use

```sh
PYTHONPATH=src .venv/bin/python -m eclipsetiming.original --tess ../tess
```

[Import and period search](../src/eclipsetiming/original.py) ·
[Date and clock checks](../src/eclipsetiming/original_checks.py) ·
[Profile code](../src/eclipsetiming/original_profiles.py) ·
[Figure code](../src/eclipsetiming/original_figure.py)
