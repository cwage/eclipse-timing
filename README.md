# Eclipse timing

This Python tool measures **how early or late an eclipse was**.

When one star passes in front of another, their combined light dips.
Give the tool a *light curve* (brightness over time) and a schedule
of expected eclipses. It finds the middle of each deep dip and prints
the difference from the predicted time in seconds.

## Try it with real data

You need Git, GNU Make and [uv](https://docs.astral.sh/uv/getting-started/installation/).
If you already have the project, open a terminal in its directory and
skip the first two commands.

```sh
git clone git@github.com:cwage/eclipse-timing.git
```

```sh
cd eclipse-timing
```

Set up a local Python environment with the required libraries.

```sh
make setup
```

Time two eclipses using [39 hours of measurements](data/derived/original-light.csv)
from the TESS space telescope. The data are included.

```sh
make example
```

```csv
cycle,mid_bjd_tdb,offset_s,depth_pct,status
0,2460937.08077505,-54.2,3.54,fit
1,2460937.88016443,16.1,3.60,fit
```

**Read `offset_s` first.** The first eclipse came 54.2 seconds early.
The next came 16.1 seconds late. Each row also gives the orbit number,
the midpoint in days and the percentage of light lost.
[See both dips on the graph.](figures/tic-33445288.png)

## Use your own light curve

The [script](tools/time_eclipses.py) reads a CSV and prints CSV to the
terminal. Replace the sample path and three numbers with yours.

```sh
PYTHONPATH=src .venv/bin/python tools/time_eclipses.py data/derived/original-light.csv --period-days 0.7985752 --epoch 2460937.0814024 --width-min 68
```

| Input | Meaning |
| --- | --- |
| `bjd_tdb` column | Observation times in days, in increasing order. Use full barycentric Julian dates on the TDB time scale. |
| `relative_flux` column | Brightness relative to normal. Zero is normal and −0.01 is 1% dimmer. |
| `--period-days` | Days between successive deep eclipses. |
| `--epoch` | Predicted midpoint of one deep eclipse in the same time system. This is cycle zero. |
| `--width-min` | Width of the dip in minutes, measured halfway down. |

Use regularly spaced measurements covering both sides of each dip.
The [fitter](src/eclipsetiming/tess.py) skips poorly sampled eclipses and
searches up to 2% of an orbit before and after the prediction. A blank
time means the fit hit that limit (`at_limit`) or found no dip (`no_dip`).
Check the light curve before treating a fitted time as evidence of an eclipse.

## Reproduce the TESS and Gaia analysis

This check uses the included data to [estimate an orbital period](docs/original.md)
from Gaia’s measurements of a star’s motion and [compare two predictions](docs/early.md)
for eclipses in two other systems.

```sh
make highlights
```

Each row covers one TESS observing run (`sector`) for one star system
(`tic`, its catalog number). Both columns give median errors in seconds.
**Closer to zero is better.**

- `constant` assumes equally spaced eclipses.
- `outer` uses Gaia’s measurements to account for changes in light travel time as the pair moves closer or farther away.

The [check](tools/highlights.py) compares seven rebuilt tables and a plot
with the saved copies.

## How long is the wider orbit?

If an eclipsing pair orbits a third star, its light has farther to travel
during part of the orbit. Can we recover a known orbit from those delays?
We chose two pairs whose Gaia periods we already knew. Both fits below
use only the TESS eclipse times. We [planned](docs/free-period-plan.md)
to try a sine wave first and an elliptical orbit as a check.

| System | TESS sine wave | TESS ellipse | Gaia sky motion |
|---|---:|---:|---:|
| TIC 360951739 | 912.2 days | 899.5 days | 895.1 days |
| TIC 289095474 | 748.7 days | 745.3 days | 744.4 days |

**Why the individual eclipses matter.** Leave out the first season for
TIC 360951739 and fit the 105 remaining eclipses. The sine wave gives
956.5 days. Reduce those same eclipses to six points, one per observing
run, and it gives **181.8 days**. [See what the six points miss](docs/free-period.md#what-one-point-per-run-leaves-out).

Repeat that quick check for both pairs, leaving out each season in turn.

```sh
make period-medians
```

The full example runs offline after setup and takes a few minutes.

```sh
make periods
```

The last lines compare [both timing fits](docs/free-period.md) with Gaia.
They also show how often the elliptical fit predicted the
[calcium lines in Gaia’s spectra](docs/free-period-spectra.md) better
than a shorter orbit.

Open [figures/free-period.html](figures/free-period.html) locally to compare
the orbits. All examples above use the files in Git. The
[full replay](docs/reproduce.md#replay-bundle) needs a separate archive.

[Input data](data/derived/) · [Results](results/) · [Plot index](docs/guide.md#plot-index) · [Methods](docs/methods.md) · [Tests](docs/reproduce.md#quick-check)
