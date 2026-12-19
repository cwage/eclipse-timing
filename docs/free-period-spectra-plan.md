# Can the TESS clocks predict the spectra?

19 December 2026. Written after the TESS fits and the sky-orbit comparison.
The [earlier spectral work](spectra.md) informed this test. The spectra,
the behaviour of three broad observations and the signs expected from
the previous work are already known. The timing solutions are fixed.
This test uses neither Gaia orbital elements nor its measured velocities
to calculate either star's motion.

## Prediction

If light travel time explains the variable part of an eclipse delay,
its rate of change multiplied by the speed of light predicts a velocity
along our line of sight. An increasing delay means motion away from us.
Keep the predicted amplitude, phase, sign and period. Only the periodic
term contributes. The fitted linear term corrects the short clock.

Evaluate the [timing solutions](free-period-plan.md) on the dates of
the Gaia spectra. Compare the winning sine and ellipse with their best
competitors more than 10% away in period. Recover the fast orbital phase
from the same schedule in each case. Use the same convention as in the
[calcium analysis](widths.md), a decreasing velocity zero crossing at
the deep eclipse for a circular inner orbit.

## Test

Use the existing [calcium profile model](../src/eclipsetiming/line_templates.py).
One pattern has the fast velocity plus the predicted wider motion.
The second pattern has a free multiplier of the same wider velocity.
Learn the fast amplitude, second multiplier and both line profiles from
the training spectra only. The sign of the second multiplier is free.
Opposite signs would be consistent with an outer companion.

Use the six fixed intervals of the full spectroscopic time span. Omit
each in turn and score all its transits, allowing the usual continuum
offset and slope for each line. Use all 29 and 39 spectra for the main
test. Compare total weighted squared error on omitted data for the long
and short solutions within each family. Count how many intervals favour
each solution. Retain per-transit errors. Use the original 300 km/s
half-window and unit ridge penalty.

Check each winning period with the pair's predicted velocity reversed
or zeroed while retaining its eclipse phase and freeing the other
profile's velocity multiplier. Also test a linear clock with a
stationary second profile. Repeat with 225 and 375 km/s windows, 0.1
and 10 times the penalty, valid broadening measurements only and those
valid measurements with the [width outliers](spectra.md#the-three-visits-that-matter-most)
removed. Preserve the time intervals for every comparison.

Agreement would support a particular timing solution and the direction
of motion. Blending, the assumed line profiles, extrapolation beyond
TESS and the repeated use of the same observations limit that inference.
No individual mass or discovery probability follows.
