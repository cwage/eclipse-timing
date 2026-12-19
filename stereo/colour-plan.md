# Does the light add up?

## Question and prior information

The [inner mass calculation](../results/inner-scale.csv) gives two possible
shares of Gaia G light for the wide companion. The sky motion measures
a displacement of the centre of light. Reversing the sign of that
displacement changes the answer. At the central velocities the possibilities
for TIC 360951739 are about 24% or 52%. An absorption line depth is a
poor way to decide between them. A narrow star with deep lines can win a
large share of the line signal with little share of the total starlight.

Prior to fitting I had seen the single-source temperature and dust entry
for TIC 360951739, the integrated foreground estimates through the Galaxy,
the catalogue photometry and the [TIC 350100733 comparison](size.md).
The calcium template temperatures are already selected from the same stars.
This check is exploratory.

## What I will compare

1. Use the 3D dust map from its first radius to the distance from the
   Gaia orbital parallax. Also look at stars in the surrounding degree
   within 15% of that distance. Use the first 69 pc separately, with
   stars within 3 degrees. Keep the individual targets out of the
   comparison. Quality flag zero, model parallax divided by its error
   above ten. The map and the comparison stars share inputs.
2. Fit the combined light of each system as one star first. Compare
   the dust-free case, the map, the field and an unconstrained dust
   fit. Keep the metallicity, extinction curve and band residuals
   visible. Give equal weight to the logarithm of the flux in twelve
   50 nm slices and J, H and Ks as in the previous comparison. Do not
   interpret the scatter as a likelihood. The optical bands are
   correlated and 2MASS might have caught an eclipse.
3. For the two main pairs, keep both possible G shares. Look for
   combinations that explain the colour, absolute flux, eclipse depths,
   durations and line widths together. Show how the result depends on
   inclination, third light, and any rotation assumption. Inspect the
   individual exposures and the shape of both eclipses before drawing
   conclusions.
4. If both signs can work, preserve both. Even if one works much better,
   the inferred masses depend on both moving-line assignments, and a
   radius deduced from rotation depends on alignment and synchronization.
   Keep the timing tests and forecasts fixed regardless of the outcome.

The two other systems serve as comparisons. There is no blind holdout or
new detection here. No age or membership inference is planned from colour
alone.
