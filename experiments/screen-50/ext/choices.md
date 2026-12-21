# Implementation decisions before outcome calculations

Local exploratory screen after the shared question list was frozen
at 66e8811978187b795dcfae9fd6b4e7a377f16624. The choices below
resolve details left open in that list. All the recordings have
been used before. The support screen read only histories.

Use support.py for grids, history cuts and units. Stop at missing
baseline or follow-up on B. For S148M train on 199 and score 182
and 186 separately. For S160W hold out each pair as an entire group,
then average pair scores. Use the 25 nearest distinct recipient
minutes by L1 distance after training-only feature standardization,
file/time order to break ties, no fitting on a scored group.
Inputs are five depth increments and current depth of B and B's five
buzz flags and stroke counts. For S148M use counts, regular time,
buzz time and pitch too. Include both movement histories for
buzz-surplus, minute-budget, excursion-side, return-band and
buzz-minimum. For buzz-surplus require ≥1 donor start in the two
bins and include the total donor buzz time there. Older cue at −5,−4.
For minute-budget include A's total active time, clip numerical excess
up to 1e−6 s and exclude larger violations. For pitch-curl require
both future absolute angles ≤ the latest. The older A bin is −4.

For cluster-bins the conditional permutation mean averages all six
placements of two marks. For excursion-side use t−5 through t as
the range. Class order is no exit, shallower, deeper. For return-band
compare forecasts for the same B target, replacing B's historical
layer features with A's in the control. They are the distinct count,
nearest distance and average distance to the layer centres from B.
Shift the entire grid by 12.5 m, reselect and refit for that check.
For buzz-minimum use older bin −4 and the mean of every nonzero
cyclic shift within directed test pairs. Clip probabilities and
fractions. Charge squared probability error or its sum across classes.

For joint-drift align to first tag, taking the others' latest boundary
at or before t. Use two subsequent minute steps per tag, no missing
depths or nonbaseline follow-up on the outer tags. Compare 25 nearest
histories in the other trio using current depths and five past changes
and marker flags on the two outer tags ordered by depth. Compare all
nonzero rotations of the middle signal within encounter. Shift the
Gulf middle signal ±one minute against unchanged histories.

For the instrument checks take complete bins inside common coverage.
Use fixed bins under clock perturbation, with and without deleting
one bin at each end per tag. Match only on strictly positive overlap.
For buzz-cap use the interval union with missing labels unconstrained.
For clock-race rank b shifts around the nearest b start for each of 30
a minutes, require complete flags and depth under every shift and use
fractional credit for tied optima. Test the SWSS 27 offsets on the
T-673 histories, recomputing selection for each offset, with the
two-minute linear projection and original rank convention.
