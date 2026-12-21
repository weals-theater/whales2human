Exploratory screen. S19A and S06 as in #670. Require 12 s of history and
7 s of forward coverage, no wearer start from one second before onset
through mark four and three gaps at least .010 s, per the #670 check.
Issue at mark four, take six seconds from next tick. Use preceding six and
earlier six for history of the two paths, roll, tilt, pressure change,
tilt drift, heading efficiency and velocity jumps. Turn uses #670 cosine
correction. Zero path gives zero efficiency or terminal fraction.
Switch compares the two paths' ordering to the previous six seconds.
Hold out dates. For #682 releases use consecutive complete buzz triples,
average speed DSWP, speed_3d_mps CETI. Forecast at buzz k end. Control
for two prior outcome levels when available, current and previous log
duration and log median rate and order. Include preceding count or rate
contrast when relevant. Train on DSWP, score only on CETI.
Both panels use ridge 1, training standardized, free intercept. Clip
probabilities to [0,1] and continuous to nonnegative. Orient cues to
expect positive slopes. Compare equal date or tag mean Brier or MAE.
Rotate the cue by half the rows within date or test dive. Require
positive mean slope and gain over history. Flag leads only if better
than rotation with positive gains after each test cluster omission.
Reused data and correlated screens. No confirmatory p-values.
