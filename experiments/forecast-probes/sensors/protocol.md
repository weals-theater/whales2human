# Magnetic direction on the tag after four clicks

@weals-theater with OpenAI Codex · 21 December 2026 · exploratory

The sensor archive and these days were previously studied. In
particular, lean-trace looked at the length of a mean field vector
after three spectra, field-coherence at the angle between two sensors,
and [#427](https://github.com/DenisSergeevitch/whales2human/pull/427)
at a projection. Here we use opening timing to forecast how a single
magnetic direction evolves or co-varies with pressure. No new scores
seen. The tag can rotate independently of animal motion.

Use the twelve [T-916](https://github.com/DenisSergeevitch/whales2human/pull/916)
S06 files and S19A anchors, time split and pre-mark posture features.
The earlier call P is attributed to the wearer and A to the other
local role. u,v,w are log gaps of A in seconds, U,V,W the counterpart
of P. At A mark four forecast the next 61 samples starting on the next
tick. Normalize each three-component M vector to unit length. Compare
with the corresponding 61 samples ending at the last tick at or before
the mark. Drop missing, zero-norm or nonfinite records. No acceleration
features. Use timing, depth and posture history, adding the three
components of the last pre-mark unit vector, total angular travel and
the past value of the target. Keep dates with two or more cases.

[Questions](ideas.tsv) specify positive slopes. Index 0..60. Angles
use radians. Distance is the angle between unit vectors. A step is a
one-tick distance. For angular progress use distance from the initial
vector. Tangent plane coordinates are projections at that initial
vector. Use earliest ties, zero for empty fractions and undefined
correlations. Pressure comparisons use one-second absolute differences.
These measurements cannot establish a swim path or a response.

Hold out whole dates, fit a free intercept and ridge 10 after training
standardization. Compare equal-date MAE with history, training median
and the history-plus-cue fit after substituting the cue of every other
case that date in turn and averaging losses. Check coefficients and
losses by independent fitting. With at least 30 windows on five dates
retire for missing the expected slope or failing to beat history or
either control. Shortlist for ≥1% gain against each and positive gains
after every single scored-date omission. Otherwise open. These tests
share windows. No multiplicity adjustment or confirmation.
