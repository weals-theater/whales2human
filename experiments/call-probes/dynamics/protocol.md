# Timing and the coupling of tilt and pressure

@weals-theater with OpenAI Codex · 21 December 2026 · exploratory

The days and recordings have been studied. These twelve outcomes
were selected before scoring. Test whether timing anticipates how
pressure changes track posture in the same animal. Prior work
includes tilt alone, pressure alone, heading versus pitch (#777),
steering-depth and magnetic direction versus pressure (field-distance).

Use the twelve original [T-916](https://github.com/DenisSergeevitch/whales2human/pull/916)
S06 tags with S19A, the same timing, movement history, overlap and
credit rules. P is the earlier wearer call and A the other local role.
Use A's fourth mark as cutoff. u,v,w are the first three log gaps in
seconds of A, U,V,W those of P. [Questions](ideas.tsv) specify
positive slopes. Keep complete windows on dates with ≥2 examples.

For each six-second window use 61 samples from the next tick onwards.
The prior window ends on the last tick at or before cutoff. Let d be
the six signed one-second pressure steps (end minus start) and s the
six means of sine of pitch on those seconds (ten samples per second,
excluding the left boundary). D and S are their absolute values. For
fractions of total activity normalize D and S separately by their sums.
Use zero for zero denominators and earliest ties. Check that outcomes
are invariant to reversing pitch. Neither signal identifies swimming
speed. Tag movement, pressure artefacts and timing error remain possible.

Fit history (T-916 pre-mark timing and posture, plus the past value
of that target and past means of D and S) against history plus one cue.
Use ridge 10 after training standardization and a free intercept, holding
out whole dates. Check with a raw-unit QR fit. Compare equal-date MAE
with history, the training median and substitutions of the cue of each
other same-tag window in turn, averaging absolute losses. Require 30
windows and five dates. Retire for nonpositive mean standardized slope
or failing to beat any control. Shortlist if gains are ≥1% against each
control and stay positive after omitting any one scored date. Otherwise
open. These screens reuse dates and have no multiplicity correction.
