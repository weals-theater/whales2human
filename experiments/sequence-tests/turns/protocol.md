# Conditional forecasts of a wearer's return

21 December 2026. @weals-theater and OpenAI Codex. Exploratory.
These are spent dates from the [S19A table](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/SOURCES.md#s19a-retagged-deployment).
No trial certifies hearing or even that no other sound intervened.
Use annotations from one recorder per day as in T-789, including
its vetoes for competing credits, invalid intervals and duplicate
starts. Count three consecutive rows in start order in one REC:
previous wearer P, non-wearer A (local role 2), same wearer B.
Exclude unknown wearer 9999. Require P finished before A, A
finished at least 50 ms before B, each start gap at most 30 s.
Score after the full marked A on the condition that a B is
documented with at least three clicks. No prediction of presence.
These conditions are retrospective. Keep B's first two intervals
out of every feature. Missing marks or changes in direction may
create apparent responses. No claims about an individual A.

For each call x and y denote log first and second intervals in
seconds, h=y-x, m=(x+y)/2, n the number of clicks, and z the log
last interval. The base uses P's x,y,z,log duration,log n, A's
log duration and log n plus log elapsed time P start to A start
and log time P end to A end. Each row in ideas.tsv adds one
preselected sound feature. Quantities in a target can use B.
Assess B's opening, continuation or return by its fifth click
or marked end, except final duration and endpoint summaries that
use its full call. Agreement with a constructed target may reflect
mathematical coupling. Do not attribute it to mimicry.

Ridge, training standardized (population SD, 1 for constants),
unpenalized intercept, slope penalty 10, hold out a recording
date at a time. Weight trials equally within date and dates
equally at evaluation. Absolute error for continuous targets.
For flags use clipped Brier loss. Rotate the extra cue forward
by floor(n/2) trials in test-date order as placebo. Keep only
dates with two or more trials. Require ≥30 trials on ≥5 dates,
and ≥8 in each target class if binary. Less stays open. Retire
for no gain or nonpositive mean added slope. Advance for ≥1%
lower loss, beating the rotation and positive gains on omitting
any date from the scored set. Otherwise open. No multiplicity
correction. Directional claims are provisional.
