# Does the second half preserve the ordering of the first?

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

Use [S01](../../../SOURCES.md#s01-dominica-dialogues) DominicaCodas
and [S02](../../../SOURCES.md#s02-pacific-codas) Pacific v2. We know
earlier work on trio properties and timing choices including T-938.
No scores seen for the following assignments. At click four given
at least seven marked clicks use positive, finite first six intervals,
valid dates (either Dominica delimiter) with two or more eligible
calls each. One test case per row. A,B,C are known. D,E,F are
hidden. No online segmentation, recipient or continuation claim.

Let x=A,B,C divided by their sum and y=D,E,F divided by theirs.
M, H, L are median, largest, smallest of x. For a permutation p,
loss d(p) is the sum of absolute differences between y and x in
that order. Thus 231 places B first, C second and A third.
I=123, R=321 and U=uniform thirds. A strict win excludes a tie.
For each comparison predict a positive slope. Ties, equalities and
rank comparisons use exact decimals. First seven targets are binary
with clipped Brier loss. Remaining six use MAE. Different targets
test different assignments, not replication. Simple shapes, rounding
and coda selection can predict rearrangement costs by themselves.

Use log A,B,C and their log total, x, sorted x and signs of
A−B, B−C, C−A as history. Add the scalar cue. Train separately
on each catalogue, test on the other, ridge 10, free intercept,
population SD scaling replacing values below 1e−12 by 1. Compare
to training median or prevalence, and moving only the added cue
forward floor(n/2) rows cyclically per test day in file order.
Average loss within date, then equally across dates. Verify
assignment scores separately and refit in original units. Report
misses, slopes, date wins and worst omission.

Require both sides ≥30 cases, five dates, eight nonmodal cues
and eight observations per binary class. Unsupported tasks stay
open. Retire if slope is nonpositive or history is not beaten in
either direction. Select for a stronger test only if both gain
≥1% against every reference and all omissions still beat history.
Otherwise open. No correction for selection among hypotheses.
