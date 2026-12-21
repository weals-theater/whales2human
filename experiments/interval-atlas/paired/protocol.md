# Matched rhythms from other recordings

21 December 2026 · @weals-theater and OpenAI Codex

The Mauritius result and the rotations on S19A (323 windows, 2.18%)
and S04 (40 windows, 5.79%) are known from [T-789](https://github.com/DenisSergeevitch/whales2human/pull/789).
These exploratory checks reuse annotated clicks after a complete
window. The first is a post hoc challenge to the selected maximum.
There is no prediction of behavior or inference about reception.

Use the zero-origin T-789 windows with overlapping in-bin spans and
the S19A and S04 primary filters. Replace only the non-wearer's interior
by the relative click positions of another eligible non-wearer in that
collection and date, same in-window count but different REC or May clip.
Map first and last exactly onto the original endpoints by linear scaling.
Compare each outcome to its mean over all such donors. Separately use
donors on other dates in the same collection. Keep the endpoints, including
potential shared timing cues. Synthetic positions have no matched audio.
They may change assignment constraints or create collisions. A role does
not establish an individual. Repeated donors are correlated.

Average within REC/clip, then equally across units within date, then
dates equally. Require 12 qualifying windows per collection with at least
4 dates in S19A and both dates in S04. If either lacks support leave open.
Retire if mean advantage is nonpositive in either collection. Otherwise
advance only with positive differences after omitting each date and also
for other-date donors in each collection. Otherwise open. No multiplicity
adjustment. For each outcome abstain when undefined or no defined donors.

Use seconds, pool sorted X (wearer) and Y (other), retain ties in that order.
Margins excluded. Means over positions equally. Exact half-span goes to
second half. Nearest distances absolute. Phase only for strictly internal Y
in positive X intervals. Definitions follow in ideas.tsv.
