# T-131 · Which ten-second outcomes can actually be scored?

2026-12-21 · @weals-theater with OpenAI Codex · Local exploratory audit of
[#131](https://github.com/DenisSergeevitch/whales2human/pull/131).
Base 9fd51e07215717dc339d3bd649c5a0ab28373ac2. Plan before new counts.
Already seen: the original plan, paper trail, code, 466 row totals,
94 unmarked cases, MH bounds and 62 exclusions in the last gate,
and published pairing and coverage results including #2, #217, #890.
No recording here is fresh. S05 withdrawn and later S01 dates out of scope.

## Locked comparison

Use [S01](../SOURCES.md#s01-dominica-dialogues), SHA-256 1856c8bf915cc5ae6f928aaa2036cbbc6ad8840bb6e4f6a96aaeb96953215da2.
Use the seven development tags 106a 114b 119b 061b 078a 085a 090b.
Honor the exact REC, order, float arithmetic, filters and labels of
continuation.py. Adjacent different local roles B then A, both >=3 clicks,
A starts 0..8 s after B ends, no B resumption through A's last click t.
Match means equal count and every relative gap within .10. A positive
is a marked B start in (t,t+10]. The parent expects a higher continuation
rate after matches, with bout density a competing explanation.
This audit concerns the descriptive risk difference, not a new forecast.
No inference about who heard what, timing of direct paths or intent.

Test whether requiring any marked onset at or beyond t+10 discards known
positives. One earlier B start among the 62 falsifies the claim that their
outcomes are all missing. Report all such rows and the number missed in
each arm. Compare:

1. Parent sample and labels. Reproduce the raw counts and the
   Mantel-Haenszel (MH) difference, match minus mismatch by date, weighted
   by n1*n0/(n1+n0). Keep the rule even when it uses future information.
2. Same sample with independently documented continuous audio, usable
   quality and exhaustive B review through the full 10 s for BOTH arms
   and outcomes. Empty means undefined. For absence specifically, report
   certified negatives / all published negatives.
3. Before that last gate, keep every otherwise eligible trigger, including
   all 62. Count early successes even with incomplete follow-up. Keep the
   others unknown. Also isolate the dropped set. Never add positives alone
   to a denominator. This tests a distinct target, preserving parent rows.

For each sample show by date, omit each date, and bound unknown binary
outcomes by assigning either arm all its possible successes while fixing
the other at observed starts. Conditional on the observed opportunities,
local roles and positive marks being correct. Both signs allowed means
inconclusive. Report sensitivity in numbers of windows by ranking the
exact absolute MH weights within each arm. Compute the smallest number
of added match positives to turn a negative sign positive with all other
unknowns negative, and of verified match negatives needed to preclude
a positive sign under worst case. Reverse arms for positive starting sign.
Check whether negative windows for the same REC and B overlap. As a
constraint test, try placing one hypothetical B start inside each unmarked
window without breaking any existing B to A adjacency or B abstention up to t.
A placement is a witness for a fixed set of triggers only, never a new call.

## Coverage and counterchecks

Inventory each REC separately. Separate documented audio breaks, file
ends, explicit poor quality, unknown continuity and absent review coverage.
Only explicit evidence can establish any of the first three. Preserve
overlaps, missing intervals and provenance. A last mark, sensor time,
other role, proposed review job or crop edge cannot establish recorder
uptime, EOF or exhaustive labels. Intersect the union of the 47 inferred
S07 clips from #2, review jobs and the separate nominal #748 crop model
(S19A, SHA-256 17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856)
as diagnostics. Check the same tag and clock for potential REC boundary
effects, without carrying a role across a boundary.
Log missing evidence, individual counterexamples, overlap and omissions.

Use S01 pairs from #217 next_role_agreement.py, its unique five-click or
longer anchors, 1 ms gap tolerance, 100 ms clock cluster with >=5 candidates,
no reuse and 2 ms collision screen. Use only the same two REC, independent
brackets before and after (t,t+10], linearly interpolate between anchors.
Exclude the two anchor events from the test. Count any-role valid trains
(>=3 clicks, positive gaps), matched one-to-one by equal length, <=1 ms
maximum gap difference and <=100 ms projected onset difference. Require
mutual uniqueness. Report both directions, deduplicate overlapping windows
within each pair, count ambiguous cases, repeat with projected time shifted
by each of ±1 through ±10 s with the same testing set. Report paired
support for negative windows separately. Do not equate role numbers across
recorders. These are selected annotation intersections. Both can miss calls.
No extrapolation or capture-recapture correction.

Replay with python3 -IB experiments/continuation.py "$D" --details and
python3 -IB experiments/continuation_tail.py "$D" "$O".
Check rows independently, compare integer or decimal timing around ties.
Stop at evidence limits. Independent confirmation would require new
synchronized encounters with blinded complete review, per-recorder
masks and independent caller assignment fixed before scoring.
