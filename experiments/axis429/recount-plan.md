# Local review of #429 and #454 (2026-12-21)
Retrospective numerical verification only, all scores known. Credit @lazarevtill and @vezmenov.
Rebuild @vezmenov's split in #429 at bf7fda79 from pinned S19A and S06 v2 (heard-call.sha256).
Use original 3, 8, 13 s exclusion and allocation rules, nonwearer onset t on the wearer's tag.
Recount body-axis swing from t−8 to t and t to t+8 relative to original same-state controls.
Split each call's original controls at 60 s (inclusive near, earlier or later, integer offsets).
Count calls with both bands, average within-call shares beaten, half for ties, count centers in REC brackets.
Expect higher far rank already before t. Compare to the public split to rounding.
Rebuild #454 at 3fdc4040 from S19A and S06 v2. Use original eligible links and screens.
A credited wearer, B nonwearer on B's tag, per-tag first mark as origin, B path rate +2 to +4 s.
Reproduce the 101-case table, uncut and 90% forecasts, previous two seconds, gains for B minus A
(equal dates and removing both small dates), strongest reported miss and compatibility fix.
Fail a numerical reproduction for different denominators, date counts, or scores differing beyond published precision.
No training or new biological inference. Different questions and overlapping, previously examined dates.
Neither annotation nor an absence of marks can establish attention, identity or silence.

## #429 exact date review, f5073406 (2026-12-21)
Retrospective. Known disagreement in the review and reply over the exact
sign counts, before-call roll and 8 vs 13 seconds. Same 3/8/13 second
eligibility, first nonwearer starts and controls as above. Fixed tags,
dates and samples. No new confirmation or behavior forecast.
Use the published 12 measures and 12 absolute deviations from each
within-set median. Compute the maximum absolute call-weighted rank
departure from 1/2 across all 24 for the eight seconds before and after
the cue. Enumerate all sign flips of whole date sums for the null.
Check the author's implementation on the unchanged assignment.
Rebuild independently from the source with SciPy negative pitch,
body-axis twist from the relative rotation. Check the three after p
values rounded to 3 decimals (.102, .104, .201), before-call roll
and counts separately. Test positive pitch only as a diagnostic.

Competing explanations include quiet-duration selection, orientation
convention and numerical rank ties. For an even total number of moments
including the call, the two central values must have identical absolute
deviations from the median in exact arithmetic. Check comparison against
the call, assigning both 1/2 for this forced tie (including duplicates).
Use no arbitrary tolerance to select ties. Count non-tied implementations
on these exact central ties and rerun the same sign reference. If ranks
and tails match to all printed digits, retire that numerical concern.
Otherwise list changes, with date breakdown for any 8 s post-call
case, and check if any after comparison crosses .05. Compute whole-date
tails in integer units of 1/1680 for ranks (1 to 8 controls). A difference
need not explain any other reviewer's code. These are diagnostics on
previously studied records with no independent behavioral inference.

## After the response on #429, e55f26fb, exploratory

First replay the published fix and its new regression test against old
and new rankers. The author now reports a date tail near .008 after
the call for a twist around the fixed horizontal axis at zero heading,
but .004 before it. Body-axis results known. Keep the published 3 s
eligibility, 131 calls, 603 controls, 14 dates, two 8 s windows and
24 measures fixed under the exact-tie rule agreed above. The original
annotation screens look ahead. No independent callers, no forecast
horizon or new recordings. This tests sensitivity of a retrospective
measurement. #662 tested heading vs direction on other cases.

Can the apparently unusual after-call result be separated from a
pre-existing state by rotating the horizontal reference? Test all
integer azimuths 0 through 179 degrees with the same rotation on all
dates. For the fixed axis use the world-frame relative rotation,
project quaternion vector onto (cos θ, sin θ, 0) and take the absolute
wrapped twist about that axis. Repeat roll and its unusual version.
Keep all other measures unchanged. Compare with body twist and plain
wrapped roll difference. Abstain if original three 3 s reference tails
or ranks fail to reproduce to reported precision.

Report how many orientations reach a whole-date tail ≤.05 after
the mark, and the largest and smallest ranks, with 0 and 90 degrees
shown regardless. These are sensitivity readings, not trials.
Use the same date sign vector across all measures and orientations.
Enumerate 16384 patterns for the family maximum of the absolute
centered rank departure separately for after and before. Primary
diagnostic is the maximum absolute after-minus-before mean rank
difference over the same family. A directional response interpretation
would need a higher post-call rank for the fixed-axis reading at zero,
a positive difference there beyond the most extreme 95% of the
absolute family null and stability to deleting any date. Otherwise
leave the reference-dependent cue unsupported. The zero-axis direction
already fails from the reported ranks. Do not relabel this as a new
test of behavior. Shared activity or tag heading can change projections.
No identification of physical north, no new model selection. Include a
body-frame invariance check after adding 90 degrees to both headings.
