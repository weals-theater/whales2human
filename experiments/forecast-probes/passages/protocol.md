# Is the return aligned with a grid set before the other voice?

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

Use [S19A](../../../SOURCES.md#s19a-retagged-deployment) and the
[pulse screen](https://github.com/weals-theater/whales2human/tree/aa0997dc77bf27d6026db6554f929beee4d34ee8/experiments/response-screen/roles)
selection without IPI requirements. The 81 earlier triples and
[T-922](https://github.com/DenisSergeevitch/whales2human/pull/922) all-tag
counts and timing results are known. No scores for these questions
seen. Unlike the continuation forecast in [#242](https://github.com/DenisSergeevitch/whales2human/pull/242)
or the within-series adjustment in [#519](https://github.com/DenisSergeevitch/whales2human/pull/519),
freeze at the marked end of A. Can its structure forecast where
the first returning click of B lands relative to P's own clocks?

Keep the tag with most known valid wearer calls per date as in
the pulse screen. Use consecutive P,A,B in one REC, unique starts,
same known wearer P and B, unassigned role 2 A. At least three
marks each, positive gaps and first two at least 10 ms. Apply the
same competing focal veto at less than 2 ms per gap. P ends before
A starts. Condition on B starting at least 50 ms after A ends.
Both onset separations at most 30 s. This conditional timing
comparison cannot establish identity, hearing, response or absence.
The call boundary itself may need later confirmation.

Set zero at P's final mark. Let t1,t2,t3 be absolute times of B's
first three marks relative to that zero. For P, F is the first gap,
L the last, M the median, H the mean of the first two gaps, U the
mean of all gaps, D the total duration and n the number of gaps.
A regular grid with period q has signed residual r(q,t) = t/q
minus floor(t/q + 0.5) and error e(q,t) = |r(q,t)| in cycles.
For a repeating template use absolute distance to the nearest mark
including the endpoints of each repeat, in seconds. P's complete
template repeats every D. Its opening pair repeats every 2H.
No clock origin, period, template or target uses A. For A and P
the internal phases are cumulative time divided by duration
excluding both endpoints. First ties for extrema. Strict tests.
All twelve [questions](ideas.tsv) expect positive slopes.

History includes logs of first, second, final, median and mean
gap, duration, gap count and largest over smallest gap for each
of P and A. Add the longest gap share of P, log P end to A start and log P end to A end,
plus sine and cosine of the phase of A end on P's F,L,M,H,U,D,
and 2H grids. This controls known opportunity, including the
earliest possible return. No time of B enters the predictors.

Keep dates with two or more cases. Hold out dates, ridge 10 with
free intercept and training population scaling (unit SD below
1e-12). Compare equal-date absolute loss or clipped Brier for
history with and without the cue, training median or prevalence,
and every other A from the same date in the cue alone. Rescale
each donor's positive gaps proportionally to the observed A span.
Keep the test P, history and target fixed. Average losses over
donors. This specificity control breaks the link to the observed
A shape while preserving boundary timing and repeated use of P
in predictors and targets. Donors are unavailable online.

Require 30 cases, five days with within-date cue variation, eight
nonmodal values, eight per binary class and at least 20 cases
whose cue changes under some donor. Otherwise open. Retire on a
nonpositive mean standardized slope or failure to beat history.
Select only for 1% or more improvement on history, beating both
other rivals and a positive gain on history in every omission of
a scored date. Otherwise open. Check with a second solver and
separate integer grid calculations. No multiplicity correction
or new data. Any selection requires new tests and receiver checks.
