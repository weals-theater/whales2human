# Do deviations from regular timing carry between local roles?

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

Reuse the [P,A,B selection](https://github.com/weals-theater/whales2human/tree/a288631207579b0146d192f006d0b8441464e226/experiments/forecast-probes/passages)
in [S19A](../../../SOURCES.md#s19a-retagged-deployment). We know 81
triples, earlier timing and return phase scores. No scores for these
questions yet. At the end of unassigned local role A predict the
internal shape of the next marked coda B of the wearer, given the
previous coda P by the same wearer. No IPI gate. Retain the chosen
tag per day, 30 s onset limits, nonoverlap, unique starts, competing
credit veto and 50 ms wait. We assume these annotations including
B's existence. No claim about online boundaries, hearing or source.

For each coda with n gaps and duration D, let u=i/n and residual
r=t_i/D−u at its interior marks, times relative to first. Use exact
integer signs. Score the [12 statistics](ideas.tsv) on each coda
separately. For bank use u at earliest minimum r including only
interior marks. Cross uses strict opposite signs on adjacent interior
marks. Skew uses sum of squared positive residuals over all squared.
Flank uses |u−1/2|. Chord splits by u, giving u=1/2 half weight
in each mean. Cover requires |r|>1/(2n). Mirror averages over all
interior marks. Use zero when a denominator vanishes.

History uses log gap count, log duration, log first and last gap,
and log median gap for P and A, log onset separation and P's value
of the target. Add the corresponding statistic of A, expecting a
positive slope. Withhold each complete date (two cases minimum).
Use training population scaling, ridge 10 and free intercept. Compare
date-balanced absolute loss (clipped Brier for both) to history,
training median or prevalence and every other same-day cue in turn,
averaging substitution losses. Require 30 cases, five varying dates,
eight nonmodal cues, and eight per class for the event. Otherwise
open. Retire if no positive mean coefficient or no gain over history.
Select only for ≥1% gain against each control and positive gains
against history on every date omission. Otherwise open. Verify with
an independent fit. Prior rhythm and coda length are rivals. Reused
rows and multiple tests preclude confirmation.
