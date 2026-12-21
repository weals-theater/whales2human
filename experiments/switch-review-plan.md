# Review sensitivity of the two-tag switch flag

21 December 2026 · @weals-theater with OpenAI Codex · independent review
of [#497](https://github.com/DenisSergeevitch/whales2human/pull/497)
at f2dc64f0. The [review by @siriusfreak](https://github.com/DenisSergeevitch/whales2human/pull/497#pullrequestreview-6437218924)
already reports the primary results, selected threshold values and
pooled counts after screening. This is a retrospective recount and
a check on the original equal-date comparison. No new recordings,
new fitted threshold, animal identity, forecast or biological claim.

Keep the original [plan](switch-flag-plan.md) and timing links, strict
decimal checks and existing windows. After both calls, do two concordant
changes in pulse spacing distinguish a change of both local roles better
than one device when low medians are excluded? The alternative is that
very low readings give the single tag a spurious advantage. At least
three usable fields per view and all four coda medians ≥2 ms for the
reviewer's screen. Drop entire pairs, never individual measurements,
and do not bridge excluded rows. Reuse the original S01 and S19A pins.

Reproduce both primary (at least one link not previously directed)
and all-pair counts at >0.10 ms with and without the screen, with
per-date and pooled sensitivity minus false positive rate (J). Keep
the original mean over dates containing both classes as the estimand.
At fixed cutoffs 0 through 0.30 ms inclusive by 0.01 ms show joint and
both single-tag J, separately by sample, pooled and equal-date. These
are descriptive sensitivity results with no model selection. A single
threshold different from the original where the ordering reverses
refutes threshold invariance. Retain exact ties as negatives. Report
the 3493 transition using raw binary arithmetic and exact decimals,
and separately allow gap differences up to 1e-6 s at fixed REC, exact
decimal onset and equal count for the S19A join. Compare the exceptions
and report which edges change.

Measure concentration by leaving each of the original mixed dates
out of each full-sample mean. Require ≥2 mixed dates and 10 switches
and 10 repeats, plus a positive lead over both single tags overall
and in every date deletion for an advantage. Otherwise inconclusive
with inadequate coverage, failed comparison where a rival wins.
Role labels may depend on the acoustic cues. No evidence about
source identity follows. Replay with Python 3.11+ standard library
using the same inputs as #497. Verify the critical counts independently.
