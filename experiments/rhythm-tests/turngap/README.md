# Does a change in rhythm carry to the wearer's next call?

[Plan](https://github.com/weals-theater/whales2human/commit/a7a686fd6c79a869d4f9ae26c8a424b024787d49)
· [Protocol](protocol.md) · [12 questions](ideas.tsv) · [Scores](results.tsv)

**Eleven cues raised error against history.** Only mass-rear lowered
it, from .0204460 to .0202934 in units of the fraction of call time.
The training median scored .0165404 and predicting no change scored
.0163769. The question stays open by the screening rule. No candidate
qualified for advancement.

Divide the *indices* of each call's gaps into quarters. A gap that
straddles a boundary contributes in proportion to the index length
on each side. At A's annotated end, ask if a change in how much
time the final quarter takes up in A relative to P anticipates
the same change in B relative to P. P and B are marked wearer calls
with the same identity and A an intervening call marked as local
role two. We condition on B's existence and earlier quality rules.
A's actual caller, hearing and independent receipt are unknown.

Use the [previous selection](https://github.com/weals-theater/whales2human/tree/07de7f9b797477e44d603941b62193eb040d81a1/experiments/call-probes/turns)
with 81 triples (214 rows) across 12 dates. Whole dates stay out
of fitting. On eight dates mass-rear improved mean absolute error
relative to history. After omitting one date its smallest gain
was .0000743. With no row reused, 61 triples gave .0245707 to
.0245541. On lines 1731–1733 of 26 March 2015, observed change
was only .000272. Absolute error rose from .039677 to .054382.
Both change scores use P, so repeated rhythms and variation in P
can produce apparent alignment even across unrelated calls.

History includes the cue and target transforms applied to P minus
a uniform distribution, including both columns when they coincide.
Same-day substitutions average errors over all alternatives,
leaving P and the remaining predictors unchanged. All twelve
questions passed the support minimum. No correction for selection
among related questions. The wording of mass-pivot was clarified
after fixing the plan, before calculation. Its formulas are unchanged.

## Replay

Obtain [Assayag et al. S19A](../../../SOURCES.md#s19a-retagged-deployment)
from the Dominica Sperm Whale Project. Save the source as
S19A/retag.csv beneath an external directory D. The reader checks
its SHA-256. Separate dataset terms unclear. No rows distributed.
Tested with Python 3.14 and NumPy 2.5.5.

```sh
python3 -IB screen.py "$D" > "$D/turngap.tsv" 2> "$D/turngap.log"
cmp results.tsv "$D/turngap.tsv"
python3 -IB verify.py "$D"
```

The log gives key, disjoint flag, date, count, losses for history,
added cue, substitution, median and no change, and standardized
cue slope. Miss lines give the largest excess loss against history,
date, source lines including header, outcome and five losses.
The checker shares the input and selection, integrates each mass
at cumulative boundaries, applies an independent contrast calculation
and fits by original-unit QR. It checks 24 combinations of question
and reuse policy, including all decisions and rounded scores.
