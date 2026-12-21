# Does alignment of pulse variation with tempo forecast the wearer's next coda?

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

Use [S19A](../../../SOURCES.md#s19a-retagged-deployment), Assayag et al.
retagged DSWP table, SHA-256
`17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856`.
Earlier screens and [#897](https://github.com/DenisSergeevitch/whales2human/pull/897)
used overlapping triples to predict within-click measurements. Here
predict a property of the wearer's future sequence at the end of
the intervening sequence, conditional on a return. No new endpoint
scored. [#748](https://github.com/DenisSergeevitch/whales2human/pull/748)
questions pulse attribution. The intervals can measure a mixture or
recording conditions. No evidence of perception, intent or coverage
to infer absence. A complete pulse annotation may be available only
offline. The null is persistent wearer tempo or a shared pulse level.

## Eligibility

Use the [handoff order](https://github.com/weals-theater/whales2human/blob/85b66c173d22f80e3f580ea12a6ff747d4638bca/experiments/next-signals/both/handoff.py)
including tag selection by known wearer count from three clicks and
the same cross-tag veto. Use three or more clicks throughout. Require
positive gaps and first two ≥10 ms. P, A, B are consecutive distinct
start times within REC (order before filtering), P and B same known
wearer, A other role 2. Require P ends strictly before A, B starts
at least 50 ms after A ends, start separations ≤30 seconds. P and A
each need three initial within-click inter-pulse intervals (IPI)
in [1,10] ms. Do not filter on B pulses. Require two rows per date.

## Forecast

In [ideas.tsv](ideas.tsv), x,y are absolute changes between the first
three IPIs of A, m the median of P's first three IPIs. IPI units are
ms. For any coda C, g1,g2 are the first two raw gaps, h their sum,
r=log(g2/g1), n the count, D the full span, t the last gap, and
M the largest gap. z1,z2,z3 denote the first three IPIs of A.
Positive slopes predicted. Zero denominators give zero. Ties in
comparisons are false unless specified. Time contrasts use seconds.
Base features are logs of g1,g2,t,h,D,n for P and A, log time from P
start to A start, first three IPIs of P, median of A, absolute
difference between medians, total absolute change in each pulse
triple, abs(r) for P and A. No B onset or B features as predictors.
The fifth column highlights a competing part of this common control.

## Challenge

Leave out each date. Standardize predictors by training mean and
population SD, replacing SD below 1e-12 with one. Ridge penalty 10,
free intercept. Score absolute error or Brier for binary targets
after clipping probabilities. Compare base with base plus one cue.
Rotate just the extra test cue by giving row i the value at i+floor(n/2)
modulo n within date in B start, REC, B row order. Also score the
training median or event rate. Average within dates then across dates.
Check via a second solver in raw units. Require 30 rows, five dates,
eight per binary class, eight nonmodal cue values and five days with
varying cue. Otherwise open. Retire on nonpositive mean standardized
cue slope or failure to improve on base. Select only for ≥1% improvement,
better than rotation and constant and improved in every scored-date
omission. Otherwise open. No multiplicity adjustment or new independent
encounters. Each selection needs a follow-up.
