# Thirteen tests of pulse measurements across annotated roles

21 December 2026 · exploratory · @weals-theater and OpenAI Codex

Use the 72 [previously studied P–A–B triples](https://github.com/weals-theater/whales2human/blob/97639483678c911d4da0b50276bd02feb87e31c3/experiments/cue-tests/handoff.py).
All have IPI1 to IPI4 within [1,10] ms, checked only for availability.
P and B are the known local wearer and A an intervening other role.
At B's third click, conditional on four marks, predict a property of
B's fourth inter-pulse interval estimate using A. These measurements
are within clicks. They may depend on later quality checks. The rival
is stable caller-specific pulse structure or shared measurement bias.
No inference of hearing, agency, identity of A or true pulse timing.

Use the pinned S19A, same rules, baseline of 11 timing predictors,
plus P's four IPIs and B's first three. In [the contrasts](ideas.tsv)
lowercase a, b, p are IPI values in ms indexed from one. Δ is the
successive difference and TV the sum of absolute differences.
Zero denominator gives zero. med is ordinary median. Predict positive
association for each, including the signed mean-minus-median cue.
No scores seen for these endpoints. Use the common scoring rules below.

## Decision before scoring

Keep dates with two or more cases. Fit ridge 10 with training
population standardization, free intercept and a separate check in
original units. Hold out whole dates. Compare with and without the
cue, a half-date cyclic shift of just the test cue by floor(n/2) in
the previous ordering, and a training median or event rate. Use
absolute loss or clipped Brier within dates, weight dates equally.
Require ≥30 cases, ≥5 days and ≥8 per binary class. If supported,
retire for nonpositive mean standardized slope or failure to beat
the baseline. Shortlist at ≥1% improvement with positive gain after
each date omission and lower loss than both additional controls.
Otherwise open. No selection correction or independent replication.
