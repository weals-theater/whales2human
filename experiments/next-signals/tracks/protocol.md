# Twelve six-second movement tests

21 December 2026 · exploratory · @weals-theater and OpenAI Codex

Use [the earlier selection and control](https://github.com/weals-theater/whales2human/blob/97639483678c911d4da0b50276bd02feb87e31c3/experiments/cue-tests/motion.py)
with pinned S19A and S06. These are previously studied windows on
the wearer, six seconds after A's fourth click, 137 cases on nine
dates. A has a different local role. P is the preceding wearer coda.
Predict the [new outcomes](ideas.tsv) using A. Prior movement is
the main rival. Use the earlier baseline including the same summary
over the previous six seconds. The wearer could already be moving.
No direct evidence of hearing. No scores seen on these contrasts.

u,v,w are log seconds in A's first three gaps. TA and TP are sums
of those raw gaps for A and P. Use six successive one-second steps
of depth, pitch, bank and heading with angular unwrapping as before.
Axis ties go in pitch, bank, heading order. Zero denominator yields
zero. Mass centers use seconds 1 to 6. Path shares for angular-shear
are normalized over time separately by axis. Predict positive slopes.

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
