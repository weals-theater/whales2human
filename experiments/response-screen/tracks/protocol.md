# Changes in the recorded acceleration vector after an opening

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

Use the previously studied [fourth-mark windows](https://github.com/weals-theater/whales2human/blob/85b66c173d22f80e3f580ea12a6ff747d4638bca/experiments/next-signals/both/motion.py)
in [S19A](../../../SOURCES.md#s19a-retagged-deployment) and the same
12 [S06](../../../SOURCES.md#s06-depth-and-posture) files. We know
137 eligible posture windows and have checked availability of A,
the 10 Hz three-axis acceleration array. No score inspected on these
new contrasts. Sensor rotation, tag motion and prior movement are
rival explanations. Do not interpret these as positions, forces,
swimming distance, perception of a signal or verified identities.

In [ideas.tsv](ideas.tsv) the local other call A has first three
log gaps u,v,w in seconds. TA is their raw sum, TP the corresponding
sum for the most recent qualifying wearer call P. At A mark four
use the earlier timing and motion baseline. Replace its prior outcome
by the matching measure on 61 samples ending at the last tick no later
than that mark. Also include log(1+path) and log(1+maximum step) on
those past samples. Forecast the same measure from 61 samples starting
one tick later. One step is a vector difference. Length is Euclidean.
Path is the sum of 60 lengths. Use indices 1 to 60 and ordinary
medians, zero for a zero denominator or a stationary half-time.
Exclude nonfinite windows. Reuse the earlier temporal spacing.

Predict positive slopes. Require 30 cases over five dates, at least
two retained cases per date. Fit ridge 10 on all other days with
train-only population scaling, free intercept. Compare mean absolute
loss with and without one cue against the training median and a
half-date rotation of just the test cue by floor(n/2) in anchor order.
Weight dates equally. Retire on supported failure to beat the base
or a nonpositive mean standardized slope. Shortlist only for ≥1%
gain over baseline, lower loss than both controls and positive
gains over baseline after every scored-date omission. Otherwise
open. Check using augmented least squares. No selection correction.
