# Three future intervals after mark five

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

Use the same [two inputs and hashes](https://github.com/weals-theater/whales2human/blob/85b66c173d22f80e3f580ea12a6ff747d4638bca/experiments/next-signals/oceans/protocol.md)
as the two-interval screen. These data have appeared in previous
tests. No scores inspected for this panel. Predict properties of
an entire unseen triple. No prediction of continuation, speaker,
response, coda type or meaning.

Require at least **eight** marked clicks, valid date (accept both
Dominica separators), positive finite first seven gaps and ≥2
eligible series per date. Ignore later gaps and type labels.
A through G are raw seconds and a through g their natural logs.
S=B+C+D, T=E+F+G. Brackets count strict comparisons in the
original decimal units. A tie does not satisfy either inequality.

For each [question](ideas.tsv) add column three to a base using
a,b,c,d,log(A+B+C+D),abs(d−c). Predict column four, expecting
positive association. Fit on S01 and test on S02, then reverse.
Use population SD scaling from training, replacing SD <1e−12
with 1, free intercept, ridge slope penalty 10. Use clipped Brier
loss for indicators, absolute error for all others including the
inversion count. Compare with training prevalence or median and
with the added cue alone rotated by floor(n/2) within each test
date in CSV order (row i takes i+floor(n/2) modulo n).
Average cases within date and dates equally.

Require ≥30 rows and ≥5 dates, plus ≥8 per binary class in each
test. Retire on nonpositive coefficient or no improvement over
base in either supported direction. Advance only with both
directions supported, ≥1% gain over base in each, beating rotation
and constant in each and positive gain over base after every
test date omission. Otherwise open. Verify with a second fit.
Shared references and overlapping summaries can inflate apparent
evidence. No multiplicity correction.
