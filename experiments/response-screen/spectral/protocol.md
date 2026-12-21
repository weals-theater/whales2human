# Does spectral shape help forecast the next local other role?

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

These [thirteen questions](ideas.tsv) use five complete spectra
from [S182C](../../../SOURCES.md#s182c-click-spectra), linked to
[S58B](../../../SOURCES.md#s58b-spectral-labels) and
[S19A](../../../SOURCES.md#s19a-retagged-deployment). The prior
[one-tag selection](https://github.com/weals-theater/whales2human/blob/85b66c173d22f80e3f580ea12a6ff747d4638bca/experiments/next-signals/islands/screen.py),
its timings and categorical scores are known. No scores for these
features have been inspected. Use the original tag per day, masks
and all 162 potential triples before the new spectral and date checks.

A is a credited five-click wearer series. At its marked end, condition
on the next marked series B in the recording being a different local
role beginning 50 ms to 10 s later. P is the last eligible earlier
series of that other role ending 50 ms to 60 s before A. The role
can change source. Spectra depend on measurement conditions. Even
their availability by A end is unverified. This is retrospective,
with no inference of hearing or of whether a next call occurs.

Require exactly the five spectral rows in order of click number
1–5 by coda number. In [2,10) kHz require finite nonnegative values
and positive sums. Use each spectral value divided by the row sum.
The frequency centroid is the weighted mean. Quantiles use the first
bin reaching the cumulative fraction. Frequencies are in kHz. Include
the left boundary of each band, with 6 kHz in the upper category.
Use first maxima and strict changes of sign. Total variation equals
half the sum of absolute differences. Zero fractions with denominator
zero are zero. For time to mark three, sum the first two intervals.

Keep the original 16 baseline features in the earlier script, adding
mean adjacent total variation, mean centroid and 10–90% width,
mean and range of log spectral totals. P’s opening and closing log
intervals remain in the original baseline.
One extra positive cue per test. Require three clicks in B, four
for shape-period. Drop singleton dates after each eligibility check.

Train holding out entire dates, predicting by ridge with slope
penalty 10, free intercept, population standardization on training
rows (unit SD below 1e−12). Check fits with augmented least squares.
Average absolute loss or clipped Brier within date then weight dates
equally. Compare history, history plus cue, shifting that cue forward
by floor(n/2) held-out rows in A order, and the training median
or event rate. Require ≥30 cases, ≥5 dates with within-date cue
variation, ≥8 values outside the modal cue and ≥8 per binary class.
Otherwise open. Reject for no gain over history or nonpositive mean
slope. Shortlist if ≥1% better than history, beats both other rivals,
and keeps a gain over history in every omission of one scored date.
Otherwise open. No correction for selection. No new encounters.
