# Thirteen conditional forecasts from a tagged five-click coda

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

Can the pattern of automatic a/i assignments in a complete five-click
wearer coda A help forecast a subsequent local other role B? The
[questions](ideas.tsv) use [S58B](../../../SOURCES.md#s58b-spectral-labels)
and [S19A](../../../SOURCES.md#s19a-retagged-deployment) in Dominica.
Other tests of these archives and exploratory counts of five-letter
and nearby rows are known. No new scores or event frequencies seen.
These data do not identify a listener. Local role 2 can refer to
different animals. Detection, propagation and overlapping sources
remain alternatives. A complete offline label need not be available
at the last click. Do not infer an online response or predict absence.

Use one tag per date, most valid wearer rows with positive ID other
than 9999, Focal 1 and Whale 1, lexical tie break. Valid calls
require an underscore in REC, 3–41 clicks with all intervals positive.
Within REC sort by start and row, retaining unusable rows in order.
At A end condition on the immediate next marked series B being valid
Whale 2, Focal 0, ID 0 starting from 50 ms through 10 s later.
Take the latest valid previous series P of this same local role ending
50 ms through 60 s before A. Exclude tied starts and equal-length
wearer credits matching A on another tag that day within 2 ms per
gap. Join A by unique coda number. Require five a/i letters, both
S58B tables focal, matching wearer names, duration within 1 ms.
A count-only prefix cannot reveal B. Masks in the table refer to A.

All time intervals use seconds. A change occurs at the arriving
letter. Use means in elapsed time for normalized positions. Both
edges of a gap share its duration equally for letter-time-share.
Closeness is negative absolute log ratio. The baseline uses P log
first, second and last gaps, log count, log span, absolute opening
log contrast, log seconds from P end to A start, four A log gaps
and log span, number of a labels, majority a indicator, and indicators
for manual a and manual i. Use only one added feature per question.
Do not adjust for the count or duration of B.

Drop singleton dates per test. Hold out whole dates, fit by row,
standardize to training mean and population SD (unit if <1e−12).
Ridge slope penalty 10, free intercept. Clip binary fits to [0,1].
Average Brier for binary or absolute error otherwise within date,
then weight dates equally. Rotate the extra held-out feature forward
by floor(n/2) entries in A start order. Also compare to the training
median (binary frequency). Verify the fit by augmented least squares.

Require ≥30 rows on ≥5 dates, ≥8 of each binary class, at least eight
cue values different from the modal value and at least five dates
with multiple cue values. Otherwise open. Retire if no gain over
baseline or mean standardized slope nonpositive. Advance only for
≥1% improvement over baseline, beating both rotation and constant,
and improving on history in every single scored-date omission.
Otherwise open. No correction for 13 related tests. Each candidate
requires fresh challenges. These are previously used recordings.
