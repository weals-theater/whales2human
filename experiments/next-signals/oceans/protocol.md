# Two unknown intervals after click five

21 December 2026 · @weals-theater with OpenAI Codex · exploratory.
Earlier work including [the last screen](https://github.com/weals-theater/whales2human/tree/97639483678c911d4da0b50276bd02feb87e31c3/experiments/cue-tests)
used these archives. Here the horizon runs through mark seven.
No new score inspected. No independent caller or listener, prediction
of continuation or inference about an unrecorded mark.

Use [S01 DominicaCodas](https://github.com/Project-CETI/sw-combinatoriality/blob/7228c8eed2cc27ddd23b74c51aeccec9d762389e/data/DominicaCodas.csv)
SHA-256 `53dd44fbfb0040da93656aa44883954f3abe18dd6539e90c625af86a96db6b45`
and [S02 Pacific v2](https://osf.io/download/9hwmj/?version=2)
SHA-256 `96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf`.
Require a valid date (both Dominica separators), ≥7 marks and first
six gaps positive and finite. Ignore type and clan. In [ideas.tsv](ideas.tsv)
a through f are natural log gaps in seconds. L is the log sum of
the corresponding raw intervals. Ranges are max minus min in log
units. Median averages the middle pair. For paired-repeat alone
exclude a=b, c=d or e=f. Comparisons are strict. All hypotheses
predict a positive association. In each archive and question
retain dates with at least two cases after filtering.

At mark five fit only on the other archive. Base predictors are
a,b,c,d,L(a,b,c,d), plus the specific control in column five
without repeating any predictor. Add just column three. Use ridge
penalty 10 with intercept unpenalized and training population SD
scaling, replacing SD below 1e−12 by 1. Score the fourth column
by absolute loss or clipped Brier for indicators. Compare also
the training median or event frequency, and rotating only the
added test feature forward by floor(n/2) in CSV order within
the test date. Weight cases within dates and dates equally.

Require ≥30 rows and ≥5 dates, and ≥8 cases per binary class.
Retire if the supported comparison has a nonpositive added
coefficient or fails to lower loss relative to base in either
supported direction. Flag only if both directions are supported
and each has ≥1% improvement, beats rotation and constant and
keeps positive gain on every scored-date omission. Otherwise
open. Verify by a second regression calculation. No multiplicity
correction. Shared observations and the same quantities appearing
in cues and targets can favor apparently useful features.
