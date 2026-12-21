# Observed movement and conditional fourth marks

21 December 2026. @weals-theater and OpenAI Codex. Exploratory.
The first 25 questions in a family of 50 on reused observations.
No multiplicity adjustment. Prior studies include T-453, T-670 and
T-850. Exact contrasts in motion.tsv and handoff.tsv precede scoring.
No confirmed identity for A, hearing, intention or direction of cause.

Use the [S19A](../../SOURCES.md#s19a-retagged-deployment) tag set with
[S06](../../SOURCES.md#s06-depth-and-posture) ten-Hz posture data for
movement. Start from the 12 tags and recording cutoffs from the
[earlier movement screen](https://github.com/weals-theater/whales2human/blob/59467fb57aad5807c265f9a683ba0d78c7169b09/experiments/next-50/mine/screen.py).
Read known wearers only (positive ID other than 9999, Whale 1,
Focal 1). A has Focal 0, Whale 2 and ID 0. Require valid REC
containing an underscore, first three intervals each at least 10 ms,
unique starts and no close same-date focal copy on another tag
(all intervals within 2 ms at equal length). Reject nonpositive
intervals. No inference of silence.

## Motion, 12 questions

At the fourth mark of A require a prior qualifying wearer P within
60 s of A's start in the same REC. Take the latest with fourth mark
strictly before A. Reject wearer starts from one second before A
through mark four of A. Separate anchors by at least 6.1 s per date,
keeping the first. Subject could already be turning. Compute seven
1 s samples ending at or immediately before mark four and starting
at the next 100 ms tick for the outcome. Only past samples for inputs.
Angles unwrapped at 10 Hz, degrees, depth in recorded metres. Use
absolute steps to find peaks, first maximum on ties. Zero movement
fractions are zero. Tilt-exit uses two successive 6 s prior windows
for its reference feature. Use 12 s of data before and 6.1 s after.
Baseline has depth, pitch, roll and heading final levels, signed
change and path over prior 6 s, sine and cosine for heading level,
prior target, log elapsed P to A and log first-four spans P and A.
Add one cue from the table. Growth is log third gap minus log first,
valley is average of outer log gaps minus middle log gap, bend is
absolute valley. Pace difference is absolute log ratio of spans.
Score the record on this clock. Shared behavior, tag motion and
imperfect start offsets remain alternatives.

## Handoff, 13 questions

Use S19A only. As in T-850 rank tags by valid known wearer calls,
breaking ties by name. Take three consecutive starts in one REC,
wearer P, non-wearer A, same wearer B. No duplicate or unknown
roles. Require all three calls with at least four marks and first
three gaps at least 10 ms. Use P end before A, A end at least 50 ms
before B, each start gap at most 30 s. At B mark three forecast a
property of B mark four conditional on a valid fourth mark. Reuse
of rows across triples is possible. Use only logs of first three P
gaps and first two B gaps, P and A log lengths and counts, log
P-to-A start separation and log A end to B start for baseline.
Do not feed B count or duration to models. Differences use log gaps
except sums, shares and linear extrapolation which use seconds.
Curvature is the second difference. Fourth-cross uses strict positive
indicator for both, pulse-lock requires first four A IPIs in [1,10]
ms. Favor positive coefficients by coding smaller distances as
negative absolute errors where indicated. Correlated references
and eligibility depending on later marks can favor apparent matches.

## Decision across all 50

Ridge, penalty 10, unpenalized intercept. Fit equal-row training
means and population scales, set scales below 1e-12 to 1. Hold out
one date at a time. Require at least two cases per date and ≥30
cases on ≥5 dates and ≥8 per class for binary outcomes. Compare
mean absolute loss (clipped Brier for binary) within date, then
give dates equal weight. Also score a test-date rotation of the
added feature by floor(n/2) in source order (time order on tags)
and training median (frequency for binary). Verify the fit using
augmented least squares. Retire for no gain over base or nonpositive
mean slope. Advance for ≥1% improvement over base, beating rotation
and constant, with positive gains over base on dropping any one
scored date. Others including insufficient data stay open. A candidate
only motivates a new test. No observation is a new replication.
