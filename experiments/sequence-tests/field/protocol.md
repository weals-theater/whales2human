# Five archive comparisons and ten paired-tag forecasts

21 December 2026 · @weals-theater and OpenAI Codex · exploratory.
These sources and their earlier scores are known from other
experiments. No proposed contrasts have been inspected. No correction
for multiple tests. A retained screen warrants a challenge.

## S782M

[Hersh and colleagues' analysed table](https://osf.io/download/hvj6k/),
as in [T-805](https://github.com/DenisSergeevitch/whales2human/pull/805).
Use four-click codas with three positive intervals A, B, C in
seconds. File keys include area and date. Labels are supplied by
the catalogue, so only compare annotation properties. The first two
contrasts use every within-file, within-type pair, averaging within
each such cell. Tick-lock measures elapsed times A, A+B, A+B+C.
For skew-sign, quantile-border and file-vote, train on four-click
codas of the other area excluding the entire test year, excluding
ties A=B for skew-sign, using only clean training codas for
quantile-border. Keep types with ≥5 train codas, at least two types,
and test all retained types. For skew-sign include all eligible
train rows in the global vote, compare case accuracy excluding
test ties. For the other two compare agreement with labels using
Euclidean distance in log interval coordinates. Use linearly
interpolated empirical quantiles at (n−1)p, nearest point of each
box and smaller type for ties. Use file medians within type.

Average cells or calls within file, then files within area and
date, then visits within year and years equally. Require ≥20
comparisons and ≥5 years with both regions represented in total.
With support, reject if proposed score minus reference is nonpositive.
Flag for challenge only if positive in both areas and on dropping
any one year, and positive in at least two thirds of years. Otherwise
open. For the first two outcomes A and B in the results denote
the first and second quantities in the proposed comparison.

## S101B

Use the [Norwegian buzz tables](https://doi.org/10.3389/fevo.2018.00200).
Reuse the fixed common spans and clock offsets in the [earlier pairing](https://github.com/weals-theater/whales2human/blob/59467fb57aad5807c265f9a683ba0d78c7169b09/experiments/next-50/ext/support.py).
Limit to events starting inside common spans. At B's recorded onset
use the most recent unambiguously completed other-tag buzz ending
30 to 600 seconds before B, with the two immediately preceding B
buzzes completed by this onset. Use all 199 tag directions to train.
Test the two directions together within each of 182 and 186 in
2017. No claim of audibility, separation from common prey conditions
or known coverage between events. Repeated tags and sources share
encounters. Arrival time uncertainty can affect selection.

In each series take complete contiguous 500 ms bins within marked
bounds rounded to nearest millisecond. At least six bins and all
measurements used in the given calculation finite, total rate
positive. Require computable outcomes on A, B and both preceding B
buzzes. Rate gives count weights. Convert sel levels to energy weights
proportional to 10^(sel/10). A normalized position is i/(n−1) for
zero-based bins. Energy concentration is n times the sum of squared
energy fractions. For peak-loop use signed shoelace area on rate
and ppeak.max each normalized by range. For level-slope take the
change in sel−10log10(rate/2)−ppeak.max on steps from a positive
rate to a higher one, skipping other steps. Undefined ratios or empty
sets abstain. Use exact equality of recorded rate on equal-rate tests.

Fit two ridge regressions with training means and population SD (one
if constant), slope penalty 10 and free intercept. Baseline uses
the two past outcomes for B, two corresponding log durations,
mean depths and maxima of half-second rates, log time from previous
B end to B start with 1 s added, A's log duration, mean depth and
maximum rate, and log lag from A end. Add only A's proposed statistic.
For a placebo rotate the added test statistic forward by half the
cases rounded down in B time order within each B tag. Exclude
singleton test directions. Score MAE. Require at least 40 training
rows and 20 rows in each test deployment. Reject with support if
the slope is nonpositive or MAE is no lower than baseline on either
date. Flag only if relative gain ≥1% and better than rotation on
both dates, positive benefit in each test direction and beats B's
last value on each date. Otherwise open. Exclude undefined losses.
