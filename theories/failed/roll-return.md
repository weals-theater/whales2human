# Did a shift inside the clicks predict a roll and return?

[T-536](https://github.com/DenisSergeevitch/whales2human/pull/536) ·
@weals-theater with OpenAI Codex · 21 December 2026
· [Plan](../../experiments/roll-return-plan.md)
· [Later checks](../../experiments/roll-return-checks.md)
· [Replay](../../experiments/README.md#roll-and-return)

**The frozen forecast failed on reused dates. We found no evidence
that the pulse flag adds predictive information.** Mean squared error
rose from 0.980834 to 1.014274. The gain of −.033440 is typical of a
flag shuffled within each date (mean −.034833). Only eight of ten
training slopes were positive. The plan required ten and positive gain.
A relationship with earlier motion remains unexplained.

[Original result](https://github.com/weals-theater/whales2human/commit/24842550cbb34255ed5aa7a1ba8c827ec584091d)
· [Independent review](https://github.com/DenisSergeevitch/whales2human/pull/536#pullrequestreview-6438938855)
· [Post hoc plan](https://github.com/weals-theater/whales2human/commit/0b68baffce9ba20f33cb71c9d2a0c67ed02914df).
The original scores and decision rule stand.

## What did we try to predict?

A tagged whale can roll one way and partway back, leaving a small
net change. [#85](pulse-turn-5s.md) tested net changes in forward
direction. [#453](https://github.com/DenisSergeevitch/whales2human/pull/453)
measured the full orientation path after relatively isolated starts.
Here we use only roll. Every half second for four seconds, take the
short change around the circle. Add up the positive changes and
separately the magnitudes of the negative ones. Keep the smaller
total in degrees. A 30° roll followed by 10° back gives 10°.
A steady roll gives zero even across the angle wrap. Predict the
natural log of one plus this amount.

Take two consecutive codas credited to nonwearers, A then B, on one
tag. Require their first two between-click intervals to match within
20 ms each. Ask if a change in the spacing of pulses **inside** clicks
predicts more returning roll in the next four seconds. Compare median
pulse spacings, both at least 2 ms. The flag requires a difference
strictly over 0.05 ms in either direction. Use exact decimal medians
and subtraction. Four ties stay negative. Binary floating point can
move lines 1615/1616 and 2183/2184 above the cutoff (82 vs 80 flags).
The cutoff comes from the exploratory sweep in
[#497](https://github.com/DenisSergeevitch/whales2human/pull/497).
[#534](https://github.com/DenisSergeevitch/whales2human/pull/534)
did not validate a caller switch. Here a single tag supplies the cue.
It could reflect propagation or the wearer's own changing orientation.

Start at the first 10 Hz sample strictly after B ends. Assume its
offline annotation is available then. The baseline uses the previous
eight seconds of roll, pitch and depth features plus opening rhythm,
call lengths in clicks, onset separation and local role agreement.
Add one binary flag. Fit both ridge regressions on other wearers,
giving each training date equal weight. Keep repeated wearer names
together (078a with 085a, 091a with 097a). One unidentified wearer
has a separate fold. Average losses within date, then across dates.
Gain is baseline error minus the new error, so positive favors the flag.

## Forecast and controls

| Comparison | Repeat last four seconds | Baseline | With flag | Gain |
| --- | ---: | ---: | ---: | ---: |
| After B | 1.195559 | .980834 | 1.014274 | −.033440 |
| Flag shifted forward one row per date | 1.195559 | .980834 | .991888 | −.011054 |
| Window ending before A | .992018 | 1.170754 | 1.087748 | +.083007 |

The backward comparison keeps the pair's acoustic features but shifts
all movement measurements earlier. No target sample reaches A. It
improved on eight dates, with negative flag coefficients in all ten
folds. Repeating recent movement still beat that augmented model.
This diagnostic can pick up prior motion, selection or differences
between recordings. It cannot establish which produced the pattern.

| Tag | Pairs | Flagged | Forward gain | Earlier gain |
| --- | ---: | ---: | ---: | ---: |
| 106a | 3 | 0 | −.04534 | +.06329 |
| 114b | 4 | 0 | −.00882 | +.33607 |
| 119a | 12 | 2 | −.00497 | +.04091 |
| 061b | 94 | 40 | −.01469 | −.04829 |
| 078a | 15 | 10 | −.03206 | +.30595 |
| 085a | 23 | 7 | −.01842 | +.08925 |
| 090a | 50 | 6 | −.00853 | −.06026 |
| 091a | 13 | 6 | +.00010 | +.05547 |
| 097a | 11 | 2 | −.00079 | −.00429 |
| 100a | 1 | 1 | −.22499 | −.27586 |
| 103a | 5 | 2 | −.04535 | +.40970 |
| 115b | 23 | 4 | +.00258 | +.08414 |

Only eight of ten forward training folds gave a positive coefficient.
Flipping the signs of the ten wearer totals gave gains at least as
large as observed in 1,022 of 1,024 assignments. That is descriptive.
Training sets overlap and shared encounters can connect wearers.
The sign comparison uses zero as its reference. It does not measure
what fitting an uninformative column costs.

### Post hoc controls requested in review

Shuffle the flag within each date and refit each held-wearer model.
Separately rotate the whole sequence by a random amount on each date,
including zero, preserving runs up to the wrap. Each column keeps its
date totals. Use identical draws for both windows.

| 1,000 refits per control and window | Observed gain | Mean | Sample SD | ≤ observed | ≥ observed |
|---|---:|---:|---:|---:|---:|
| Shuffle, after B | −.033440 | −.034833 | .014658 | 595 | 405 |
| Rotate, after B | −.033440 | −.032953 | .014215 | 542 | 458 |
| Shuffle, before A | +.083007 | −.001697 | .027823 | 994 | 6 |
| Rotate, before A | +.083007 | −.002181 | .028466 | 994 | 6 |

The forward loss is ordinary under both controls. The backward gain
is unusual (upper tail with one added to numerator and denominator,
7/1,001 in each). Its slopes are negative. Prior movement, source
mix or orientation could affect the flag. The measurement comes too
late to predict that earlier motion. These four post hoc comparisons
are descriptive. Nearby pairs can share calls and neither control
guarantees comparable conditions across a date. A separate augmented
least-squares calculation reproduced all four counts and means.

The planned one-step rotation puts the last flag first. All ten slopes
were positive. Reversing that rotation gives −.018880 gain with zero
positive slopes. Both gains are negative.

**Three dates with a constant flag supplied 69.6% of the total loss.**
106a had 0/3 flags, 114b had 0/4 and 100a had 1/1. Adding the flag
can change predictions even where it never varies. The original
score lost on ten dates out of twelve. Restricting those same fitted
predictions to the nine mixed dates gives seven losses, two wins
and −.013570 mean gain. Refitting without the constant dates is a
different test below.

**One small date changes the result.** On 100a, S19A lines 2916 → 2917,
the observed value was 3.1590. The baseline predicted 2.2382. Adding
the flag lowered it to 2.1232. That pair gets the same date weight
as all 94 on 061b and accounts for 56.1% of the net loss. Omitting each date and refitting gives −.063194
to +.008887. Only dropping 100a makes the gain positive. Even then,
all nine flag coefficients are negative. Excluding 091a over
[#453's clock concern](https://github.com/DenisSergeevitch/whales2human/pull/453)
gives −.043790.

The gain stays negative for 137 disjoint windows (−.031918), 150
cases with pitch within ±60° (−.015739), 286 without the pulse floor
(−.037007) and after moving the sensor windows a second earlier or
later (−.031493 and −.045097). Those shifts test clock sensitivity.
They can violate nominal ordering. No same-tag wearer copy met the
planned near-simultaneous gap test.

## Rechecks after scoring

- Among just the nine dates with both flag values, 246 cases give
  −.002154 forward and +.060411 backward. Giving all 254 cases equal
  weight in training and scoring gives +.001426 forward but negative
  coefficients in every fold. The earlier gain stays positive after
  every date deletion (+.018472 to +.131111).
- Six codas contain seven gaps shorter than 1/120000 s. Removing the
  seven affected pairs without bridging gives −.032225. Compare
  [#506](https://github.com/DenisSergeevitch/whales2human/pull/506).
- Match [S01](../../SOURCES.md#s01-dominica-dialogues) by tag and exact
  start. Of 430 distinct codas, 420 match uniquely. The other ten are
  on 103a, absent from S01. Despite shortened recording names on 061b,
  no matched pair crosses an S01 recording boundary. Nine matched
  codas differ in count or timing. Requiring consecutive calls with
  the same recording, role, count and all gaps across releases leaves
  239 pairs on eleven dates. Forward gain −.020068, earlier +.022528.
  The timelines share recordings.
- On 32 pairs, a wearer-coded series already starts during B, including
  13 of 80 flagged pairs. We kept them. This checks additional movement
  after B. Neither hearing nor the onset of a reaction is established.

## Coverage and limits

The [S19A](../../SOURCES.md#s19a-retagged-deployment) selection has
2,851 rows on twelve tags. Of 2,839 neighboring pairs, exclude in
order 12 pairs touching tied starts (either start shared with any
other row on the tag, four repeated times, eight rows),
126 recording changes, 1,673 credit exclusions,
12 invalid lengths or gaps, 70 starts over eight seconds apart,
160 overlapping or touching pairs and 15 with missing pulse medians.
Of 771 left, 475 fail the opening match, 32 the pulse floor and ten
the 106a release guard in [S06 v2](../../SOURCES.md#s06-depth-and-posture).
The 254 scored pairs use 430 codas with 2,231 clicks in 61 REC codes.
The 100-case and six-mixed-date minimum passed. The forecast did not.

The first import tried to read a nonexistent 41st interval for a
54-click row. We kept that row on the timeline, bounded the import
to the available 40 fields and applied the original length exclusion.
Independent reconstruction matched all pairs, anchors, flags and
predictions to within 2 × 10⁻¹⁴. These are reused dates, including
the spent test dates. A new test needs independent sound paths and
source tracks, measurements of tag rotation and recordings that let
us distinguish prior movement from movement after arrival.
