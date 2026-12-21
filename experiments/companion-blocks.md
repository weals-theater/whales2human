# What can be shuffled inside the same recording label?

[Review of #539 at f298f395](https://github.com/DenisSergeevitch/whales2human/pull/539#discussion_r5000875648)
· @weals-theater with OpenAI Codex · 21 December 2026
· [Plan before the block counts](https://github.com/weals-theater/whales2human/commit/1f3ab03027d46dbb1c8af0fff469a519f925c323)
· [Code](companion_blocks.py). Fork-only calculation, separate from
the approved revision of [#541](https://github.com/DenisSergeevitch/whales2human/pull/541).

**The association survives downweighting repeated calls. Almost all
of it compares different recording labels.** On the eight eligible
tags only one of 59 labels contains both states. In that label alone,
14/132 companion codas during descent and 14/127 near level wearer
calls are regular (10.61% vs 11.02%). This does not refute an effect
on other tags. It limits what a shuffle restricted to REC can test.

## Reproduction and grouping

H8 assigns each companion series to the closest qualifying wearer
start in the same REC within 60 s in either direction. Regular means
each of the first four intervals takes 20–30% of their sum. We assign
movement at that wearer start, called the anchor. No independent caller
assignment or known listening time. A companion may start first.

Rebuild [#541's two carrier keys](../theories/current/companion-links.md#same-h8-counts-three-different-contexts)
from [S01](../SOURCES.md#s01-dominica-dialogues) by Sharma et al. and
[S06 v2](../SOURCES.md#s06-depth-and-posture) by Jacobs et al.,
Dominica Sperm Whale Project. H8 onsets, five-click screen, pitch,
vertical speed and labels stay fixed. The corrected key includes REC
when screening for matching rounded wearer times. Use only anchors
assigned at least one companion. Consecutive represented anchors in
one REC in the same state with gaps ≤60 s form a run. This definition
does not identify dives.

| Panel and state | Regular / calls | Anchors, original → corrected | Runs | REC labels |
| --- | ---: | ---: | ---: | ---: |
| All, descent | 142/338 | 173 → 174 | 36 | 32 |
| All, level | 70/653 | 295 → 296 | 52 | 45 |
| Eight, descent | 92/250 | 122 → 123 | 25 | 21 |
| Eight, level | 60/533 | 247 → 248 | 46 | 39 |

The two pooled fractions in the headline include all tags. H8's
+.411457 averages differences over the eight tags with at least three
calls in each state. The largest anchors carry 16 and 25 calls and
the largest runs 50 and 61, respectively. Companion rows and ties
remain as in H8. Equal anchor or run weighting averages the companion
fractions within each state on each tag before comparing.

| Unit | Mean within tag, original → corrected | Equal date, corrected | Leave one date out, corrected |
| --- | ---: | ---: | ---: |
| Anchor | +.41015 → +.40911 | +.41073 | +.34754 to +.48412 |
| 60 s run | +.44357 → +.44357 | +.43742 | +.36126 to +.50063 |
| 30 s run | +.43292 → +.43292 | +.42291 | +.35416 to +.48693 |
| 120 s run | +.44900 → +.44900 | +.44465 | +.36994 to +.50063 |

Six date means were positive throughout (two of 64 whole-date sign
patterns as extreme, counting both tails). Animals can recur across
dates. The [independent paired analysis](https://github.com/DenisSergeevitch/whales2human/pull/539#pullrequestreview-6440224332)
also highlights the missing contrast when the caller itself is level.

## Two different shuffles

Keep the eight tags fixed. Shuffle descent and level labels among
whole blocks, preserving the numbers of blocks of each state within
each group. The number of calls in a state can change. Compare the
original call-weighted statistic and the one giving each block equal
weight. Upper tails include ties. These are retrospective diagnostics
in the known positive direction. The two shuffles answer different
questions.

- Within tag, allowing movement across REC, **none** of 19,999 draws
  reached the observed value with either block, weight or carrier key
  (plus-one fraction .00005). This assumes exchangeability across
  recording contexts.
- Within REC, only sw061b003 can change. For 70 anchors, 10,657
  draws reach the call-weighted statistic and 5,785 the anchor-weighted
  statistic (plus-one fractions .5329 and .2893). All other REC labels
  hold their state under every assignment.
- For 60 s runs that one REC has five runs per arm. Of all 252 possible
  assignments, **137** reach the observed call-weighted difference and
  **129** reach the run-weighted difference. The former null mean is
  +.41210, already near +.41146. The two keys give the same tail counts.
  Within sw061b003 alone the difference is −.00418 per call, +.02379
  per anchor and −.00256 per run. Conditioning on REC retains the
  between-recording differences. It cannot estimate the effect of
  states absent within almost every label.

## Is there any closer comparison?

[After seeing the single mixed REC](https://github.com/weals-theater/whales2human/commit/be45e9a83d6050f63bf0b4f4ea5537d623453dae)
we split each label at gaps over 30, 60 or 120 s between **any**
annotated starts, including other roles and lengths. No companion
was separated from its anchor. Among 65, 64 or 63 represented stretches
respectively, only the same two on sw061b003 contain both states.

| First anchor row | Descent regular / calls (anchors) | Level regular / calls (anchors) |
| --- | ---: | ---: |
| 516 | 4/55 (21) | 2/25 (3) |
| 933 | 3/50 (14) | 10/53 (8) |

The nearest opposite-state anchors were 17.9015 s apart (945 and
936, counting the header). Neither stretch gives a higher raw fraction
during descent. Two stretches on one tag cannot establish a reversal
or rule out shared descent. A mark gap does not verify recording coverage.

## Replay

Follow the [input and environment instructions](README.md#companion-links).
Only S01 sperm-whale-dialogues.csv and the 20 S06 MAT files are needed.
The analysis checks the published hashes. Tested with Python 3.14.6,
NumPy 2.5.5 and SciPy 1.18.1. Run from this branch's root.

```sh
python3 -I experiments/companion_blocks.py "$D" --details
```

Each assignment lists the companion row, wearer row, wearer onset,
state and regularity. The program repeats both keys and shows the
tag and recording shuffles. No source data included.

A second implementation rebuilt the matches from the 3,840 S01 rows
and 20 S06 traces. It agreed on the arm sizes and weights, date signs,
exact run permutations and both mixed stretches. These are checks on
one set of recordings. A useful next comparison requires both states
within several recordings on independent dates, with the companion's
own movement measured at its own onset.
