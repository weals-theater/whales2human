# How many distinct wearer calls carry the association?

T-539 · @weals-theater with OpenAI Codex · 21 December 2026
· [Review question](https://github.com/DenisSergeevitch/whales2human/pull/539#discussion_r5000875648)
· [Earlier audit](https://github.com/DenisSergeevitch/whales2human/pull/541).

This is a fork-only review calculation. No change to the approved
#541 branch or to @AnvarBakiyev's #539. **Retrospective.** We know
the H8 effect, the earlier sign checks, the three changed contexts and
the [paired support check](https://github.com/DenisSergeevitch/whales2human/pull/539#pullrequestreview-6440224332).
The owner may use this check in a revision. Repeated companion rows
can inherit the same state. Does a positive within-tag difference
persist when the unit of replication is the wearer anchor or a run of
anchors? Does any recording actually allow changing the assigned state?

Use the #541 reconstruction at 881ed7c1 on S01 dialogues and 20
S06 v2 traces. Run both original and REC-scoped carrier filters.
Stop unless both recover 142/338 vs 70/653 and +.411457 over eight
tags (at least three calls per arm). No additional exclusions. The
outcome is regularity of the first four gaps of a local nonwearer
series, measured after the fifth click. Use the nearest qualifying
wearer start within 60 s either way in the same REC. No forecast
horizon or known listener. This association cannot identify shared
movement, causal order or independent animals.

- Count calls, distinct anchor row IDs, REC labels and runs by arm
  overall and in the fixed eight tags. A run joins consecutive
  represented wearer anchors in one REC sorted by onset then row,
  same state and at most 60 s gap. Report the largest load. Repeat
  with 30 and 120 s gaps. These are proxies, not annotated dives.
- Keep all companion outcomes attached to each anchor or run.
  Report the original mean of within-tag differences and the mean
  giving equal weight to each block within tag and arm. Give each
  date equal weight after averaging tag effects within date, print
  leave-one-date means and exact two-sided sign counts. Report how
  many REC labels have both states, also their mean within-REC
  difference (weight blocks equally within label). No mixed labels
  means no local contrast, not a zero effect.
- For single anchors and 60 s runs, randomly permute the state
  labels of whole blocks within each REC, keeping each REC's state
  counts. Also shuffle whole blocks within each tag, ignoring REC.
  Retain the eight tags selected on observed counts throughout.
  Count distinct assignments and blocks able to change. Evaluate
  the original call-weighted statistic and the equal-block statistic.
  Enumerate all combinations up to 100,000. Otherwise use 19,999
  independent uniform draws with NumPy default_rng(539) per analysis.
  Give null means and upper tails including ties within 1e-12, using
  (1 + hits)/20,000 for sampling. All original signs were positive.
  The upper tail is a descriptive check in that known direction.
  Neither exchangeability nor independence of dates is guaranteed.
- A zero or negative equal-block mean or a nonpositive leave-date
  mean undermines robustness to weighting. A within-REC tail above
  .05 or a degenerate null leaves recording-local support unresolved.
  Do not reinterpret these diagnostics as a new success criterion
  or combine them into a new claim. Check separately from the CSV
  and MAT files. No fit or new encounters.

## After seeing one mixed REC, before splitting on gaps

Only one of 59 REC labels on the eight eligible tags contains both
states. Its 70 represented wearer anchors form ten runs at 60 s.
Retaining REC leaves an upper tail of 137/252 for the call-weighted
statistic. A REC label may span disconnected stretches of annotation,
as seen in [#604](https://github.com/DenisSergeevitch/whales2human/pull/604).
Which label is it, and is there support within a short stretch?

For both carrier keys, keep the original H8 assignments. In each
REC sort **all** dialogue onsets, any role or length, by time then
row. Split before any gap greater than 30, 60 and 120 s in separate
diagnostics. Do not reassign partners. Exclude a companion in a
different stretch from its wearer anchor and count exclusions. Report
mixed stretches, counts of anchors and regular/call counts in each arm,
and the closest opposing represented anchors in the mixed REC. If no
stretch has both states the local comparison is unsupported. Even a
short gap cannot certify continuous recording. These are coverage
diagnostics on the original recordings, not additional independent tests.
