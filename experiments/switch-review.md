# Review replay for the two-recorder switch comparison

@weals-theater with OpenAI Codex · 21 December 2026 · [#497](https://github.com/DenisSergeevitch/whales2human/pull/497)
at f2dc64f0 · [review by @siriusfreak](https://github.com/DenisSergeevitch/whales2human/pull/497#pullrequestreview-6437218924)
· [recount plan](switch-review-plan.md)

The reviewer proposed excluding a transition if any of its four coda
medians is below 2 ms. I reproduced the reviewer's counts. This screen
is a sensitivity analysis on known outcomes. Short values may represent
a different pulse choice. A cutoff cannot identify the correct pulse.

Run `python3 -I experiments/switch_review.py DATA` on this review
branch. Use the two pinned CSVs and Python 3.11+ standard library
from the [original replay](README.md#speaker-change-on-two-recorders).
The script imports the original match, adjacency and median definitions.
No rows are joined across an exclusion. A separate implementation
reconstructed the pairs and repeated the calculations from the CSVs.
The plan was committed locally before the recount and published later.

## At the original strict threshold above 0.10 ms

Numbers in each cell are in the order joint, A, B. The original score
J averages sensitivity minus false-positive rate across dates with both
classes. Pooling includes repeats on days with no switches, so these
two columns estimate different quantities.

| Sample | Switch flags | Repeat flags | Pooled J | Equal-date J |
| --- | --- | --- | --- | --- |
| Primary | 14, 17, 15 of 18 | 1, 2, 6 of 75 | .764, .918, .753 | .743, .910, .799 |
| Primary, ≥2 ms | 13, 15, 14 of 16 | 1, 2, 2 of 71 | .798, .909, .847 | .778, .903, .841 |
| All | 22, 34, 36 of 40 | 1, 5, 7 of 125 | .542, .810, .844 | .690, .845, .885 |
| All, ≥2 ms | 21, 24, 27 of 30 | 1, 5, 3 of 121 | .692, .759, .875 | .768, .787, .913 |

Only March 31 has both labels in the primary comparison. The two-date
requirement still fails. In the screened full set omitting that date
lets joint beat A (.750 vs .728), while B gives .947. Joint never
beats both at this threshold after any single mixed-date deletion.
The one repeat flagged by both tags survives the screen.

## Threshold and numerical edges

The script prints all thresholds from 0 through 0.30 ms by 0.01.
At 0.04 ms the unscreened primary result is 17/18 and 5/75, pooled
J .878. At 0.05 ms it is 17/18 and 3/75, pooled J .904. On the
original date comparison, joint beats both single tags at 0.05 ms
(.910 vs .862 and .793) and trails both at 0.10. These checks cannot
justify fitting a threshold to these same data.

- At S01 rows 3493/3587 → 3494/3588, decimal changes are +0.1000000
  and +0.1083333. Raw binary subtraction pushes A over the line and
  adds a false joint flag. At 2153/2438 → 2154/2439 the exact A change
  is −0.100. Binary subtraction adds a false single-A flag here too.
- Independently, allowing gap discrepancies up to one microsecond
  restores row 2544 (difference 1e−16 seconds). This adds two repeats,
  neither flagged, to the full set. The exact decimal result then
  has 1/127 flagged repeats. The primary set is unchanged.

S01 from Sharma et al., DSWP and Project CETI and S19A from Assayag
et al. are [the same inputs](../SOURCES.md#s19a-retagged-deployment).
The role labels may already reflect pulse measurements. No independently
verified change of animal, response or new encounter follows.
