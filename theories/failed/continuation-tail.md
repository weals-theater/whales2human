# T-131 · The last-start rule drops 31 marked continuations

**Exploratory audit of [#131](https://github.com/DenisSergeevitch/whales2human/pull/131) by @Takexito.** @weals-theater with OpenAI Codex.
[Plan](../../experiments/continuation-tail-plan.md) · [extra checks](../../experiments/continuation-tail-checks.md) · [label checks](../../experiments/continuation-tail-labels.md) · [replay](../../experiments/README.md#last-start-rule)

The [original study](matched-reply.md) already treats 94 unmarked outcomes
as unknown after review. It abstains on 62 **other** opportunities because
no marked start in the same REC reaches the ten-second deadline.
On **31 of these 62**, B had already started again. A positive event can be
observed before follow-up runs out. Establishing an absence takes the full
window. Keep the original comparison and show how it depends on this gate.

## Which denominator?

Use Sharma et al. [S01](../../SOURCES.md#s01-dominica-dialogues), one tag per
development date. A follows another local role B within 0 to 8 s of B's end.
Require three or more clicks each, adjacent starts and no B resumption through
A's last click t. Match means equal count and each duration-normalized gap
within 0.10. Look for a marked B start in (t, t + 10 s]. No crossing REC.
Of 1,519 cross-role pairs remove 631 overlaps, 34 late, six short and 320
already resumed. The remaining 528 are fixed before testing the last start.

| Sample | After match | After mismatch | Unknown | Pooled difference | By date | Bounds by date |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original 466, 48 REC | 192/243 | 180/223 | 94 | −1.71 | −5.12 | −22.87 to +17.75 |
| Excluded 62, 36 REC | 15/26 | 16/36 | 31 | +13.25 | +20.09 | −38.98 to +59.08 |
| All 528, 59 REC | 207/269 | 196/259 | 125 | +1.28 | −0.64 | −24.03 to +23.39 |
| Verified full windows among 466 | 0/0 | 0/0 | — | undefined | undefined | — |

Differences in percentage points. The point columns score **marks**, setting
each unmarked outcome to zero as in the early comparison. The 31 excluded
successes are distinct first-return rows on 18 REC and five dates, with delays
0.0511–6.2077 s. Two delays under 100 ms (A 1852 and 1892) illustrate why
a marked start need not be a reaction. Include all 62 or keep the parent.
Adding just the observed successes would select on the answer.

| Date | Original matched / different | Before last gate, matched / different | Difference before gate | Omit date, before gate |
| --- | --- | --- | ---: | ---: |
| 16 Apr 2014 | 1/3 · 10/14 | 1/3 · 14/20 | −36.67 | +0.17 |
| 24 Apr 2014 | 8/8 · 0/0 | 8/9 · 0/0 | undefined | −0.64 |
| 29 Apr 2014 | 0/1 · 3/5 | 0/1 · 3/6 | −50.00 | −0.28 |
| 2 Mar 2015 | 117/149 · 135/169 | 119/151 · 141/184 | +2.18 | −7.16 |
| 19 Mar 2015 | 15/21 · 12/14 | 16/25 · 15/20 | −11.00 | +0.43 |
| 26 Mar 2015 | 34/39 · 14/15 | 41/49 · 16/20 | +3.67 | −1.22 |
| 31 Mar 2015 | 17/22 · 6/6 | 22/31 · 7/9 | −6.81 | −0.25 |

Weight each date by n1 n0 / (n1 + n0) as in the parent's Mantel–Haenszel
difference. A date missing an arm has zero weight. Without 2 March the
original score is −16.07 points. Every single-date omission permits both
signs in both samples. Combining the enlarged rates with the original weights
gives −0.42, and the original rates with enlarged weights give −5.63.
Thus the shift involves the within-date fractions, even at fixed weights.

## What can certify a zero?

Require continuous samples, known usability, and complete B review through
the deadline in either arm, regardless of outcome. The indexed materials
certify **0/94** unmarked windows. Another role is marked inside 87,
and seven contain no start at all. None has an explicit recorder dropout,
acquisition EOF or poor-quality interval in the inspected records. All three
logs are missing. Zero documented failures cannot establish uninterrupted
sound. The verified-only estimand has an empty denominator.

* On sw061b001_513, S01 lines 80 → 81 → 82, A ends at 602.7066167 s and B
  starts at 602.8856 s. This last mark is 9.8210 s short of the deadline.
  The yes is visible even though the parent abstains.
* For A 145, a later mark reaches 4,398.5919 s. The [47 inferred S07
  placements](../../experiments/recipient/wham.csv) cover just 1.8549 s of
  (4,368.102, 4,378.102]. A 215 has 0.5 s. These are the only two overlaps
  out of 94. Crop edges belong to excerpts. Source file ends remain unknown.
* The separate [#748](https://github.com/DenisSergeevitch/whales2human/pull/748)
  sequence model for 218 clips on 061b covers parts of seven unmarked
  windows. On that model the union spans 310.259 s in 148 pieces, longest
  5.1514 s. [#914](https://github.com/DenisSergeevitch/whales2human/pull/914)
  uses the same excerpts for stereo direction. Neither inventory spans a full
  target. We used existing inferred timings and did no new waveform scoring.
* [Proposed listening jobs](../../experiments/recipient/blind-cuts.csv) span
  four unmarked windows completely and touch six more. They target any
  fifth click. They do not document completed, role-specific review.
  All seven [S06](../../SOURCES.md#s06-depth-and-posture) pressure vectors
  contain finite 10 Hz samples across all 528 windows. They lack audio.
  Removing windows reaching the suspected release buffer in [W02](../../experiments/dive.py)
  leaves 460 (−4.04 points) and 516 (+0.41) respectively. Both ranges cross zero.

## Two recorders and two annotation checks

Use [#217](https://github.com/DenisSergeevitch/whales2human/pull/217)
unique timing links with collision filtering. Interpolate only between
bracketing anchors on both REC. Find 22/466 windows on 29 April 2014 and
31 March 2015 (5 and 17), including 8/94 unmarked (3 and 5). These are
overlaps in annotation time. Merge overlapping target sets within REC pairs
by row, using the first A row's projection when several apply.

Among valid trains with at least three clicks, require a mutual unique
match within 100 ms on the projected clock, same count and every gap within
1 ms, irrespective of role. **32/51 in either direction** match, including
9/17 in either direction on the eight unmarked windows. No strict match
at any ±1 through ±10 s shift. This control uses fixed sets with edge loss.
The second recorder also has a single click, 2114, outside the train rule.

The anchor pool itself favors strict matches. Removing every clean anchor
gives **4/23 and 0/8** respectively. Using only outer endpoint anchors for
interpolation leaves these counts unchanged. Timing and count alone give
45/51 and 17/17 (post hoc), or 19/23 and 8/8 off the anchor list. Shifted
timing/count controls give at most 3 and 1 respectively per shift.
Lines 2555 ↔ 2267 have five clicks and nearly equal duration, yet a gap
differs by 2.9702 ms. A failed match alone cannot diagnose a missed sound.

For 12 of 22 windows at least one of B or A has no unique strict partner,
and two pairs collapse to one role on the second recorder (A 2447 and
2448). Of eight with distinct linked roles, five have B marked on both
and three on neither. Both can miss a sound. Even concordant marks on
two instruments do not establish that a particular whale heard anything.

All 31 omitted positives have at least three clicks and keep the same
three role labels in [S19A](../../SOURCES.md#s19a-retagged-deployment)
under the same-tag start and first-two-gap 1 ms check. B and A map
with agreeing roles in 516/528. All 516 binary indicators agree.
The [S81A workbook](../../SOURCES.md#s81a-april-annotations) maps only
290/528 with exact REC, count, timing, two gaps and both roles.
Three S01 names sw061b002–004 share the short workbook name sw061b00.
Of 846 S01 and 839 workbook rows there, 820 link uniquely in both directions.
Pooling that name would let eight more opportunities pass the last-start
test (five positive, three unknown). Retaining S01 boundaries on projected
links avoids this. For A 507–508 and 510–513 the next linked start comes
from 003, at least 618 s after the deadline. For A 1242–1243 the next one
comes from 004, more than 2,729 s later. These are gaps between marks.
Neither table is an independent recording.

## Uncertainty and decision

Assign every unknown in one arm a return, keep the opposite arm at its
observed minimum, then reverse. These are bounds on the fixed opportunities,
conditional on correct positive marks and roles. They are not sampling
intervals. No same-REC, same-B unknown windows overlap. Each admits an
interior hypothetical start preserving all original adjacent pairs and
their early-return screens. New annotation could also create new pairs,
move the last-start gate or change labels. That estimand is unrestricted here.

Even fixing the original 94 as nonreturns, letting just the 31 excluded
unknowns vary permits **−8.90 to +1.98** points on 528. Rank the possible
changes by their date weights. On 466, eight strategically placed additional
match positives leave at most −0.298 points and nine can reach +0.201.
On 528 just one at A 3179, 3229 or 3520 can flip the imputed sign if all
other unmarked windows are nonreturns. A 3179 crosses the 106a release flag
and 3229 is later. A 3520 has paired timing but lacks a strict partner for B.
None is claimed as a missed return. To rule out a positive sign in the
original sample would take at least 34 strategically selected, verified
match negatives if all came back negative (58 for the enlarged sample).

The [original forecast and placebo](matched-reply.md) stand. This test
concerns its descriptive denominator only. High bout density, imperfect
source assignment and selection by later annotation remain viable.
The [three-second IPI audit](https://github.com/DenisSergeevitch/whales2human/pull/890)
tested another parent, role rule, horizon and statistic.
The more recent [wearer analysis](https://github.com/DenisSergeevitch/whales2human/pull/959)
uses the T-131 rhythm criterion but compares hazards 0.25–8 s after the cue
against the wearer's own cycle on 16 dates. Here the endpoint stays fixed
at ten seconds for each original local role. We audit the 62 exclusions.
No new encounter was used here. For a decisive next test, freeze eligibility at A's last
click, blind independent raters to the match and outcome, and review both
arms on synchronized raw tags with sample logs, quality masks and
independent source assignments. Separate early observed returns from
censored follow-up. Replication requires new encounters.
