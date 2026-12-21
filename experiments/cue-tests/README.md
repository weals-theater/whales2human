# Fifty exploratory timing and movement tests

21 December 2026 · @weals-theater with OpenAI Codex

[All questions, controls, nearby work and initial results in Russian](all.tsv).
The last three columns are screening results. Four comparisons warranted
a stronger test. Seven were unresolved and 39 failed. Shared observations,
mathematically related targets and selection from 50 unadjusted comparisons
preclude confirmation. Tests on annotated return cases cannot predict if
a return happens. The test records include previously studied dates.

| Scope | Failed | Open | Candidate | Plan before scoring |
| --- | ---: | ---: | ---: | --- |
| 137 posture windows on nine dates | 12 | 0 | 0 | [motion](https://github.com/weals-theater/whales2human/blob/7eb9bd11d206e5e6dc20c8011134de4b971425af/experiments/cue-tests/motion.tsv) |
| 72 wearer returns on 11 dates | 10 | 2 | 1 | [handoff](https://github.com/weals-theater/whales2human/blob/7eb9bd11d206e5e6dc20c8011134de4b971425af/experiments/cue-tests/handoff.tsv) |
| Automatic spectral labels, Galápagos | 10 | 0 | 2 | [islands](https://github.com/weals-theater/whales2human/blob/92849d7544da059ff29b9086e06ce9f4912a5601/experiments/cue-tests/islands.tsv) |
| Timing prediction in both directions between archives | 7 | 5 | 1 | [crossing](https://github.com/weals-theater/whales2human/blob/92849d7544da059ff29b9086e06ce9f4912a5601/experiments/cue-tests/crossing.tsv) |

## Read the challenges before using any apparent gain

- [T-887](https://github.com/DenisSergeevitch/whales2human/pull/887)
  checks fourth-cross against the wearer's previous rhythm and
  substitutes another opening while retaining the same reference.
  Only eight positive outcomes supported the initial comparison.
- [T-886](https://github.com/DenisSergeevitch/whales2human/pull/886)
  tests island-splice and minority-call beyond the prior label sequence.
  Timing of access to those derived labels is uncertain.
- [T-885](https://github.com/DenisSergeevitch/whales2human/pull/885)
  tests scale-overlap against a donor calculation. A cue involving
  two of the measured gaps might help merely because those gaps
  also help define the error being predicted.

### Follow-up on the four selected comparisons

The [original screen and correction](https://github.com/weals-theater/whales2human/tree/97639483678c911d4da0b50276bd02feb87e31c3/experiments/cue-tests)
remain unchanged in all.tsv. The follow-up does not turn any of these
comparisons into a confirmed listener prediction. All four were tested
again with stronger alternatives. Lower losses are better.

| Cue | Additional check | Disposition |
| --- | --- | --- |
| fourth-cross | Brier .078300 to .072879 on S19A. Loss rose on both May dates, each with just one event where two were required. | Open |
| island-splice | Brier .130862 to .133352 after controlling for the preceding label history. | Retire |
| minority-call | A .35% gain reversed without 1 May. Exact prefix frequencies won on later dates. | Open |
| scale-overlap | Matched median absolute error .101020 vs .133542 in Dominica and .143207 vs .158789 in the Pacific. | Retire |

That leaves 41 failed and nine unresolved out of 50. These questions
include related outcomes with distinct predictors. In particular 45
and 48 share a target, and 26 and 27 predict complementary outcomes
with different gap selections. They are dependent comparisons.

## Date correction

The [first pass](initial-crossing.tsv) recognized only slashes in
Dominica dates. It skipped 245 rows with day-month-year before
checking positive intervals. The [audit](https://github.com/weals-theater/whales2human/blob/5add0476444fc08e88a66c2d5c80b177bf14d77f/experiments/scale-overlap-coverage.md)
records the error before refitting. After normalizing both separators,
1,391 rows on 71 dates replaced 1,148 on 63 dates. The Pacific has
9,643 rows on 220 dates. Refit both directions for all 13 comparisons.
No screening decisions changed. Both score sets remain visible.

## Replay

Use Python 3.10 or later with NumPy and SciPy. Read the
[common protocol](protocol.md) and [continuation](continuation.md).
Keep the following original inputs outside this repository. Each
file is checked by SHA-256. Source records and audio are excluded.

- Under D use S19A/retag.csv from [Assayag, Gero, Paradise and
  Diamant, DSWP observations](../../SOURCES.md#s19a-retagged-deployment)
  and the 12 S06 posture files under S06/ from [Jacobs et al.](../../SOURCES.md#s06-depth-and-posture).
  Follow [the file inventory](https://github.com/weals-theater/whales2human/blob/bd830f905c4c282932ea811c5a4abfd648bc41c7/experiments/README.md#order-of-two-angular-paths).
  The S06 files are CC BY 4.0. No separate table license identified
  for S19A. For standalone use copy [the checksums](../translator/sensors.sha256)
  to D/experiments/translator/sensors.sha256.
- Under A place [Sharma et al., DSWP and Project CETI](../../SOURCES.md#s01-dominica-dialogues)
  DominicaCodas.csv, [Hersh et al. and Pacific survey teams](../../SOURCES.md#s02-pacific-codas)
  S02/pacific_coda_data.csv (version 2), and [Beguš, Galápagos](../../SOURCES.md#s03-galapagos-codas)
  S03/codasp.galapagos.20260423.csv. Check the original terms. No
  separate licenses are assumed. Read the first five automatic
  a/i letters as labels, with no interpretation of their meaning.

From this folder run

```sh
shasum -a 256 -c files.sha256
python3 -IB screen.py "$D" "$A" > "$A/rebuilt.tsv" 2> "$A/dates.log"
diff -u all.tsv "$A/rebuilt.tsv"
```

`dates.log` gives counts before and after the two-case floor per day,
then question, archive, date, n, baseline loss, added loss, rotation
loss, constant loss and standardized slope. The constant is trained
on the other dates or archive. Cases are weighted within dates. A
separate original-unit least squares calculation checks every ridge
prediction. Floating-point output may differ in the last digit.

Motion uses successive one-second changes in the six-second panel.
Heading and bank are unwrapped at the native frequency. Tilt-exit
compares each panel to its preceding panel. The anchor for past
movement is the sample at or before A's fourth mark. The outcome
starts one sample later. The largest absolute step defines a peak.
No eligible known wearer exists on sw103a. For curvature-hop the
explicit quantitative prediction uses continuous signed curvature,
not a binary sign score. The question title is shorthand. Handoff
retains 72 triples involving 190 distinct rows, with possible reuse
within a day. The order and gap checks were separately reproduced
by filtering the T-850 selection. Later annotation and repeated
observations limit all biological interpretations.
