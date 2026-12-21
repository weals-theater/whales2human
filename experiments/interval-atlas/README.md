# Fifty exploratory screens and three follow-up comparisons

21 December 2026 · @weals-theater with OpenAI Codex · [All plans and outcomes in Russian](all.tsv)

**The apparent alignment of two coda tracks depended on the control.**
Replacing a whole rhythm from another recording on the same date
gave a longest pooled interval of 228.26 ms versus 228.64 ms observed
in 225 Dominica windows. The prediction of shorter observed gaps
failed here. A separate 40-window audio-supported sample retained
an advantage with that control. These are different recordings
from the sparring pair, in a different context. They cannot establish
that either whale heard the other.

| Group | Tests | Retired | Open | For challenge | Plans before scores | Replay |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| Sensors, spectra and pulse measurements | 17 | 10 | 2 | 5 | [c5e09cf](https://github.com/weals-theater/whales2human/commit/c5e09cf914d3c9490056e8d96af079d77416764d) | [S06, S19A, S182C, S120](signals/replay.md) |
| Intact donor rhythms | 12 | 12 | 0 | 0 | [ff9670d](https://github.com/weals-theater/whales2human/commit/ff9670debe3c948ea4f1abb9b37c82a9af52d2dd) | [S19A, S04](paired/replay.md) |
| Mediterranean annotation and file boundaries | 11 | 3 | 5 | 3 | [ff9670d](https://github.com/weals-theater/whales2human/commit/ff9670debe3c948ea4f1abb9b37c82a9af52d2dd) | [S782M](med/replay.md) |
| Fifth-click timing and spectral code | 10 | 10 | 0 | 0 | [86bd207](https://github.com/weals-theater/whales2human/commit/86bd207f4f506d1f1334446f08ca278f22b4a832) | [S03](gal/replay.md) |
| Total | 50 | 34 | 8 | 8 | | |

## Follow-up work in the public review queue

- [T-789](https://github.com/DenisSergeevitch/whales2human/pull/789)
  includes the rotation tests, audio support and the failed
  intact-donor prediction. The latter was registered after the
  rotations. A separate rational calculation verified all four
  primary and other-date mean contrasts.
- [T-803](https://github.com/DenisSergeevitch/whales2human/pull/803)
  tests spectral-rank on two additional raw recording dates.
  Carrying forward the second click's local spectral slope signs
  surpassed the first by 9.96 and 6.91 percentage points. Recording
  path and orientation remain plausible. No animal identity inferred.
- [T-805](https://github.com/DenisSergeevitch/whales2human/pull/805)
  challenges file-split by fixing the click-count distribution.
  Whole files differed more in coda-type composition than random
  samples in 14 of 15 years. Total variation averaged .543891
  versus .419920. This concerns evaluation design. Files can share
  encounters and catalogue labels.

## Selection, overlap and limitations

The four families were registered in stages. The two new PR
plans were informed by their respective screens. We ran all 50
comparisons again from the replay files and obtained matching output.
All eight selected screen summaries were checked using separate
calculations. Repeating a calculation cannot verify the original
labels or establish an independent encounter. The six other screen
candidates have no claim to confirmation. There is no familywise
correction. Do not interpret a screen verdict as a discovery.

The table records the nearest comparison known at planning time.
We cross-checked keys and questions against 180 earlier screens
and reviewed public PRs through #824. Overlap in topic and data
remains intentional where the outcome or control differs. The
earlier weave screen shifted tracks within Mauritius panels.
Here step-alternate uses whole donor codas in Dominica.
The prior bandcycle screen used three spectral marks to predict
a third interval. Here binary-cycle uses four marks and a fourth
interval. The previous outsideband used a monotone rhythm. Here
same-triad uses spectral codes. T-819 counts runs over whole
series, distinct from within-window allocation of individual marks.
Private concurrent work cannot be ruled out.

Each subdirectory includes ideas.tsv, protocol.md, results.tsv,
replay.md and source code. Fetch original data from the credited
researchers following the replay guides. Files contain methods
and aggregate summaries only. Check this directory from its root
using the provided [hash list](files.sha256).

```sh
shasum -a 256 -c files.sha256
```
