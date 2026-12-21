# Fifty new comparisons on the same or related recordings

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

[Questions, closest studies, controls and first scores in Russian](all.tsv).
A question is defined by the information, forecast time and outcome.
Some tests share outcomes or predictors. There is no adjustment for
multiple comparisons and no claim of fifty independent experiments.
The recordings have been studied before. A tag measures the acoustic
scene at a receiver. It cannot show perception or intent.

| Group | Initial failures | Unresolved | Selected | Before scoring |
| --- | ---: | ---: | ---: | --- |
| [Wearer motion](tracks/protocol.md), 137 windows on nine dates | 12 | 0 | 0 | [Plan](https://github.com/weals-theater/whales2human/tree/b95639ee199f75376baf665175afb695ee261b8f/experiments/next-signals/tracks) |
| [Fourth pulse estimate](texture/protocol.md), 72 triples on 11 dates | 9 | 3 | 1 | [Plan](https://github.com/weals-theater/whales2human/tree/b95639ee199f75376baf665175afb695ee261b8f/experiments/next-signals/texture) |
| [Dominica five-letter histories](islands/README.md), 162 triples before filtering | 6 | 7 | 0 | [Plan](https://github.com/weals-theater/whales2human/tree/681deba79ec20d0f5bfcf006538b0ae5b9ea5ca6/experiments/next-signals/islands) |
| [Two future gaps](oceans/README.md), 961 Dominica and 6,485 Pacific cases for pair-ratio | 7 | 4 | 1 | [Plan](https://github.com/weals-theater/whales2human/tree/ed7ae8bf9682afd88aaa52913168b0c755948255/experiments/next-signals/oceans) |

## Follow-up to the two selections

- [T-897](https://github.com/DenisSergeevitch/whales2human/pull/897).
  A concentrated change in A's inter-pulse estimates improved
  Brier for B's next estimate from .170030 to .165690 in screening.
  On the strengthened comparison, matching cases on B's own prior
  maximum change did better (.175761 vs .197007). A substitution
  of A also did slightly better (.196949). This is a measurement
  test. See also [#748](https://github.com/DenisSergeevitch/whales2human/pull/748)
  on limits of pulse attribution.
- [T-898](https://github.com/DenisSergeevitch/whales2human/pull/898).
  First-pair similarity is a shared reference. With its size controlled
  and both missing intervals transferred together, 25 matched openings
  beat the ratio model on all six comparisons, including tests in the
  Mediterranean and Galápagos. The same holds after a 10 ms floor.

After those checks, 36 failed and 14 remain open. The original
screening statuses are unchanged in the table.

## Corrections and limits

The plan called its first movement contrast sweep-lag. An older test
used that key for pitch. Here the contrast is heading versus bank.
The new key yaw-bank-lag changes only the identifier. Rescoring
reproduced every number. The folder islands refers to the spectral
method, and the observations for these 13 questions are from Dominica.

Two exact timing ties in the Pacific table (lines 12994 and 13146)
were initially evaluated using logarithms back-transformed to floating
point. We retained [both earlier rows and the other ten](oceans/initial.tsv)
and repeated both directions using decimal raw sums for strict
comparisons. The counts became 388 and 721, one fewer each. Both
hypotheses still failed. The selected pair-ratio forecast is unchanged.

## Replay

Use Python 3.10+ with NumPy and SciPy. Follow each linked protocol
and the original terms. D is outside the repository with
[S19A/retag.csv](../../SOURCES.md#s19a-retagged-deployment) from
Assayag et al. and DSWP, [S06](../../SOURCES.md#s06-depth-and-posture)
under S06 from Jacobs et al. (CC BY 4.0) using the
[earlier sensor inventory](../translator/sensors.sha256), and
[S58B](../../SOURCES.md#s58b-spectral-labels) files under S58B
from Beguš and colleagues. C and P are the unchanged DominicaCodas
and Pacific V2 CSVs from [Sharma et al.](../../SOURCES.md#s01-dominica-dialogues)
and [Hersh et al.](../../SOURCES.md#s02-pacific-codas). See the
group notes for sources and checksums. No additional table licenses
assumed. Audio, sensor data and source rows are excluded.

From this folder in a checkout, with a fresh external output folder O,
run the commands below. Keep detailed logs private. The expected tables
contain rounded scores. The last digits can vary with software versions.

```sh
shasum -a 256 -c files.sha256
for group in tracks texture
do
  python3 -IB both/screen.py "$D" "$group" > "$O/$group.tsv" 2> "$O/$group.log"
done
python3 -IB islands/screen.py "$D" > "$O/islands.tsv" 2> "$O/islands.log"
python3 -IB oceans/screen.py "$C" "$P" > "$O/oceans.tsv"
python3 -IB oceans/screen.py "$C" "$P" --legacy > "$O/initial.tsv"
python3 -IB oceans/verify.py "$C" "$P"
diff -u oceans/initial.tsv "$O/initial.tsv"
for group in tracks texture islands oceans
do
  diff -u "$group/results.tsv" "$O/$group.tsv"
done
python3 -IB combine.py | diff -u all.tsv -
```

The two groups under both adapt the earlier [cue-tests extraction](https://github.com/weals-theater/whales2human/tree/97639483678c911d4da0b50276bd02feb87e31c3/experiments/cue-tests).
One implementation uses training-standardized regression. A second
solves augmented least squares in original units to check the fits.
The additional studies above recheck the selected cases.
