# Fifty tests of movement, timing and two-click predictions

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

**43 failed and 7 remain open after follow-up.** The [original score
table](all.tsv) in Russian preserves the initial 40 failures, nine open
items and one selected comparison. Each row records a cue, a target,
a control, nearby work and a limitation. The four plans were committed
separately before their respective scores. The data and many related
questions had been seen. The comparisons share records and some share
forecasts. There is no adjustment for multiple testing. No independent
confirmation, caller assignment or finding of hearing is claimed.

| Family | Plan before scoring | Questions | Initial failures | Open | Selected |
|---|---|---:|---:|---:|---:|
| [Six seconds of magnetic direction](sensors/README.md) | [6cec23f8](https://github.com/weals-theater/whales2human/commit/6cec23f811e462dedaed58cea9c295508f566439) | 12 | 12 | 0 | 0 |
| [Spectral movement and timing](timbre/README.md) | [a5690efa](https://github.com/weals-theater/whales2human/commit/a5690efa8e40d26f678ce71ce556a27d0861e311) | 13 | 10 | 3 | 0 |
| [Return phase on a prior grid](passages/README.md) | [2beea402](https://github.com/weals-theater/whales2human/commit/2beea40283300f26c66f5a4e56bb58bf506a011c) | 12 | 10 | 2 | 0 |
| [Choosing between two forecasts](latitude/README.md) | [0a60fe41](https://github.com/weals-theater/whales2human/commit/0a60fe4186c559dd75ee6099f740aa239633e627) | 13 | 8 | 4 | 1 |

## Later checks

- [T-927](https://github.com/DenisSergeevitch/whales2human/pull/927)
  tested the two open return-phase claims. The median under uniform
  phase was zero in all 99 cases for each task. Predicting zero beat
  both cues even after omitting any one date. Both are retired.
- [T-928](https://github.com/DenisSergeevitch/whales2human/pull/928)
  challenged winner-reset. Both competing clocks placed click five at
  the same instant. A reference based on the overall distribution of
  training endings beat the candidate in Dominica. Retire broad transfer.

## Replay

Use Python 3.14, NumPy 2.5.5 and SciPy 1.18.1. Each family guide
lists input versions, original teams, external paths, diagnostics
and commands. For a standalone copy consult the [source ledger](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/SOURCES.md).
Use an external directory D with the original files under S06, S19A,
S58B and S182C. If running outside the checkout, put the
[sensor list](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/experiments/translator/sensors.sha256)
at D/experiments/translator/sensors.sha256. Set C and P as in the
latitude guide. No source recordings or private paths are included.

```sh
shasum -a 256 -c files.sha256
for group in sensors timbre passages
do
  python3 -IB "$group/screen.py" "$D" > "$D/$group.tsv"
  python3 -IB "$group/verify.py" "$D"
  cmp "$D/$group.tsv" "$group/results.tsv"
done
python3 -IB latitude/screen.py "$C" "$P" > "$D/latitude.tsv"
cmp "$D/latitude.tsv" latitude/results.tsv
python3 -IB combine.py | cmp - all.tsv
```
