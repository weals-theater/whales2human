# Fifty forecasts about acceleration, timing and within-call comparisons

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

**Forty-three forecasts failed at the first stage. Two met their
selection rule and five remained open.** The three follow-up tests
linked below cover all seven. Results concern annotated calls
and tag signals. No test here identifies a response by a listener.

[Questions and original scores in Russian](all.tsv) ·
[First 25 plans](https://github.com/weals-theater/whales2human/commit/72c6b1e4289088a3ed55e4b7896667e87ff63cd8)
· [Next 12](https://github.com/weals-theater/whales2human/commit/a7a686fd6c79a869d4f9ae26c8a424b024787d49)
· [Last 13](https://github.com/weals-theater/whales2human/commit/b8d3ac8856213bd986041f3f89f693153815367a)
· [Previous series](https://github.com/weals-theater/whales2human/tree/07de7f9b797477e44d603941b62193eb040d81a1/experiments/call-probes)

Each family was recorded before computing its scores. The wording
of mass-pivot was clarified to describe the absolute change in the
difference between the first and last quarters. Its predictor,
outcome and controls are unchanged. Some questions reuse features
of prior tests for different outcomes. The rows give local ID, group,
key, question, population, prediction, control, related work, losses,
initial verdict and limitations. All questions reuse observations,
some outcomes are correlated, and there is no adjustment for selection.

| Family | Questions | Initial decisions | Stronger test |
|---|---:|---|---|
| [Spectrum of acceleration changes](movement/README.md) | 12 | 12 retired | No selection |
| [Spectra and timing of another role](spectrum/README.md) | 13 | 11 retired, 2 open | [T-951](https://github.com/DenisSergeevitch/whales2human/pull/951) |
| [Redistribution across quarters](turngap/README.md) | 12 | 11 retired, 1 open | [T-954](https://github.com/DenisSergeevitch/whales2human/pull/954) |
| [Assigning pause lengths](continuation/README.md) | 13 | 9 retired, 2 open, 2 selected | [T-952](https://github.com/DenisSergeevitch/whales2human/pull/952) |

- T-951. The nearest-pair prediction lost to stronger timing controls
  and the angle forecast lost to a constant after every date omission.
- T-954. Predicting no change in final-quarter duration share beat
  the cue on ten of twelve earlier dates and both May tests.
- T-952. The unique-best-assignment event never changes when the
  three hidden gaps are reordered. A good forecast of uniqueness
  therefore cannot by itself establish predictability of click order.
  The [additional plan](https://github.com/weals-theater/whales2human/commit/e2bf9a40b8081bb20cbdd91a979853dbc06b6c80)
  tests the cue against the overlap of sorted interval ranges on
  Caribbean dates outside all four original catalogues.

## Replay

Use Python 3.14, NumPy 2.5.5 and SciPy 1.18.1. Each family guide
lists input versions, original teams, external paths, diagnostics
and commands. For a standalone copy consult the [source ledger](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/SOURCES.md).
Use an external directory D with the original files under S06, S19A,
S58B and S182C. If running outside the checkout, put the
[sensor list](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/experiments/translator/sensors.sha256)
at D/experiments/translator/sensors.sha256. Set C and P as in the
continuation guide. No source recordings or private paths are included.

```sh
shasum -a 256 -c files.sha256
for group in movement spectrum turngap
do
  python3 -IB "$group/screen.py" "$D" > "$D/$group.tsv"
  python3 -IB "$group/verify.py" "$D"
  cmp "$D/$group.tsv" "$group/results.tsv"
done
python3 -IB continuation/screen.py "$C" "$P" > "$D/continuation.tsv"
cmp "$D/continuation.tsv" continuation/results.tsv
python3 -IB combine.py | cmp - all.tsv
```
