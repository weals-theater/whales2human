# Fifty tests of movement, pulse spacing and click timing

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

**Two cues passed the screen. Neither worked reliably on transfer.**
One question about exact repeats remains unresolved. A new archive
can have different precision, selection or call lengths. No test
here establishes a listener's response.

[All questions and first scores in Russian](all.tsv) ·
[First 37 plans](https://github.com/weals-theater/whales2human/commit/3ab08fd6a9de78584d13dfb9b923c949a0951c0f)
· [Last 13 plans](https://github.com/weals-theater/whales2human/commit/2aecef71c55ded4e5d9725d2acae5d9941510f69)
· [Prior series](https://github.com/weals-theater/whales2human/tree/a288631207579b0146d192f006d0b8441464e226/experiments/forecast-probes)

Each family was specified before its scores were computed. Three
comparisons with previous work were clarified in acoustic/ideas.tsv
after scoring. No question, formula or control changed. The rows give
local ID, group, key, question, population, prediction, control,
related work, losses, initial verdict and limitations. All outcomes
including failures remain available. Tests reuse observations and
are uncorrected for selecting among many possibilities.

| Family | Tests | Initial result | Subsequent challenge |
|---|---:|---|---|
| [Pressure and tilt](dynamics/README.md) | 12 | 11 retired, 1 selected | [T-940](https://github.com/DenisSergeevitch/whales2human/pull/940) |
| [Spectra and pulse spacing](acoustic/README.md) | 13 | 13 retired | No selection |
| [Internal timing across calls](turns/README.md) | 12 | 12 retired | No selection |
| [Opening range](intervals/README.md) | 13 | 9 retired, 3 open, 1 selected | [T-942](https://github.com/DenisSergeevitch/whales2human/pull/942) |

- T-940. Matching rhythm between marked roles appeared to predict
  agreement between pressure and tilt changes. On 46 alternate
  windows, adding the cue raised absolute error .123385 to .130449.
- T-942. When the third gap was the largest, a later record looked
  predictable. After strengthening history, only one of four external
  comparisons beat all controls. For only the next gap there was
  improvement against history in all four but a simpler rank rule
  won both times after Dominica training. A constant also challenged
  two secondary forecasts. Exact repeats were too rare to decide.

## Replay

Use Python 3.14, NumPy 2.5.5 and SciPy 1.18.1. Each family guide
lists input versions, original teams, external paths, diagnostics
and commands. For a standalone copy consult the [source ledger](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/SOURCES.md).
Use an external directory D with the original files under S06, S19A,
S58B and S182C. If running outside the checkout, put the
[sensor list](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/experiments/translator/sensors.sha256)
at D/experiments/translator/sensors.sha256. Set C and P as in the
intervals guide. No source recordings or private paths are included.

```sh
shasum -a 256 -c files.sha256
for group in dynamics acoustic turns
do
  python3 -IB "$group/screen.py" "$D" > "$D/$group.tsv"
  python3 -IB "$group/verify.py" "$D"
  cmp "$D/$group.tsv" "$group/results.tsv"
done
python3 -IB intervals/screen.py "$C" "$P" > "$D/intervals.tsv"
cmp "$D/intervals.tsv" intervals/results.tsv
python3 -IB combine.py | cmp - all.tsv
```
