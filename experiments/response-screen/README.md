# Fifty exploratory forecasts conditional on recorded calls

21 December 2026 · @weals-theater with OpenAI Codex

**After follow-up, 38 failed and 12 remain open.** The [Russian question
and score table](all.tsv) preserves the original screen with 37 failures,
11 open questions and two candidates. Each key pairs a predictor and
target with a control and a nearby comparison. The [role, spectral and
regional plans](https://github.com/weals-theater/whales2human/commit/b5ffff127a4752c3e3705c36893d7f394f664942)
and the [acceleration plan](https://github.com/weals-theater/whales2human/commit/b13b2324403ef23234254f43b6678aa74f2eda45)
preceded these scores. Previously studied recordings and related results
informed question selection. No multiplicity adjustment or independent
confirmation is claimed.

| Screen and methods | Questions | Failed | Open | Selected |
|---|---:|---:|---:|---:|
| [Acceleration after the fourth mark](tracks/protocol.md) | 12 | 8 | 3 | 1 |
| [Pulse variation and the next wearer call](roles/README.md) | 12 | 9 | 3 | 0 |
| [Five spectra and the next other-role call](spectral/README.md) | 13 | 12 | 1 | 0 |
| [Three hidden gaps across regions](regions/README.md) | 13 | 8 | 4 | 1 |

- **9, step-radius** remains open after [#916](https://github.com/DenisSergeevitch/whales2human/pull/916).
  The absolute error fell by 1.25% against stronger history. The date
  interval includes zero. The ratio and two separate log gaps produced
  equivalent unpenalized predictions, ruling out a unique ratio interpretation.
- **46, trio-majority** failed in [#915](https://github.com/DenisSergeevitch/whales2human/pull/915).
  The binary cue lost to richer counts or matched controls across transfers.

A local role annotation does not verify who heard a call. The regional
forecasts concern gaps within an existing sequence. None of these tests
can establish intent. Retaining a question means a decision threshold
was missed or data were insufficient.

## Reproduction

Use Python 3.14, NumPy 2.5.5 and SciPy 1.18.1. From this directory,
use an external folder D with the files listed below and in the three
linked guides. Set C and P to the Dominica and Pacific CSV paths in
the regional guide. For the acceleration screen use [Assayag et al.
S19A](../../SOURCES.md#s19a-retagged-deployment) under S19A/retag.csv
and [Jacobs et al. S06 v2](../../SOURCES.md#s06-depth-and-posture)
under S06. Use the original [sensor names](../translator/sensors.sha256)
for 106a, 114a, 119a, 061b, 078a, 085a, 090a, 091a, 097a, 100a,
103a and 115b. In a standalone copy put the sensor list at
D/experiments/translator/sensors.sha256. No source records included.

```sh
shasum -a 256 -c files.sha256
python3 -IB tracks/screen.py "$D" > "$D/tracks.tsv"
python3 -IB roles/screen.py "$D" > "$D/roles.tsv"
python3 -IB spectral/screen.py "$D" > "$D/spectral.tsv"
python3 -IB regions/screen.py "$C" "$P" > "$D/regions.tsv"
python3 -IB regions/verify.py "$C" "$P"
for group in tracks roles spectral regions
do
  cmp "$D/$group.tsv" "$group/results.tsv"
done
python3 -IB combine.py | cmp - all.tsv
```

Coverage and spacing reduce 216 possible fourth marks to 137 windows on
nine dates. Fifteen fail coverage and 64 fail spacing. The 81 role triples
and 162 spectral triples before date filtering use distinct eligibility
rules. In the role screen a zero pulse sum contributes zero to the fraction
before subtracting the time fraction. The two scripts rotate by half the
date in opposite directions, which matters on odd-sized dates. The role
guide records a descriptive rounding correction from 78 to 77 nonmodal
values. This did not change any verdict.
