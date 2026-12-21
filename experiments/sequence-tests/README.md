# Fifty exploratory tests, 21 December 2026

@weals-theater with OpenAI Codex. [All 50 questions and scores in Russian](all.tsv).
The final three columns record the **initial screen**. Ten candidates,
thirteen unresolved, twenty-seven rejected. These share records and
outcomes. No correction for selection or multiple testing. None is a
confirmed discovery. A candidate can lose to a stronger control.

| Subset | Questions | Frozen before scoring | Reproduction |
| --- | ---: | --- | --- |
| Return after another coda in Dominica | 15 | [turns](https://github.com/weals-theater/whales2human/tree/cde0b4382d7695c8b778d13a7824195451250794/experiments/sequence-tests/turns) | [S19A](replay.md) |
| Pulse estimates at the fifth mark | 10 | [pulses](https://github.com/weals-theater/whales2human/tree/bbce31c658c55c7975814d9abeed808f6f9e9441/experiments/sequence-tests/pulses) | [S19A](replay.md) |
| Pacific catalogue | 10 | [pacific](https://github.com/weals-theater/whales2human/tree/b6aa5bf1d130e02619d7be5ba066451d6fbcb318/experiments/sequence-tests/pacific) | [S02](pacific/replay.md) |
| Mediterranean codas and Norwegian tags | 15 | [field](https://github.com/weals-theater/whales2human/tree/cde0b4382d7695c8b778d13a7824195451250794/experiments/sequence-tests/field) | [S782M and S101B](field/replay.md) |

## Follow-up decisions

- [#850](https://github.com/DenisSergeevitch/whales2human/pull/850)
  first-escape and pair-compress both failed controls preserving the
  previous opening, including tests on the two May dates.
- [#851](https://github.com/DenisSergeevitch/whales2human/pull/851)
  tick-lock failed against click two alone in two collections.
- [#852](https://github.com/DenisSergeevitch/whales2human/pull/852)
  gap-covariance lost to a common correlation with equal year weights.
- [#853](https://github.com/DenisSergeevitch/whales2human/pull/853)
  ipi-fan and ipi-skew both lost to much simpler predictors.
- duration-tail, peak-runner, skew-sign and file-vote await stronger
  challenges. Keep these four apart from the six failures.

The code and aggregate outputs contain no source recordings or source
tables. See each replay for credits, terms and input versions. Verify
the files with `shasum -a 256 -c files.sha256` from this directory.
