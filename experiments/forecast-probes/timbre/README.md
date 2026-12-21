# Can changes of spectral shape predict the other role's timing profile?

[Plan commit](https://github.com/weals-theater/whales2human/commit/a5690efa8e40d26f678ce71ce556a27d0861e311)
· [Protocol](protocol.md) · [13 questions](ideas.tsv) · [Scores](results.tsv)

**Ten failed, three remain open. None qualified for follow-up.**
A five-click wearer series A has four transitions. Divide each
other-role call P and B into four intervals on the gap index axis.
For example, in a three-click call the first gap contributes half
its duration to each of the first two bins. Normalize to sum one.
The comparison asks whether the distribution of spectral movement
among A's transitions predicts a redistribution of time from P to B.

- In redistribution-edge, the cue compares the closing and opening
  amounts of two-way spectral movement after removing centroid shift.
  Absolute error for the change in end-minus-start time share fell
  from .0804061 to .0797693. All 11 single-day omissions retained some
  gain. Shifting the cue within dates scored .0793771 and the training
  median .0621878. On S19A lines 1958/1960/1961 of 31 March 2015 error
  rose from .148365 to .177992.
- In transport-narrow, error predicting time concentration fell from
  .0246361 to .0246052. In entropy-palindrome, asymmetry error fell
  from .0777207 to .0777015. Both gains reversed on omitting a day
  and both medians won. All three miss the 1% gate.
- Entropy-rival improved Brier .0878084 to .0876015 but had negative
  mean slope, opposing the expected positive relation. The other
  nine tests failed to improve on history.

The [T-910](https://github.com/DenisSergeevitch/whales2human/pull/910)
join reproduced 199 triples on 12 dates with 509 distinct source rows.
All had spectra. Dropping 12 May 2016 with only one case gave 198 on
11 dates, including 40 on 1 April 2015. The eligibility also matches
the immediate spectral panel in [T-922](https://github.com/DenisSergeevitch/whales2human/pull/922).
These are related descriptions on repeated observations. Before date
filtering the time-centre and edge-balance outcomes correlate .992.
The cues differ and no two have absolute correlation above .752.
Neither multiple tests nor recording tags supply independent evidence.
The local roles do not identify P and B as the same animal.

## Reproduction

Use [Assayag et al. S19A](../../../SOURCES.md#s19a-retagged-deployment)
as S19A/retag.csv, [Beguš et al. S58B](../../../SOURCES.md#s58b-spectral-labels)
as S58B/codasp.csv and S58B/codamd.csv, and
[Beguš and Sprouse S182C](../../../SOURCES.md#s182c-click-spectra)
as S182C/clickspec.csv under an external folder D. Original recordings
by the Dominica Sperm Whale Project. Individual dataset terms unclear.
Hashes checked, no inputs included. Python 3.14 and NumPy 2.5.5.

```sh
python3 -IB screen.py "$D" > "$D/timbre.tsv" 2> "$D/timbre.log"
cmp results.tsv "$D/timbre.tsv"
python3 -IB verify.py "$D"
```

The log gives date counts, losses for history, augmented, rotated and
constant forecasts, the standardized slope and the largest excess loss
over history per test. The screen also fits a separate raw-unit solver.
The check shares input selection. It reconstructs all 2,587 cue and
outcome pairs using rational overlap lengths and signed flows between
frequency bins. It replaces B with P to verify that no future feature
contributes to history or the cue. An initial check implementation
used a floating zero in the rational calculation. Switching to an exact
zero restored the unit-sum assertion. No screen result changed.
