# Do five spectra forecast the next role's interpulse intervals?

[Plan commit](https://github.com/weals-theater/whales2human/commit/3ab08fd6a9de78584d13dfb9b923c949a0951c0f)
· [Protocol](protocol.md) · [13 questions](ideas.tsv) · [Scores](results.tsv)

**All 13 predictions failed.** Eleven raised the loss versus history.
Two lowered it with slopes opposite to the stated direction. Both
also lost to the training median. No reverse-direction test was added.

Of 199 original triples, S19A lines 2652/2656/2657 on 1 April 2015
failed the pulse gate. Dropping the singleton on 12 May 2016 left
197 cases on 11 dates. At the end of A, a five-click wearer call, we
predicted features of the first three reported interpulse intervals
(IPIs) of the next local role 2 call B. History includes those fields
in A and in an earlier role 2 call P, timing, labels and spectral
controls. Each held-out date contributes one mean loss.

- Roughness-span asked if a rise in spectral roughness across A
  anticipated greater IPI spread in B relative to P. Mean absolute
  error improved on nine dates and fell from 1.025960 to .993698 ms.
  The slope was −.091728 ms per training SD and the median scored
  .730865 ms. On 26 March 2015, lines 1843/1845/1846, the cue
  increased loss from 1.750985 to 2.404258 ms.
- Upper-slope used the change in high-band mass to predict a change
  in third minus first IPI. Loss fell from .989669 to .966912 ms,
  with a −.083534 slope. Shifting the cue within dates scored
  .963388 and the median .604864. On 16 April 2014, lines
  3325/3326/3327, loss rose from 1.145698 to 1.621338 ms.

Before the singleton removal the largest absolute correlations
were .926 for cues (peak-attraction and persistent-ridge) and
.677 for outcomes (bookend-drift and texture-release). These
tests share observations. A receiver can capture multiple animals,
local role 2 may change and IPIs may depend on reception and signal
processing. Equality means matching decimal annotations. The screen
supports no inference about identity, perception or pulse production.

The closest-work descriptions of bookend-span, rough-pulse and
ipi-fan were corrected after scoring. The first used spectral labels
to predict timing. The latter two concerned IPIs within a series.
All definitions, filters and decisions remain as planned.

## Reproduction

Use [Assayag et al. S19A](../../../SOURCES.md#s19a-retagged-deployment)
as S19A/retag.csv, [Beguš et al. S58B](../../../SOURCES.md#s58b-spectral-labels)
as S58B/codasp.csv and S58B/codamd.csv and
[Beguš and Sprouse S182C](../../../SOURCES.md#s182c-click-spectra)
as S182C/clickspec.csv in an external folder D. Original recordings
by the Dominica Sperm Whale Project. Separate dataset terms unclear.
Hashes checked, no inputs redistributed. Python 3.14 and NumPy 2.5.5.

```sh
python3 -IB screen.py "$D" > "$D/acoustic.tsv" 2> "$D/acoustic.log"
cmp results.tsv "$D/acoustic.tsv"
python3 -IB verify.py "$D"
```

The log gives counts and date losses for history, added cue, rotated
cue and constant, plus slopes and the largest excess loss over history.
The screen checks predictions against a raw-unit least squares solver.
The second script shares selection, reconstructs 2,574 cue and outcome
pairs by scalar sums and decimal arithmetic and substitutes P for B
to check that predictors remain unchanged.
