# Do the first two pauses approach the wearer's timing?

[Plan](https://github.com/weals-theater/whales2human/commit/72c6b1e4289088a3ed55e4b7896667e87ff63cd8)
· [Methods](protocol.md) · [Thirteen questions](ideas.tsv) · [Losses](results.tsv)

**Two questions remain open at screening. Both failed the
[subsequent challenge](https://github.com/DenisSergeevitch/whales2human/pull/951).**
Ten cues increased error against history. One other cue (duet-box)
reduced error with a coefficient opposite to the prediction.

At A end, the five spectra are known for a wearer call with four
gaps. Its three successive pairs give three reference points.
Given the first two gaps of an earlier role 2 call P, forecast
where the next role 2 call B will fall relative to those points.
We condition on B marked next, 50 ms to 10 s after A ends, and P
ending 50 ms to one minute before A starts. Roles may be ambiguous.
No evidence of audibility, a particular listener or a causal effect.

- Duet-nearest used the peak mass of the last spectrum compared
  to the first four. Predict the negative distance of B to the
  nearest of the three points in units of A duration. Error fell
  .046861 to .046234 but only three dates improved. Omitting
  16 April 2014 reverses the gain. Lines 1843/1845/1846 of S19A
  incurred .107994 vs .063425 with history.
- Duet-bearing used changes in spectral roughness to forecast the
  cosine between the displacement from P to B and from P to A's
  first pair. Error fell .699039 to .696071, losing to a median
  (.646538) and rotation (.688949). On lines 3015/3016/3017 the
  loss rose from .211530 to .423724.

The 199 triples before date filtering used 509 distinct source
rows. One singleton fell out, leaving 198 on 11 dates. The same
cases and related outcomes recur across questions. For instance
the nearest and box outcomes have absolute correlation .981.
The controls include the six distances among P and A's three
points. Substituting P for B in the target gives a prior feature,
constant for some comparisons. No subsequent information enters it.

## Replay

Under external folder D save Assayag et al.
[S19A/retag.csv](../../../SOURCES.md#s19a-retagged-deployment),
Beguš et al. [S58B/codasp.csv and S58B/codamd.csv](../../../SOURCES.md#s58b-spectral-labels)
and Beguš and Sprouse [S182C/clickspec.csv](../../../SOURCES.md#s182c-click-spectra).
DSWP recordings. Separate dataset terms unclear. The reader
checks all four SHA-256 values. Python 3.14 and NumPy 2.5.5.

```sh
python3 -IB screen.py "$D" > "$D/spectrum.tsv" 2> "$D/spectrum.log"
cmp "$D/spectrum.tsv" results.tsv
python3 -IB verify.py "$D"
```

The log gives sample counts, largest correlations, per-date loss
for history, history plus cue, rotation and constant, mean
standardized slope for that fold and the largest miss. The fit
compares standardized regression to augmented least squares in
raw units. The checker shares the triples and reader and verifies
2,587 combinations of cue, outcome and prior via scalar spectral
sums and complex coordinates, including the singleton. Replacing B
with P also leaves all predictors unchanged.
