# Do five spectral codes help predict the next other role?

Exploratory [design before scoring](https://github.com/weals-theater/whales2human/commit/681deba79ec20d0f5bfcf006538b0ae5b9ea5ca6)
· [Questions](ideas.tsv) · [Rules](protocol.md) · [Scores](results.tsv)

**Six failed, seven lack support, none advanced.** The 162 initial
P–A–B triples use 419 distinct recorded rows, so some histories are
shared. On questions with all codas eligible, one singleton date
dropped out, leaving 161 triples across ten dates. The five
automatic letters come from the wearer. The earlier and later
other-role series can come from different sources. These tests
cannot infer whether a listener heard a call or would respond.

- A longer run of equal letters reduced absolute error on the
  next opening asymmetry from .100639 to .099767. The coefficient
  was negative for the proposed regularity score. Predicting the
  training median scored .079356. The proposed direction failed.
- The disagreement of the human category with the automatic
  majority gave .751142 vs .757787 absolute log wait error.
  Rotation gave .749414, the median .703130 and only four dates
  varied in disagreement status. The minimum was five.
- Just five of 161 rows differed from the modal central-isolation
  flag. Seven of 161 ended at three clicks. Each test required
  at least eight. Among mixed labels at most 28 cases remained
  after exclusions, below the 30 required. No test was relaxed.

## Replay

Use Python 3.10+ with NumPy. Set D to an external folder with
S58B/codasp.csv, S58B/codamd.csv and S19A/retag.csv. All three
hashes are checked. Use the original files from [Beguš et al.,
DSWP, S58B](../../../SOURCES.md#s58b-spectral-labels) and
[Assayag et al., DSWP, S19A](../../../SOURCES.md#s19a-retagged-deployment).
Separate dataset terms were not established. No inputs redistributed.

From this directory run

```sh
python3 -IB screen.py "$D" > "$D/islands.tsv" 2> "$D/islands.log"
diff -u results.tsv "$D/islands.tsv"
```

The log reports per-date errors in baseline, added, rotated and
constant order, followed by the standardized slope. The comparison
uses the number of rows differing from the modal cue, counting
ties with their original precision. Both main fits are checked by
least squares in raw units with a free intercept and a diagonal
penalty. All scores, including failures, are retained.
