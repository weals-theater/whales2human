# Do opening gaps predict how tilt and pressure vary together?

[Plan before scoring](https://github.com/weals-theater/whales2human/commit/3ab08fd6a9de78584d13dfb9b923c949a0951c0f)
· [Methods](protocol.md) · [Twelve questions](ideas.tsv) · [Results](results.tsv)

**Shortlist tilt-side for a transfer test. Retire eleven forecasts.**
The cue is similarity between A and P in how their third gap changes
relative to the first. At A's fourth mark predict how often two
quantities rise or fall together across adjacent seconds in the next
six seconds. They are the absolute one-second pressure step and the
absolute mean sine of pitch. Count strict agreement out of five
transitions. A is the other local role and P the earlier wearer call.

Adding the cue lowered equal-date mean absolute error from .185298
to .183247 (1.11%). A median gave .203608 and substitution of every
other same-tag cue .186818. The mean standardized slope was +.042343.
Six of nine dates improved against history. The smallest gain after
omitting one scored date was just .000038. On 26 March 2015, S19A
lines 1835 and 1837, the forecast with the cue was .210075 against
.502435 from history and .4 observed. Ten other cues worsened error.
The remaining one, tilt-fit, lowered it from .142670 to .141091 with
the opposite slope to the prediction (−.020084).

Of 216 openings on twelve tags, coverage and release limits excluded
15 and spacing excluded 64. The 137 cases on nine dates have 106
distinct earlier wearer calls and 3,096 possible ordered substitutions
per question. Each scored date uses just one tag. History includes
log start separation, log spans through mark four, pre-mark depth and
angle levels, changes and total variation, the past target and both
past mean magnitudes. All tests share data. Selection among twelve
questions and the small margin call for a check on separate tags and
dates. Movement of the tag itself can affect these quantities. Local
role annotations cannot establish hearing.

## Replay

Under an external D use the [Assayag et al. S19A table](../../../SOURCES.md#s19a-retagged-deployment)
at S19A/retag.csv and the [Jacobs et al. S06 v2 files](../../../SOURCES.md#s06-depth-and-posture)
in S06 for 106a, 114a, 119a, 061b, 078a, 085a, 090a, 091a, 097a,
100a, 103a and 115b. Both scripts check the pinned input hashes.
For a standalone copy pass the [sensor list](../../translator/sensors.sha256)
as the second argument. Tested with Python 3.14, NumPy 2.5.5
and SciPy 1.18.1. No sensor data or annotations distributed.

```sh
cd experiments/call-probes/dynamics
python3 -IB screen.py "$D" > "$D/dynamics.tsv" 2> "$D/dynamics.log"
cmp results.tsv "$D/dynamics.tsv"
python3 -IB verify.py "$D"
```

The log includes selection, 108 date scores and each worst miss.
Date rows give count, history and added losses, median and substitution
losses, and standardized cue coefficient. A second fit uses QR with
an explicit intercept and a penalty in original units, checking slopes
and individual forecasts including substitutions. The last command
recomputes 3,288 measurements on the same windows, with maximum
absolute difference below 2 × 10⁻¹⁵, and checks pitch sign reversal.
