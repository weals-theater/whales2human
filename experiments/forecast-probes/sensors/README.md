# Does opening timing forecast the tag's magnetic direction?

[Plan before scoring](https://github.com/weals-theater/whales2human/commit/6cec23f811e462dedaed58cea9c295508f566439)
· [Methods](protocol.md) · [Twelve questions](ideas.tsv) · [Results](results.tsv)

**Retire all twelve forecasts.** Nine cues raised mean absolute error
against timing and movement history. The remaining three all lost
to a training median. In particular, the predicted change in the
plane of rotation lowered error from .250905 to .250882. Substituting
other opening cues that day scored .250834 and the median .237055.
On 2 March 2015 (S19A lines 216 and 217) the observed value was
.463475 against .130020 with the cue and .379493 without it.
For coupling between depth and magnetic direction and the distance
between early and late directions, the fitted mean slopes also ran
opposite to the planned direction.

Of 216 openings on the twelve tags, prior coverage and release limits
excluded 15 and spacing excluded 64. All 137 retained cases on nine
dates had valid magnetic samples, with 106 distinct earlier wearer
openings. Use log start separation and both log three-gap spans,
the prior pressure and angle levels, changes and total variation,
last magnetic direction, past angular travel and past target.
Train on other dates. There are 3,096 ordered cue substitutions per
test. Magnetic observations can include arbitrary rotation of the
tag. Local role annotations cannot establish hearing.

## Replay

Under an external D use the [Assayag et al. S19A table](../../../SOURCES.md#s19a-retagged-deployment)
at S19A/retag.csv and the [Jacobs et al. S06 v2 files](../../../SOURCES.md#s06-depth-and-posture)
in S06 for 106a, 114a, 119a, 061b, 078a, 085a, 090a, 091a, 097a,
100a, 103a and 115b. Both scripts verify the inputs against pinned
hashes. For a standalone copy pass the [sensor list](../../translator/sensors.sha256)
as the second argument. Tested with Python 3.14, NumPy 2.5.5
and SciPy 1.18.1. No sensor data or annotations distributed.

```sh
cd experiments/forecast-probes/sensors
python3 -IB screen.py "$D" > "$D/sensors.tsv" 2> "$D/sensors.log"
cmp results.tsv "$D/sensors.tsv"
python3 -IB verify.py "$D"
```

The log includes selection, 108 date scores and each worst miss.
Date rows give count, baseline and added losses, median and
substitution losses, and standardized cue coefficient. A second fit
uses QR with an explicit intercept and a penalty in original units,
checking slopes and individual forecasts including substitutions.
The last command recomputes 3,288 measurements on the same windows
using chord lengths, scalar products and pairwise sums. Maximum
difference was below 2 × 10⁻¹⁴.
