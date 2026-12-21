# Do opening gaps forecast the spectrum of acceleration changes?

[Plan](https://github.com/weals-theater/whales2human/commit/72c6b1e4289088a3ed55e4b7896667e87ff63cd8)
· [Protocol](protocol.md) · [Twelve questions](ideas.tsv) · [Losses](results.tsv)

**Retire all twelve forecasts.** Seven cues raised error against
history. The remaining five reduced error but lost to the median
of the training responses. No direction was reversed after scoring.

- The clearest gain against history concerned the change in mean
  frequency from the first three seconds to the next three
  (vibration-slide). Error fell from .340719 to .325646 Hz. The
  slope had the wrong sign (−.108856 Hz per training SD) and the
  median gave .323617 Hz. On S19A lines 2180 and 2183, the target
  was +.217120 Hz. Adding the cue moved the estimate from −.010936
  to −.147889 Hz.
- A more uniform log timing difference between the two roles
  predicted a stronger single spectral peak (vibration-sharp) with
  the proposed sign on average. Six of nine dates improved over
  history and error fell from .090129 to .089401. The median gave
  .084313. On lines 128 and 129 the observed maximum fraction was
  .403248. The estimate fell from .148919 to .117176.

At the fourth mark of the other local role, forecast the spectrum
of the next 60 differences of the three-axis wearer accelerometer.
Normalize squared amplitudes across nonzero frequencies, pooling
axes. Differences favor fast changes and a short rectangular window
can smear energy across bins. Effects of the device, orientation,
unsampled frequencies and shared activity remain possible. This
comparison cannot assign a listener or establish a stroke rhythm.

We used the [T-916 selection](https://github.com/DenisSergeevitch/whales2human/pull/916).
On twelve tags, 216 potential openings lost 15 cases to coverage
and 64 to spacing. There were 137 cases after 106 distinct earlier
wearer calls on nine dates, with 3,096 directed within-date cue
substitutions per test. Hold out a full date per fit. Weight dates
equally. Reused observations, unadjusted comparisons.

## Replay

Under an external D use the [Assayag et al. S19A table](../../../SOURCES.md#s19a-retagged-deployment)
at S19A/retag.csv and the [Jacobs et al. S06 v2 files](../../../SOURCES.md#s06-depth-and-posture)
in S06 for 106a, 114a, 119a, 061b, 078a, 085a, 090a, 091a, 097a,
100a, 103a and 115b. Both scripts check the pinned input hashes.
For a standalone copy pass the [sensor list](../../translator/sensors.sha256)
as the second argument. Tested with Python 3.14, NumPy 2.5.5
and SciPy 1.18.1. No sensor data or annotations distributed.

```sh
cd experiments/rhythm-tests/movement
python3 -IB screen.py "$D" > "$D/movement.tsv" 2> "$D/movement.log"
cmp results.tsv "$D/movement.tsv"
python3 -IB verify.py "$D"
```

The log lists selection, 108 date scores and worst misses. Date rows
give count, history and added losses, median and substitution losses
and standardized cue coefficient. A second fit uses QR with a free
intercept and a penalty in raw units, checking slopes and individual
forecasts including substitutions. The last command checks all cues
and compares 3,288 targets across the same 274 windows using direct
sums of sines and cosines. Maximum difference below 6 × 10⁻¹⁵. It
also checks invariance to one signed permutation of the three axes.
