# Can spectra predict the next series from another role?

[Design before scoring](https://github.com/weals-theater/whales2human/commit/b5ffff127a4752c3e3705c36893d7f394f664942)
· [Questions](ideas.tsv) · [Protocol](protocol.md) · [Scores](results.tsv)

**Twelve failed, one remains open.** All 162 eligible wearer series
had five spectra. Their earlier and later other-role series bring the
total to 419 distinct rows. Dropping singleton dates left 161 triples
on ten dates. Requiring a fourth click in B left 154 on ten dates.

- When more of the spectrum was common across A's five clicks, would
  B reproduce P's closing interval more closely? Adding the shared
  fraction reduced MAE from .152640 to .152134 for the negative
  absolute log ratio. It beat history on eight dates and under every
  omission of one scored date. The gain was only 0.33%, below the
  planned 1%, and a training median scored .112162. Keep this open.
- Less variation below 4 kHz improved MAE from .387573 to .382786
  on how closely B matched A's opening. The fitted slope had the
  wrong sign. Shifting the cue scored .378737. The spectral level
  roughness test also improved slightly with the wrong sign.
  The other ten tests never improved mean loss over history.

These comparisons reuse data from the earlier code screen. Recorders,
orientation and propagation can affect spectral measurements. All
targets condition on observing a qualifying next call. P and B can
be different animals. None of this establishes reception or an
individual's response.

## Replay

Use Python 3.10+ with NumPy. Under an external folder D place
S182C/clickspec.csv from [Beguš and Sprouse](../../../SOURCES.md#s182c-click-spectra),
S58B/codasp.csv and S58B/codamd.csv from
[Beguš et al.](../../../SOURCES.md#s58b-spectral-labels), and
S19A/retag.csv from [Assayag et al.](../../../SOURCES.md#s19a-retagged-deployment).
Field recordings by the Dominica Sperm Whale Project. All four
hashes are checked. No separate dataset terms established. No
source rows redistributed. From this directory run

```sh
python3 -IB screen.py "$D" > "$D/spectral.tsv" 2> "$D/spectral.log"
diff -u results.tsv "$D/spectral.tsv"
```

After coverage, the log lists question, date, size, loss for history,
added cue, rotated cue and training constant, then standardized
slope. Both fitted forecasts are checked against augmented least
squares in raw units with an explicit free intercept.
