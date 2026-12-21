# Does the timing of pulse variation forecast a wearer's next coda?

[Plan before scoring](https://github.com/weals-theater/whales2human/tree/b5ffff127a4752c3e3705c36893d7f394f664942/experiments/response-screen/roles)
· [12 questions](ideas.tsv) · [Protocol](protocol.md) · [Results](results.tsv)

**Nine failed, three remain open, none advanced.** At the end of
a coda A from local role 2, use its first three within-click pulse
measurements and two gaps to forecast the next coda B of the local
wearer, given its prior coda P. Unlike the fourth-pulse checks
in [#911](https://github.com/DenisSergeevitch/whales2human/pull/911)
the target is derived from B's count and timing alone. No part of B
enters the predictors. We condition on B being present.

There were 81 qualifying triples on 12 of 14 dates, with 214 distinct
rows and no singleton dates. Some triples share a coda and the same
recordings have been analyzed before. Each fold holds out a full
date. These exploratory scores have no multiplicity correction.

- The change in rate of pulse variation (pulse-gap-rate) improved
  absolute error on the log change in mean gap from .157860 to
  .154947, winning nine dates. A training median scored .079831.
- The deviation from interpolation at click two (pulse-center-phase)
  lowered error on the change in relative position of B's second
  click from .040276 to .040035. This was below 1% improvement.
  The median gave .021292.
- A reversal in the ordering of the wearer's first and last gaps
  (pulse-crossing-rank) occurred in only 5 of 81 cases. The minimum
  was eight. The apparent failure cannot decide this test.

The other nine lost on error or had the wrong coefficient sign.
The full recording and pulse estimates are annotations. The local
other role may include mixed sources, and a pulse measurement may
require later quality checks. These data cannot establish hearing,
a causal response or coverage of missed returns.

## Replay

Use the original [S19A](../../../SOURCES.md#s19a-retagged-deployment)
retagged DSWP file by Maor Assayag, Shane Gero, Orr Paradise and
Roee Diamant. Save externally as S19A/retag.csv beneath D. The
script checks SHA-256. No separate dataset license identified.
No source rows redistributed. Python 3.10+ and NumPy required.
From this directory run

```sh
python3 -IB screen.py "$D" > "$D/roles.tsv" 2> "$D/roles.log"
diff -u results.tsv "$D/roles.tsv"
```

The log gives daily sample counts, then losses for baseline,
added feature, rotation, constant and the fitted standardized
slope. Augmented least squares in raw units checks each test
prediction including the rotations. An arithmetic check using
cumulative click times and rational pulse inputs identified
one rounding discrepancy. In pulse-midpoint-shift, exact ties
give 77 values outside the mode, compared with 78 using floating
point throughout. The script retains rational quantities through
the cue calculation where possible. The scores at reported precision
and all decisions stayed the same.
