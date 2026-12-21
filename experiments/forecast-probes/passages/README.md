# Can A forecast the return phase on a grid defined only by P?

[Plan](https://github.com/weals-theater/whales2human/commit/2beea40283300f26c66f5a4e56bb58bf506a011c)
· [Protocol](protocol.md) · [12 questions](ideas.tsv) · [Scores](results.tsv)

**Ten failed and two remain open. Neither qualified for selection.**
These tests concern the timing of an annotated wearer return B
after another local role A, given the earlier wearer call P. The
last mark of P anchors all clocks. None of B's annotations enter
the forecast, and A has no role in defining any target.

Of 14 dates, 12 provided eligible triples, 81 triples using 214
distinct S19A rows. Omitting the IPI requirement did not add cases
to the earlier pulse-screen sample. The largest date, 2 March 2015,
provided 15. Some calls recur. Dates are held out in full, and no
independent encounter or verified perception is claimed.

- **return-alternate.** When the first two gaps of A and P divided
  their own total similarly, would B start closer to the alternating
  pair of P than its equally spaced version? Adding the cue lowered
  absolute loss .0624766 to .0595026. Substituting each other A shape
  from that date, scaled to the observed A duration, gave .0630273.
  A training median did better at .0404426. On S19A lines 1685–1687
  the added cue increased loss from .010690 to .225139.
- **return-template.** Does resemblance of all internal phases
  predict a better fit to the whole repeated P pattern? Loss fell
  from .1960411 to .1877436. A substitution scored .1869000 and
  the training median .1379495. Loss rose from .258861 to .306066
  on lines 232–234.
- Both gains over history persist after dropping any one date score.
  The two target distances use P in both terms. A pattern with uneven
  gaps can yield different errors under chance timing even if the
  intervening voice has no predictive content. A stronger control
  would score the expected advantage for that particular pattern.
- **return-median-race** also lowered loss but its slope was negative.
  The remaining nine failed to improve on history.

The substitution changes the scalar in all 81 cases for each
question under at least one alternative. It cannot control unknown
source assignments or recover missed calls. These related tests
are exploratory with no multiple-comparison correction.

## Reproduction

Use [Assayag et al. S19A](../../../SOURCES.md#s19a-retagged-deployment)
from the Dominica Sperm Whale Project. Save as S19A/retag.csv beneath
an external folder D. The reader checks the SHA-256. Separate data
terms unclear, no rows distributed. Python 3.14 and NumPy 2.5.5.

```sh
python3 -IB screen.py "$D" > "$D/passages.tsv" 2> "$D/passages.log"
cmp results.tsv "$D/passages.tsv"
python3 -IB verify.py "$D"
```

The log prints date counts, history, added, donor and constant losses,
the standardized slope and the largest extra loss over history for
each question. The second fit uses an explicit intercept in raw units.
The check uses integer ticks for all 972 targets and a second calculation
of each original and substitute cue, sharing the screened triples.
