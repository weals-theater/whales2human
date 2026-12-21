# Does timing drift within a coda recur in the wearer's return?

[Plan](https://github.com/weals-theater/whales2human/commit/3ab08fd6a9de78584d13dfb9b923c949a0951c0f)
· [Protocol](protocol.md) · [12 questions](ideas.tsv) · [Scores](results.tsv)

**All twelve predictions failed.** For every measure of timing
relative to a regular grid, adding the intervening call's value
increased mean loss against history. Each measure cleared its
minimum counts. A positive slope alone often looked encouraging,
but none justified selecting a forecast.

For each coda, fix a uniform grid between the first and last clicks.
Measure how early or late each interior mark falls as a fraction
of the full duration. At the end of the intervening call A,
forecast that statistic of the next wearer call B. History includes
the same statistic from an earlier wearer call P, count and timing
summaries of P and A, and their onset separation. The two wearer
credits must agree. Each alternative replaces A's statistic with
that of one other eligible A on the same date. Retain the original
history, model and target. Average losses over all such alternatives.

The [previous selection](https://github.com/weals-theater/whales2human/tree/a288631207579b0146d192f006d0b8441464e226/experiments/forecast-probes/passages)
gave 81 eligible triples using 214 distinct rows. Twelve of 14 dates
provided two or more cases. Neither 12 April nor 12 May 2016 had
an eligible triple. The largest date, 2 March 2015, had 15 cases.
Hold each date out once, giving each date equal weight.

- **inside-focus** asks what fraction of all absolute deviations falls
  at the most displaced mark. The added cue helped on seven dates,
  but mean absolute error rose from .0771741 to .0772676. Alternative
  cues gave .0803225 and the training median .0908827. On 2 March
  2015, lines 143–145, error rose from .032330 to .090981.
- **inside-both** asks whether marks occur on both sides of the grid.
  Just eight returns qualified as positives. Only five dates had
  variation in the cue and only 48 cases could change it by substitution.
  Brier loss rose from .0730386 to .0740038 against .0744498
  for substitutions and .0591862 for training prevalence. At lines
  2828–2830 on 7 April 2015 there was no such crossing in B. Loss
  rose from .144448 to .176928. The mean slope was negative.
- **inside-cross** measures the fraction of adjacent interior pairs
  with strictly opposite signs. It too barely met the cue counts.
  Loss rose from .0713559 to .0764352. The training median gave
  .0263889. A series with a single interior mark has no adjacent
  pairs and gets zero under the plan.

These measures share data and describe related aspects of timing.
Some calls recur and all dates were previously inspected. We
assume reliable boundaries, a qualifying return and the reported
wearer credits. Local role A lacks an independent identity and
the record cannot establish what was heard. These outcomes only
retire the twelve specified prediction rules.

## Reproduction

Obtain [Assayag et al. S19A](../../../SOURCES.md#s19a-retagged-deployment)
from the Dominica Sperm Whale Project. Save the pinned file as
S19A/retag.csv beneath an external folder D. The reader checks
the SHA-256. Separate dataset terms unclear. No rows distributed.
Use Python 3.14 and NumPy 2.5.5 in this directory.

```sh
python3 -IB screen.py "$D" > "$D/turns.tsv" 2> "$D/turns.log"
cmp results.tsv "$D/turns.tsv"
python3 -IB verify.py "$D"
```

The log gives date, count, history, added, substitution and constant
losses and the standardized slope. Each miss line shows the largest
extra loss against history, date, CSV rows counting the header,
outcome and losses. Integer residuals agree with the fractional
calculation on every call, comparing the floating-point square
roots for RMS. An augmented
QR fit checks every prediction including substitutions. The separate
replay shares the screened sample, reconstructs history in raw ticks
and checks all reported losses, counts, omissions, slopes and decisions
by direct scalar substitution.
