# Can the opening predict a unique best placement?

[Plans](https://github.com/weals-theater/whales2human/commit/b8d3ac8856213bd986041f3f89f693153815367a)
· [Protocol](protocol.md) · [Questions](ideas.tsv) · [Scores](results.tsv)

**Two forecasts met the screening rule.** At the fourth click use
the first three gaps divided by their total. Compare all six orders
of these three shares with the next three shares scaled separately.
Cost is total absolute error. We require seven marked clicks.
This is a within-call question conditional on that selection.

- A middle share closer to one third predicted that all minimum-cost
  orders would keep it in the middle. Brier loss fell from .183104
  to .170715 in Dominica and .203744 to .180558 in Pacific. Dominica
  line 6033 had no such outcome. History lost .144203 and adding
  the cue lost 1.
- Greater minimum pair separation predicted a unique minimum. Loss
  fell from .241376 to .210811 in Dominica and .245324 to .222139
  in Pacific. Dominica line 5080 had a unique minimum but the cue
  raised loss from 0 to .502514. Permuting the three future values
  leaves the number of minimizing assignments unchanged. Thus this
  success need not reflect a predictable order of clicks.
- Direct versus reversed order and moving the last gap to the first
  position each improved history but lost to a constant in Dominica.
  Nine other contrasts missed history or had the wrong sign.
  [T-952](https://github.com/DenisSergeevitch/whales2human/pull/952)
  checks all four against typical endings from training dates.

From 8,719 and 24,237 rows respectively, 7,747 and 17,736 were too
short. Two and four had invalid dates or gaps. Excluding nine and
twelve dates with one remaining case left 961 calls on 63 dates
and 6,485 on 206. All tasks have the required support. The script
checks fractional losses using integer mass intersections and every fit
using augmented least squares in original units on the same examples.
No claim of new encounters, listener behavior or multiplicity control.

## Replay

Use [Sharma et al. DominicaCodas.csv](https://github.com/Project-CETI/sw-combinatoriality/blob/7228c8eed2cc27ddd23b74c51aeccec9d762389e/data/DominicaCodas.csv)
as C and [Hersh et al. Pacific v2](https://osf.io/download/9hwmj/?version=2)
as P. Both hashes are checked. Use Python 3.14 and NumPy 2.5.5.
D is a writable directory outside Git. The log gives exclusions,
event counts and the largest deterioration per test and archive.

```sh
python3 -IB screen.py "$C" "$P" > "$D/continuation.tsv" 2> "$D/continuation.log"
cmp results.tsv "$D/continuation.tsv"
```
