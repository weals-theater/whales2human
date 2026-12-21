# Two clocks at click four

[Plan](https://github.com/weals-theater/whales2human/commit/0a60fe4186c559dd75ee6099f740aa239633e627)
· [Definitions](protocol.md) · [Questions](ideas.tsv) · [Results](results.tsv)

**Eight failed, four remained open and one qualified for challenge.**
The outcomes are different pairwise contests between timing rules.
All are conditional on reaching click six. Several contests share
a clock or predict one of the two marks identically. This limits
interpretation of apparent gains across related tasks.

For winner-reset the displaced first gap lowered Brier from .219595
to .182045 on 1,378 Dominica series and from .225275 to .211125 on
9,368 Pacific series. This is the only selected contrast. It shares
its first forecast between rules. [T-928](https://github.com/DenisSergeevitch/whales2human/pull/928)
tests the decision boundary directly and retires the general advantage.
The four open items are repeat, ramp, equal and low. None cleared
the full control and effect-size requirements. For example, repeating
the last two gaps in order versus repeating only the last gap gave
.240542 with the cue on Dominica versus .209302 using prevalence.

From 8,719 [Dominica](../../../SOURCES.md#s01-dominica-dialogues)
and 24,237 [Pacific](../../../SOURCES.md#s02-pacific-codas) rows,
1,396 and 9,650 met the six-click and date requirements. The reader
excludes short rows first. Each contest then excludes nonpositive
or identical forecasts before dropping dates with a single case.
All strict comparisons use fractions, verified with integer ticks.
Augmented least squares in raw units checks each prediction. Training
is by row. Every evaluation date has equal weight. There is no claim of
an observed listener, independent replication or online segmentation.

From this directory set C to [Sharma et al. DominicaCodas.csv](https://github.com/Project-CETI/sw-combinatoriality/blob/7228c8eed2cc27ddd23b74c51aeccec9d762389e/data/DominicaCodas.csv),
P to [Hersh et al. Pacific v2](https://osf.io/download/9hwmj/?version=2)
and D to an external writable directory. Both hashes are checked.
Use Python 3.14 and NumPy 2.5.5. The log contains exclusions, ties,
wins and largest misses. Add --dates for daily scores.

```sh
python3 -IB screen.py "$C" "$P" > "$D/latitude.tsv" 2> "$D/latitude.log"
cmp results.tsv "$D/latitude.tsv"
```
