# Does a coda escape its opening range?

[Plan before scoring](https://github.com/weals-theater/whales2human/commit/2aecef71c55ded4e5d9725d2acae5d9941510f69)
· [Methods](protocol.md) · [Thirteen questions](ideas.tsv) · [Losses](results.tsv)

**Only one rule met the screen.** At mark four predict whether a
later gap through click eight will exceed all three known gaps.
Identifying the last gap as the strictly largest lowered Brier
loss from .197714 to .188624 when testing on Dominica and .322985
to .282404 when testing on Pacific. The smallest gains against
history on dropping one scored day were .008038 and .039565.

Rotation and prevalence both lost, but all three gaps were already
in history. The result can reflect a threshold the linear fit cannot
represent, or the number of chances to set a new record. See the
[transfer test](https://github.com/DenisSergeevitch/whales2human/pull/942)
for rank controls, one next interval and fixed call length.

Nine tests missed history or the expected sign. Three improved
history both ways but missed other requirements. Exact repeats
lost to rotation on Pacific. For outside share and steps to a
boundary, a constant beat the cue on both archives. Mark precision,
archive selection and short calls can dominate these comparisons.

Of 8,719 Dominica and 24,237 Pacific rows, respectively 936 and
7,574 were too short. Five and eight lacked usable dates or gaps.
Applying the two-case date minimum removed five Pacific rows,
leaving 7,778 calls on 94 dates and 16,650 on 229. No later gap
enters the features. All 13 outcomes were checked by a separate
integer-clock calculation, fits by augmented least squares in raw
units. The data and selection are shared across the checks.

## Replay

Set C to [Sharma et al. DominicaCodas.csv](https://github.com/Project-CETI/sw-combinatoriality/blob/7228c8eed2cc27ddd23b74c51aeccec9d762389e/data/DominicaCodas.csv)
and P to [Hersh et al. Pacific v2](https://osf.io/download/9hwmj/?version=2).
Use an external directory D. The program checks both SHA-256
digests. Tested with Python 3.14 and NumPy 2.5.5.

```sh
python3 -IB screen.py "$C" "$P" > "$D/intervals.tsv"
cmp results.tsv "$D/intervals.tsv"
```
