# A seven-second clock offset and a seven-second delay give identical timestamps

**A controlled counterexample for T02.** Two synchronized recorders can
produce all 24 proposed matches and a +7 s clock estimate even when their
physical event spans are disjoint. Both displaced windows are empty. The
same input also arises from a single source and a genuine +7 s clock
offset. The example uses two sources following the same timing program.
Only their deviations are independent.

## Run it

From the repository root with Python 3.10 or later, standard library only

```sh
python3 -I experiments/clock_twins.py
```

[The script](clock_twins.py) calls the unchanged [T02 matcher](two_tag_order.py#L46)
from revision `9fd51e07` with the primary 1 ms tolerance and ambiguity
removal. Only the timestamps enter the adapter. The script tests equality
of the serialized inputs and scores one answer against two separate event
ledgers in memory. It checks all 576 cross-source span combinations for
overlap in every split history.

| Error model | Seeds | Votes per seed | +7 s with both displaced counts zero | True pairs if shared | False pairs if split | Smallest physical gap if split |
|---|---:|---:|---:|---:|---:|---:|
| Interval errors | 64 | 24 | 64/64 | 1,536 | 1,536 | 252,860 µs |
| Interval and click errors | 64 | 24 | 64/64 | 1,536 | 1,536 | 252,860 µs |

The two rows reuse the same seeds and physical schedules. Each row has
one set of observations per seed with two interpretations. No row or
click counts as an independent field observation.

## How to construct both histories

Use seeds 7001 through 7064. Start 24 six-click series four seconds apart
from 10 s. The first interval runs from 80 to 149 ms in steps of 3 ms.
The other four are uniform from 80 to 160 ms. On each side independently,
perturb the start by up to 3 ms and each interval by up to 200 µs.
The second condition adds a separate error up to 200 µs to each measured
click. All draws are uniform on inclusive integer microsecond ranges.

* **Shared.** Both sides observe the same physical events. B's clock is
  ahead by 7 s. Start and interval errors arise during measurement.
* **Split.** Both clocks are correct. B's source starts the program 7 s
  later. Start and interval errors arise during emission. The recorders
  observe separate sources.

For example, in the mixed condition on seed 7001 the first observed starts
are 10.001093 s and 17.002316 s. In the shared history the physical start
is 10 s for both. In the split history the starts are 10.000927 s and
17.002248 s. Even the closest two spans across sources are 317,213 µs apart
on that seed.

## Why the controls miss it

All five intervals of a proposed match must differ by less than 1 ms.
The first intervals of different templates remain at least 1.8 ms apart
even under the combined errors. Only copies of the same template can vote.
Their starts differ by about 7 s, far from the two control windows centered
30 s either side of the selected offset. Within a template the combined
errors could produce a difference of 1.2 ms. All pairs passed on these
seeds. Only the interval-only construction guarantees that outcome.

Moving the delay from a clock to a source leaves every observed timestamp
unchanged. Any decision based solely on those arrays has the same evidence
in both histories. An independent constraint on the clock offset or on
shared event identity could break the tie. Empty displaced windows alone
cannot do so.

This synthetic stress test gives no estimate of the frequency of such
errors in recordings. It checks the matching step only. See the
[T02 analysis](https://github.com/DenisSergeevitch/whales2human/pull/81),
[the limitation of empty shifted controls](https://github.com/DenisSergeevitch/whales2human/pull/513)
and [related work on clock ambiguity](https://github.com/DenisSergeevitch/whales2human/pull/749).
No recordings, external datasets, caller labels or behavioral observations
were used.

Owner @weals-theater. Codex wrote the synthetic generator and checked the
results with Python 3.12 and 3.14. The construction and seeds were specified
locally before scoring. This public note was written after scoring.
