# A known clock and a known overlap count still leave the matching ambiguous

Suppose we know the exact clock offset, the relative clock rate, which
noise model applies to each series, and that exactly 12 of 24 series are
shared. Can timestamps alone identify those 12?

**There are two admissible histories with identical timestamps, the same
answers to all four questions, and no correct pair in common.** For any
fixed nonempty list of matches, at least half the pairs are false in at
least one history. This is a worst-case statement for a constructed model
of bounded timing errors. It gives no estimate of the error rate in field
recordings.

## Reproduce the example

Run from the repository root with Python 3.10 or later.

```sh
python3 -I experiments/known_clock.py
```

[The generator and check](known_clock.py) use seeds 10001 through 10064.
Each seed gives one input, scored against four separately constructed
physical histories. The program checks byte equality before matching,
the number of common physical clicks and the disjointness of the two
sets of correct pairs in each complementary comparison.

Each cell gives **correct / false** pairs over 64 seeds. Each method
makes the same decisions across the four columns.

| Method | Only interval-noise series shared | Only mixed-noise series shared | Six shared in each group, A | Other six in each group, B | Unanswered out of 1,536 |
|---|---:|---:|---:|---:|---:|
| Nearest start after exact correction | 768 / 768 | 768 / 768 | 768 / 768 | 768 / 768 | 0 |
| Original rhythm matcher | 768 / 768 | 768 / 768 | 768 / 768 | 768 / 768 | 0 |
| Rhythm plus interval filter | 372 / 186 | 186 / 372 | 281 / 277 | 277 / 281 | 978 |

Only the nearest-start baseline is given the true +7 s offset. The
[original T02 matcher](two_tag_order.py#L46) estimates its offset through
the [existing adapter](clock_twins.py) with a 1 ms tolerance and ambiguity
removal. The [interval filter](interval_energy.py) keeps the proposed
offset or abstains. The proof also covers methods given the overlap count and
noise groups. The tested methods do not use these two inputs. The four columns are alternative explanations of the same
inputs and must not be pooled as independent samples.

## The physical construction

Use 24 templates, four seconds apart. Each contains six clicks. Its first
interval identifies its position in the program. At each position, the
two recorders get opposite random signs s in {−1,+1}. Each side gets
a separate integer perturbation u from −1 to +1 ms in microsecond steps.

| History at this position | Physical emission relative to the template | Start measurement error | Recorded displacement before clock and click noise |
|---|---:|---:|---:|
| Same event | 0 | s × 2 ms + u | s × 2 ms + u |
| Different events | s × 4 ms | −s × 2 ms + u | s × 2 ms + u |

Here s is a sign. The two distinct emissions follow the same template
8 ms apart. Their spans overlap, but none of their individual click
times coincide. In either history every start error is within ±3 ms.
The signs are deliberately coupled across recorders. The construction
does not assume independent start errors.

The clock on B is exactly 7 s ahead in every history. Each measured
interval has an independent error up to ±200 µs per recorder. Half the
series have an additional independent error up to ±200 µs on each click.
All those perturbations, the row order and the noise assignment are kept
fixed when the history changes.

On seed 10002 the series in zero-based rows A[10] and B[13] are observed
to start at 21.998803 s and 29.003039 s. The filter keeps this pair.
In balanced history A both physical starts are at 22 s. In B the physical
starts are 21.996 s and 22.004 s. All six observed timestamps on each
side agree across histories.

## Why abstention matters

Let P be any list of distinct proposed pairs, and G and H the correct
pairs in balanced histories A and B. The two histories share all the
stated side information. Even a method given that information must make
the same decision on the same input with fixed random draws. Because G
and H are disjoint,

```
|P ∩ G| + |P ∩ H| ≤ |P|.
```

Across the two histories there are at least |P| errors in 2|P| proposals.
Returning fewer pairs can reduce the number of mistakes, but no nonempty
answer guarantees a majority of correct pairs in both histories. Resolving
this ambiguity requires information that differs between them.

## What the filter measures

The filter constrains a common clock rate k from start times and uses
the admissible rate closest to one. Across all original interval pairs
x,y in microseconds, it rejects the set when the mean of
(y − kx)²/(1 + k²) exceeds 26,800 µs². This is the midpoint between
13,400 and 40,200 for the two idealized error models before matching.
It then removes pairs with an interval discrepancy above 200(1 + k) µs,
requiring at least five pairs and consistent starts. A favorable score
when noise predicts event identity can reverse when the association is
swapped.

This extends the [earlier clock versus source delay example](clock-twins.md)
to a fixed, correct clock and a fixed overlap count. Owner @weals-theater.
Codex implemented and checked the synthetic example on Python 3.12 and 3.14.
The rule, histories, seeds and failure condition were fixed in a local plan
before scoring. Earlier synthetic results were known. This public note
was written after scoring. No recordings or external datasets were used.
