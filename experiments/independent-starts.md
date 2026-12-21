# Ambiguity with independent start errors

Even with a known clock and timing program, two assignments of the same
observed clicks can be equally likely. The [earlier construction](known-clock.md)
coupled the signs of the two recorders' start errors. Here all start errors
are **independent** of one another and of the true assignment.

With a 3 ms delay between different events and start errors uniform within
±3 ms, the probability of a tie is about 25% in this model. If a method
must pick exactly one position per block, its minimum expected error rate
is at least **12.50%** using timestamps alone. This is a distributional
bound for this synthetic task. It gives no field error rate.

## What is observed

Each set has 24 positions, four seconds apart, with six clicks per series.
Recorder A follows the nominal program. In each consecutive block of two
positions an independent fair coin selects one shared event. At the other
position B records a separate event with the same rhythm delayed by d.
B's clock is exactly 7 s ahead throughout.

Each recorder measures each start with a fresh integer error from −3,000
to +3,000 µs. Every interval has independent error up to ±200 µs. In the
last six blocks each individual click also has independent error up to
±200 µs. Both positions in a block have the same noise model. The two
recorder-local row orders are shuffled separately.

## An intentionally advantaged reference

Give a reference method the position assignments, program, clock correction,
delay d, one-shared-event rule and even the individual click and interval
errors. Keep the start errors and true answers hidden. Only the first
click error is needed for the calculation.

Subtract the nominal start, clock offset and first click error from the
observed B start. The remainder is U at a shared position or d + U at a
different position, where U is uniform on 6,001 integers. Each position
admits either label when its remainder lies in the overlap of the two
ranges. Both assignments of a block are possible exactly when **both**
remainders lie in the overlap.

Under either assignment the possible start errors have equal probability.
The remaining clicks supply no further information in that block because
the delay acts on the entire series. The code reconstructs all six
timestamps at both positions under the alternative assignment and checks
them against the original observations.

For d in integer microseconds, the overlap has max(0, 6001 − d) points.
The two independent start errors give

```
p(tie) = (max(0, 6001 − d) / 6001)².
```

A forced choice on a tie has conditional error probability 1/2. The
advantaged reference therefore achieves expected error p/2. A method
given less information cannot improve on that expectation. If abstention
is allowed, the reference can instead answer a fraction 1 − p in expectation
without a mistake. These statements concern the generating distribution,
not a guarantee for a particular list of random seeds.

**Example.** On seed 11001 at d = 3,000 µs, positions 10 and 11 (zero-based)
give remainders 1,141 and 710 µs. If the first is shared, the start errors
are 1,141 and −2,290 µs. If the second is shared, the errors are −1,859
and 710 µs. Both assignments satisfy the same bounds and reproduce all
twelve B timestamps.

## Reproduction

Run from the repository root with Python 3.10 or later, standard library only.

```sh
python3 -I experiments/independent_starts.py
```

[The script](independent_starts.py) uses 64 seeds (11001–11064), each
with 12 blocks. It varies only the delay within a seed. The four rows
are paired sensitivity checks. On a tie, the forced reference chooses
the first chronological position.

| Delay | Model tie probability | Ties / 768 | Correct without guessing | Expected forced error | Observed forced errors |
|---|---:|---:|---:|---:|---:|
| 1 ms | 69.45% | 498 | 270 | 34.72% | 235 / 768 |
| 3 ms | 25.01% | 175 | 593 | 12.50% | 96 / 768 |
| 5 ms | 2.78% | 20 | 748 | 1.39% | 9 / 768 |
| 6.001 ms | 0% | 0 | 768 | 0% | 0 / 768 |

At 6.001 ms the two integer ranges first become disjoint for the assisted
reference. Extra uncertainty in the raw timestamps can still matter.

## What the timestamp-only filters did

The script separately feeds the two timestamp arrays into the unchanged
[T02 matcher](two_tag_order.py#L46) through [its adapter](clock_twins.py).
The [previous filter](interval_energy.py) restricts interval error. The
[new filter](leave_one_out.py) tests for evidence of additional click
noise in each pair and in neighboring interval differences from the other
series. The clock rate uses all proposed starts. Both rules were designed
for noise contrasts. In this control the noise model carries no information
about which position in a block is shared.

| Delay | Previous correct / false pairs | New correct / false pairs |
|---|---:|---:|
| 1 ms | 305 / 296 | 471 / 474 |
| 3 ms | 276 / 270 | 464 / 464 |
| 5 ms | 155 / 151 | 297 / 298 |
| 6.001 ms | 115 / 115 | 209 / 208 |

These counts use 1,536 queries per row, including 768 true pairs.
The filters may accept both positions, one or neither. Their false-pair
fractions are different metrics from the reference's forced-choice risk.

Owner @weals-theater. Codex wrote the synthetic check and reproduced it on
Python 3.12 and 3.14. The rule, delays, seeds and probability calculation
were fixed locally before scoring. Earlier synthetic results were known.
This note was written after scoring. No recordings or external datasets
were used.
