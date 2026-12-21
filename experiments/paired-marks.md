# Matching depends on which timing errors the recorders share

At 48 clicks per series the same filter kept all **768 true pairs** in
three synthetic mixtures. It also kept **0, 24 or 768 false pairs**.
The difference was how often two devices used the same error for an
individual timestamp. Each device separately had the same error law in
all three cases.

In the specified 12-shared, 12-different model the calculated length
for at least a 99% chance of a completely correct set rose from **44**
clicks with independent mark errors to **91** when each error was copied
with probability one half. With all mark errors copied, length cannot
help this rule. These are model calculations. The sampled lengths were
6, 12, 24, 48 and 96.

## Reproduce

Use Python 3.10+ from the repository root. Only the standard library is required.

```sh
python3 -I -B experiments/check_paired_marks.py
```

The [script](check_paired_marks.py) prints 21 conditions from a larger
local test. Each uses seeds 14001–14064 and 24 queries per set. A perfect
set has exactly the true pair list, allowing for order. Only the two
shuffled arrays of observations enter prediction. Event labels and the
noise ledger are separate. Scores for different lengths and dependence
conditions are paired on each seed.

## Timestamp-only rule

Start from one proposal by the [unchanged rhythm matcher](two_tag_order.py).
The [filter](compatible_gate.py) can remove pairs or abstain on the entire
set. It cannot change partners or the proposed clock offset.

* Require an offset and a range of at most 12,800 µs for the differences
  between proposed B and A starts. This checks that a unit clock rate
  is feasible. Require five pairs and at least 90% of adjacent start
  differences x on A and y on B to satisfy |y−x| ≤ 40000 + 0.001x in µs,
  both before and after filtering.
* Let R be the largest absolute difference in adjacent gaps within a
  pair. Keep candidates with R ≤ 400 µs. Two independent gap errors
  bounded by ±200 µs per device cannot exceed that limit when nominal
  gaps agree.
* Count w proposals with R > 400. Under a reference model with both
  gap and mark noise on **every** pair, compute P(W ≤ w) using the
  [previous length calculation](series-length.md). Keep the candidates
  only if this probability is strictly below 1%. The local diagnostic
  skips just this set-level veto.

For g gaps the reference probability of exceeding 400 is
q(g) = 1 − S₀(g,400)/S₀(g,999), where S₀(g,T) is the probability of R ≤ T
with independent errors. The lower tail sums coefficients through w in
the product of (1−q + q z) over the proposed lengths. The reference uses
the integer approximation to the original strict 1 ms tolerance. Any
proposal admitted by floating-point rounding at R = 1000 contributes to w.
The 1% cutoff tests a model for a collection of series. It gives no
false-pair guarantee.

## Comparison on the six-click grid

These [grid controls](noise-swaps.md) have start errors within ±3 ms.
Each gap has up to ±200 µs error per side. With both noises each click
also has up to ±200 µs error. In the pure negative controls clocks agree
and independent events follow schedules 7 s apart. In the shared controls
and mixtures the true offset is +7 s. Each entry gives **true / false
pairs**. The first two filters used an [overall mean](interval_energy.py)
or the [lower half of the series scores](quiet_half.py). The immediately
preceding rule [tested for extra noise](length_gate.py).

| Events and noise | Raw | Overall | Lower half | Previous | New | Local |
|---|---:|---:|---:|---:|---:|---:|
| Different, both | 0 / 1536 | 0 / 0 | 0 / 0 | 0 / 1536 | 0 / 0 | 0 / 636 |
| Shared, gaps only | 1536 / 0 | 1536 / 0 | 1536 / 0 | 0 / 0 | 1536 / 0 | 1536 / 0 |
| Shared, both | 1536 / 0 | 0 / 0 | 0 / 0 | 1536 / 0 | 0 / 0 | 630 / 0 |
| Different, gaps only | 0 / 1536 | 0 / 1536 | 0 / 1536 | 0 / 0 | 0 / 1536 | 0 / 1536 |
| 22 shared with gap noise, 2 different with both | 1408 / 128 | 1408 / 58 | 1408 / 58 | 0 / 0 | 1408 / 58 | 1408 / 58 |
| 12 shared with gap noise, 12 different with both | 768 / 768 | 372 / 189 | 684 / 293 | 300 / 506 | 468 / 242 | 768 / 322 |

The new filter removed all 64 false +7 s estimates in the first row.
The earlier mean filters matched both target results. Reversing the
noise assignment reversed the apparent success. In the 12/12 grid mixture
the set veto sacrificed 300 true pairs to remove 80 false pairs relative
to the local check. It made no fully correct set in this row.

## Paired experiment on mark dependence

The [generator](paired_marks.py) spaces 24 positions 20 s apart. The first
interval is 80 + 3i ms in position i starting at zero. Remaining intervals
are uniform from 80 to 160 ms. Twelve positions chosen at random are
shared and have gap noise alone. At each other position B receives a
separate event with the same rhythm 400 µs later. Its clock is 7 s ahead.
Both sides have independent integer uniform errors within ±3,000 µs for
starts and ±200 µs for each gap. Only the different positions have extra
mark noise.

For each such click draw the error on A uniformly within ±200 µs. With
probability ρ use the identical error on B, otherwise take an independent
draw. Each click uses a new decision. Underlying programs, roles, gap
errors, starts and row permutations stay fixed across ρ. Shorter rows
are exact prefixes of the 96-click rows. Here 50% denotes a probability,
so the realized fraction can vary.

| Clicks | False pairs at ρ = 0 / ½ / 1 | Perfect sets out of 64 at ρ = 0 / ½ / 1 |
|---:|---:|---:|
| 6 | 234 / 519 / 768 | 0 / 0 / 0 |
| 12 | 118 / 314 / 768 | 12 / 0 / 0 |
| 24 | 20 / 138 / 768 | 45 / 9 / 0 |
| 48 | 0 / 24 / 768 | 64 / 43 / 0 |
| 96 | 0 / 0 / 768 | 64 / 64 / 0 |

At six clicks the filter abstained on 26, 2 and 0 entire sets respectively,
retaining 456, 744 and 768 true pairs. At the four longer tested lengths
it kept all 768 true pairs in every condition. For example, at 48 clicks
on seed 14003 with ρ = ½, the pair A[19], B[16] was false. Its largest
gap difference was only 393 µs. This was the only false pair returned
alongside all 12 true pairs.

## Why the model threshold moves

With probability ρ the mark difference is zero. Otherwise its integer
weights are proportional to 401 − |x| on −400…400 µs. Gap differences
retain the triangular law. The [path calculation](length_gate.py)
propagates the difference of mark errors to the next gap, accounting for
the mark shared by adjacent gaps. For ρ = ½ the modified recurrence adds
401² to the central mark weight and doubles its normalizing constant.
For ρ = 1 the mark errors cancel and R ≤ 400 is certain.

Let Sρ(g,400) be the chance a different pair passes this local gap test.
Every true pair passes. The spacing of first intervals prevents a
cross-position match even at maximum error. The 12 true pairs guarantee
support for the original offset. Start differences after subtracting the
clock are within [−6000,6000] for shared events and [−6000,6800] for
different events. Thus the start requirements hold. A different pair
with R ≤ 400 also clears the original tolerance.

Before the set veto, the expected number of false pairs is 12 Sρ per
set and the probability of exactly the correct answer is (1−Sρ)¹².
There are at least 12 proposals without an exceedance and at most 24
proposals in total. Consequently the lower tail used by the veto is
bounded above by the probability of at least 12 non-exceedances in 24
reference trials. For every length from 12 through 200 the largest such
bound is 0.01191%, below 1%. The veto therefore leaves this formula
unchanged over that range. At six clicks the bound is insufficient.

| ρ | Last length below 99% | First length at or above 99% |
|---|---:|---:|
| 0 | 43 clicks, 98.8536% | 44 clicks, 99.0273% |
| ½ | 90 clicks, 98.9262% | 91 clicks, 99.0071% |
| 1 | All tested lengths, 0% | None |

These numbers depend on the fixed noise laws and event assignments.
Even perfect separation on the two pure controls cannot establish event
identity for other noise models. The filter also abstains when drift
requires a non-unit clock rate.

Owner @weals-theater. Codex fixed the rule, comparisons, seeds and model
question locally before scoring (plan 6d8fa086). Prior synthetic results
were known. This note and compact reproduction were prepared after scoring.
Checks included an independent transition matrix, all 1,344 public cases
against the full run, and Python 3.12 and 3.14. Unit tests run with
`python3 -I -B -m unittest discover -s experiments/synthetic_matching`.
No recordings, external datasets or animal behavior were used.
