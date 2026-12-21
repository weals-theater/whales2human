# When the noise model follows the label

A timestamp filter removed **1,520 of 1,535** false pairs from the previous
rule in a control with two kinds of noise. It kept **all 1,536** true pairs
when only intervals were noisy. An earlier rule did better on those two
controls. The advantage of the new rule appeared in sets containing both
kinds of series, where it also made substantial errors.

Even if we require that **only different events get extra click noise**,
some shared and different events can exchange roles without changing any
observed timestamps. The example below keeps the true clock offset,
number of shared series and delay between different events fixed.

## Reproduce

From the repository root, using Python 3.10+ and the standard library, run

```sh
python3 -I -B experiments/check_noise_swaps.py
```

[The script](check_noise_swaps.py) prints nine rows for 64 fresh seeds
12001–12064 each. There are 24 queries per set, six clicks per series
and 24 rhythms. Seeds are paired across conditions. Counts within a
set share a clock decision. The 1,536 queries per row are not independent
trials. The script reproduces a subset of a local 69-condition test.
It passes only the two timestamp arrays to prediction. Correct answers
and the extra information for the feasibility calculation stay separate.

The boundary tests run with
`python3 -I -B -m unittest discover -s experiments/synthetic_matching`.

## Timestamp-only comparison

The unchanged [rhythm matcher](two_tag_order.py) supplies one proposal
via [this adapter](clock_twins.py). Filters may drop pairs or abstain
on the whole set. They cannot change the partners or the proposed offset.

The [new rule](quiet_half.py) uses the [earlier start checks](interval_energy.py).
It takes the feasible clock rate k nearest 1 within 0.999–1.001. For every
difference between proposed starts x on A and y on B we require
|y − kx| ≤ 6400(1+k) µs. Both before and after filtering we require five
pairs and at least 90% of successive start differences in A order to obey
|y − x| ≤ 40000 + 0.001x in µs.

For intervals x and y **within** a proposed pair, average (y − kx)²/(1+k²)
over that pair. Average the smallest ceil(n/2) of these n scores, weighting
each series equally. Abstain above 13,400 µs², the variance of one uniform
integer error on −200…200 µs. This is a heuristic based on the unselected
gap-only model. The cutoff has no associated confidence level. If the set passes,
keep any original pair with |y − kx| ≤ 200(1+k) µs on every interval.

The [immediately previous rule](leave_one_out.py) looked for extra noise
using each pair and neighboring interval differences from the other series.
The [earlier rule](interval_energy.py) used a 26,800 µs² cutoff on the
mean over all proposed intervals and the same per-interval check as the new rule.

### Pure controls and mixtures

Starts have independent errors up to ±3 ms. Each gap has an error up to
±200 µs per side. In the two-noise condition every click also has an
independent error up to ±200 µs. The shared grid uses a common realized
rhythm and a true clock offset of +7 s. In the negative control, synchronized
recorders see different events from the same rhythm dictionary on schedules
7 s apart. Its gap variations are clipped to keep intervals within 70–180 ms.
The blend cases interleave rows from the two controls with a true +7 s clock.
Each cell gives **true / false pairs**.

| Condition | Raw | Earlier | Previous | New |
|---|---:|---:|---:|---:|
| Different, both noises | 0 / 1535 | 0 / 0 | 0 / 1535 | 0 / 15 |
| Shared, gap noise only | 1536 / 0 | 1536 / 0 | 0 / 0 | 1536 / 0 |
| Shared, both noises | 1536 / 0 | 0 / 0 | 1536 / 0 | 0 / 0 |
| Different, gap noise only | 0 / 1536 | 0 / 1536 | 0 / 0 | 0 / 1536 |
| 22 shared gap-only, 2 different with both noises | 1408 / 128 | 1408 / 60 | 0 / 0 | 1386 / 59 |
| 12 shared gap-only, 12 different with both noises | 768 / 767 | 396 / 209 | 465 / 569 | 696 / 302 |

All 15 false matches in the first row and the sole surviving false +7 s
occurred on seed **12058**. The lower-half mean was 13,038.87 µs² and
the full mean was 38,334.40 µs². The new rule abstained on 1,521 queries.
Reversing the association of noise with event identity reversed the
apparent success. In the 12/12 blend the new rule returned 300 more true
pairs and 93 more false pairs than the earlier full mean. The new false
share was 302/998 (30.26%). Omitting the set veto returned 768 / 338.

## How many assignments fit the same timestamps?

[Three additional mixtures](noise_swaps.py) each have 12 shared positions
chosen uniformly out of 24. Each other position is a separate realization
on B of the same nominal series, delayed by d. Both sides have independent
uniform integer errors as above, without clipping. Only the separate
positions have extra mark errors. The clock offset is genuinely +7 s.

For this separate calculation, give the observer the true clock, delay,
correspondence of positions and count of shared events. Allow unknown
nominal starts and positive gaps. Alternative histories may use different
nominal programs. We do **not** require them to lie on the generator's known
four-second grid. Feasible histories can differ in probability.

For each position try a lag L of zero (shared) and d (separate). For each
click take z = B − A − 7000000 − L in µs. The cumulative difference of
start and gap errors begins within ±6000 and changes by at most 400 each
step. Intersect its reachable integer interval with [z−a,z+a] on each
click, using a = 0 for shared events or 400 for separate events. Expand by
400 on each side before processing the next click. All intermediate integers
are reachable. A backward pass splits each difference into two bounded
errors and checks that both observed rows reconstruct the same program.

With f positions forced shared locally and u allowing either label, the
number of feasible assignments is C(u,12−f). The count constraint can
force additional labels. Intersecting all assignments yields pairs safe
to return for every history. Taking their union is necessary to keep every
true pair in every history. In the latter case the excess over 12 is the
minimum number of false pairs per set under that strict guarantee.

| d | Sets admitting an exchange | Forced shared out of 768 | False pairs required for universal full recall | Previous true / false | New true / false |
|---|---:|---:|---:|---:|---:|
| 1 ms | 64/64 | 3 | 317 | 496 / 615 | 672 / 289 |
| 3 ms | 64/64 | 74 | 286 | 496 / 607 | 660 / 285 |
| 6.001 ms | 58/64 | 364 | 161 | 220 / 256 | 264 / 113 |

The bound applies only to universal full recall. A filter that misses
true pairs can make fewer errors. These counts apply only to the specified
synthetic model.

### One exchange

Run `python3 -I -B experiments/check_noise_swaps.py --example` for both
timestamp rows and the reconstructed errors at seed 12001, d = 3 ms.
Position 0 was shared and position 3 separate in chronological order
starting from zero. The reverse assignment has admissible start errors
(+670, −669) µs at position 0 and (−2507, +2507) µs at position 3.
All six marks on each recorder at both positions still agree exactly.
The other 22 positions can stay unchanged. There are 6,188 possible
assignments for this set.

Owner @weals-theater. Codex fixed the rule, test matrix, seeds and
feasibility calculation locally before scoring (plan 27aa0262). Previous
synthetic results were known. This note and compact reproduction were
prepared after scoring. Checks covered Python 3.12 and 3.14, all 576
published inputs against the full run, and an independent reconstruction
using pairwise difference constraints and dynamic programming. No recordings
or external datasets were used. No animal behavior was tested.
