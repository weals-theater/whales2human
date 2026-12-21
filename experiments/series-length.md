# How many clicks support a pair without borrowing evidence?

In a synthetic mixture of 12 shared and 12 different series, applying a
noise decision to the entire set introduced **264 false pairs** across
64 six-click sets. With the same series extended to 12 clicks, a
length-dependent check blocked that transfer every time. It retained
628 of 768 true pairs and returned no false pairs. At 48 clicks the
counts were 765 true and zero false. At 96 clicks the original rhythm
matcher had already lost five true pairs.

This works under a specific assignment of noise to event identity.
**Reversing that assignment defeats the filter.** There is no general
12-click threshold for identifying shared events.

## Reproduce the comparison

Run from the repository root with Python 3.10+ and the standard library.

```sh
python3 -I -B experiments/check_series_length.py
```

The [compact check](check_series_length.py) reports 11 conditions from a
larger local test. Each uses seeds 13001–13064 and 24 queries per set.
Only the two shuffled arrays of integer timestamps enter prediction.
Event identities and true clock offsets are separate. Scores are paired
across methods and lengths. A set shares one offset decision, so the
1,536 queries in a row cannot be treated as independent trials.

## Direct evidence and transfer

The [original matcher](two_tag_order.py) proposes the offset and partners.
A post-filter may keep or remove them. The [new filter](length_gate.py)
uses the same clock-rate and start consistency checks as the
[previous one](noise-swaps.md). The estimated rate k was 1 in all prefix
tests. At that rate a gap difference above 400 µs in absolute value is
impossible under gap errors bounded by ±200 µs per recorder and identical
nominal gaps. This gives one **direct indication of additional noise** per
series with such a difference. For a fitted rate k the condition is
|gap B − k × gap A| > 200(1+k) µs.

Require five directly supported pairs. If the set has fewer, abstain.
As in an earlier rule, sets with all residuals within 2 µs can pass as
rounding-only cases. The start checks and five-pair minimum always apply.

To decide whether to extend a positive decision to the other proposals,
ask how often a set with extra mark noise **on every series** would
produce as few directly supported pairs as observed, or fewer. Extend
only if this lower tail is at least 1%, k is exactly 1 and all absolute
gap differences are at most 999 µs. Otherwise keep only the directly
supported pairs. The diagnostic without transfer omits this extension.

## What the rule gains and loses

The first four rows use the six-click [grid controls](noise-swaps.md).
Each recorder has start errors up to ±3 ms and gap errors up to ±200 µs.
The second noise is an additional error up to ±200 µs on every individual
click. The clocks agree in the negative controls, where different sources
follow schedules 7 s apart. The shared sets have a true +7 s clock offset.
Each cell counts **true / false pairs**. The earlier comparator
[leaves one series out](leave_one_out.py) when assessing noise from other
series. The immediately preceding rule uses the [lower half of the
series scores](quiet_half.py).

| Condition | Raw | Earlier | Previous | New | Without transfer |
|---|---:|---:|---:|---:|---:|
| Different, gap noise only | 0 / 1536 | 0 / 0 | 0 / 1536 | 0 / 0 | 0 / 0 |
| Shared, both noises | 1534 / 0 | 1534 / 0 | 29 / 0 | 1517 / 0 | 876 / 0 |
| Shared, gap noise only | 1536 / 0 | 0 / 0 | 1536 / 0 | 0 / 0 | 0 / 0 |
| Different, both noises | 0 / 1536 | 0 / 1536 | 0 / 0 | 0 / 1536 | 0 / 900 |
| Grid mixture, 12 shared with both noises | 766 / 768 | 562 / 423 | 305 / 732 | 505 / 312 | 421 / 0 |

The new rule removed all 64 false +7 s estimates in the first control.
In the second it preserved all 29 true pairs from the previous rule and
gained 1,488. Two pairs were already absent in the raw answer. On seed
13058 only 7 of 24 shared series provided direct support. The model
lower tail was 0.598%, so 17 more true pairs were lost. The earlier
comparator performed better in these two pure controls.

In the grid mixture, transfer added 84 true and 312 false pairs.
For example, on seed 13003, A[1] and B[23] differed by −141, 5, −27,
346 and −38 µs across the five gaps. They came from different events.
Eight other pairs among 23 proposals supplied direct evidence. With
a lower tail of 2.85% the filter extended support to this pair as well.

## Paired prefixes

[The generator](series_length.py) makes 24 series spaced 20 s apart.
The first gap is 80 + 3i ms in position i, starting at zero. Later gaps
range from 80 to 160 ms. Both recorders have independent integer uniform
start and gap errors as above, without clipping. Twelve random positions
are shared and have extra independent mark errors. At the other positions
a different event on B repeats the same rhythm 1 ms later, with gap
noise only. B's clock is genuinely 7 s ahead. Each shorter row is an
exact prefix of the 96-click row. These are separate controls from the grid
mixture. All 12 different pairs were proposed on every prefix.

| Clicks | Raw true | Direct true before set checks | Sets extending support | New true / false | Without transfer true / false |
|---:|---:|---:|---:|---:|---:|
| 4 | 768 | 310 | 37/64 | 444 / 444 | 218 / 0 |
| 6 | 768 | 425 | 22/64 | 474 / 264 | 400 / 0 |
| 12 | 768 | 628 | 0/64 | 628 / 0 | 628 / 0 |
| 24 | 767 | 749 | 0/64 | 749 / 0 | 749 / 0 |
| 48 | 766 | 765 | 0/64 | 765 / 0 | 765 / 0 |
| 96 | 763 | 763 | 0/64 | 763 / 0 | 763 / 0 |

Longer series give more chances to exceed 400 µs and more chances to
break the original strict 1 ms tolerance. On seed 13007 the 96-click
true pair A[16], B[16] reached 1,114 µs. No post-filter can recover a
pair missing from the proposal. The difference between 48 and 96 clicks
does not establish an optimal recording length.

## Accounting for dependence between adjacent gaps

Write X for the difference of two independent mark errors and E for the
difference of two independent gap errors. Each has integer weights
t(x) = 401 − |x| on −400…400. The residual at gap j is
E(j) + X(j+1) − X(j). Two neighboring residuals use the same mark.
Multiplying single-gap probabilities would ignore this dependence.

For a series with g gaps, let S(g,T) be the probability that every
absolute residual is at most T under both kinds of noise. Begin at
v(x) = t(x) and apply this update g times.

```text
v_next(y) = t(y) × sum_x v(x) × sum_e t(e) × 1{|e+y−x| ≤ T}
S(g,T)    = sum_y v(y) / 401^(4g+2)
q(g)      = 1 − S(g,400) / S(g,999)
```

The model conditions on the integer approximation to the raw tolerance.
The original floating-point comparison at exactly 1,000 µs lies between
the 999 and 1,000 µs inclusive checks. No shared prefix in this run had
a maximum of exactly 1,000 µs. The probability of both passing the strict
integer check and providing direct evidence is S(g,999) − S(g,400).
It rises from 56.68% at six clicks to 99.74% at 48, then falls to 99.55%
at 96. These are model probabilities before set-level checks.

For observed gap counts g_i, the lower tail sums coefficients through
the observed count in the product of (1−q(g_i) + q(g_i) z). This assumes
independent series with correct initial partners. The clock fit, other
selection effects and any mismatch of the noise law limit interpretation.
The 1% cutoff gives no false-pair guarantee.

**Why transfer stopped in these mixtures.** This explanation was derived
after the run. With all 12 gap-only positions proposed and k = 1, at
least 12 proposals lack direct evidence. With at most 24 proposals of
equal length, the lower tail is bounded above by the probability of at
least 12 such failures in 24 model trials. The script prints this bound
as `max_tail`. At six clicks it is 32.21%. At 12 clicks it is 0.01191%,
below the 1% cutoff, and smaller still at the longer tested lengths.
This bound concerns the transfer step only. The rounding exception is
separate and did not occur in these mixtures.

Owner @weals-theater. Codex froze the seeds, model, rule and comparisons
locally before scoring (plan 9917d3f8), with earlier synthetic results
known. This note and the compact reproduction were prepared after scoring.
Checks included exhaustive enumeration for a small integer noise law,
an independent transition calculation, agreement of the 704 public cases
with the local run, and reproduction on Python 3.12 and 3.14. Run the
unit tests with `python3 -I -B -m unittest discover -s experiments/synthetic_matching`.
No external data, recordings or animal behavior were used.
