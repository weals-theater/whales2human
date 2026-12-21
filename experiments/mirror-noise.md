# Why more clicks eventually cost true pairs

A timestamp rule removed **1,536 false pairs and 64 false +7 s offsets**
when different events had gap noise only. It kept **1,507 of 1,536 true
pairs** when shared events also had mark noise. Two earlier rules recovered
28 more true pairs. The new rule made fewer false matches in a six-click
mixture, at a cost in true matches.

In the controlled 12-shared, 12-different model below, **no series length
gives this rule a 99% chance of recovering the entire set**. More clicks
help reveal extra noise but also create more chances to fail the original
1 ms tolerance. This differs from the [reverse assignment](paired-marks.md)
where extra noise affected the different events.

## Reproduce

Run from the repository root with Python 3.10+ and the standard library.

```sh
python3 -I -B experiments/check_mirror_noise.py
```

The [compact script](check_mirror_noise.py) prints CSV for 20 conditions.
Each uses seeds 15001–15064, 24 queries per set. Predictions receive
only two anonymous timestamp arrays. Scoring and the length calculation
use separate information. Lengths and noise conditions reuse draws on
each seed. Individual pairs share a clock decision.

## Rule frozen before scoring

Keep the partners and offset from the [original matcher](two_tag_order.py)
or abstain. The [new filter](odds_gate.py) uses the [previous start
checks](compatible_gate.py). The range of proposed B minus A starts must
be at most 12,800 µs, consistent with unit clock rate. Require at least
five pairs and 90% agreement on adjacent start differences x on A and y
on B in A order, with |y−x| ≤ 40000 + 0.001x µs, before and after selection.

Let R be the maximum absolute gap difference within a pair. Retain
proposals with R ≤ 999 µs to remove ambiguity at the floating-point 1 ms
boundary. A pair with R > 400 µs has direct evidence of more than bounded
±200 µs gap noise per side at unit rate. Require at least five such pairs.
The rule has no exception for clean inputs and abstains when all gaps agree.

For each retained pair with g gaps compute q = 1 − S₀(g,400)/S₀(g,999)
using the [earlier path calculation](series-length.md). Here S₀(g,T)
is the probability of R ≤ T with independent mark and gap errors. Among
retained proposals compare two models for the evidence indicators.

* Under the first, every pair has both noises. Its indicator probability is q.
* Under the second, each pair independently has both noises with
  probability one half and gap noise alone otherwise. Its indicator
  probability is q/2.

With w positive indicators the likelihood ratio is 2ʷ times the product
of (1−q)/(1−q/2) over proposals without direct evidence. If the ratio
exceeds 1, extend the decision to every retained proposal. Otherwise
keep only direct evidence. The local diagnostic always skips extension.
The filter has no access to the actual mixture, delay or mark dependence.

## Six-click grid

Starts vary by ±3 ms. On each recorder gap errors and any additional
mark errors are bounded by ±200 µs. The [grid controls](noise-swaps.md)
use a genuine +7 s offset for shared events. In the pure negative
controls, devices with synchronized clocks observe different schedules
7 s apart. The mixture has 12 shared events with both noises and 12
different events with gap noise only. Entries are **true / false pairs**.
The comparators use [leave-one-out evidence](leave_one_out.py),
[series length](length_gate.py) and the immediately preceding
[gap compatibility rule](compatible_gate.py).

| Condition | Raw | Leave one out | Length | Previous | New | Local |
|---|---:|---:|---:|---:|---:|---:|
| Different, gap errors | 0 / 1536 | 0 / 0 | 0 / 0 | 0 / 1536 | 0 / 0 | 0 / 0 |
| Shared, both errors | 1535 / 0 | 1535 / 0 | 1535 / 0 | 0 / 0 | 1507 / 0 | 886 / 0 |
| Shared, gap errors | 1536 / 0 | 0 / 0 | 0 / 0 | 1536 / 0 | 0 / 0 | 0 / 0 |
| Different, both errors | 0 / 1536 | 0 / 1536 | 0 / 1536 | 0 / 0 | 0 / 1480 | 0 / 899 |
| 12 shared, 12 different | 768 / 768 | 554 / 382 | 495 / 264 | 258 / 504 | 429 / 12 | 428 / 0 |

In the second row seed 15051 lost one raw proposal at 1,019 µs. Seeds
15028 and 15036 each supplied 10 direct indications among 24. The ratio
was 0.889, so each lost 14 true pairs. Reversing the link between
event identity and noise reversed the apparent success.

In the mixture, all 12 false pairs came from one extension on seed 15047.
Eleven direct indications gave a ratio of 2.942. Extension gained just
one true pair. A[2] and B[5] had gap differences −137, −119, 123, −66
and 17 µs and came from different events.

## Paired test of mark dependence

[Paired histories](mirror_noise.py) use the programs and noise draws of
the [previous generator](paired_marks.py). We exchange the roles and
move the physical delay. At 12 shared positions both sides hear the
same event with gap and mark errors. At the other 12 positions B hears
a different event 400 µs later, with gap errors alone. Its clock is
7 s ahead. Starts have independent integer uniform errors within ±3 ms.
All gap errors are independent uniform integers within ±200 µs. On each
shared click, B copies A's mark error with probability ρ, otherwise
drawing independently from the same uniform law within ±200 µs.

Each shorter sequence is an exact prefix of the longer one. The table
gives true pairs out of 768 and entirely correct sets out of 64. There
were no false pairs or extensions in these 15 samples. With all mark
errors copied the filter abstained everywhere.

| Clicks | True pairs, ρ = 0 / ½ / 1 | Perfect sets, ρ = 0 / ½ / 1 |
|---:|---:|---:|
| 6 | 418 / 142 / 0 | 0 / 0 / 0 |
| 12 | 639 / 431 / 0 | 5 / 0 / 0 |
| 24 | 747 / 634 / 0 | 44 / 5 / 0 |
| 48 | 766 / 748 / 0 | 62 / 48 / 0 |
| 96 | 765 / 768 / 0 | 61 / 64 / 0 |

## Exact recovery under this model

For shared events the mark difference has mass ρ at zero plus weight
1−ρ on the difference of independent integer uniform errors. The gap
difference always follows the latter law. Propagating the mark difference
from one gap to the next accounts for dependence between adjacent
residuals. Write Sρ(g,T) for the probability that all g absolute gap
differences stay within T. A shared pair supplies usable direct evidence
with probability D = Sρ(g,999) − Sρ(g,400).

The 3 ms spacing of first gaps rules out mismatched positions. The 12
different pairs always pass the raw tolerance and provide offset support.
Their corrected start differences lie in [−5600,6400] µs, and shared
ones in [−6400,6400] µs, so the start checks hold. Perfect recovery
requires all 12 shared pairs to provide direct evidence. Any extension
would include all 12 different pairs. Thus the probability of a perfect
set is D¹² unless the rule would extend at w = 12 out of 24, in which
case it is zero. This condition also explains why six-click sets can
fail even when all true pairs have direct support.

We evaluated integer lengths from 4 through 200. Beyond 200 clicks,
success requires every true pair to pass at least the first 199 gaps.
This bounds the probability by Sρ(199,999)¹².

| Mark copying probability | Maximizing clicks | Peak chance of a perfect set | Upper bound beyond 200 |
|---|---:|---:|---:|
| 0 | 50 | 96.8985% | 89.2984% |
| ½ | 113 | 98.2456% | 97.2089% |
| 1 | Any | 0% | 0% by cancellation |

At ρ = 1 the tolerance bound alone is uninformative. All mark differences
cancel and D is identically zero. Partial copying can increase the
attainable peak by reducing extreme residuals at the cost of requiring
longer series. The model peaks are separate from the sampled lengths.
At ρ = ½ and 96 clicks the model gives 97.9952% for one perfect set,
consistent with seeing 64 perfect sets in a sample of 64. These results
apply only to this rule, tolerance and generator.

Owner @weals-theater. Codex fixed the rule, controls, seeds and model
search locally before scoring (plan 0c882140), with earlier synthetic
results known. This note and compact reproduction were prepared after
scoring. Independent checks used a dense transition matrix and separate
scoring of all saved inputs. All 1,280 public inputs, answers and predictions
were compared with the full run. Python 3.12 and 3.14 agreed.
Run tests with `python3 -I -B -m unittest discover -s experiments/synthetic_matching`.
No external data or recordings were used. No animal behavior was tested.
