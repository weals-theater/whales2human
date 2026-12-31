# Which part of the peak carries the difference?

T-5220 · [#5220](https://github.com/DenisSergeevitch/whales2human/pull/5220) · 31 December 2026

Performed by: @weals-theater (with OpenAI Codex)

**On all 16 remaining dates, a two-millisecond spectrum gave 56.61%
mean ordering accuracy. On 13 with every comparison available, it gave
55.72% at the fitted delays, 55.85% farther out and 57.16% looking
backwards.** There is no consistent evidence here that the difference
is specific to the selected delayed arrivals.

## Where the weight falls

The [initial test](README.md) used a 1,973-sample Hann taper centred
789 samples after the peak, nearly 4 ms. Its weight at the selected
peak is 0.095. A second peak 790 samples later is permitted by the
detector and receives almost full weight. After observing both panels,
we [fixed a shorter test and the remaining selections](https://github.com/weals-theater/whales2human/blob/872fa85cbdb7701185781fddc860c2575f614015/experiments/echo-spectra/isolation-plan.md)
before scoring the short window or extracting those 16 overlaps.

Use a 395-sample taper centred on the peak, about one millisecond
each side. Also try removing any peak within 10 ms of another
detected maximum or near the selection edge. Every template is fit
anew on early pairs in its own excerpt. All 40 selected UTC groups
had enough early and late A-only and B-only peaks. The 16 lower-ranked
groups exhaust the remaining eligible date groups at one excerpt each.
They are **selected from the same surveys**, with the same detectors,
same ranking criterion and potentially the same animals.

| Groups | Peaks | Isolated | Long | Short | Long isolated | Short isolated |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| First twelve | 9,278 | 6,863 | 61.92% | 59.41% | 60.58% | 61.21% |
| Older twelve | 8,207 | 5,934 | 57.44% | 54.49% | 58.51% | 54.40% |
| Remaining nine from first | 6,019 | 4,856 | 56.73% | 53.51% | 57.03% | 52.26% |
| Remaining seven from older | 3,391 | 2,715 | 59.82% | 60.59% | 60.17% | 61.32% |
| Remaining sixteen together | 9,410 | 7,571 | 58.08% | **56.61%** | 58.40% | 56.22% |

[All encounter denominators](peak.txt) · [Exact pair votes and isolation masks](repeat_peak.txt).
On the remaining 16, 2,054 peaks lit only A, 1,869 only B, 797 both
and 4,690 neither. There were 17,033 training and 14,248 test pairs.
On these dates the short-window 95% encounter bootstrap range was
50.90 to 62.23%, single omissions 55.43 to 58.30%, level alone 46.56%
and the same window 30 ms earlier 53.05%. Below the 65% requirement.
**Inconclusive.** With isolated peaks the earlier spectrum gave 55.56%
against 56.22%. Isolation removes detected neighbours only. A shorter
window changes spectral resolution as well as timing.

## How far away is a shifted comparison?

The original +35 ms probe is not independent of the fitted probe. At
one anchor, a shifted central probe can meet the other line's actual
central probe. Including the energy sums, this was possible for 0 of
9,278, 941 of 8,207 and 2,253 of 9,410 peaks. Some side probes overlap
for every peak. The long spectrum can even share samples with a side
probe in 55 cases, all in the remaining first-panel encounter 14.
The short spectrum shared no filtered samples with any actual probe
for that same anchor. See the touch rows in [the recount](repeat_peak.txt).

We wrote a [further diagnostic](separation.md) after observing those
results. Shift both fitted delays later by 60 ms plus the maximum
separation rounded up in milliseconds, or reverse both delays to
look earlier. These windows share no level samples with the fitted
ones for the same peak. Compare only on **dates supported by all four**
versions. Labels, pairs and templates change across columns.

| Common dates | Fitted | +35 ms | Farther out | Earlier, reversed |
| --- | ---: | ---: | ---: | ---: |
| First 12 | 59.41% | 47.94% | 49.99% | 50.57% |
| Older 12 | 54.49% | 48.23% | 48.74% | 55.13% |
| Remaining 13 | 55.72% | 54.89% | 55.85% | 57.16% |

For the remaining groups, the +35 ms version lost IDs 55 and 66, the
farther version 66 and 33, and the earlier version 66. On pairwise
common dates the fitted score exceeded the respective controls by
+0.24, −0.26 and −0.39 percentage points. Each range of differences
omitting one date includes zero. The first twelve alone favoured the
fitted delays across these checks. [Full details](separation.txt) ·
[independent recount](repeat_separation.txt).

Shared background estimates, filter history and overlaps between
different peaks remain. Reversed probes can detect a parent of an
echo. Farther probes can meet another path or another train. The
controls need not be empty. No new decision rule and no inference
of equivalence. No peak has a separately verified source or listener.

## Replay

Follow [the original instructions](README.md#reproduce) first, using
the same Python environment, repository root and two original caches.
Then use two more empty directories outside the checkout. The first two
commands after directory creation request public byte ranges. The rest
are offline. Run with LF line endings and assertions enabled.

```sh
p=experiments/echo-spectra
LOW_A=$(mktemp -d)
LOW_B=$(mktemp -d)
python3 -I -B "$p/remaining.py" first --fetch "$LOW_A"
python3 -I -B "$p/remaining.py" older --fetch "$LOW_B"
python3 -I -B "$p/remaining_check.py" "$LOW_A" "$LOW_B"
for test in peak repeat_peak separation repeat_separation
do
  python3 -I -B "$p/$test.py" "$FIRST" "$OLDER" "$LOW_A" "$LOW_B" | diff - "$p/$test.txt"
done
```

The four diffs should be empty. [The manifest](remaining.csv) covers
another 765 seconds of overlap plus context. Checked 147,527 more frame
headers and 303,823,647 original bytes. Both panels together with the
supplement cover 1,935 seconds of overlaps, 372,673 headers and
776,729,544 original bytes. [SRHGOM](../../SOURCES.md#srhgom-gulf-rockhopper-recordings),
BOEM, Cornell and WHOI via [NOAA NCEI 2023](https://doi.org/10.25921/5zsb-7z22),
accessed 31 December 2026. Same data credit, terms and derived inputs
as [the original study](README.md). No audio redistributed.
