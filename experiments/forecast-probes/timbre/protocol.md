# Does the pattern of spectral movement anticipate how the other role allocates time?

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

Reuse [T-910](https://github.com/DenisSergeevitch/whales2human/pull/910)
and the [spectra screen](https://github.com/weals-theater/whales2human/tree/aa0997dc77bf27d6026db6554f929beee4d34ee8/experiments/response-screen/spectral).
We know 199 all-tag triples, earlier spectrum scores on one tag per day
and the proposed T-910 follow-up. No scores inspected for these questions.
Do transitions in a wearer's spectrum A anticipate timing changes
from P to B of local role 2? The competing explanation is rhythm already
present in P and A, or frequency-dependent reception. Neither the
continuity of role 2 nor perception of A is verified.

Apply the exact T-910 all-tag immediate-successor join of S19A, S58B
(wearer, five clicks, unique timing, competing credit veto, role 2 P
ending 50 ms to 60 s before A starts). At A end condition on the next
row being an eligible role 2 call B starting 50 ms to 10 s later.
Require five usable S182C spectra as in the earlier screen. This is
conditional and retrospective. Complete annotations need not be known
by that time. No B time or B feature enters the forecasts.

For A normalize each spectrum over the same 34 bins in [2,10) kHz.
Each of four adjacent transitions has spectral displacement W, the sum
of absolute differences of cumulative mass times bin spacing, and
signed centroid shift C in kHz. R is W minus absolute C, clipped at
zero for roundoff. E is absolute change of spectral entropy in nats.
Normalize each vector W, R, E by its sum before the named contrasts,
denoting the results by w,r,e. Zero sums give uniform shares.

For P and B place each gap's share of total duration uniformly over
its own equal-width slot on a unit index axis, in chronological order.
Collect masses in four equal bins p,b. The four gap shares of A are a.
In [ideas.tsv](ideas.tsv) H is entropy in nats. Centre uses indices
1 through 4. A median location interpolates linearly within a bin,
using the first cumulative value reaching one half. Nearest, smallest
and largest use the first tie. Use strict comparisons. Positive slopes
predicted throughout.

Keep T-910 history plus p, a, the five earlier spectral controls,
sum W, sum R and sum E. Hold out complete dates. After requiring two
cases per date, fit ridge 10 with training population scaling (unit SD
below 1e-12), free intercept. Compare absolute loss or clipped Brier
with and without the named cue, training median or event rate, and
the same fitted model with only the extra scalar shifted forward by
floor(n/2) rows via positive roll within held-out dates in tag, A start,
A line order. Weight dates equally. Verify via a second solver and
separate construction of quarter masses. Require 30 cases, five dates
with cue variation, eight nonmodal cues and eight per binary class.
Otherwise open. Retire if no gain over history or nonpositive mean
standardized slope. Select only for at least 1% gain, beating both other
rivals and improving on history on every scored-date omission. Otherwise
open. Exploratory screen with no adjustment for selecting among tests.
