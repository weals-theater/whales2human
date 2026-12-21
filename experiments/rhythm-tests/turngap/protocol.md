# Can the end of an intervening call predict how the wearer reallocates time?

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

Reuse the [81 P,A,B triples](https://github.com/weals-theater/whales2human/tree/07de7f9b797477e44d603941b62193eb040d81a1/experiments/call-probes/turns)
in [S19A](../../../SOURCES.md#s19a-retagged-deployment). We know earlier
internal timing and onset phase scores, but have not scored these
contrasts. At the other role A's annotated end, given an eligible
wearer return B, forecast how the wearer redistributed the duration
of B relative to its earlier annotated call P. The gap from P's end
to A's onset may reveal activity shared by both, even though it
contains no information from B. No inference of hearing, intent,
identity for A or ability to detect the last click online.

Partition each call into its n interclick gaps by index. Each gap
carries a mass equal to its duration divided by call duration,
spread uniformly on its index interval [(i−1)/n,i/n]. Compute mass
in four equal bins by exact rational intersection. Thus even a
two-gap call has four bin totals summing to 1. Let X be A minus P,
Y be B minus P in that representation. Positive means a larger
share of time at that stage. All questions predict Y contrasts from
X contrasts. Common P is a strong mathematical rival.

For each test add its specified scalar to history of all four P
masses, log gap number, duration, first and last gaps of P and A,
log gap from P end to A start and log onset separation. Include
the same transform as the cue on P minus the uniform vector, and
the same transform as the target on P minus uniform. Withhold
whole dates with two or more cases. Ridge 10, training population
scaling, free intercept and equal-date MAE. Also compare to training
median, no change (Y=0), and averaging losses for every other
same-date X cue. Require 30 triples, five dates varying in cue and
eight nonmodal cues. Otherwise open. Retire if no positive mean
standardized slope or no improvement over history. Select only
for gains ≥1% over all controls, positive versus history on all
single-date omissions and wins over history when keeping only the
earliest non-reusing triples per date (apply date minimum again).
Otherwise open. Report misses. Verify masses and fits separately.
No multiple testing adjustment. A result can reflect binning alone.
