# Does timing forecast the spectrum of movement on the wearer tag?

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

These twelve questions concern one tag per date. The local role A
may be another whale. At A's fourth click predict how acceleration
on the wearer tag varies in the next six seconds. P is the earlier
wearer call. We know these dates and earlier geometry results on
the same records, including [T-916](https://github.com/DenisSergeevitch/whales2human/pull/916).
We have not scored these frequency outcomes. Keep T-916 original
S06 and S19A windows, tagging, overlap checks, four-click thresholds,
movement history and date splits. The [questions](ideas.tsv) use
log time intervals u,v,w and U,V,W for the first three gaps of A and
P respectively. Write a=u−U, b=v−V, c=w−W. Positive slopes expected.

Use 61 three-axis acceleration samples, starting immediately after
the cutoff at 10 Hz, and 61 samples ending at the last tick at or
before cutoff for history. On the 60 successive vector differences
use the untapered Fourier transform. Sum squared moduli over three
axes at positive bins k=1..30, frequency f=k/6 Hz. Double the power
below Nyquist. Normalize by the sum to obtain fractions p. Treat
halves as separate 30-step sequences at k/3 Hz, k=1..15, when
specified. Zero for undefined ratios. Check fractions and targets
by direct trigonometric sums and an orthogonal change of axes.
Transforming differences emphasizes fast changes. Neither a peak
nor a period in this short tag signal identifies a stroke or a call.

History uses T-916 pressure and angular levels, endpoint differences
and variations, logs of opening spans and start separation, log1p
of path length and maximum acceleration step and the previous
value of the target. Compare history plus cue against history, the
training median and replacing the held cue by every other same-tag
cue (mean absolute error averaged across alternatives). Use training
standardization, ridge 10, free intercept, unclipped predictions and
date-balanced absolute error leaving out each whole date. Recheck
each fit in raw units. Require at least two windows per held date,
30 cases total and five dates. If supported, retire on nonpositive
mean slope or failing to beat any rival. Select only with ≥1% gains
over every rival that remain positive when any one scored date is
removed. Otherwise open. No adjustment for testing multiple features.
Unobserved shared activity, tag movement or timing error may explain
a gain. No inference of an independent recipient or hearing.
