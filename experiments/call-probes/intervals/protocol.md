# Does a coda leave the range of its opening?

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

Use [S01](../../../SOURCES.md#s01-dominica-dialogues) DominicaCodas
and [S02](../../../SOURCES.md#s02-pacific-codas) Pacific v2, as in
[the previous clock comparisons](https://github.com/weals-theater/whales2human/tree/a288631207579b0146d192f006d0b8441464e226/experiments/forecast-probes/latitude).
We know related timing results including T-915 and T-928. No scores
seen for these range and stopping comparisons. At click four condition
only on a fifth marked click and usable gaps through min(count,8).
Use valid dates, accepting both Dominica separators, and positive
finite intervals. Take all available subsequent gaps g through that
limit. Short calls have less opportunity to escape. Never condition
predictors on count or later time. Catalogue limits and truncation
can explain a signal. This tests within-call timing. No listener is identified.

A,B,C are the first three intervals in seconds, S their sum. L,M,H
are sorted A,B,C. Lowercase letters are natural logarithms. Compare
values in exact source decimals. In [the tests](ideas.tsv) positive
slopes are expected. First six targets are indicators with clipped
Brier loss. Others use absolute error. Score only dates with two
or more cases. Use log A,B,C,S and L,M,H divided by S as baseline,
then add the single test cue. Train on each archive, test on the
other. Ridge 10, train population SD scaling (replace SD below
1e−12 by one), free intercept. Compare with training median or
prevalence and with the added test cue moved forward floor(n/2)
places within date in original row order, wrapping. Average cases
by date, then dates equally.

Require 30 cases, five dates, eight per class for indicators and
eight nonmodal cue values in each panel. Retire for nonpositive
slope or failure to improve history in any supported transfer.
Select for challenge only when both qualify, both gain ≥1% over
each control and gains against history persist after deleting any
one test day. Otherwise open. Check fits in original units and
verify boundary events separately. No multiple testing correction.
