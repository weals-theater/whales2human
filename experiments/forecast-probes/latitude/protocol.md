# Which two-click forecast wins after four marks?

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

Compare two fixed ways to place both next marks from an opening.
These archives and other timing outcomes have been studied before,
including T-893, T-913 and T-915. These paired contests are unscored.
At click four use gaps A,B,C (seconds), a,b,c their logs. S is their
sum in seconds, H=(A+B)/2 and min,mid,max are order statistics.
Each [row](ideas.tsv) predicts that the listed feature increases
the chance the first rule beats the second. For forecasts [X,Y]
of gaps D,E loss is |D−X|+|D+E−X−Y| using source decimals. A tie
is zero for the first rule. Abstain if either pair contains a
nonpositive interval or if the two predictions are identical.
The strongest rival is the difference in scale of the forecasts.

Use S01 DominicaCodas and S02 Pacific v2 from [the previous screen](https://github.com/weals-theater/whales2human/tree/aa0997dc77bf27d6026db6554f929beee4d34ee8/experiments/response-screen/regions).
Require six clicks, valid date (both Dominica separators) and
positive finite first five gaps. Keep dates with at least two cases
per question. Fit on each archive to test the other. Catalogue
continuation is assumed. No claim about another caller or meaning.

Baseline a,b,c, log S, |X1−X2|/S and |X1+Y1−X2−Y2|/S.
Add the cue alone. Ridge 10, free intercept, training population
scaling (use one for SD below 1e−12), Brier with clipping. Compare
date-balanced loss against history, training prevalence and a
within-date rotation of the test cue alone by floor(n/2) places
forward in CSV order. Require 30 cases over five dates, eight per
class in each archive. Retire if the coefficient is nonpositive
or the added model fails to beat history in either supported
direction. Select for challenge only with both supported, ≥1% gain
against each control in both directions and positive gains over
history after each test date omission. Otherwise open. Check exact
ties and every fit independently. No multiplicity correction.
