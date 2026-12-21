# Exploratory diagnostics after the first independent counts

The [initial plan](continuation-tail-plan.md) remains unchanged.
The independent check found 31/62 terminal positives, a small negative
pre-gate MH difference, 22 bracketed opportunities, 32/51 strict matches
and 9/17 in unmarked windows. It then found 0/8 off the clean anchor list
in those unmarked windows but 8/8 under timing plus count alone.
Keep both failures and every original threshold. The latter two contrasts
were chosen after seeing the data. Repeat them with the same ±1…10 s
controls and show individual discrepancies. Estimate no miss rate.

Additional post hoc checks specified before the corresponding runs:

* Separate the change of within-day rates from the change of MH weights.
  Use both orders. Report the effect of removing the dominant date.
* Test the #131 examples against W02's suspected tag release time minus
  30 seconds, copied from dive.py. As a stress test remove windows reaching
  that buffer. This metadata concerns possible detachment only. It cannot
  establish EOF, bad acoustics or a broken recorder.
* Retain the original all-arm denominators but constrain the parent unknowns
  to no additional starts, and let only the excluded unknowns vary in the
  enlarged cohort. This isolates how much uncertainty the terminal gate
  adds. Also reverse the constraint. These are hypothetical scenarios.
* Make the clock check less dependent on the matching rule. Keep only
  the two outer anchor rows per pair of REC to form one linear clock,
  remove those endpoints, and report the same metrics on all testable
  parent windows. This removes direct reuse of the two fitted observations,
  but selecting the pair and estimating the initial offset still use the day.
