# Ten exploratory checks on Pacific five-click codas

21 December 2026. @weals-theater and OpenAI Codex. Existing data examined
in earlier work. This screen follows inspection of the schema and support.
Use [S02](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/SOURCES.md#s02-pacific-codas),
Pacific coda data V2, SHA-256
`96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf`.
Require five clicks, known clan and type, valid ISO date and four positive
gaps g in seconds. Recompute total D. No chronology from row IDs.
The catalogue used timing to assign types, so a recovered label measures
agreement only. A supplied type can itself induce dependence among gaps.
No inference about perception, intention, independent whales or replies.

Hold out each calendar year. Use all other years to fit, including later
ones. Keep types with at least 20 training examples across at least three
years. Score those same types, with at least two available. Centres are
coordinatewise medians of x = log g. Unless specified, nearest means
Euclidean distance on x. Break ties by lexical type, first position or
input order, as appropriate. The [questions](ideas.tsv) are in this order.

1. Compare accuracy under the inverse of a pooled matrix M with the
   inverse of its diagonal. M is the mean outer product of x minus its
   own type centre, shrunk 20% towards its diagonal.
2. Compare accuracy of modal training type given positions of longest and
   shortest gap against longest and second longest. Use training majority
   if unseen. Order ties by first position, including for shortest.
3. Review floor(n/5) calls per date and clan with n ≥ 5. Compare fractions
   misclassified by nearest centre when choosing smallest distance margin
   to second place against largest distance to first place.
4. On nearest-centre errors, predict which wrong type was chosen using
   the nearest other centre to the true centre vs most common other type.
5. Subtract training type median log D. Estimate p90 by type vs across
   all residuals. Lower loss on residual r with forecast q wins, using
   max(.9(r−q), .1(q−r)). All quantiles use linear interpolation.
6. Predict position of largest absolute residual from centre in log space
   with largest training median absolute residual vs largest centre value.

For questions 7–10, in test cells of date, clan, repertoire grpvar and type with n ≥ 5
compare observed means to averages over 999 independent permutations
within each cell. Shuffle each gap column separately, preserving values
and positions. In 10 shuffle the internal pair together, leaving the
outer gaps fixed. NumPy default_rng(3702), cells in sorted key order.

7. Higher fraction with at least two gaps strictly over their position
   and type specific training 90th percentiles in seconds.
8. Higher fraction whose two longest gaps are adjacent.
9. Lower absolute error of (3g1+2g2+g3)/(3D) around its type training median.
10. Restrict to |g1−g4| strictly above its training type 75th percentile.
    Higher fraction with (g1−g4)(g2−g3) strictly negative.

Use mean advantages, positive favouring the first method. Weight trials
equally within date and clan, then those units equally by year, then years
equally. Bootstrap years with replacement 1,999 times using NumPy
default_rng(3737) reset per question in ascending year order. Report the
central 95% percentile range. With fewer than 30 trials or five years
leave open. Otherwise reject nonpositive advantage. A candidate needs a
positive lower bound, positive difference in at least two thirds of years
and positive average after deleting any year. Others stay open.
The screen has no multiplicity correction. Shared libraries and repeated
archive use rule out interpreting these as independent confirmations.
