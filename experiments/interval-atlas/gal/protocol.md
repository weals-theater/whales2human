# Timing and spectral codes on Galápagos recordings

Exploratory, @weals-theater and OpenAI Codex, 21 December 2026.
[Beguš S03](https://osf.io/xbaur/) is a reused annotated archive.
Use the first five clicks of every eligible string of a and i,
requiring positive finite gaps and one code per marked click.
The unit is a marked sequence, averaged within date then across dates.
Automatic labels can depend on the waveform window. Conditional on
five marked clicks. There is no assertion of real-time availability,
individual identity, interpretation or an unmarked absence.

A-D are the four successive gaps in seconds. p,q,r,s,t are the five
binary marks with a=1. Compare a baseline of log A,B,C, log(A+B+C)
and p,q,r,s with one additional indicator from ideas.tsv.
For the last four tests use a spectral history baseline of p,q,r,s,
the three consecutive change flags, and the total number of changes.
Always predict after mark four. Fit ridge with training means and
population SD, scale 1 for constant fields, slope penalty 10, free
intercept, hold out a full date. Clip probability outputs to [0,1].
Use squared error for probabilities and absolute error otherwise.
Compare to rotating the extra feature half the rows forward within
test date in file order, dropping singleton dates. Positive coefficient
expected for each coded target. Use no manual adjustments.

Require ≥40 calls and ≥6 dates, both binary classes ≥10 for binary
targets, at least 10 positive and 10 negative examples for binary
predictors. Lower support stays open. Reject if equal-date loss
does not drop or mean coefficient is nonpositive. Flag for challenge
if loss drops ≥1%, beats rotation and every date omission on fixed
predictions preserves a positive gain. Otherwise open. No adjustment
for multiple comparisons. Scores are conditional on the observed dates.
