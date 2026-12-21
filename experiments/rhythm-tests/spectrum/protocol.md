# Which pair of pauses will the next recorded role approach?

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

The [previous spectral tests](https://github.com/weals-theater/whales2human/tree/07de7f9b797477e44d603941b62193eb040d81a1/experiments/call-probes/acoustic)
used interpulse outcomes. Here compare the two opening gaps of
the next call with the three adjacent gap pairs available in A.
The data, 199 possible triples, previous timing forecasts and
spectra have been seen. No scores yet for these new comparisons.

At the marked end of a five-click wearer call A, condition on the
immediate next marked call B being local role 2, starting 50 ms to
10 s later. P is the last eligible role 2 call ending 50 ms to
60 s before A starts. Keep the same S19A/S58B/S182C selection as
the previous spectral tests with no IPI requirement. No claims of
distinct sources, reception or replies. Call length, common activity
and recording conditions can drive similarities.

For A's four gaps form X=(1st,2nd), Y=(2nd,3rd), Z=(3rd,4th).
P and B denote the respective first two gaps. S is A's duration.
Use Euclidean distance d, strict comparisons on integer ticks
and zero for undefined divisions. Cross is the signed determinant.
Use the linked screen's five normalized spectra, H, F, U, C, Q, L
and squared Hellinger D. Let R1 through R4 be the D between
adjacent spectra, V their sum. Expect positive slopes throughout.

History uses the same 21 timing and label terms and five spectral
controls, distances from P to X,Y,Z and all three between X,Y,Z
scaled by S, and the value of the target substituting P for B.
Only P and A enter history. Keep the linked screen's date holdouts,
two per day minimum, training standardization, ridge 10, free
intercept and equal-date means. Absolute loss, clipped Brier for
indicators. Compare training median or prevalence and moving just
the cue by positive floor(n/2) roll inside date in tag, A start and
row order. Require 30 cases, five varying dates, eight nonmodal
cues and eight per binary class. Otherwise open. Retire on
nonpositive mean slope or failure to beat history. Select only
with at least 1% gain over history, wins over both rivals and
positive gains against history after every single-date omission.
Otherwise open. Check features and outcomes separately and verify
fits by augmented least squares. No correction for multiple tests.
