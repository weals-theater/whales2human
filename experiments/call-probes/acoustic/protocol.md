# Can five received spectra predict the next role's pulse measurements?

21 December 2026 · @weals-theater with OpenAI Codex · exploratory

[T-922](https://github.com/DenisSergeevitch/whales2human/pull/922)
tested pulse measurements as inputs, and the previous
[spectrum screen](https://github.com/weals-theater/whales2human/tree/a288631207579b0146d192f006d0b8441464e226/experiments/forecast-probes/timbre)
used gap allocations as targets. We know 199 potential triples before
the pulse filters. This time B's first three interpulse intervals
(IPIs) are outcomes. We have not scored these questions.

Keep that spectrum screen's exact S19A, S58B, S182C immediate
successor join across tags, with five spectra on a wearer call A,
prior local role 2 call P ending 50 ms to 60 s before A starts, and
next role 2 call B starting 50 ms to 10 s after A ends. Require the
first three IPI fields of all three calls to be in [1,10] ms. Compare
decimal entries exactly. This is conditional on coverage, eligibility
and B following A. Only P and A enter the features at A's end.

Let p,a,b denote the three IPI vectors. In ideas.tsv m is the median,
d the third minus first, r the range and c twice the middle minus
the two endpoints. Distances are absolute. S1 through S5 are A's
spectra normalized separately over 34 bins in [2,10) kHz. For each,
H is Shannon entropy in nats, Q the sum of squared masses, F the sum
of absolute differences of adjacent bin masses, U the mass at or above
6 kHz, C the centroid in kHz and L the largest bin mass. D(i,j) is
one minus the sum of square roots of matching bin mass products.
Positive slopes predicted throughout. Exact ties count only where
specified. A common path, geometry, annotation or an unobserved change
of caller could produce a predictive relation. Pulse equality would
not establish identity, hearing, communication or coordination.

Use the previous 21 timing and label controls plus five spectral
controls (mean total variation across transitions, mean centroid,
mean 10–90% width, mean and range of log band total), p,a and
their medians, ranges and absolute median difference. Follow the
linked screen's exact ridge 10, date holdouts and date means,
training median or prevalence, clipped binary Brier or continuous
absolute loss, and within-date positive roll of the added scalar by
floor(n/2) in tag, A start and source line order. Require at least
two cases per date, 30 scored, five dates with variation, eight
nonmodal cues and eight per binary class. Otherwise leave open.
Retire on no improvement over history or nonpositive mean slope.
Select only at 1% or greater improvement over history with both other
rivals beaten and gains on history on every scored-date omission.
Otherwise open. Check by alternate features and a second solver.
This screen has no correction for the family of questions.
