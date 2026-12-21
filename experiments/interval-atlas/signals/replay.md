# Replaying the 17 measurement tests

[Public plan before scores](https://github.com/weals-theater/whales2human/commit/c5e09cf914d3c9490056e8d96af079d77416764d) · [Selection and failure rules](protocol.md) · [Questions](ideas.tsv) · [Results](results.tsv)

All 17 tests are exploratory. Different hypotheses share signals. Each anchor can overlap other observations and the original archives have been used before. A screen candidate warrants a stronger comparison. This procedure gives neither multiplicity-adjusted significance nor independent evidence of a whale's response. The magnetic projection comparison labeled T-426 in the second plan row is [PR #427](https://github.com/DenisSergeevitch/whales2human/pull/427).

## Inputs outside the checkout

The pinned ledger links give researchers, versions, original archives and terms. Obtain each dataset directly from its stewards. The sensor manifest is the 12 selected entries from the repository's [translator manifest](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/experiments/translator/sensors.sha256). All programs use SHA-256 before reading data.

- `$T/S06/` contains the [12 files](sensors.sha256) by Jacobs and colleagues, [S06](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/SOURCES.md#s06-depth-and-posture), v2, CC BY 4.0. We summarize the 10 Hz tag axes, posture and pressure.
- `$T/S19A/retag.csv` is the [S19A](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/SOURCES.md#s19a-retagged-deployment) annotation by Assayag and colleagues, renamed only. Local wearer assignments and marks come from that table.
- `$A/S182C/clickspec.csv` is [S182C](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/SOURCES.md#s182c-click-spectra), Beguš and Sprouse, 2 April 2025 revision. Use the provided spectral magnitudes by coda number and click index. Field observations from the Dominica Sperm Whale Project.
- `$A/S120/IPI_dataset.xlsx` is the [S120](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/SOURCES.md#s120-dominica-pulse-intervals) workbook of Mevorach and colleagues and Project CETI. We use detected mark times and three interval estimators. For annotations, spectra and workbook no separate dataset license was established. No data are included.

## Commands

Use this directory, Python 3.11 or later, NumPy and SciPy. Tested on 3.14.6, 2.5.5 and 1.18.1. T and A can be the same external folder. Choose a writable output directory OUT. The last command checks every date of all five candidates with a second calculation.

```sh
python3 -IB screen.py "$T" "$A" "$OUT/daily.tsv" > "$OUT/results.tsv"
python3 -IB verify.py "$T" "$A" "$OUT/daily.tsv"
```

The screen reproduces 10 rejections, 2 inconclusive cases and 5 candidates. The two ridge solutions in the main program use different linear algebra. The independent script re-reads the raw tables, recomputes eligibility with rational gaps, verifies local frequency order by differences of rolling sums, checks the two candidate regressions with an augmented pseudoinverse, and reconstructs the pulse scatter scores with decimal arithmetic. It checks 112 date-by-test rows. This checks computational reproducibility only.

## Reading the output

The first score is the proposed one. Lower is better for MAE and Brier loss. Higher is better for agreement. Each date has equal weight. The daily file uses deployment suffixes for one tag per date and workbook date serials for S120. The small-sample diagnostic omits one set of date scores at a time, leaving the original models fixed. A cue coefficient is averaged over training fits. Rotation is a placebo in held-out rows, never a deployable forecast. For movement, peak-fork, gain-ceiling and gap-discord, the other scores are the baseline and then the fitted cue model with rotated cue.

- Among 1,070 complete wearer rows on selected tags, 53 conflict with other potential credits and 47 lack valid first-three spectra. Of 970 eligible openings, 946 have both movement windows. The low-band change is negated to predict less pressure fluctuation, per protocol. The other cues use absolute centroid change, width increase, absolute log gap ratio, decrease in raw spectral sum and cosine similarity, respectively. Negative fitted directions count against the predictions.
- For band-repair the alternatives are straight-line interpolation and scaling over the entire visible band. Error is in the original table's summed spectral units. In frequency-mirror use squared Euclidean distance to the template from the other dates or the previous spectrum. For spectral-rank compare rotated targets and first-click signs. A singleton date lacks a rotation. For notch-depth use the observed previous value or its two neighbors' mean. The 2 kHz peak jump and new maximum occurred 31/967 and 228/961 times. Small event counts and limited dates constrain interpretation.
- S120 has 457 recording keys. One occurs on multiple sheets and is skipped. Full blocks before filtering number 41,676, 31,205, 20,729, 15,490 and 12,357 for lengths 3, 4, 6, 8 and 10. Larger gaps, missing values and repeated times break eligibility. Gap-discord has 3,523 positives. Scores for pulse-outlier average six injected errors within one block and compare with raw disagreement and deviation from phase median. Pulse-changepoint compares agreement with cepstrum, autocorrelation and the rotated joint estimate in that order. Numerical ties in the scores are resolved at 12 decimal places in milliseconds. Clock-interpolate compares midpoint and nearest neighbor. For equal distances the nearest-neighbor prediction averages both options. Divided-scatter compares untrimmed and median step sizes. Detection schedules and different animals can alter variability between blocks.

Of the five selected questions, [#803](https://github.com/DenisSergeevitch/whales2human/pull/803) moved spectral-rank to two different May 2018 raw recording dates with disjoint-window, background and fourth-click controls. A shared sound path remains an explanation. The other candidates await stronger checks. Motion predictions did not meet their criteria. No inferred caller identity, translated sound or independent listener response is claimed.
