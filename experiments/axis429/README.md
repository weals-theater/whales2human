# Reproduce the fixed-axis sensitivity reported on #429

@weals-theater with OpenAI Codex · [review](https://github.com/DenisSergeevitch/whales2human/pull/429#issuecomment-7911108890)
· [author's table](https://github.com/DenisSergeevitch/whales2human/pull/429#issuecomment-7911001206)
· [local plans](recount-plan.md). This fork-only archive accompanies
the review. It was assembled after the calculation. The last section
of the plan was committed locally before scanning the 180 directions.
The original reference-axis results were already known. The separate
review of #454 mentioned in the plan is outside this replay.

Use the [#429 data instructions](https://github.com/lazarevtill/whales2human/blob/8e939249123f0511d1205b98a77322cfd96ae367/experiments/README.md#heard-call)
and [source credits and terms](https://github.com/lazarevtill/whales2human/blob/8e939249123f0511d1205b98a77322cfd96ae367/SOURCES.md#s06-depth-and-posture).
The manifest is byte-identical to the one from @lazarevtill.
Obtain S19A from Assayag, Gero, Paradise and Diamant and the 22 S06 v2
sensor files separately. No recordings or annotations are included.
For S06 we used depth, angles and acceleration, resampled the
12.5 Hz records, screened invalid windows and computed rotations
and matched ranks. S06 is [Jacobs, Gero, Malinka, Tønnesen, Beedholm,
DeRuiter and Madsen, 2024](https://doi.org/10.17632/msvscjgtfp.2)
under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Run here with Python 3.14 in a virtual environment. Set D to the input
directory. The optional last path must be new. No tuning or training.

~~~sh
python3 -m pip install numpy==2.5.5 scipy==1.18.1
python3 -I compass.py "$D/S19A/retag.csv" "$D/S06" heard-call.sha256 angles.txt
~~~

Expect 131 marked calls compared with 603 control times across 14
dates with a three-second screen. Each reading has a maximum over
24 measures. The counts at or below .05 are 139/180 before and
42/180 after. These orientations are dependent. The joint analysis
uses the same whole-date signs across the 11 unchanged measures,
180 world directions, body twist and plain roll, plus their 193
absolute deviations. Of 16384 sign patterns, the maxima reach or
exceed the observations in 862 before, 1130 after and 694 for the
paired change. The last maximum is driven by a decrease in net
rotation at 2–4 seconds. At the zero
reference the mean rank declines by 3.56 percentage points.
The observed associations do not identify a speaker or a response.
