# Thirteen Pacific and Mauritius comparisons

[Screen questions](ideas.tsv) · [Scoring details](choices.md) · [Results](results.tsv)

The questions were recorded before scoring and selected among 50.
All calls and field dates have been used in other analyses. A positive
screening result needs other encounters and independent labels.

## Inputs

Use a private directory `$D` outside the checkout. Programs verify
SHA-256 for all inputs they read. No coordinates or call lists are
included.

- [Hersh et al. S02](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/SOURCES.md#s02-pacific-codas),
  [Pacific codas v2](https://osf.io/download/9hwmj/?version=2),
  `$D/pacific_coda_data.csv`.
- [Beguš S03](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/SOURCES.md#s03-galapagos-codas),
  [Galápagos 2023](https://osf.io/download/tgn2u/),
  `$D/codasp.galapagos.20260423.csv`.
- [Berkenbaum et al. S130](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/SOURCES.md#s130-mauritius-sparring),
  [v1 PDF](https://arxiv.org/pdf/2609.12593v1),
  `$D/berkenbaum.pdf`. Four energy panels on 4 May 2023.
  [T-195 detector](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/experiments/sparring_level.py) builds on #130 and #137.
- Download the [daily table](https://raw.githubusercontent.com/yes-i-like-pina-coladas/whales2human/6046f5fc302c128873c1189b148fdee32a62f35c/experiments/galapagos-ocean/context/daily.csv)
  from [#686](https://github.com/DenisSergeevitch/whales2human/pull/686)
  to `$D/context/daily.csv`. SHA-256
  `012903394c1c295b3ac0057cdbd06cd655aac74b289592f0a533c2d9d0c208b7`.
  See the [original credits, methods and terms](https://github.com/yes-i-like-pina-coladas/whales2human/blob/6046f5fc302c128873c1189b148fdee32a62f35c/experiments/galapagos-ocean/context/SOURCES.md).
  Join by date and clan at GAL, 10,598 calls over 103 days.

For photo history credit the field teams and Whitehead, Clarke and
Eguiguren's [corrected identification records](https://doi.org/10.1371/journal.pone.0353342).
For rain, contains modified Copernicus Climate Change Service information
(2026). [ERA5](https://doi.org/10.24381/cds.adbb2d47) via
[Open-Meteo](https://open-meteo.com/en/docs/historical-weather-api)
under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
For seabed depth credit Amante and Eakins, NOAA,
[ETOPO1](https://doi.org/10.7289/V5C8276M) via
[Open Topo Data](https://www.opentopodata.org/datasets/etopo1/).
These are day-level proxies. A photo need not include a caller.
UTC rain coverage may differ from recording hours and seabed
relief cannot establish dive depth.

## Replay from the repository root

Tested with Python 3.14.6, NumPy 2.5.5, SciPy 1.18.1 and pypdf
7.4.2. Keep the catalogue order and original file bytes.

```sh
P=experiments/next-50/pac
A="$D/pacific_coda_data.csv"
B="$D/codasp.galapagos.20260423.csv"
C="$D/context"
T=experiments/sparring_level.py
python3 -IB "$P/availability.py" "$A" "$B" "$D/berkenbaum.pdf" "$T" "$C"
python3 -IB "$P/context_days.py" "$A" "$C"
python3 -IB "$P/site.py" "$A"
python3 -IB "$P/rhythm.py" "$A" "$B"
python3 -IB "$P/two_tracks.py" "$D/berkenbaum.pdf" "$T"
python3 -IB "$P/check_footprint.py" "$A"
python3 -IB "$P/check_familiar.py" "$A" "$C"
```

## Reading the output

- `context_days.py` excludes undefined within-group correlations.
  In familiar, 43 eligible repeat dates in five informative groups
  give mean Spearman correlation +.310603. Equalizing previous
  sample sizes at ten calls reduces it to +.049385. The independent
  checker uses rational probabilities and explicit rank counting.
  This candidate is sensitive to coverage.
- `site.py` compares log-tempo differences across and within sites.
  The independent direct enumeration reproduces .039745 overall,
  .037897 outside GAL and .025443 at ≥5 km. [#797](https://github.com/DenisSergeevitch/whales2human/pull/797)
  separately checks catalogue spacing. The other outputs are
  previous versus latest mode, historical versus local other-clan
  samples and type-missingness scores. No within-cell AUC is
  estimable if all labels in a cell have one status.
- `rhythm.py` prints other mixed triples versus ABA, then arithmetic,
  geometric and harmonic gap estimates in milliseconds. For the
  fifth gap it prints the previous interval, alternating adjustment,
  median adjustment and reverse sign in log units.
- `two_tracks.py` prints the local level contrast, unchanged,
  +1 and −1 dB errors and leadership switch accuracy for scenes 3,
  4, 8 and 9. Pool directions within a scene before averaging scenes.
  Use only complete four-scene draws for the shift comparisons.
  Four panels still give one pair on one day. Results depend on
  figure resolution and track assignment. No raw audio or verified
  time-of-arrival assignment was used.

Для повтора из ZIP поместите каталог next-50 в experiments в копии [базовой версии](https://github.com/DenisSergeevitch/whales2human/tree/9fd51e07215717dc339d3bd649c5a0ab28373ac2).
