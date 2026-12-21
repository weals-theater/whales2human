# Replaying the two Dominica screens

Read the protocols in [turns](turns/protocol.md) and [pulses](pulses/protocol.md).
Use Python 3.10+ and NumPy. Put these two files outside the checkout in D.

- Save the [original CSV](https://github.com/MaorAssayag/coda-sequences-relations-and-prediction/blob/aab40e2bac7bf2dae2c3b9b2b752ba262b66fc93/dataset/dswp-2014-2016-retagged-maor-2025.csv)
  as retag.csv. [Maor Assayag, Shane Gero, Orr Paradise and Roee Diamant](https://doi.org/10.1080/09524622.2026.2684665),
  Dominica Sperm Whale Project, [S19A](https://github.com/DenisSergeevitch/whales2human/blob/9fd51e07215717dc339d3bd649c5a0ab28373ac2/SOURCES.md#s19a-retagged-deployment).
  Apache 2.0 repository, no separate table license identified.
- Save [the T-789 selection code](https://github.com/weals-theater/whales2human/blob/5a1611cd4c537bd5152fe7dcbdb35840de9d6ff3/experiments/quietjoin_transfer.py)
  as quietjoin_transfer.py. Both files are checked by hash.

```sh
for group in turns pulses
do
  python3 -IB screen.py "$group" "$D/retag.csv" "$D/quietjoin_transfer.py" > "$D/$group.tsv" 2> "$D/$group.log"
  diff -u "$group/results.tsv" "$D/$group.tsv"
done
```

The logs give exclusions and scores by held date in the order reference,
added feature, rotated feature, fitted coefficient. For the 81 triples
and 832 pulse rows, 12 days each, the folds share training data. The
rotation does not preserve construction of a cue against a given prior
call. The pulse targets can have built-in bounds. See the follow-ups
in the [index](README.md) before interpreting the apparent gains.
