# Intact donor tests

Use [the checked T-789 version](https://github.com/weals-theater/whales2human/tree/0de8cfcd8d480ec2416a82f4fa5c867898460344)
to prepare the private files in one folder R. Follow the
[commands for S19A and S04](https://github.com/weals-theater/whales2human/blob/0de8cfcd8d480ec2416a82f4fa5c867898460344/experiments/README.md#t-789-intact-rhythm-substitution).
[Source credits and terms](https://github.com/weals-theater/whales2human/blob/0de8cfcd8d480ec2416a82f4fa5c867898460344/SOURCES.md#use-log)
cover Assayag et al., Gubnitsky et al. and the Dominica field teams.
Inputs remain with their original stewards. No raw times are redistributed.

```sh
python3 -IB screen.py "$R/dominica.tsv" "$R/marks.tsv"
```

The first row independently reproduces the T-789 rational-arithmetic
control in floating-point seconds. The other eleven outcomes use
the same 278 and 40 overlapping windows before donor and measurement
availability. All twelve miss the same-direction requirement across
collections. No posterior choice between dates. The largest gap
result is a new negative control of the original endpoint-rotation
question. The other outcomes concern expectation, density, order,
coverage, time balance or relative shape. [Rules](protocol.md) and
[results](results.tsv) use seconds for time quantities, natural logs
and dimensionless counts or proportions otherwise.
