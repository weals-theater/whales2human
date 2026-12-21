# Pulse timing at a marked fifth click

21 December 2026 · @weals-theater with OpenAI Codex. Exploratory.
Same selected S19A recorders and vetoes as in the turns plan. Take
all valid wearer rows with positive known ID other than 9999, five
or more marked clicks, IPIs a,b,c,d,e in [1,10] ms for the first
five. Use only four IPIs for inputs, and log gaps u,v,w up to click
four. Condition on availability, never infer a fifth click.
IPI can reflect path, detector choices or missing pulses. Seek a
forecast of the recorded number only. No inference of body size,
identity, species differences or individual response.

Baseline inputs a,b,c,d,u,v,w and one added summary per rule.
Signed positive coefficient required after coding as in ideas.tsv.
Use the same ten-penalty ridge, standardization, losses, within-date
half rotation and held-date decision as [turns](../turns/protocol.md).
Use at least 30 observations on five dates with two rows each
and at least eight of each target class for binary outcomes.

Use the median of the middle two values for four observations.
All dates reused. No adjustment for the ten correlated tests.
