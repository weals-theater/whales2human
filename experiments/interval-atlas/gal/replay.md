# Fifth-click screens

Use Python 3.11+ with NumPy. Supply the original [CSV](https://osf.io/download/tgn2u/)
from [Gašper Beguš, Spectral properties of sperm whale coda vowels off Galápagos Islands, Ecuador](https://osf.io/xbaur/)
(S03, April 2026 snapshot). Verify the hash in the script. The catalogue's
published automatic code sequence is an annotation. It is not an independent
account of a whale's perception. No separate license was found. Link only.

```sh
python3 -IB screen.py "$D/codasp.galapagos.20260423.csv"
```

Expect [10 results](results.tsv) on 385 of 687 rows across 23 dates.
All failed either the direction or score comparison. Some lower
errors accompanied opposite coefficients. The script independently
checks every ridge solution using an augmented least squares problem.
[Predictions](ideas.tsv) · [Frozen scoring rule](protocol.md).
