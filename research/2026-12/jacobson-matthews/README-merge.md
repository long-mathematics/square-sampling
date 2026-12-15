# Cycle merging and the Jacobson–Matthews walk

Compile the self-contained manuscript with two runs of pdflatex jm-merge.tex, keeping split-kernel.tex beside it. Run python3 merge_check.py and python3 hamilton.py with assertions enabled. Python 3.10 or later suffices. Expected transcripts are included. Exhausting all labeled order-five squares can take several minutes.

## Running the normalized chain

The Python reference works on labeled squares. Calling canonical gives an orbit key. The labeled representative can be retained between steps, since the projected transition law is independent of the representative.

```python
from random import Random
from hamilton import step, canonical
n = 7
rng = Random(20261215)
s = tuple(tuple((i+j) % n for j in range(n)) for i in range(n))
for t in range(100):
    s = step(s, rng)
print(canonical(s))
```

The first two rows must form a single cycle. The constructor above has that property. The step uses only discrete draws. Random is a seeded pseudorandom generator for reproducible experiments. The stationary law of J on labeled states is uniform on this slice. This is a transition implementation. There is no proved polynomial burn-in or exact independent sampler for this chain in this work.
