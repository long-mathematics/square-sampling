"""Compare all unordered splits with the first input line on the first side."""
from itertools import combinations
from pathlib import Path
import subprocess
import sys

print('input first_triple retained_first matched_profiles semimagic')
for name, expected in [('six', 5656553), ('six-ripatti', 518299)]:
    lines = Path('../cross-class/examples', name).read_text().splitlines()
    for i,j in combinations(range(1,6),2):
        first = [0,i,j]
        order = first + [k for k in range(6) if k not in first]
        data = '\n'.join(lines[k] for k in order)
        result = subprocess.check_output([sys.argv[1], 'split'], input=data, text=True)
        assert int(result.split()[-1]) == expected
        print(name, ''.join(str(k+1) for k in first), result.strip(), flush=True)
