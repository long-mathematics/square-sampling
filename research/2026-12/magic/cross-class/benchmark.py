"""Run serially. Compare the shared diagonal pool with per-cover searches."""
from pathlib import Path
from statistics import median
import json
import sys

from neighborhood import run

results = {}
for name, k in [('six', 6), ('six-ripatti', 6), ('seven', 4), ('eight', 4)]:
    board = [list(map(int, row.split())) for row in (Path('examples')/name).read_text().splitlines()]
    data = results[name] = {}
    times = {'fast': [], 'flat': []}
    for mode in ['check', 'fast', 'flat', 'flat', 'fast', 'fast', 'flat']:
        rec = run(sys.argv[1], board, k, mode)
        print(name, mode, rec['seconds'], file=sys.stderr)
        values = {field: int(rec[field]) for field in ('order','free','candidates','classes','edges','labeled','checksum')}
        if mode == 'check':
            data.update(values)
            data['covers'] = int(rec['leaves'])
            data['diagonal_pool'] = int(rec['transversals'])
        else:
            assert all(data[f] == v for f, v in values.items())
            if mode == 'flat':
                assert data['covers'] == int(rec['leaves'])
            else:
                data['fast_leaves'] = int(rec['leaves'])
            times[mode].append(float(rec['seconds']))
    data['seconds'] = times
    data['median_speedup'] = round(median(times['flat'])/median(times['fast']), 3)
print(json.dumps(results, indent=2))
