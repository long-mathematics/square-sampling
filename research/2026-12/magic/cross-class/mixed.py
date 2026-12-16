"""Count distinct mixed destination classes from each particular array."""
from math import isqrt
from pathlib import Path

from bridges import key, trades, rows

for name in ('six', 'seven', 'eight'):
    a = tuple(map(int, (Path('examples')/name).read_text().split()))
    n = isqrt(len(a))
    origin = key(a)
    for k in (2, 3, 4):
        seen = set()
        hits = 0
        example = None
        for d, lows, b in trades(a, k):
            target = key(b)
            if any(u == v for u, v in zip(origin, target)):
                continue
            board = rows(b, n)
            assert all(sum(line) == n*(n*n+1)//2 for line in (
                *board, *zip(*board), b[::n+1], b[n-1:n*n-1:n-1]))
            hits += 1
            seen.add(target)
            if example is None:
                example = [(x, x+d) for x in lows]
        print(name, k, hits, len(seen), example)
