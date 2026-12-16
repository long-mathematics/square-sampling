"""Independent check of class keys and direct counts for the small orbit."""
from itertools import permutations, product
from math import factorial
from pathlib import Path

from bridges import key, rows, completions

for p in (5, 7):
    high = [(0, 1, *x) for x in permutations(range(2, p))]
    low = [(0, *x) for x in permutations(range(1, p))]
    cells = [((i+2*j) % p, (i+3*j) % p) for i in range(p) for j in range(p)]
    keys = set()
    total = 0
    for f, g in product(high, low):
        a = tuple(p*f[u]+g[v]+1 for u,v in cells)
        if not keys:
            if p == 7:
                assert a == tuple(map(int, Path('examples/seven').read_text().split()))
            b = tuple(p*u+(1-v if v < 2 else v)+1 for u,v in cells)
            assert all(x != y for x, y in zip(key(a), key(b)))
            assert sum(x != y for x, y in zip(a, b)) == 2*p
            assert all(sum(line) == p*(p*p+1)//2 for line in (
                *rows(b, p), *zip(*rows(b, p)), b[::p+1], b[p-1:p*p-1:p-1]))
        # One bit per label, sorted separately on each side.
        board = rows(a, p)
        keys.add(tuple(tuple(sorted(sum(1 << x for x in r) for r in side))
                       for side in (board, zip(*board))))
        if p == 5:
            total += sum(1 for _ in completions(board))
    assert len(keys) == factorial(p-1)*factorial(p-2)
    print(p, len(keys), 'distinct classes')
    if p == 5:
        print(total, 'squares')
        assert 'labeled '+str(total)+'\n' in Path('digits.txt').read_text()
