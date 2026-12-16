"""Find and check short simultaneous trades from all order-five exceptions."""
import itertools as it
import json
import sys
from math import isqrt
from pathlib import Path

from neighborhood import run

sys.path.insert(0, '../transformations')
from expand import completions, rows, direct

blocks = [set(c) for c in it.combinations(range(1, 26), 5) if sum(c) == 65]


def decode(k):
    return [blocks[(k >> (11*i)) & 2047] for i in reversed(range(5))]


def extract():
    for line in Path('five.txt').read_text().splitlines():
        if line.startswith('exception'):
            r, c = map(int, line.split()[1:])
            board = [tuple(next(iter(i & j)) for j in decode(c)) for i in decode(r)]
            arrays = sorted(a for _, a in completions(board))
            assert len(arrays) == 16 and arrays == sorted(direct(board))
            yield [r, c], arrays


def key(a):
    b = rows(a, isqrt(len(a)))
    return tuple(tuple(sorted(tuple(sorted(r)) for r in side)) for side in (b, zip(*b)))


# Base 8 counts on rows, columns and two diagonals. No carry for k <= 4.
def incidence(i, n):
    r, c = divmod(i, n)
    return 8**r + 8**(n+c) + (r == c)*8**(2*n) + (r+c == n-1)*8**(2*n+1)


def trades(a, k):
    n = isqrt(len(a))
    assert 2 <= k <= 4
    pos = {x: i for i, x in enumerate(a)}
    mask = {x: incidence(i, n) for x, i in pos.items()}
    for d in range(1, n*n):
        diff = {x: mask[x] - mask[x+d] for x in range(1, n*n+1-d)}
        for lows in it.combinations(diff, k):
            if sum(map(diff.get, lows)) or any(x+d in lows for x in lows):
                continue
            b = list(a)
            for x in lows:
                b[pos[x]], b[pos[x+d]] = x+d, x
            yield d, lows, tuple(b)


def check(exe):
    exceptions = list(extract())
    keys = {key(arrays[0]) for _, arrays in exceptions}
    assert len(keys) == len(exceptions) == 12
    records = []
    for packed, arrays in exceptions:
        a = arrays[0]
        board = rows(a, 5)
        for view in (board, list(zip(*board))):
            info = run(exe, view, 5, 'check')
            assert (info['classes'], info['labeled']) == ('1', '16')
        for k in (2, 3, 4):
            hit = next((t for t in trades(a, k) if key(t[2]) not in keys), None)
            if hit:
                break
            # Test even transitions between exceptions, in every realization.
            assert not any(key(b) != key(x) for x in arrays for _, _, b in trades(x, k))
        assert hit
        d, lows, b = hit
        assert all(u != v for u, v in zip(key(a), key(b)))
        assert sorted(b) == list(range(1, 26))
        out = rows(b, 5)
        assert all(sum(line) == 65 for line in (*out, *zip(*out), b[::6], b[4:21:4]))
        records.append(dict(source=packed, square=a, swaps=[(x, x+d) for x in lows], result=b))
    return records


if __name__ == '__main__':
    print(json.dumps(check(sys.argv[1]), indent=1))
