"""Compare a complete order-four run and small pinned slices with other listings."""
from itertools import combinations
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, '../transformations')
from expand import completions, rows


def records(board, k, mode):
    data = '\n'.join(' '.join(map(str, r)) for r in board)
    run = subprocess.run([sys.argv[1], str(len(board)), str(k), mode],
                         input=data, check=True, capture_output=True, text=True)
    for line in run.stdout.splitlines():
        yield tuple(map(int, line.split()))


def partitions(left):
    if not left:
        yield []
        return
    x = min(left)
    for rest in combinations(sorted(left - {x}), 3):
        if x + sum(rest) == 34:
            for tail in partitions(left - {x} - set(rest)):
                yield [(x, *rest), *tail]


def test_four():
    data = Path('../../../../magic_square_sampling_lab/magic_lab/magic4.txt')
    expected = sorted(tuple(map(int, line.split())) for line in data.read_text().splitlines())
    results = []
    total = 0
    for r in partitions(set(range(1, 17))):
        total += 1
        results.extend(records(r, 4, 'list'))
    assert sorted(results) == expected and len(set(results)) == 7040
    print('Order four, row partitions and unique squares:', total, len(results))


def test_slice(board, k, fresh):
    suffix = '-fresh' if fresh else ''
    n = len(board)
    factor = {5: 16, 6: 96}[n]
    expected = []
    original = set(map(frozenset, zip(*board)))
    for e, *a in records(board, k, 'emit' + suffix):
        b = rows(a, n)
        if fresh:
            assert len(original.intersection(map(frozenset, zip(*b)))) == n-k
        arrays = [v for _, v in completions(b)]
        assert len(arrays) == e*factor
        expected.extend(arrays)
    results = list(records(board, k, 'list' + suffix))
    assert sorted(results) == sorted(expected) and len(set(results)) == len(results) > 0
    print('Order', n, 'free', k, 'fresh', fresh, 'unique squares', len(results))


if __name__ == '__main__':
    test_four()
    six = [list(map(int, row.split())) for row in Path('examples/six').read_text().splitlines()]
    test_slice(six, 2, False)
    test_slice(six, 2, True)
    test_slice(rows((3,14,25,16,7,24,15,2,23,1,13,4,19,12,17,20,11,10,6,18,5,21,9,8,22), 5), 5, False)
