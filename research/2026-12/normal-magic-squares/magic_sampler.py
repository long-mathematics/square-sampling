"""Exact uniform normal (semi)magic squares, small-order implementation.

Python 3.10+. Run "python magic_sampler.py 4" or "python magic_sampler.py 3 --semi".
The runnable sampler uses the finite rejection bound in Section 8. It is not
the quasipolynomial construction of Sections 4-7. Orders >=5 may be very slow.
"""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from math import factorial
from secrets import randbelow


def lines(n, magic):
    rows = [tuple(range(n*i, n*i+n)) for i in range(n)]
    cols = [tuple(range(i, n*n, n)) for i in range(n)]
    diags = [tuple(n*i+i for i in range(n)), tuple(n*i+n-1-i for i in range(n))]
    return rows + cols + (diags if magic else [])


@lru_cache(None)
def width(m, k):
    """Width of the componentwise order on increasing k-tuples from [m]."""
    dp = [Counter() for _ in range(k+1)]
    dp[0][0] = 1
    for i in range(1, m+1):
        for j in range(min(i, k), 0, -1):
            for s, count in dp[j-1].items():
                dp[j][s+i] += count
    return max(dp[k].values())


@lru_cache(None)
def plan(n, magic=True):
    if n < 1 or n == 2:
        raise ValueError('Use n = 1 or n >= 3')
    ll = lines(n, magic)
    masks = [sum(1 << i for i in line) for line in ll]

    @lru_cache(None)
    def best(free):
        if not free:
            return 1, ()
        options = []
        for i, mask in enumerate(masks):
            k = (free & mask).bit_count()
            if k:
                rest, tail = best(free & ~mask)
                bound = width(free.bit_count(), k) * factorial(k)
                options.append((bound * rest, (i,) + tail))
        return min(options)

    free = (1 << (n*n)) - 1
    if n <= 7:
        envelope, order = best(free)
        best.cache_clear()
    else:
        order = tuple(i for j in range(n) for i in (j, j+n))
        envelope = None
    result, denominator = [], 1
    for i in order:
        cells = tuple(j for j in ll[i] if free & (1 << j))
        if cells:
            cap = width(free.bit_count(), len(cells))
            result.append((ll[i], cells, cap))
            denominator *= cap * factorial(len(cells))
            free &= ~masks[i]
    assert not free and (envelope is None or envelope == denominator)
    return denominator, tuple(result)


@lru_cache(65536)
def ways(values, k, target):
    if not k:
        return int(target == 0)
    if len(values) < k or sum(values[:k]) > target or sum(values[-k:]) < target:
        return 0
    if k == 1:
        return int(target in values)
    return (ways(values[:-1], k, target) +
            ways(values[:-1], k-1, target-values[-1]))


def unrank(values, k, target, index):
    chosen = []
    while k:
        skip = ways(values[:-1], k, target)
        if index >= skip:
            index -= skip
            chosen.append(values[-1])
            target -= values[-1]
            k -= 1
        values = values[:-1]
    assert target == index == 0
    return chosen


def sample(n, magic=True, draw=randbelow):
    """Return (flat tuple in row order, number of attempts)."""
    _, steps = plan(n, magic)
    goal = n * (n*n + 1) // 2
    ll = lines(n, magic)
    attempts = 0
    while True:
        attempts += 1
        a = [0] * (n*n)
        left = tuple(range(1, n*n+1))
        for line, cells, cap in steps:
            target = goal - sum(a[j] for j in line)
            k = len(cells)
            count = ways(left, k, target)
            assert count <= cap
            if not count:
                break
            rank = draw(cap) if cap > 1 else 0
            if rank >= count:
                break
            take = unrank(left, k, target, rank)
            left = tuple(v for v in left if v not in take)
            for cell in cells:
                a[cell] = take.pop(draw(len(take)) if len(take) > 1 else 0)
            if any(all(a[j] for j in l) and sum(a[j] for j in l) != goal for l in ll):
                break
        else:
            return tuple(a), attempts


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('n', type=int)
    parser.add_argument('--semi', action='store_true', help='omit the two diagonal tests')
    parser.add_argument('--plan', action='store_true', help='only compute the envelope and line order')
    args = parser.parse_args()
    den, steps = plan(args.n, not args.semi)
    print('Per-target probability in one attempt = 1 /', den)
    print('Cells filled per step:', [len(cells) for _, cells, _ in steps])
    if not args.plan:
        result, attempts = sample(args.n, not args.semi)
        print('Attempts:', attempts)
        for i in range(args.n):
            print(*result[args.n*i:args.n*(i+1)])
