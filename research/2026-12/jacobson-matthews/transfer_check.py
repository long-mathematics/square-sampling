"""Independent two-palette transfer check, standard Python 3.10+.

Run python3 transfer_check.py with assertions enabled.  Edges are (left,right)
pairs, vertices on each side numbered from 0.  Colors 0,...,r-1 are red.
For n <= 4 test every ordered proper source, every nontrivial palette size
and every target red subgraph of its support.  For n = 5,...,20 test fixed
pseudorandom examples as well.  A single deterministic cycle order is used.
"""
from collections import Counter, defaultdict
from itertools import permutations
from random import Random


def cycles(red, target):
    # Direct old red edges from right to left and new ones from left to right.
    arcs = {((1, y), (0, x)) for x, y in red - target}
    arcs |= {((0, x), (1, y)) for x, y in target - red}
    while arcs:
        path = [min(arcs)[0]]
        while True:
            v = min(v for u, v in arcs if u == path[-1])
            if v in path:
                path = path[path.index(v):]
                break
            path.append(v)
        if path[0][0] == 0:
            path = path[1:] + path[:1]
        path.append(path[0])
        arcs.difference_update(zip(path, path[1:]))
        yield [(path[i][1], path[i-1][1], path[i+1][1])
               for i in range(1, len(path), 2)]


def inspect(f, n, d, r, start=None, tip=None):
    # The only right defects are (red missing, blue doubled) at start and
    # (blue missing, red doubled) at tip, with the same two colors.
    left, right = [[] for _ in range(n)], [[] for _ in range(n)]
    for (x, y), c in f.items():
        left[x].append(c)
        right[y].append(c)
    base = Counter(range(d))
    assert all(Counter(a) == base for a in left)
    assert all(len(a) == d for a in right)
    bad = {y: Counter(a) for y, a in enumerate(right) if Counter(a) != base}
    if start == tip:
        assert not bad
        return ()
    assert set(bad) == {start, tip}
    red, = (base - bad[start]).elements()
    blue, = (base - bad[tip]).elements()
    assert 0 <= red < r <= blue < d
    assert bad[tip] - base == Counter([red])
    assert bad[start] - base == Counter([blue])
    return red, blue


def recolor(f, colors, x, old, plus, minus):
    # f already contains the transferred edges.  Each pair forms even cycles
    # and possibly a degree-three vertex joined to a degree-one vertex.
    if len(colors) == 1:
        return
    low, high = sorted(colors)
    lines = defaultdict(list)
    for e, c in f.items():
        if c in colors:
            lines[0, e[0]].append(e)
            lines[1, e[1]].append(e)
    nbr = defaultdict(list)
    roots = set()
    for (side, v), es in lines.items():
        expected = 2 + side * ((v == plus) - (v == minus))
        assert len(es) == expected
        if (side == 0 and v == x) or (side == 1 and v in (old, plus, minus)):
            roots.update(es)
        if len(es) == 3:
            es = sorted(es)[1:]  # split off one incidence as a new leaf
        if len(es) == 2:
            a, b = es
            nbr[a].append(b)
            nbr[b].append(a)
    seen = {}
    for e in sorted(roots):
        todo = [(e, low)] if e not in seen else []
        while todo:
            edge, c = todo.pop()
            if edge in seen:
                assert seen[edge] == c
                continue
            f[edge] = seen[edge] = c
            todo.extend((g, low+high-c) for g in nbr[edge])


def repair(f, defect, start, tip):
    if not defect:
        return f.copy()
    red, blue = defect
    a = f.copy()
    # Follow one alternating arc of the red/blue component from tip to start.
    e = min(e for e, c in f.items() if c == red and e[1] == tip)
    side, seen = 0, set()
    while True:
        assert e not in seen
        seen.add(e)
        a[e] = red+blue-f[e]
        if side == 1 and e[1] == start:
            assert f[e] == blue
            return a
        e, = (g for g, c in f.items() if g[side] == e[side] and c == a[e])
        side = 1-side


def transfer(src, n, d, r, target, stats):
    f = src.copy()
    last = src
    defect = inspect(f, n, d, r)
    red = lambda: {e for e, c in f.items() if c < r}
    expected = red()
    stats['pairs'] += 1
    for steps in cycles(expected, target):
        stats['cycles'] += 1
        start = tip = steps[0][1]
        for x, y, z in steps:
            assert y == tip and f[x, y] < r <= f[x, z]
            R, B = {f[x, y]}, {f[x, z]}
            if defect:
                R.add(defect[0])
                B.add(defect[1])
            for S, palette in ((R, range(r)), (B, range(r, d))):
                if len(S) == 1 and len(palette) > 1:
                    S.add(min(set(palette) - S))
            f[x, y], f[x, z] = f[x, z], f[x, y]
            expected.remove((x, y))
            expected.add((x, z))
            tip = z
            recolor(f, R, x, y, tip, start)
            recolor(f, B, x, y, start, tip)
            assert red() == expected and src.keys() == f.keys()
            defect = inspect(f, n, d, r, start, tip)
            fixed = repair(f, defect, start, tip)
            inspect(fixed, n, d, r)
            changed = {c for e in f if fixed[e] != last[e]
                       for c in (fixed[e], last[e])}
            assert changed <= R | B and len(changed) <= 4
            stats['max_colors'] = max(stats['max_colors'], len(changed))
            stats['steps'] += 1
            stats['repairs'] += bool(defect)
            last = fixed
        assert not defect and tip == start
    assert red() == target and last == f


def tables(n, d):
    perms = list(permutations(range(n)))
    def rec(a, c):
        if c == d:
            yield a
        else:
            for p in perms:
                if all(e not in a for e in enumerate(p)):
                    yield from rec(a | dict.fromkeys(enumerate(p), c), c+1)
    yield from rec({}, 0)


def random_factors(n, d, edges, rng):
    # Repeated augmenting-path perfect matchings in a regular support.
    a = {}
    for c in range(d):
        adj = [[] for _ in range(n)]
        for x, y in sorted(edges - a.keys()):
            adj[x].append(y)
        for row in adj:
            rng.shuffle(row)
        match = {}
        def aug(x, seen):
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    if y not in match or aug(match[y], seen):
                        match[y] = x
                        return True
            return False
        for x in range(n):
            assert aug(x, set())
        a.update({(x, y): c for y, x in match.items()})
    return a


def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    rng = Random(20261215)
    print('mode n pairs cycles steps repairs max_colors')
    for n in range(2, 21):
        stats = Counter()
        if n <= 4:
            for d in range(2, n+1):
                groups = defaultdict(list)
                for f in tables(n, d):
                    groups[frozenset(f)].append(f)
                for group in groups.values():
                    for r in range(1, d):
                        targets = {frozenset(e for e, c in g.items() if c < r)
                                   for g in group}
                        for f in group:
                            for h in targets:
                                transfer(f, n, d, r, h, stats)
        else:
            complete = {(x, y) for x in range(n) for y in range(n)}
            for d in (2, 3, n//2, n-1, n):
                for r in sorted({1, d//2, d-1}):
                    src = random_factors(n, d, complete, rng)
                    target = set(random_factors(n, r, set(src), rng))
                    transfer(src, n, d, r, target, stats)
        print('all' if n <= 4 else 'sample', n,
              *(stats[key] for key in ('pairs', 'cycles', 'steps', 'repairs', 'max_colors')),
              flush=True)


if __name__ == '__main__':
    main()
