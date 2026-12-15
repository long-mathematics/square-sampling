"""Check the rectangular support switch in Appendix D, Python 3.10+, no packages.

Enumerate reduced Latin squares of orders 2 to 5, every nontrivial palette
and each alternating rectangle with the first column before the second.
Verify the temporary color paths, the support of the endpoint, and recovery
from the endpoint and two initial colors. Does not simulate signed channels.
"""
from itertools import combinations, permutations
from collections import Counter


def reduced(n):
    # Transposed view: entry (column, symbol) is the row label.
    rows = list(permutations(range(n)))

    def add(prefix):
        x = len(prefix)
        if x == n:
            yield {(i,j): v for i,line in enumerate(prefix)
                   for j,v in enumerate(line)}
            return
        for p in rows:
            if p[0] == x and all(all(i != j for i,j in zip(p, q)) for q in prefix):
                yield from add(prefix+[p])
    yield from add([tuple(range(n))])


def retag(T, n, old, new, missing, doubled):
    if old == new:
        return 0
    # Walk from the missing symbol to the doubled symbol.
    y, path = missing, []
    while y != doubled:
        x, = [i for i in range(n) if T[i,y] == new]
        z, = [j for j in range(n) if T[x,j] == old]
        path.append((x, y, z))
        y = z
        assert len(path) <= n
    for x,y,z in path:
        T[x,y], T[x,z] = old, new
    return len(path)


def verify(n):
    stats = Counter()
    labels = set(range(n))
    pairs = list(combinations(range(n), 2))
    for S in reduced(n):
        stats['reduced'] += 1
        for mask in range(1, (1<<n)-1):
            red = {c for c in labels if mask & (1<<c)}
            H = {z for z in S if S[z] in red}
            for x,y in pairs:
                for i,j in pairs:
                    u,v = (i,j) if S[x,i] in red else (j,i)
                    if not (S[x,u] in red and S[y,v] in red and
                            S[x,v] not in red and S[y,u] not in red):
                        continue
                    c, e, a, b = S[x,u], S[x,v], S[y,v], S[y,u]
                    T = S.copy()
                    T[x,u], T[x,v] = e, c
                    r = retag(T, n, c, a, u, v)
                    h = retag(T, n, e, b, v, u)
                    assert (T[y,v],T[y,u]) == (a,b)
                    T[y,v],T[y,u] = b,a
                    assert {z for z in T if T[z] in red} == H ^ {(x,u),(x,v),(y,u),(y,v)}
                    assert all({T[w,z] for w in labels} == labels and
                               {T[z,w] for w in labels} == labels for z in labels)
                    T[y,v],T[y,u] = T[y,u],T[y,v]
                    assert retag(T, n, T[y,u], e, v, u) == h
                    assert retag(T, n, T[y,v], c, u, v) == r
                    T[x,u], T[x,v] = T[x,v], T[x,u]
                    assert T == S
                    stats['switches'] += 1
                    stats['retags'] += (r>0)+(h>0)
                    stats['nontrivial_cycles'] += (r>1)+(h>1)
    assert stats['reduced'] == {2:1,3:1,4:4,5:56}[n]
    print(n, *(stats[k] for k in ('reduced','switches','retags','nontrivial_cycles')), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    print('n reduced switches retags nontrivial_cycles')
    for n in range(2,6):
        verify(n)
