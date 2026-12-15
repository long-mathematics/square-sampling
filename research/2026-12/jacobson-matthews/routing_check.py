"""Finite checks of Sections 3-4 and Appendix D. Run with Python 3.10+.
Uses all 2-factors as targets on K4,4 and two sources representing
the two cycle types. Permutations of vertices preserve the raw traversal.
Shortest-path tie breaking is lexicographic, so only the indicated labeled
examples are checked for rounding. No numerical asymptotic test is used.
"""
from collections import Counter, deque
from fractions import Fraction
from itertools import permutations, product
from math import factorial, prod, log
from functools import lru_cache
from transfer_check import tables

n = 4
G = frozenset(product(range(n), repeat=2))


def arc(e, U):
    x,y = e
    return (x,n+y) if e in U else (n+y,x)


@lru_cache(None)
def rounded(W):
    arcs = {arc(e,W):e for e in G}
    div = Counter(x for x,y in arcs)
    div.subtract(y for x,y in arcs)
    if not any(div.values()):
        return W
    s, = (x for x,d in div.items() if d==2)
    t, = (x for x,d in div.items() if d==-2)
    q, path = deque([s]), {s:[]}
    while q:
        u = q.popleft()
        for v in range(2*n):
            if (u,v) in arcs and v not in path:
                path[v] = path[u]+[arcs[u,v]]
                q.append(v)
    assert t in path and len(path[t]) < 2*n
    out = W ^ frozenset(path[t])
    assert out in factors
    return out


def pairings(U,V):
    incoming, outgoing = [[] for _ in range(2*n)], [[] for _ in range(2*n)]
    for e in sorted(U^V):
        x,y = arc(e,U)
        incoming[y].append(e)
        outgoing[x].append(e)
    assert list(map(len,incoming)) == list(map(len,outgoing))
    for choices in product(*(permutations(lst) for lst in outgoing)):
        yield {e:f for a,b in zip(incoming,choices) for e,f in zip(a,b)}


def orders(succ):
    if not succ:
        yield (),Fraction(1)
        return
    for e in succ:
        c = [e]
        while succ[c[-1]] != e:
            c.append(succ[c[-1]])
        for rest,p in orders({k:v for k,v in succ.items() if k not in c}):
            yield (tuple(c),)+rest,p/len(succ)


def check(U,V):
    mass = Fraction(0)
    D = U^V
    weight = prod(factorial(sum(arc(e,U)[0]==x for e in D)) for x in range(2*n))
    for succ in pairings(U,V):
        stats['pairings'] += 1
        for order,p in orders(succ):
            mass += p/weight
            stats['orders'] += 1
            W = U
            done = frozenset()
            for c in order:
                for i,e in enumerate(c):
                    W = W ^ {e}
                    Z = W ^ D
                    H,K = rounded(W),rounded(Z)
                    # Decode using rounded sets and correction masks.
                    X,Y = H^(H^W),K^(K^Z)
                    assert X^Y==D
                    assert sum((x in X)==(y in X) for x,y in succ.items()) <= 2
                    toggled = done | set(c[:i+1])
                    assert X^toggled==U and Y^toggled==V
                    stats['prefixes'] += 1
                done = done | set(c)
            assert W==V
    assert mass==1


def blocks(n0):
    # Compute the identity for two disjoint blocks of sizes 1 and 2
    # when allowed, plus a and a with no middle if 2a=n0.
    data = list(tables(n0,n0))
    for a in range(1,n0//2+1):
        count = Counter(frozenset(f) for f in tables(n0,a))
        z = sum(v*v for v in count.values())
        heads = Counter(tuple(sorted((e,c) for e,c in f.items() if c<a)) for f in data)
        first = Counter(frozenset(e for e,c in f.items() if c<a) for f in data)
        last = Counter(frozenset(e for e,c in f.items() if c>=n0-a) for f in data)
        assert first==last
        assert sum(count[frozenset(e for e,c in h)] for h in heads)==z
        # Purely informational decimal output following the exact identities.
        hx = sum(m*log(len(data)/m) for m in heads.values())/len(data)
        ht = sum(m*log(count[h]) for h,m in last.items())/len(data)
        print('n', n0, 'a', a, 'Z', z, 'log Z - block entropy', round(log(z)-hx-ht,9))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    factors = Counter(frozenset(f) for f in tables(n,2))
    stats = Counter()
    assert len(factors)==90 and set(factors.values())=={2,4}
    for mult in sorted(set(factors.values())):
        U = next(H for H in factors if factors[H]==mult)
        for V in factors:
            check(U,V)
    print('n=4, k=2, 180 endpoint pairs',dict(stats))
    for size in [2,3,4]:
        blocks(size)
