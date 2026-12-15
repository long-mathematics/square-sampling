"""Exact check of the marked cycle merge on labeled Latin squares.

Python 3.10+, standard library. For orders 3 to 5 test the entire directed
flow by processing states in increasing order of the marked cycle length.
For higher orders use direct inverse enumeration on seeded cyclic examples.
"""
from collections import defaultdict, Counter
from fractions import Fraction as F
from itertools import permutations
from random import Random


def squares(n):
    perms = list(permutations(range(n)))
    def gen(s):
        if len(s)==n:
            yield s
            return
        for p in perms:
            if all(all(a!=b for a,b in zip(p,q)) for q in s):
                yield from gen(s+(p,))
    yield from gen(())


def cycle(s, p=0):
    x = p
    seq = []
    while True:
        seq.append(x)
        x = s[1].index(s[0][x])
        if x==p:
            return tuple(seq)


def row_flip(s,z):
    a,b = map(list,s[:2])
    for i in z:
        a[i], b[i] = b[i],a[i]
    return (tuple(a),tuple(b))+s[2:]


def col_cycle(s,i,j):
    col = [r[j] for r in s]
    out = []
    x = 0
    while True:
        out.append(x)
        x = col.index(s[x][i])
        if x==0:
            return out


def col_flip(s,i,j):
    c = col_cycle(s,i,j)
    assert 1 not in c
    t = list(s)
    for r in c:
        a = list(s[r])
        a[i], a[j] = a[j], a[i]
        t[r] = tuple(a)
    return tuple(t)


def step(s,i,j):
    z = cycle(s)
    w = cycle(s,j)
    assert i in z and j not in z
    pre = 1 in col_cycle(s,i,j)
    t = row_flip(s,z) if pre else s
    out = col_flip(t,i,j)
    assert set(cycle(out)) == set(z) | set(w)
    return out,pre


def check(n):
    layers = defaultdict(list)
    for s in squares(n):
        layers[len(cycle(s))].append(s)
    size = sum(map(len,layers.values()))
    assert size=={3:12,4:576,5:161280}[n]
    mass = defaultdict(lambda:F(1))
    tilt = defaultdict(lambda:F(1))
    counts = Counter()
    high = F(0)
    total = F(0)
    for a in sorted(layers):
        for s in layers[a]:
            p,q = mass.pop(s,F(1)), tilt.pop(s,F(1))
            assert p <= F(n*(n-1),(n-a+1)*(n-a+2))
            assert q <= n**4
            if a==n:
                high = max(high,p)
                total += p
                continue
            z = cycle(s)
            for i in z:
                for j in set(range(n))-set(z):
                    y,pre = step(s,i,j)
                    counts[pre]+=1
                    mass[y]+=p/(a*(n-a))
                    tilt[y]+=2*q/(a*(n-a))
                    back = col_flip(y,i,j)
                    assert (row_flip(back,cycle(back)) if pre else back)==s
    assert not mass and not tilt and total==size
    print(n,size,len(layers[n]),counts[False],counts[True],high,flush=True)


def inverse_check(n,rng):
    # Form a square with a Hamiltonian pair by randomized forward moves.
    s=tuple(tuple((i+j)%n for j in range(n)) for i in range(n))
    for _ in range(4*n):
        a,b=rng.sample(range(n),2)
        p=list(s)
        rest=[x for i,x in enumerate(s) if i not in (a,b)]
        t=(s[a],s[b],*rest)
        p[a],p[b]=row_flip(t,cycle(t,rng.randrange(n)))[:2]
        s=tuple(p)
    while len(cycle(s))<n:
        z=cycle(s)
        s,_=step(s,rng.choice(z),rng.choice(sorted(set(range(n))-set(z))))
    bounds=Counter()
    for i in range(n):
        for j in range(n):
            if i==j or 1 in col_cycle(s,i,j):
                continue
            t=col_flip(s,i,j)
            z=cycle(t)
            if i not in z or j in z:
                continue
            for u in (t,row_flip(t,z)):
                assert step(u,i,j)[0]==s
                bounds[len(z)]+=1
    assert all(cnt<=2*a for a,cnt in bounds.items())
    return sum(bounds.values())


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    print('n labeled terminal direct preflip max_terminal_mass')
    for n in (3,4,5):
        check(n)
    rng=Random(20261215)
    print('seeded terminal inverse checks, n = 6 to 30')
    print('inverse arcs',sum(inverse_check(n,rng) for n in range(6,31) for _ in range(4)))
