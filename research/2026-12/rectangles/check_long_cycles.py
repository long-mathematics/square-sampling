"""Exact finite tests. Run using Python 3.10+ with assertions enabled."""
from itertools import permutations, combinations
from math import comb, factorial
from collections import Counter
from fractions import Fraction as Q

def cycles(p):
    visited=set()
    for i in range(len(p)):
        if i in visited:continue
        c=[]
        while i not in visited:
            visited.add(i)
            c.append(i)
            i=p[i]
        yield tuple(c)

def distance(p):
    return len(p)-len(list(cycles(p)))

def cut_check(n):
    # Normalize x to the identity. Only cycle type matters for the metric test.
    types={}
    for p in permutations(range(n)):
        types.setdefault(tuple(sorted(map(len,cycles(p)))),p)
    tests=0
    for p in types.values():
        k=distance(p)
        for d in range(1,n+1):
            drop=0
            for sub in combinations(range(n),d):
                S=set(sub)
                arrows={i:p[i] for i in range(n) if i not in S}
                R=dict(arrows)
                for v in set(range(n))-set(arrows.values()):
                    z=v
                    while z in arrows:z=arrows[z]
                    R[z]=v
                r=tuple(R[i] for i in range(n))
                assert set(r[i] for i in S)==set(p[i] for i in S)
                delta=k-distance(r)
                assert delta==sum(max(0,len(S.intersection(c))-1) for c in cycles(p))
                drop+=delta
                tests+=1
            assert drop*n*(n-1)>=comb(n,d)*k*d*(d-1)
    print('transposition distance',n,tests)

def donor_check(n,h):
    # Count moves on the first h rows by enumerating all h+1 ordered rows.
    # Test all cycle lengths, including those outside the asymptotic window.
    P=list(permutations(range(n)))
    counts=Counter()
    flow=Counter()
    def rec(rows):
        if len(rows)<h+1:
            for p in P:
                if all(all(u!=v for u,v in zip(p,r)) for r in rows):rec(rows+(p,))
            return
        key=rows[:-1]
        donor=rows[-1]
        counts[key]+=1
        for i,x in enumerate(key):
            inv={v:j for j,v in enumerate(x)}
            for c in cycles(tuple(inv[j] for j in donor)):
                d=len(c)
                new=tuple(donor[j] if j in c else x[j] for j in range(n))
                aux=tuple(x[j] if j in c else donor[j] for j in range(n))
                out=key[:i]+(new,)+key[i+1:]
                assert all(all(u!=v for u,v in zip(aux,r)) for r in out)
                flow[key,out,d]+=d
    rec(())
    marg=Counter()
    for (x,y,d),w in flow.items():
        assert w==flow[y,x,d]
        marg[x]+=w
    assert all(marg[x]==n*h*freq for x,freq in counts.items())
    print('spare row',n,h,len(counts),sum(counts.values()),len(flow),'spare counts',min(counts.values()),max(counts.values()))

def overlap_check(n):
    # H is a fixed cyclic 2-board. Compute the exact first and second
    # moments by both random relabeling and random regular board sampling.
    P=list(permutations(range(n)))
    def mask(edges):return sum(1<<(i*n+j) for i,j in edges)
    matching=[mask(enumerate(p)) for p in P]
    boards={x|y for x,y in combinations(matching,2) if x&y==0}
    shape=[(i,(i+j)%n) for i in range(n) for j in (0,1)]
    H=mask(shape)
    rel=Counter(mask((p[i],q[j]) for i,j in shape) for p in P for q in P)
    N=factorial(n)**2
    assert sum(rel.values())==N
    Y=[Q(sum(w for B,w in rel.items() if A&B==0),N) for A in boards]
    p=Q(sum(not A&H for A in boards),len(boards))
    assert p==sum(Y)/len(Y)
    second=sum(y*y for y in Y)/len(Y)
    assert second==Q(sum(w*sum(not A&(H|B) for A in boards) for B,w in rel.items()),N*len(boards))
    assert sum(w*(B&H).bit_count() for B,w in rel.items())==4*N
    print('overlap',n,'boards',len(boards),'p',p,'relative second moment',second/(p*p))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    for n in range(3,9):cut_check(n)
    for n in [4,5]:overlap_check(n)
    for n,h in [(4,1),(4,2),(4,3),(5,2)]:donor_check(n,h)
