"""Exact tests of defect inequalities and pivot selection. No third-party packages."""
from collections import Counter
from itertools import product,permutations
from random import Random
from check_strip import cycles

def audit(G,weights,full=True):
    n=len(G); rows=[]; h=Counter()
    for w in product(*G):
        k=len(set(w))
        if k<n-1:continue
        v=1
        for i,b in enumerate(w): v*=weights[i][b]
        if k==n:
            rows.append(w)
            h[None]+=v
        else:
            x,=set(range(n))-set(w)
            y,=[i for i in set(w) if w.count(i)==2]
            h[x,y]+=v
    P=h[None]
    assert P
    for x,y in permutations(range(n),2):
        assert 2*h[x,y]*h[y,x]<=P**2
        for z in set(range(n))-{x,y}:
            assert h[x,y]*h[y,z]<=P*h[x,z]
    choices=set(range(n)); rank={}
    while choices:
        x=min(b for b in choices if all(h[b,c]<=P for c in choices if c!=b))
        rank[x]=len(rank)
        choices.remove(x)
    if not full:return 0
    checked={}
    for M,N in product(rows,repeat=2):
        W=list(M);V=list(N)
        for C in cycles(M,N):
            pick=max(range(len(C)),key=lambda t:rank[M[C[t]]])
            C=[C[(pick-t)%len(C)] for t in range(len(C))]
            j=C[0]
            for pos,l in enumerate(C):
                k=(tuple(W),tuple(V),j,pos)
                assert checked.setdefault(k,(M,N))==(M,N)
                if pos!=0:
                    a,=set(range(n))-set(V)
                    b,=[i for i in set(V) if V.count(i)==2]
                    assert b==M[j] and h[a,b]<=P
                W[l],V[l]=V[l],W[l]
        assert tuple(W)==N and tuple(V)==M
    return len(checked)

def all_cubic(n):
    R=list(permutations(range(n)))
    A=[p for p in R if all(i!=j for i,j in enumerate(p))]
    return {tuple(tuple(sorted((i,x,y))) for i,(x,y) in enumerate(zip(p,q)))
            for p,q in product(A,repeat=2) if all(x!=y for x,y in zip(p,q))}

def jerrum(m):
    # Three chains of K33 minus a port edge, with one source and one sink.
    G=[[] for _ in range(1+9*m)]
    for i in range(3):
        x=1+i*3*m
        G[0].append(x)
        for j in range(m):
            for a in range(3):
                G[x+a]=[x+b for b in range(3) if a or b]
            G[x].append(x+3 if j+1<m else 0)
            x+=3
    return G

def dp(G):
    # Work by used target masks, retaining all single-collision prefixes.
    n=len(G)
    counts={(0,-1):1}
    for N in G:
        out=Counter()
        for (mask,d),v in counts.items():
            for x in N:
                if (mask>>x)&1:
                    if d<0:out[mask,x]+=v
                else:out[mask|1<<x,d]+=v
        counts=out
    P=counts[(1<<n)-1,-1]
    h={((mask^((1<<n)-1)).bit_length()-1,x):v for (mask,x),v in counts.items() if x>=0}
    assert all(h.get((x,y),0)*h.get((y,z),0)<=P*h.get((x,z),0) for x,y,z in permutations(range(n),3))
    return P,sum(counts.values()),max(h.values())

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Use assertions')
    for n in (3,4,5):
        graphs=all_cubic(n)
        rec=sum(audit(G,[[1]*n]*n) for G in graphs)
        print('side',n,'cubic graphs',len(graphs),'pivot records',rec)
    rng=Random(1729)
    for n in range(2,7):
        for _ in range(30):
            G=[sorted({i,*rng.sample(range(n),min(n,3))}) for i in range(n)]
            audit(G,[[rng.randrange(1,30) for _ in G] for _ in G],False)
    print('150 weighted cases passed')
    for m in (1,2,3,4,5):
        P,D,H=dp(jerrum(m))
        assert P==3*2**(5*m)
        print('arm length',m,'P',P,'D',D,'largest defect',H,'max/P',H/P)
    print('All checks passed.')
