"""Finite checks of the cubic path encoding and one-row spectral identities.
Run with Python 3.10+ and NumPy. No data files or network needed.
"""
from itertools import permutations
from collections import Counter
from functools import lru_cache
from math import factorial
import numpy as np

def erase(G, m):
    return tuple(x ^ (1<<y) for x,y in zip(G,m))

@lru_cache(None)
def rows(G):
    return [p for p in permutations(range(len(G))) if all(x>>y&1 for x,y in zip(G,p))]

@lru_cache(None)
def F(G):
    return 1 if not G[0] else sum(F(tuple(sorted(erase(G,x)))) for x in rows(G))

def cycles(M,N):
    unseen=set(range(len(M)))
    while unseen:
        i=min(unseen)
        C=[]
        while i in unseen:
            C.append(i)
            unseen.remove(i)
            i=N.index(M[i])
        if len(C)>1:
            yield C

def check_paths(G):
    # Verify that all complementary words satisfying the one-defect rule
    # admit a signed completion with a resolving pair inside the triple.
    n=len(G)
    words=set()
    checked={}
    for M in rows(G):
        w=F(tuple(sorted(erase(G,M))))
        U=rows(erase(G,M))[0]
        V=rows(erase(erase(G,M),U))[0]
        assert w==2**len(list(cycles(U,V)))
        for N in rows(G):
            red=list(M)
            active=[0]*n
            for C in cycles(M,N):
                j=C[0]
                for pos,h in enumerate(C[1:],1):
                    W=red.copy()
                    W[j]=M[j]
                    T=tuple((a if bit else b) for a,b,bit in zip(M,N,active))
                    assert W==[b if bit else a for a,b,bit in zip(M,N,active)]
                    key=(tuple(W),T,j,pos)
                    assert checked.setdefault(key,(M,N))==(M,N)
                    words.add(T)
                    assert red[j]==N[h]
                    red[j],red[h]=red[h],red[j]
                    active[h]=1
                active[j]=1
            assert tuple(red)==N
    defective=0
    for W in words:
        freq=Counter(W)
        if len(freq)==n: continue
        defective+=1
        v,=[x for x in freq if freq[x]==2]
        u,=set(range(n))-set(freq)
        H=erase(G,W)
        # Independent brute-force enumeration of a blue row that is a permutation.
        A=rows(H)[0]
        B=tuple(x.bit_length()-1 for x in erase(H,A))
        assert Counter(B)==Counter(range(n))+Counter([u])-Counter([v])
        j=W.index(v)
        red=list(W)
        red[j]=u
        assert sorted(red)==list(range(n))
        # The signed correction at j is +v-u in B and +u-v in W.
        # If improper its negative has a positive mate in the corrected red row.
        assert B[j]!=v
        if B[j]!=u:
            assert A[j]==u or not (G[j]>>u&1)
    return len(checked),defective

def link(G,explicit=True):
    R=rows(G)
    index={x:i for i,x in enumerate(R)}
    B=np.zeros((len(R),len(R)))
    for i,M in enumerate(R):
        H=erase(G,M)
        for N in rows(H):
            B[i,index[N]]=F(tuple(sorted(erase(H,N))))
    w=B.sum(1)
    d=G[0].bit_count()
    assert sum(w)==F(tuple(sorted(G))) and np.array_equal(B,B.T)
    K=B/np.sqrt(w[:,None]*w[None,:])
    lam=np.linalg.eigvalsh(K)
    assert abs(lam[0]+1/(d-1))<1e-9
    pred=max(1/(d-1),(1+(d-1)*lam[-2])/d)
    if explicit:
        # Build conditional expectations directly on the whole factorization space.
        def enum(H):
            if not H[0]:
                yield ()
                return
            for M in rows(H):
                for Z in enum(erase(H,M)):
                    yield (index[M],)+Z
        X=np.array(list(enum(G)))
        C=np.zeros((len(X),len(X)))
        for a in X.T:
            C+=(a[:,None]==a[None,:])/(w[a,None]*d)
        assert abs(np.linalg.eigvalsh(C)[-2]-pred)<1e-9
    print('n=%d d=%d matchings=%d F=%d lambda2=%.9f projection=%.9f' %
          (len(G),d,len(R),sum(w),lam[-2],pred))

    return lam[-2]

def all_cubic(n):
    full=((1<<n)-1,)*n
    # Column and symbol relabeling puts any chosen first matching on the diagonal.
    I=tuple(range(n))
    H=erase(full,I)
    return {tuple((1<<i)|(1<<a)|(1<<b) for i,(a,b) in enumerate(zip(A,B)))
            for A in rows(H) for B in rows(erase(H,A))}

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Use assertions')
    for n in (3,4,5):
        boards=all_cubic(n)
        out=[check_paths(G) for G in boards]
        print('n=%d cubic boards=%d path records=%d defective complements=%d' %
              (n,len(boards),sum(a for a,b in out),sum(b for a,b in out)))
    for n in range(3,7):
        for d in range(3,n+1):
            G=tuple(sum(1<<((i+j)%n) for j in range(d)) for i in range(n))
            link(G,n<=4)

def star(A,B,d):
    # Last left vertex of A joined to last right vertex of B, in natural port order.
    n=len(A)-1
    h=len(B)-1
    I=[i for i in range(n+1) if (A[n]>>i)&1]
    J=[j for j in range(h+1) if (B[j]>>h)&1]
    assert len(I)==len(J)==d
    return A[:-1]+tuple(((q&((1<<h)-1))<<(n+1)) |
                        ((1<<I[J.index(j)]) if j in J else 0) for j,q in enumerate(B))

def heat_gap(G,d):
    def fac(G):
        if not G[0]:
            yield ()
        else:
            for M in rows(G):
                for f in fac(erase(G,M)):
                    yield (M,)+f
    X=list(fac(G))
    # d=4. Holding one row frozen is the three-row heat bath.
    assert d==4
    # Nonzero eigenvalues from the Gram matrix of normalized frozen-row indicators.
    idx={x:i for i,x in enumerate(rows(G))}
    a=len(idx)
    Z=np.zeros((len(X),d*a))
    for i,x in enumerate(X):
        for j,M in enumerate(x):
            Z[i,j*a+idx[M]]=1
    Z/=np.linalg.norm(Z,axis=0)
    return 1-np.linalg.eigvalsh(Z.T@Z/d)[-2]

def verify_star():
    for d in (3,4):
        A=((1<<d)-1,)*d
        B=tuple(((1<<(d+1))-1)^(1<<i) for i in range(d+1)) if d==3 else A
        H=star(A,B,d)
        assert F(tuple(sorted(H)))*factorial(d)==F(A)*F(B)
        a,b,h=(link(g,False) for g in (A,B,H))
        assert abs(max(a,b)-h)<1e-9
        if d==4:
            x=heat_gap(A,d)
            y=heat_gap(H,d)
            assert abs(x-y)<1e-9
            print('degree four star heat gaps',round(x,9),round(y,9))

if __name__=='__main__':
    verify_star()
    print('All checks passed.')
