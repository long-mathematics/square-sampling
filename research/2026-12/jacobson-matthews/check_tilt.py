"""Test the reserved-row weights, speed factors and the four-row matrix."""
from check_three_rows import F, rows, erase
from functools import lru_cache
from itertools import permutations, product
import numpy as np

@lru_cache(None)
def W(G):
    if G[0].bit_count()==2:
        return 1
    return sum(W(tuple(sorted(erase(G,m)))) for m in rows(G))

def factorizations(G):
    if not G[0]:
        yield ()
        return
    for m in rows(G):
        for rest in factorizations(erase(G,m)):
            yield (m,)+rest

def speed(G):
    n=len(G)
    R=rows(G)
    defective=sum(len(set(w))==n-1 for w in product(*[
        [i for i in range(n) if x>>i&1] for x in G]))
    # Each near-perfect matching extends in 3 ways, each defective word twice, each permutation n times.
    near=0
    for i in range(n):
        near+=sum(all(G[j]>>a&1 for j,a in zip([k for k in range(n) if k!=i],p))
                  for p in permutations(range(n),n-1))
    assert 2*defective+n*len(R)==3*near
    return len(R)/(len(R)+defective)

def test(G):
    n=len(G)
    d=G[0].bit_count()
    R=rows(G)
    idx={x:i for i,x in enumerate(R)}
    B=np.zeros((len(R),len(R)))
    for i,m in enumerate(R):
        H=erase(G,m)
        for p in rows(H):
            B[i,idx[p]]=W(tuple(sorted(erase(H,p))))
    assert B.sum()==W(G) and np.array_equal(B,B.T)
    w=B.sum(axis=1)
    K=B/np.sqrt(w[:,None]*w[None,:])
    e=np.linalg.eigvalsh(K)
    r=d-2
    alpha=max((1-e[0])/r,(1+(r-1)*e[-2])/r)
    if n<=5:
        check=np.zeros_like(B)
        for X in factorizations(G):
            H=G
            for M in X[:-2]: H=erase(H,M)
            check[idx[X[0]],idx[X[1]]]+=1/F(tuple(sorted(H)))
        assert np.array_equal(check,B)
    print('n=%d d=%d W=%d lambda=%.8f projection=%.8f'%(n,d,W(G),e[-2],alpha))
    if r!=2: return
    speeds=np.array([speed(erase(G,m)) for m in R])
    assert np.max(B)==1
    # Symmetric spectrum of the weighted conditional-variance form.
    p,q=np.where(B)
    t=len(p)
    cost=(speeds[p]+speeds[q])/2
    D=np.diag(cost)
    for ix in (p,q):
        D-=0.5*(ix[:,None]==ix[None,:])*(speeds[ix]/w[ix])[:,None]
    assert np.allclose(D.sum(axis=1),0) and np.allclose(D,D.T)
    b=min(cost.min(),np.linalg.eigvalsh(D)[1])
    assert b>0
    print('  disjoint pairs=%d min speed=%.8f b=%.8f'%(t,speeds.min(),b))
    if n==4:
        # Test on all ordered factorizations, including orientation residuals.
        X=list(factorizations(G))
        weights=np.array([1/F(erase(erase(G,x[0]),x[1])) for x in X])
        labels=np.array([[idx[m] for m in x[:2]] for x in X])
        D=np.zeros((len(X),len(X)))
        for ix in labels.T:
            S=(ix[:,None]==ix[None,:])*np.sqrt(weights[:,None]*weights[None,:])/w[ix,None]
            D+=0.5*speeds[ix,None]*(np.eye(len(X))-S)
        assert abs(np.linalg.eigvalsh(D)[1]-b)<1e-9

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Use assertions")
    for n in range(4,7):
        for d in range(4,n+1):
            test(tuple(sum(1<<((i+j)%n) for j in range(d)) for i in range(n)))
    print('All checks passed.')
