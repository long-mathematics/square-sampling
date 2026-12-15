"""Verify the tilted rectangle reduction for all proper states through order four."""
from check_three_rows import F,erase,rows
from check_tilt import factorizations,speed
import numpy as np

def check(n):
    G=((1<<n)-1,)*n
    X=list(factorizations(G))
    R=sorted(set(x[:-2] for x in X))
    idx={x:i for i,x in enumerate(R)}
    B=np.zeros((len(X),len(R)))
    weights=[]
    for i,x in enumerate(X):
        B[i,idx[x[:-2]]]=1
        H=G
        for m in x[:-2]:
            H=erase(H,m)
        weights.append(1/F(H))
    w=np.array(weights)
    assert np.array_equal(w@B,np.ones(len(R)))
    T=np.zeros((len(R),len(R)))
    D=np.zeros((len(X),len(X)))
    for j in range(n-2):
        for z in {r[:j]+r[j+1:] for r in R}:
            H=G
            for m in z:
                H=erase(H,m)
            q=speed(H)/(n-2)
            I=[i for i,r in enumerate(R) if r[:j]+r[j+1:]==z]
            Y=[i for i,x in enumerate(X) if x[:j]+x[j+1:-2]==z]
            assert len(I)==len(rows(H))==w[Y].sum()
            T[np.ix_(I,I)]+=q*(np.eye(len(I))-np.ones((len(I),len(I)))/len(I))
            D[np.ix_(Y,Y)]+=q*(np.diag(w[Y])-np.outer(w[Y],w[Y])/len(I))
    A=w[:,None]*B
    E=D-A@T@A.T
    assert np.linalg.eigvalsh(E)[0]>-1e-10 and np.max(np.abs(E@B))<1e-10
    gap=np.linalg.eigvalsh(T)[1]
    assert gap>0 and np.max(np.abs(T.sum(axis=1)))<1e-10
    print('n=%d squares=%d rectangles=%d gap=%.10f'%(n,len(X),len(R),gap))

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Use assertions')
    for n in (3,4): check(n)
    print('All checks passed.')
