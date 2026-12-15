"""Run python3 check_flux.py for the combinatorial checks. Optional --spectrum uses scipy."""
from itertools import product
from collections import Counter, deque, defaultdict
from fractions import Fraction as F

def check(n):
    triples = list(product(range(n), repeat=3))
    initial = tuple(int((i+j)%n == k) for i,j,k in triples)
    def adj(state):
        corners = [-1] if -1 in state else [0]
        for s, a in zip(state, triples):
            if s not in corners:
                continue
            choices = []
            for j in range(3):
                choices.append([b[j] for v,b in zip(state,triples)
                                if v==1 and all(a[h]==b[h] for h in range(3) if h!=j)])
            for b in product(*choices):
                y=list(state)
                for mask in product([0,1], repeat=3):
                    i,j,k = [(b if flag else a)[h] for h,flag in enumerate(mask)]
                    y[(i*n+j)*n+k] += (-1)**sum(mask)
                assert min(y)>=-1 and max(y)<=1 and y.count(-1)<=1
                yield tuple(y)
    G={}
    todo=deque([initial])
    while todo:
        x=todo.popleft()
        if x in G: continue
        G[x]=list(adj(x))
        assert len(G[x])==(8 if -1 in x else n*n*(n-1))
        todo.extend(y for y in G[x] if y not in G)
    assert all(G[y].count(x)==G[x].count(y) for x in G for y in G[x])
    # Build row-pair cycle channels from each proper endpoint.
    proper=[x for x in G if -1 not in x]
    index={x:i for i,x in enumerate(G)}
    pi={x:i for i,x in enumerate(proper)}
    channels=[]
    adj2={x:Counter() for x in G}
    fibers=defaultdict(list)
    for x in proper:
        rows=[[k for a,(i,j,k) in zip(x,triples) if i==r and a] for r in range(n)]
        for i in range(n):
            for j in range(i):
                # edges are (row,column,symbol)
                perm={a:b for b,a in enumerate(rows[j])}
                left=set(range(n))
                while left:
                    c=min(left)
                    e=[]
                    while c in left:
                        left.remove(c)
                        a=rows[i][c]
                        e.append((i,c,a))
                        c=perm[a]
                        e.append((j,c,a))
                    D=len(e)
                    d=D//2
                    def swap(l,h):
                        z=list(x)
                        for t in range(l,l+h):
                            r,u,v=e[t%D]
                            z[(r*n+u)*n+v]=0
                            z[((i+j-r)*n+u)*n+v]=1
                        if 0<h<D:
                            r,u,v=e[l]
                            _,b,a=e[(l+h-1)%D]
                            if r==i:v=a
                            else:u=b
                            z[((i+j-r)*n+u)*n+v]=-1
                            z[(r*n+u)*n+v]=1
                        return tuple(z)
                    y=swap(0,D)
                    if y<x:continue
                    layers=[[x]]+[[swap(l,2*h+1) for l in range(D)] for h in range(1,d-1)]+[[y]]
                    members=[z for layer in layers for z in layer]
                    assert len(set(members))==2+D*(d-2)
                    for z in members:fibers[z].append((len(channels),D if z in (x,y) else 4))
                    channels.append((x,y,d))
                    for h,layer in enumerate(layers):
                        for l,z in enumerate(layer):
                            if d==2:adj2[z][y if h==0 else x]+=D
                            elif h in (0,d-1):adj2[z].update(layers[1 if h==0 else -2])
                            else:
                                adj2[z].update([layer[(l-1)%D],layer[(l+1)%D],
                                    x if h==1 else layers[h-1][(l+1)%D],
                                    y if h==d-2 else layers[h+1][(l-1)%D]])
    for z in G:
        assert Counter(G[z])==adj2[z]
        assert sum(v for _,v in fibers[z])==len(G[z])
        if z not in pi:assert len(fibers[z])==2
    print(n,len(G),len(proper),len(channels),sum(map(len,G.values())), 'OK',flush=True)
    if '--spectrum' not in sys.argv:return
    import numpy as np
    import scipy.sparse as sp
    from scipy.sparse.linalg import eigsh
    def sparse(entries,shape):
        i,j,w=zip(*entries)
        return sp.coo_matrix((np.array(w,dtype=float),(i,j)),shape=shape).tocsr()
    def norm(T):
        return sp.diags(1/np.sqrt(T.sum(1).A1))@T@sp.diags(1/np.sqrt(T.sum(0).A1))
    def gap(T):
        if T.shape[0]<=3:return 1-np.linalg.eigvalsh(T.toarray())[-2]
        return 1-min(eigsh(T,k=2,which='LA',return_eigenvectors=False,tol=1e-10))
    u,v,w=len(G),len(channels),len(proper)
    P=(sp.eye(u)+norm(sparse(((index[x],index[y],1) for x in G for y in G[x]),(u,u))))/2
    M=norm(sparse(((index[x],h,j) for x in G for h,j in fibers[x]),(u,v)))
    N=norm(sparse(((h,pi[z],2*d*(2*d-3)) for h,(x,y,d) in enumerate(channels) for z in [x,y]),(v,w)))
    A=M@N
    g,b,c=gap(P),gap(M@M.T),gap(A.T@A)
    gamma=0.5*np.sin(np.pi/(2*(n-1)))**2
    load=np.zeros(w)
    for x,y,d in channels:
        for z in (x,y):load[pi[z]]+=2*d*(2*d-3)
    alpha=load/(n*n*(n-1)*(2*n-3))
    R=sp.diags(np.sqrt(alpha))
    C=sp.diags(1-alpha)+R@(A.T@A)@R
    assert np.max(abs(C.sum(1).A1-1))<1e-10
    gc=gap(C)
    assert g/(2*n-3)-1e-9<=gc<=24*(n-1)**2*g+1e-9
    print('lazy, channel, biased proper, uniform proper gaps',g,b,c,gc)
    assert g+1e-7>=gamma*b and g<=b+1e-7 and b<=c+1e-7 and g+1e-7>=c/(32*n*n)
    if u>w:
        I=[index[x] for x in G if x not in pi]
        kill=1-eigsh(P[I,:][:,I],k=1,which='LA',return_eigenvectors=False)[0]
        print('killed gap and bound',kill,gamma)
        assert kill>=gamma-1e-7
import sys
for order in range(2,5):check(order)
