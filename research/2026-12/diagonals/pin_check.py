"""Exact finite transition tests for normalized pins, not estimates on asymptotic gaps."""
from itertools import product, permutations
from collections import Counter,defaultdict,deque
from fractions import Fraction as F

def check(n,k):
    coords=list(product(range(n),repeat=3))
    ind={p:i for i,p in enumerate(coords)}
    pins=tuple(ind[(i,i,i)] for i in range(k))
    start=tuple(int((i+j)%n==a) for i,j,a in coords)
    def adj(x):
        neg=-1 if -1 in x else 0
        for ix,v in enumerate(x):
            if v!=neg:continue
            p=coords[ix]
            opt=[[u for u in range(n) if x[ind[p[:i]+(u,)+p[i+1:]]]==1] for i in range(3)]
            for q in product(*opt):
                y=list(x)
                for b in product(range(2),repeat=3):
                    y[ind[tuple((p,q)[b[j]][j] for j in range(3))]]+=(-1)**sum(b)
                yield tuple(y)
    todo=deque([start])
    seen=set()
    D={}
    while todo:
        x=todo.popleft()
        if x in seen:continue
        seen.add(x)
        ys=list(adj(x))
        if all(x[i]==1 for i in pins):D[x]=ys
        todo.extend(y for y in ys if y not in seen)
    assert len(seen)=={3:66,4:7488}[n]
    def permmap(ps):
        return tuple(ind[tuple(ps[j][p[j]] for j in range(3))] for p in coords)
    group=[permmap(ps) for ps in product([tuple(range(k))+p for p in permutations(range(k,n))],repeat=3)]
    def change(x,mp):return tuple(x[i] for i in mp)
    orbit={}
    for x in D:
        if x in orbit:continue
        orb={change(x,a) for a in group}
        y=min(orb)
        for z in orb:orbit[z]=y
    assert orbit.keys()==D.keys()
    flow=defaultdict(Counter)
    kernel={}
    mass=Counter()
    for x,ys in D.items():
        o=orbit[x]
        deg=len(ys)
        row=Counter({o:F(1,4)})
        for y in ys:row[orbit.get(y,o)]+=F(1,4*deg)
        for j in range(k):
            triples=[p for v,p in zip(x,coords) if v==1 and all(u>=k or u==j for u in p)]
            for p in triples:
                ps=[]
                for u in p:
                    a=list(range(n))
                    a[u],a[j]=a[j],a[u]
                    ps.append(a)
                z=change(x,permmap(ps))
                assert z in D
                row[orbit[z]]+=F(1,2*k*len(triples))
        assert sum(row.values())==1
        if o in kernel:assert kernel[o]==row
        kernel[o]=row
        mass[o]+=deg
        for q,w in row.items():flow[o][q]+=w*deg
    assert all(w==flow[q][o] for o,r in flow.items() for q,w in r.items())
    a=set()
    todo=deque([next(iter(flow))])
    while todo:
        o=todo.popleft()
        if o not in a:
            a.add(o)
            todo.extend(flow[o])
    assert len(a)==len(flow)
    print('n,k',n,k,'signed',len(seen),'pinned',len(D),'orbits',len(a),'directed entries',sum(map(len,flow.values())),'reversible and connected')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    for n in [3,4]:
        for k in [1,2]:check(n,k)
