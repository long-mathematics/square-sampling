"""Exact finite checks for the pointwise completion and weighted switch note.
Standard Python 3.10+. No assumption about asymptotic errors is tested.
"""
from collections import Counter, defaultdict, deque
from itertools import permutations, combinations, product
from math import factorial
from fractions import Fraction
from functools import lru_cache

def rectangles(n):
    allbits=(1<<n)-1
    P=list(permutations(range(n)))
    @lru_cache(None)
    def choices(b):
        return tuple(p for p in P if all(not ((1<<a)&u) for a,u in zip(p,b)))
    def add(b,p): return tuple(u|(1<<a) for a,u in zip(p,b))
    @lru_cache(None)
    def count(b):
        if b[0]==allbits: return 1
        return sum(count(tuple(sorted(add(b,p)))) for p in choices(b))
    def gen(h,x=(),b=(0,)*n,fixed=False):
        if h==0: yield x,b
        else:
            for p in ([P[0]] if fixed and not x else choices(b)):
                yield from gen(h-1,x+(p,),add(b,p),fixed)
    L=count((0,)*n)
    assert L=={3:12,4:576,5:161280,6:812851200}[n]
    for h in range(1,min(n-1,3)+1):
        hist=Counter()
        for x,b in gen(h,fixed=True):
            hist[count(tuple(sorted(b)))]+=factorial(n)
        assert sum(f*w for f,w in hist.items())==L
        print('n,h',n,h,'tuples',sum(hist.values()),'min,max completions',min(hist),max(hist),
              'max/min',Fraction(max(hist),min(hist)),flush=True)
        if n>5: continue
        F=Counter()
        flow=Counter()
        for x,b in gen(h):
            F[b]+=1
            for p in x:
                for i,j in combinations(range(n),2):
                    if b[i]&(1<<p[j]) or b[j]&(1<<p[i]): continue
                    d=(1<<p[i])|(1<<p[j])
                    c=list(b);c[i]^=d;c[j]^=d
                    flow[b,tuple(c)]+=1
        for (b,c),f in flow.items():
            assert 0<f==flow[c,b]<=min(F[b],F[c])
        mass={b:f*count(tuple(sorted(b))) for b,f in F.items()}
        assert sum(mass.values())==L
        for b,c in flow:
            a=min(1,Fraction(mass[c],mass[b]))
            assert a*mass[b]==min(mass[b],mass[c])
        print('  supports',len(F),'directed lifted switch pairs',len(flow),flush=True)

def signed(n):
    triples=list(product(range(n),repeat=3))
    def key(i,j,k): return (i*n+j)*n+k
    def cube(x,p,q):
        b=list(x)
        for a in product((0,1),repeat=3):
            ijk=[(p,q)[a[t]][t] for t in range(3)]
            b[key(*ijk)]+=(-1)**sum(a)
        return tuple(b)
    def moves(x):
        for s,v in enumerate(x):
            if v!=(-1 if -1 in x else 0): continue
            p=triples[s]
            for q in product(*[[t for t in range(n) if x[key(*p[:i],t,*p[i+1:])]==1]
                               for i in range(3)]):
                yield tuple(sorted((p[0],q[0]))),cube(x,p,q)
    x=tuple(int((i+j)%n==k) for i,j,k in triples)
    g={};todo=deque([x])
    while todo:
        x=todo.popleft()
        if x in g: continue
        g[x]=defaultdict(set)
        for rs,y in moves(x):
            g[x][rs].add(y)
            if y not in g:todo.append(y)
    total=need=longest=0
    for s in g:
        if -1 in s:continue
        row=[[next(k for k in range(n) if s[key(i,j,k)]) for j in range(n)] for i in range(n)]
        for i in range(n):
            for p,q in combinations(range(n),2):
                u,v=row[i][p],row[i][q]
                a=next(t for t in range(n) if row[t][q]==u)
                b=next(t for t in range(n) if row[t][p]==v)
                x=cube(s,(i,q,u),(a,p,v))
                assert x in g[s][tuple(sorted((i,a)))]
                total+=1
                need+=a!=b
                dist={x:1};todo=deque([x])
                while todo:
                    y=todo.popleft()
                    if -1 not in y:break
                    for z in g[y][tuple(sorted((a,b)))]:
                        if z not in dist:dist[z]=dist[y]+1;todo.append(z)
                assert -1 not in y and dist[y]<=n+1
                longest=max(longest,dist[y])
                for r,j in product(range(n),repeat=2):
                    if r in (a,b):continue
                    col=({p:q,q:p}.get(j,j) if r==i else j)
                    assert y[key(r,j,row[r][col])]==1
    print('signed',n,'states',len(g),'transpositions',total,'repairs',need,'max steps',longest,flush=True)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run with assertions enabled.')
    for n in (3,4):signed(n)
    for n in (3,4,5,6):rectangles(n)
