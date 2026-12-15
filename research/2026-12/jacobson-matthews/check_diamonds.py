"""Check partial cube commutations and involutions for every improper state up to n=4."""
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
    def vertex(x):
        i=x.index(-1)
        return triples[i]
    def frame(x):
        c=vertex(x)
        return tuple(tuple(b[j] for b,v in zip(triples,x) if v==1 and all(b[l]==c[l] for l in range(3) if l!=j)) for j in range(3))
    base={x:frame(x) for x in G if -1 in x}
    def move(x,f,t):
        a=vertex(x)
        b=tuple(f[i][t>>i&1] for i in range(3))
        u=base[x]
        z=sum((1<<(2-i))*u[i].index(b[i]) for i in range(3))
        y=G[x][z]
        if y not in base:return None
        assert vertex(y)==b
        g=tuple(pair if pair[t>>i&1]==a[i] else pair[::-1] for i,pair in enumerate(base[y]))
        return y,g
    valid=diam=0
    for x,f in base.items():
        for i in range(8):
            y=move(x,f,i)
            if y is None:continue
            valid+=1
            assert move(*y,i)==(x,f)
            for bit in [1,2,4]:
                j=i^bit
                z=move(*y,j)
                if z is None:continue
                w=move(x,f,j)
                assert w is not None and move(*w,i)==z
                diam+=1
    print(n,len(base),valid,diam)
for n in [3,4]:check(n)
