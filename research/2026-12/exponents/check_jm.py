"""Run python3 check_jm.py. Exhaustive checks using integer and rational arithmetic."""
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
    A={x for x in G if -1 not in x}
    assert len(A)=={2:2,3:12,4:576}[n]
    chords=0
    for x in A:
        rows=[[k for a,(i,j,k) in zip(x,triples) if i==r and a] for r in range(n)]
        for i in range(n):
            for j in range(i):
                perm=dict(zip(rows[i],rows[j]))
                while perm:
                    d=0
                    u=next(iter(perm))
                    while u in perm:
                        u=perm.pop(u)
                        d+=1
                    chords+=2*d*(d-2)
    assert chords==4*(len(G)-len(A))
    print(n,len(G),len(A),chords,'chord and degree checks passed')
    # Exact transition denominator for the small path checks.
    # Common denominator per step is 2*lcm(D,8) with D the proper degree.
    from math import lcm
    den=2*lcm(n*n*(n-1),8)
    # Direct enumeration of all stationary trajectories with n consecutive observations.
    volume=sum(map(len,G.values()))
    labels={x:i for i,x in enumerate(G)}
    proper=[x in A for x in G]
    transitions=[]
    for x in G:
        row=Counter(G[x])
        row[x]+=len(G[x])
        transitions.append([(labels[y],v*(den//(2*len(G[x])))) for y,v in row.items()])
    factor=lcm(*range(1,n+1))
    mass=[0]*len(G)
    def paths(x,p,seen,t):
        if proper[x]:seen=seen+(x,)
        if t==1:
            if seen:
                w=p*(factor//len(seen))
                for a in seen:mass[a]+=w
            return
        for y,c in transitions[x]:paths(y,p*c,seen,t-1)
    for x in G:paths(labels[x],len(G[x]),(),n)
    # Independent reverse check. counts[t][x][j] counts weighted paths with
    # j proper visits during the t steps after x (excluding the initial x).
    counts=[[[1] for x in G]]
    for t in range(1,n):
        h=[[0]*(t+1) for x in G]
        for i,row in enumerate(transitions):
            for y,w in row:
                for a,u in enumerate(counts[-1][y]):
                    h[i][a+proper[y]]+=w*u
        counts.append(h)
    freq=Counter()
    for x in A:
        j=labels[x]
        fx=sum(F(v*u,1+a+b) for i in range(n)
               for a,v in enumerate(counts[i][j]) for b,u in enumerate(counts[n-1-i][j]))/(n*den**(n-1))
        q=F(mass[j],volume*den**(n-1)*factor)
        assert q/(64*fx)==F(n*len(G[x]),64*volume)
        freq[q]+=1
    print('path identity passed, uncorrected mass and multiplicities',freq)
for n in range(2,5): check(n)
