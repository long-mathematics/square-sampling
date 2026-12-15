"""Exact local reachability checks at order four via the original signed cube rule."""
from itertools import permutations, product
from collections import defaultdict,Counter
from functools import lru_cache
n=4
def idx(i,j,k):return 16*i+4*j+k
coords=list(product(range(n),repeat=3))

def graph():
    root=tuple(int((i+j)%n==k) for i,j,k in coords)
    G={}
    todo=[root]
    while todo:
        x=todo.pop()
        if x in G:continue
        out=set()
        for a in range(64):
            if x[a]!=(-1 if -1 in x else 0): continue
            p=coords[a]
            cand=[[q for q in range(n) if x[idx(*p[:t],q,*p[t+1:])]==1] for t in range(3)]
            for q in product(*cand):
                y=list(x)
                for c in product((0,1),repeat=3):
                    y[idx(*((p,q)[b][i] for i,b in enumerate(c)))]+=(-1)**sum(c)
                z=tuple(y)
                out.add(z)
                if z not in G:todo.append(z)
        G[x]=out
    assert len(G)==7488
    return G

def records():
    R=list(permutations(range(n)))
    for red in product(R,repeat=4):
        # red[j] is the whole column at j, the first two positions red.
        M=tuple(tuple(x[i] for x in red) for i in range(4))
        bad=[i for i in range(4) if len(set(M[i]))!=n]
        if bad and (len(bad)!=2 or bad[0]>=2 or bad[1]<2 or len(set(M[bad[0]]))!=3):continue
        H=tuple(frozenset(x[:2]) for x in red)
        base=tuple(int(M[i][j]==k) for i,j,k in coords)
        if not bad:
            yield H,None,{base}
        else:
            c,e=bad
            u,=set(range(n))-set(M[c])
            v,=set(range(n))-set(M[e])
            assert M[c].count(v)==M[e].count(u)==2
            codes=set()
            for j in range(n):
                if M[c][j]!=v and M[e][j]!=u:continue
                a=list(base)
                for i,k,d in [(c,v,-1),(c,u,1),(e,v,1),(e,u,-1)]:
                    a[idx(i,j,k)]+=d
                codes.add(tuple(a))
            yield H,(u,v),codes

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    G=graph()
    data=list(records())
    occ=defaultdict(set)
    for H,d,C in data:
        assert C<=G.keys()
        occ[H].update(C)
    # For every encoding verify a bounded cube path to some code of every next support.
    # Reverse breadth-first search from all codes of each target.
    needs=defaultdict(set)
    for H,d,C in data:
        for j,A in enumerate(H):
            for a in ([d[1]] if d else A):
                if a not in A:continue
                for b in set(range(4))-A:
                    W=H[:j]+((A-{a})|{b},)+H[j+1:]
                    needs[W].update(C)
    hist=Counter()
    for H,starts in needs.items():
        left=set(starts)
        seen=set()
        fr=occ[H].copy()
        steps=0
        while left:
            assert fr and steps<=16
            hist[steps]+=len(left&fr)
            left-=fr
            seen.update(fr)
            if left:fr=set().union(*(G[x] for x in fr))-seen
            steps+=1
    print('signed states',len(G),'temporary tables',len(data),'support targets',len(needs))
    print('shortest cube distances',sorted(hist.items()))
    print('All checks passed.')
