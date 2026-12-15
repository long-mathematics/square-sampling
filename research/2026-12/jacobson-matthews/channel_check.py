"""Verify the same-donor step by actual signed graph reachability, n<=4.
Build all states by the signed cube rule, with no channel assumptions.
"""
from itertools import product, combinations
from collections import defaultdict, deque

def check(n):
    coords = list(product(range(n),repeat=3))
    def idx(i,j,k): return (i*n+j)*n+k
    root = tuple(int((i+j)%n==k) for i,j,k in coords)
    def moves(a):
        start = -1 if -1 in a else 0
        for ix,s in enumerate(a):
            if s!=start: continue
            p=coords[ix]
            options=[]
            for j in range(3):
                options.append([u for u in range(n)
                                if a[idx(*p[:j],u,*p[j+1:])]==1])
            for q in product(*options):
                b=list(a)
                for mask in product([0,1], repeat=3):
                    b[idx(*(point[i] for i,point in enumerate((p,q)[m] for m in mask)))]+=(-1)**sum(mask)
                yield tuple(sorted((p[0],q[0]))),tuple(b)
    graph={}
    todo=deque([root])
    while todo:
        a=todo.popleft()
        if a in graph: continue
        links=defaultdict(set)
        for key,b in moves(a):
            links[key].add(b)
            if b not in graph: todo.append(b)
        graph[a]=links
    assert len(graph)=={2:2,3:66,4:7488}[n]
    total=indirect=dist_max=0
    for a,links in graph.items():
        if -1 not in a: continue
        U,j,s=coords[a.index(-1)]
        for R in range(n):
            if a[idx(R,j,s)]!=1: continue
            key=tuple(sorted((R,U)))
            for h in range(n):
                if a[idx(U,h,s)]!=1: continue
                t,=(b for b in range(n) if a[idx(R,h,b)]==1)
                b=list(a)
                for i,col,z in product([U,R],[j,h],[s,t]):
                    b[idx(i,col,z)]+=(-1)**((i==R)+(col==h)+(z==t))
                target=tuple(b)
                assert target in graph
                total+=1
                indirect+=target not in links[key]
                distances={a:0}
                queue=deque([a])
                while target not in distances:
                    v=queue.popleft()
                    for w in graph[v][key]:
                        if w not in distances:
                            distances[w]=1+distances[v]
                            queue.append(w)
                assert distances[target]<=2*n
                dist_max=max(dist_max,distances[target])
    print('n',n,'states',len(graph),'swaps',total,'indirect',indirect,'max distance',dist_max)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    for n in (2,3,4): check(n)
