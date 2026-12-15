"""Integer certificate for the path-length drift. Standard Python 3.10+."""
from itertools import permutations
import sys
def dist(i,j):return (i^j).bit_count()
cliques=[(i,) for i in range(8)]+[(i,j) for i in range(8) for j in range(i) if dist(i,j)==1]
cliques=[tuple(sorted(c)) for c in cliques]
def images():
    for p in permutations(range(3)):
        for j in range(8):
            yield tuple(j^sum(((i>>a)&1)<<p[a] for a in range(3)) for i in range(8))
maps=[{c:tuple(sorted(m[i] for i in c)) for c in cliques} for m in images()]
def canon(s):
    return min(tuple(m[c] for c in s) for m in maps)
def extensions(s):
    for c in cliques:
        if not s or all(any(dist(i,j)>=2 for j in s[-1]) for i in c):
            yield s+(c,)
def normalize(s):
    # Newest layers first, compute height from noncommuting newer letters.
    out=[]
    for c in s:
        for i in c:
            j=max((h+1 for h,d in enumerate(out) if any(dist(i,x)!=1 for x in d)),default=0)
            if j==len(out):out.append([])
            out[j].append(i)
    return tuple(tuple(sorted(l)) for l in out)
def transitions(s,k):
    for i in range(8):
        if s and i in s[0]:
            def kill(w):
                a=(tuple(t for t in w[0] if t!=i),)+w[1:]
                return canon(normalize(a)[:k])
            yield -1,sorted({kill(w) for w in extensions(s)}) if len(s)==k else [kill(s)]
        else:
            yield 1,[canon(normalize(((i,),)+s)[:k])]
def bound(k):
    states={()}
    for _ in range(k):
        states|={canon(w) for s in states for w in extensions(s)}
    states=sorted(states)
    nums={s:i for i,s in enumerate(states)}
    graph=[[(d,[nums[t] for t in a]) for d,a in transitions(s,k)] for s in states]
    scale=10**8
    v=[0]*len(states)
    for it in range(100):
        w=[sum(d*scale+max(v[j] for j in a) for d,a in row) for row in graph]
        cap=max(y-8*x for x,y in zip(v,w))
        if it%20==19:print(k,len(states),it+1,cap,8*scale,cap/(8*scale),flush=True)
        v=[(y-w[0])//8 for y in w]
    return cap,8*scale
if __name__=='__main__':
    for k in map(int,sys.argv[1:] or ["3"]):
        p,q=bound(k)
        if k==3:assert p*100000<=61928*q
