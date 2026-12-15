"""Integer certificate for the degree-four example. Python 3.10+, standard library."""
from itertools import product

P=((2,0,5,1,3,4),(1,2,0,4,5,3),(4,3,1,5,0,2),(0,1,2,3,4,5))
S=((0,0,0,0,0,1),(0,1,0,0,-1,0),(0,0,0,1,-1,0),(0,0,0,0,0,0))
E=[(i,p[i],d) for p,s in zip(P,S) for i,d in enumerate(s) if d]
H={(i,p[i]) for p,s in zip(P,S) for i in range(6) if not s[i]}

def cycles(a,b):
    inv={y:i for i,y in enumerate(b)}
    left=set(range(len(a)))
    while left:
        i=min(left)
        c=[]
        while i in left:
            c.append(i)
            left.remove(i)
            i=inv[a[i]]
        yield c

def connected(edges,n):
    q=[0]
    seen=set(q)
    adj=[[] for _ in range(2*n)]
    for i,j in edges:
        adj[i].append(j+n)
        adj[j+n].append(i)
    for i in q:
        for j in adj[i]:
            if j not in seen:
                seen.add(j)
                q.append(j)
    return len(seen)==2*n

def build(m):
    # Four short arms (K44 with one edge removed) and four long arms.
    n=2+4*4+4*6*m
    F=[[-1]*n for _ in range(4)]
    off=2
    def put(a,i,j):
        assert F[a][i]<0
        F[a][i]=j
    for a in range(4):
        for h in range(2):
            j=h^(a//2)
            put(a,h,off+(0 if a<2 else 4))
            if a<2:
                for b in range(4):
                    for x in range(4):
                        if b==x==0: put(a,off,j)
                        else: put((a+b)%4,off+x,off+(x+b)%4)
                off+=4
            else:
                for t in range(m):
                    for b in range(4):
                        for x,y in enumerate(P[b]):
                            u=t+S[b][x]
                            if b==0 and u==m:
                                z=j
                            elif 0<=u<m:
                                z=off+6*u+y
                            else:
                                z=off+6*t+P[b][S[b].index(-S[b][x])]
                            put((a+b)%4,off+6*t+x,z)
                off+=6*m
    assert off==n and all(sorted(a)==list(range(n)) for a in F)
    assert all(len(set(c))==4 for c in zip(*F))
    assert connected({(x,y) for p in F for x,y in enumerate(p)},n)
    return [len(list(cycles(F[i],F[j]))) for i in range(4) for j in range(i)]

def fillings(edges,k,L,R):
    """All completions in one label, with left and right vertices already used."""
    if len(set(L))!=len(L) or len(set(R))!=len(R) or len(L)!=len(R):return ()
    def extend(i,U):
        if i==k:
            yield frozenset()
        elif i in L:
            yield from extend(i+1,U)
        else:
            for j in range(k):
                if j not in U and (i,j) in edges:
                    for A in extend(i+1,U|{j}):
                        yield A|{(i,j)}
    return tuple(extend(0,set(R)))

def entry(x,y):
    out=[]
    for color in [1,2]:
        L=[]; R=[]
        for (i,j,d),a,b in zip(E,x,y):
            if (b if d==1 else a)==color:L.append(i)
            if (a if d==1 else b)==color:R.append(j)
        out.append(fillings(H,6,L,R))
    return sum(a.isdisjoint(b) for a in out[0] for b in out[1])

def transfer(f):
    V=[s for s in product(range(3),repeat=5) if all(
        sum(d for (_,_,d),w in zip(E,s) if w==label)==flux
        for label,flux in [(1,f),(2,0)])]
    assert len(V)==31
    return V,[[entry(x,y) for y in V] for x in V]

def times(T,U):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*U)] for row in T]

def cap(x,f):
    return x[0]==f and x[1]==x[2] and x[3]==x[4]

def capped(V,T,f):
    return sum(T[i][j] for i,x in enumerate(V) if cap(x,f)
               for j,y in enumerate(V) if cap(y,f))

def direct(f):
    # One layer with caps and no external edges, except reserved port vertices.
    edges=H|{(4,2),(4,5),(1,5),(3,0)}
    assert len(edges)==23
    A=fillings(edges,6,[5] if f else [],[4] if f else [])
    B=fillings(edges,6,[],[])
    return sum(x.isdisjoint(y) for x in A for y in B)

def hub_check():
    from collections import Counter
    from fractions import Fraction
    # Each matching chooses two hub edges, one at each left hub.
    choices=list(product(range(4),repeat=2))
    choices=[p for p in choices if p[0]//2==p[1]//2]
    freq=Counter()
    for a,b in product(choices,repeat=2):
        if all(x!=y for x,y in zip(a,b)):
            i,j=a[0]//2,b[0]//2
            if i==j==0:assert all(x==1-y for x,y in zip(a,b))
            freq[i,j]+=Fraction(54,108)**(4-2*(i+j))
    coeff=[freq[i,j]/freq[0,0] for i,j in product(range(2),repeat=2)]
    assert coeff==[1,16,16,16]
    print('SS, SL, LS, LL coefficients before q powers',list(map(int,coeff)))
    assert coeff[1]*9**2/2==648

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Use assertions')
    hub_check()
    assert len(H)==19 and connected(H,6)
    assert E==[(5,4,1),(1,2,1),(4,5,-1),(3,5,1),(4,0,-1)]
    for i in range(4):
        for j in range(i):
            drift=[sum(S[i][x]-S[j][x] for x in c) for c in cycles(P[i],P[j])]
            assert all(drift)
            print('colors',i,j,'displacements',drift)
    for m in (1,2,3,16,32,64,256):
        counts=build(m)
        assert max(counts)<=36
        print('m',m,'side',18+24*m,'row-pair cycles',counts)
    short={(i,j) for i in range(4) for j in range(4) if i+j}
    A=fillings(short,4,[],[])
    B=fillings(short,4,[0],[0])
    assert sum(x.isdisjoint(y) for x in A for y in A)==108
    assert sum(x.isdisjoint(y) for x in A for y in B)==54
    for f in (0,1):
        V,T=transfer(f)
        assert capped(V,T,f)==direct(f)
        print('flux',f,'one layer',direct(f))
        for _ in range(4):T=times(T,T)
        if f==0:
            i=V.index((0,)*5)
            print('T0^16[0,0]',T[i][i])
            assert T[i][i]>=297**16
        else:
            print('T1^16 row bound',max(map(sum,T)))
            assert max(map(sum,T))<=263**16
        for t in (16,32,64,128,256):
            print('m',t,'flux',f,'log2 count floor',capped(V,T,f).bit_length()-1)
            T=times(T,T)
    print('All checks passed.')
