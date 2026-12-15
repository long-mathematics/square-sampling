"""Exact discrete transition J of Section 9. Zero-based tuple-of-tuples.
The caller supplies a random.Random or SystemRandom instance. Each call
expects a labeled Latin square whose first two rows form one cycle.
Use canonical() for an orbit key only, not as an extra transition.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from random import Random


def inverse(p):
    a = [0]*len(p)
    for i,x in enumerate(p):
        a[x]=i
    return a


def cycle(s,mark,r=0,t=1):
    inv=inverse(s[t])
    z=[mark]
    while (i:=inv[s[r][z[-1]]])!=mark:
        z.append(i)
    return z


def colcycle(s,i,j):
    inv=inverse([row[j] for row in s])
    z=[0]
    while (r:=inv[s[z[-1]][i]])!=0:
        z.append(r)
    return z


def swaprows(s,z,r=0,t=1):
    T=list(s)
    a,b=list(s[r]),list(s[t])
    for i in z:
        a[i],b[i]=b[i],a[i]
    T[r],T[t]=tuple(a),tuple(b)
    return tuple(T)


def swapcols(s,i,j,z):
    # A column flip can change all rows, so materializing the immutable
    # output here may cost O(n^2). This reference version favors simplicity.
    T=list(s)
    for r in z:
        p=list(T[r])
        p[i],p[j]=p[j],p[i]
        T[r]=tuple(p)
    return tuple(T)


def join(s,mark,i,j):
    z=colcycle(s,i,j)
    pre=1 in z
    if pre:
        s=swaprows(s,cycle(s,mark))
        z=colcycle(s,i,j)
    assert 1 not in z
    return swapcols(s,i,j,z),pre


def split(s,mark,z,a,offset,pre):
    b=len(z)
    j=z[-1-offset]
    i=z[(a-1-offset)%b]
    w=colcycle(s,i,j)
    if 1 in w:
        return None
    u=swapcols(s,i,j,w)
    v=cycle(u,mark)
    if len(v)!=a or i not in v or j in v:
        return None
    if pre:
        u=swaprows(u,v)
    assert join(u,mark,i,j)==(s,pre)
    return u


def reverse(s,rng):
    n=len(s)
    mark=rng.randrange(n)
    while True:
        z=cycle(s,mark)
        # Pass over sizes in descending order. Probability of no choice
        # down through a+1 is m_(a+1)/m_b.
        for a in range(len(z)-1,1,-1):
            if rng.randrange(n-a+2)<2:
                s=split(s,mark,z,a,rng.randrange(a),rng.randrange(2))
                if s is None:
                    return None
                break
        else:
            return s


def forward(s,rng):
    n=len(s)
    mark=rng.randrange(n)
    while len(z:=cycle(s,mark))<n:
        outside=sorted(set(range(n))-set(z))
        s,_=join(s,mark,rng.choice(z),rng.choice(outside))
    return s


def proper_update(s,rng):
    r,t=rng.sample(range(len(s)),2)
    z=cycle(s,rng.randrange(len(s)),r,t)
    return swaprows(s,z,r,t) if rng.randrange(2) else s


def middle(s,rng):
    n=len(s)
    r,t=rng.sample(range(n),2)
    z=cycle(s,rng.randrange(n),r,t)
    q=len(z)
    if rng.randrange(2*n-3)>=2*q-3:
        return None
    if rng.randrange(2*q-3)==0:
        return proper_update(swaprows(s,z,r,t) if rng.randrange(2) else s,rng)
    # Represent the signed state by its positive incidences and one chord.
    edges=[]
    for i,j in zip(z,z[1:]+z[:1]):
        edges.extend([(r,i,s[r][i]),(t,j,s[r][i])])
    l=rng.randrange(2*q)
    arc=(edges+edges)[l:l+2*rng.randrange(1,q-1)+1]
    pos={v:set(enumerate(s[v])) for v in (r,t)}
    for v,i,k in arc:
        pos[v].remove((i,k))
        pos[r+t-v].add((i,k))
    first,x,y=arc[0]
    _,xx,yy=arc[-1]
    chord=(x,yy) if first==r else (xx,y)
    neg=r+t-first
    pos[first].add(chord)
    i,k=chord
    other,=[v for v,row in enumerate(s) if row[i]==k]
    assert other not in (r,t)
    mate=rng.choice([first,other])
    if mate==other:
        pos[other]=set(enumerate(s[other]))
    pos[mate].remove(chord)
    # Orient the chosen available cycle uniformly, preserving the others.
    cols=defaultdict(list)
    syms=defaultdict(list)
    for row in (neg,mate):
        for a,b in pos[row]:
            cols[a].append(b)
            syms[b].append(a)
    assert all(len(es)==2 for es in list(cols.values())+list(syms.values()))
    a=i
    b=rng.choice(sorted(cols[a]))
    new={neg:dict(pos[neg]),mate:dict(pos[mate])}
    while True:
        new[neg][a]=b
        a=sum(syms[b])-a
        new[mate][a]=b
        if a==i:
            break
        b=sum(cols[a])-b
    T=list(s)
    for row,entries in pos.items():
        d=new[row] if row in new else dict(entries)
        T[row]=tuple(d[j] for j in range(n))
    return tuple(T)


def step(y,rng):
    s=reverse(y,rng)
    if s is None:
        return y
    s=middle(s,rng)
    return y if s is None else forward(s,rng)


def canonical(s):
    n=len(s)
    z=cycle(s,0,1,0)
    assert len(z)==n
    def key(p):
        rank=inverse([s[0][i] for i in p])
        return tuple(sorted(tuple(rank[row[i]] for i in p) for row in s[2:]))
    return min(key(z[i:]+z[:i]) for i in range(n))


def valid(s):
    V=set(range(len(s)))
    return all(set(row)==V for row in (*s,*zip(*s)))


def check_reverse(n):
    from merge_check import squares
    H=Counter()
    for s in squares(n):
        z=cycle(s,0)
        if len(z)==n:
            H[s]+=1
        else:
            # n<=5 allows just one join.
            for i in z:
                for j in set(range(n))-set(z):
                    H[join(s,0,i,j)[0]]+=Fraction(1,len(z)*(n-len(z)))
    for s,mass in H.items():
        z=cycle(s,0)
        w=Fraction(1)
        for a in range(2,n):
            for off in range(a):
                for pre in (0,1):
                    if split(s,0,z,a,off,pre) is not None:
                        w+=Fraction(1,a*(n-a))
        assert mass==w
    print('reverse masses',n,len(H),'checked',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    for n in (3,4,5):
        check_reverse(n)
    rng=Random(20261215)
    print('n steps changes middle_probes')
    for n in (3,4,5,6,7,10,17,24,32):
        s=tuple(tuple((i+j)%n for j in range(n)) for i in range(n))
        changes=0
        for _ in range(2000):
            t=step(s,rng)
            assert valid(t) and len(cycle(t,0))==n
            changes+=s!=t
            s=t
            mid=middle(s,rng)
            if mid is not None:
                assert valid(mid)
                u=forward(mid,rng)
                assert valid(u) and len(cycle(u,0))==n
                s=u
        print(n,2000,changes,2000,flush=True)
