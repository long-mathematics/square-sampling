"""Exact finite checks for the research note on residual Latin graphs. Python 3.10+."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, factorial

def matchings(G, used=0):
    if not G:
        yield ()
        return
    mask=G[0]&~used
    while mask:
        bit=mask&-mask
        mask-=bit
        for tail in matchings(G[1:],used|bit):
            yield (bit,)+tail

@lru_cache(None)
def count(G):
    if not G[0]:
        return 1
    return sum(count(tuple(x^y for x,y in zip(G,M))) for M in matchings(G))

def crossing(d):
    a,b=(1<<d)-1,(1<<(d//3))-1
    return (a^b|(b<<d),)+(a,)*(d-1)+(((a^b)<<d)|b,)+(a<<d,)*(d-1)

def splice(B,j,m):
    w=len(B)
    G=[mask<<(i*w) for i in range(m) for mask in B]
    for i in range(m):
        G[w*i]^=(1<<(w*i+j))|(1<<(w*((i+1)%m)+j))
    return tuple(G)

def verify(m,entropy):
    B=tuple(15^(1<<j) for j in range(4)) if entropy else crossing(3)
    w=len(B)
    G=splice(B,1,m)
    assert count(G)*3**(m-1)==count(B)**m
    hist={}
    for M in matchings(G):
        bits=[int(M[i*w] == 1<<(w*((i+1)%m)+1)) for i in range(m)]
        assert len(set(bits))==1
        b=bits[0]
        signals=[]
        for i in range(m):
            block=[x>>(i*w) for x in M[w*i:w*(i+1)]]
            if b:
                block[0]=2
            pi=[x.bit_length()-1 for x in block]
            signals.append(int(all(pi[pi[t]]==t for t in range(4))) if entropy else int(pi[0]>=3))
        key=b,sum(signals)
        h=hist.setdefault(key,[0,0])
        h[0]+=1
        h[1]+=count(tuple(x^y for x,y in zip(G,M)))
    for b in [0,1]:
        totals=[sum(h[j] for (a,_),h in hist.items() if a==b) for j in [0,1]]
        assert F(totals[1],count(G))==F(1 if b else 2,3)
        if not entropy:
            assert totals[0]==(8 if b else 12)**m
        for k in range(m+1):
            for j,p in enumerate([F(1,3),F(1,2)]):
                if b and not entropy:
                    p=F(0)
                assert F(hist.get((b,k),[0,0])[j],totals[j])==comb(m,k)*p**k*(1-p)**(m-k)
    print('entropy' if entropy else 'greedy',m,'components, ordered completions',count(G))

def cycles(pi):
    seen=set()
    c=0
    for x in range(len(pi)):
        if x not in seen:
            c+=1
            while x not in seen:
                seen.add(x)
                x=pi[x]
    return c

def tilt(n):
    z=F(2,3)
    def moment(k):
        v=F(1)
        for j in range(1,k+1):
            v*=1+(z-1)/j
        return v
    s=[F(0)]*(n+1)
    for pi in permutations(range(n)):
        v=z**cycles(pi)
        for k in range(n+1):
            if all(x<k for x in pi[:k]):
                s[k]+=v
    for k in range(n+1):
        assert s[k]*comb(n,k)/factorial(n)==moment(k)*moment(n-k)

def cuts():
    # Every subset of at least three rows of every reduced square of order 5.
    n=5
    subsets=[set(x) for s in (1,2) for x in combinations(range(n),s)]
    def extend(R):
        if len(R)==n:
            yield R
            return
        for p in permutations(range(n)):
            if p[0]==len(R) and all(a!=b for row in R for a,b in zip(p,row)):
                yield from extend(R+[p])
    total=0
    for R in extend([tuple(range(n))]):
        total+=1
        def size(A):
            return min(2*sum(row[x] not in Y for row in A for x in X)
                       for X in subsets for Y in subsets if len(X)==len(Y))
        for d in range(3,n+1):
            for A in combinations(R,d):
                bad=sum(size(T)<=2 for T in combinations(A,3))
                assert size(A)*3*comb(d,3)>=4*d*(comb(d,3)-bad)
                if d>3:
                    assert sum(sum(size(T)<=2 for T in combinations(B,3))
                               for B in combinations(A,d-1))==(d-3)*bad
    assert total==56
    print('cut and deletion inequalities on',total,'reduced Latin squares of order 5')


def star_checks():
    # One cubic leaf attached to K_33. The restored matching maps port 0 to j.
    G=(7,7,1|16|32,2|8|32,4|8|16,8|16|32)
    # Leaf right vertices 0,1,2 meet the hub. Leaf vertex 3 has no hub edge.
    # Leaf rows 2,3,4 have one hub neighbor each, row 5 none.
    # Decode the star by transposing the leaf: row 5 was the diagonal exception.
    hist={}
    for M in matchings(G):
        j=next(i for i in range(2,5) if M[i]<8)
        # Classify via the missing-neighbor permutation of the restored cube.
        restored=[j-2]+[next(i-2 for i in range(2,6) if M[i]==1<<k) for k in [3,4,5]]
        pi=[restored[1],restored[2],restored[3],restored[0]]
        typ=all(pi[pi[i]]==i for i in range(4))
        t=hist.setdefault((j,typ),[0,0])
        t[0]+=1
        t[1]+=count(tuple(x^y for x,y in zip(G,M)))
    assert all(hist[j,False][0]==2*hist[j,True][0] and hist[j,False][1]==hist[j,True][1] for j in range(2,5))
    assert count(G)==12*24//6
    def mincut(G):
        n=len(G)
        # For fixed left set, minimize over all right sets independently.
        d=G[0].bit_count()
        best=d
        for s in range(1,(1<<n)-1):
            hits=[sum((x>>j)&1 for i,x in enumerate(G) if s>>i&1) for j in range(n)]
            best=min(best,sum(min(h,d-h) for h in hits))
        return best
    assert mincut(G)==3
    for d in range(3,11):
        for h in range(d,d+3):
            assert mincut(tuple(sum(1<<((i+j)%h) for j in range(d)) for i in range(h)))==d
    # Three-group block at degree four.
    B=[15]*3+[240]*3+[3840]*3
    B+=[3|16|256,4|96|512,8|128|3072]
    assert mincut(B)==4
    # Exhaust all special assignments (ordinary completions have constant multiplicity).
    for d in range(4,1001):
        r=3 if d>=10 else d-1
        b=(d+3)//4 if d>=10 else 1
        a=d-(r-1)*b
        assert a>b and 2*a<=d
        z=0
        hit=0
        for pi in permutations(range(r)):
            t=sum(i==x for i,x in enumerate(pi))
            w=a**t*b**(r-t)
            z+=w
            hit+=w*(pi[0]==0)
        p,q=F(a,d),F(hit,z)
        for u,v in [(F(a-1,a),F(1)),(F(1),1-F(1,b*(r-1)))]:
            def tilt(x):
                return u*x/(u*x+v*(1-x))
            assert tilt(q)>tilt(p)
    print('star products, cuts and conditional biases passed')

if __name__=='__main__':
    for d in range(3,1001):
        k=d//3
        a=d-k
        assert F(a,a*a+k*k)<=F(2,5)
        assert F(k,d-1)-F(k*k,k*k+a*(a-1))>=F(2,15)
    for m in (2,3):
        for entropy in (False,True):
            verify(m,entropy)
    for n in range(2,9):
        tilt(n)
    cuts()
    star_checks()
    print('All checks passed.')
