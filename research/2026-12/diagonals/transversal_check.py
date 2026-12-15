"""Independent exact checks for the array estimate. Python 3.10+."""
from itertools import combinations_with_replacement, product, permutations
from math import factorial, perm, comb, log, prod
from fractions import Fraction as F
from collections import Counter

def parts(k):
    if k==0:
        yield ()
        return
    for p in parts(k-1):
        for j in range(len(p)):
            yield p[:j]+(p[j]|(1<<(k-1)),)+p[j+1:]
        yield p+(1<<(k-1),)

def rank2(vs):
    basis={}
    for v in vs:
        while v:
            i=v.bit_length()
            if i not in basis:
                basis[i]=v
                break
            v^=basis[i]
    return len(basis)

def rankp(vs,k,p):
    basis={}
    for v in vs:
        x=[(v>>i)&1 for i in range(k)]
        for j in range(k):
            if x[j]:
                if j in basis:
                    x=[(a-x[j]*b)%p for a,b in zip(x,basis[j])]
                else:
                    u=pow(x[j],-1,p)
                    basis[j]=[(a*u)%p for a in x]
                    break
    return len(basis)

def partition_check(r,k):
    # Every coordinate has one group variable per block. Each sample imposes
    # the zero-sum equation. Rank over a field gives exact counts, including
    # vector spaces over that field. Equality indicator uses partition Mobius.
    pp=list(parts(k))
    count=0
    totals=Counter()
    for xs in combinations_with_replacement(pp,r):
        w=factorial(r)//prod(factorial(t) for t in Counter(xs).values())
        count+=w
        cols=sum(xs,())
        b=k*r-len(cols)
        # Forest for each color, and union component count via binary incidence
        edges=[]
        for bmask in cols:
            root=bmask&-bmask
            h=bmask^root
            while h:
                edges.append(root|(h&-h))
                h^=h&-h
        q=b-rank2(edges)
        N=sum(all(any(m>>i&1 and m>>j&1 for m in ps) for ps in xs)
              for i in range(k) for j in range(i))
        mu=(-1)**b*prod(factorial(m.bit_count()-1) for m in cols)
        for mod,n in [(2,64),(67,67)]:
            rank=rank2(cols) if mod==2 else rankp(cols,k,mod)
            if q<2*r-3:
                assert n**(k-rank)==1+N*(n-1)
            if q==2*r-3:
                assert k-rank<=1
            totals[n]+=w*mu*n**(len(cols)-rank)
    assert count==len(pp)**r
    for n,val in totals.items():
        assert k<=n//(4*r)
        ratio=F(val*n**k,perm(n,k)**r)
        leading=F((-1)**r*comb(k,2),(n-1)**(r-1))
        if k==2:assert ratio==1+leading
        # Display only. No finite big-O constant is assumed.
        err=log(float(ratio))-float(leading)
        print('r,k,n',r,k,n,'tuples',count,'exact ratio',ratio,
              'scaled log error',round(err*n**(2*r-2)/k**3,6))

def cross(n,k):
    # Compare two Latin squares by the word law, then by the 4-array count.
    L=lambda x,y:(x+y)%n
    M=lambda x,y:x^y
    def words(A):
        return Counter(tuple(A(x,y) for x,y in zip(a,b)) for a,b in
            product(permutations(range(n),k),repeat=2))
    X,Y=words(L),words(M)
    rows=[e for e in product(range(n),repeat=4) if L(*e[:2])==M(*e[2:])]
    def recurse(j,avail):
        if j==k:return 1
        return sum(recurse(j+1,tuple(z for z in avail if all(a!=b for a,b in zip(z,x)))) for x in avail)
    matches=recurse(0,rows)
    assert matches==sum(X[w]*Y[w] for w in X)
    assert sum(X.values())==perm(n,k)**2
    print('cross',n,k,'ordered matches',matches,'TV',F(sum(abs(X[w]-Y[w]) for w in X.keys()|Y.keys()),2*perm(n,k)**2))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    for r in (3,4):
        for k in range(2,6 if r==3 else 5):partition_check(r,k)
    for k in range(1,5):cross(4,k)
