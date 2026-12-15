"""Rational implementation of the ordering subroutine in the research draft.
Supply fields in units of inverse raw labels, e.g. centered residual means
divided by sigma^2, and values in centered raw units. No floats enter the law.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from collections import Counter
from math import factorial, perm, prod
from secrets import randbelow

DEG = 11

def partitions(n, upper):
    if n==0:
        yield ()
    else:
        for d in range(min(n,upper),0,-1):
            for rest in partitions(n-d,d):
                yield (d,)+rest

def terms(j):
    for lam in partitions(j,j):
        den=prod(factorial(d) for d in lam)*prod(factorial(m) for m in Counter(lam).values())
        yield lam, factorial(j)//den

BASIS = [list(terms(j)) for j in range(DEG+1)]

def distinct_power_sums(x):
    ps=[sum(a**j for a in x) for j in range(DEG+1)]
    @lru_cache(None)
    def total(lam):
        if not lam:
            return 1
        if len(lam)>len(x):
            return 0
        d, tail=lam[0],lam[1:]
        # Unrestricted first index, then subtract each possible collision.
        v=ps[d]*total(tail)
        for i,h in enumerate(tail):
            new=tuple(sorted(tail[:i]+(h+d,)+tail[i+1:],reverse=True))
            v-=total(new)
        return v
    answer={lam:total(lam) for parts in BASIS for lam,_ in parts}
    total.cache_clear()
    return answer

def moments(x,y):
    m=len(x)
    assert m==len(y)
    dx,dy=distinct_power_sums(x),distinct_power_sums(y)
    return [sum((F(c,perm(m,len(lam)))*dx[lam]*dy[lam]
                 for lam,c in parts if len(lam)<=m), F(0)) for parts in BASIS]

def logmean(x,y):
    # Formal log of an exponential generating function.
    if not x:
        return F(0)
    avg=F(sum(y),len(y))
    mom=moments(x,[t-avg for t in y])
    a=[q/factorial(i) for i,q in enumerate(mom)]
    b=[F(0)]
    for j in range(1,DEG+1):
        b.append(a[j]-sum((i*b[i]*a[j-i] for i in range(1,j)),F(0))/j)
    return avg*sum(x)+sum(b)

def exp_rat(x,k):
    # Positive rational approximation (relative error at most k^-3).
    power=1
    while abs(x)*2>power:
        power*=2
    y=F(x,power)
    a=t=F(1)
    j=0
    while True:
        j+=1
        t=t*y/j
        a+=t
        if abs(t)*16*power*k**3<=1:
            return a**power

def choices(x,y,k):
    if len(x)==1:
        return [F(1)]
    weights=[exp_rat(y[0]*a+logmean(x[:i]+x[i+1:],y[1:]),k)
             for i,a in enumerate(x)]
    return [v/sum(weights) for v in weights]

def order(x, y, sigma2, forced=None, draw=randbelow):
    """Draw a permutation and return it with its exact rational probability.
    Pass forced to evaluate instead. Values must all be distinct.
    """
    k=len(x)
    assert k==len(y) and len(set(x))==k
    x,y=list(map(F,x)),list(map(F,y))
    small=all((b*b*sigma2)**3*k*k<=1 for b in y)
    atom=F(1)
    out=[]
    while x:
        probs=choices(x,y,k) if small else [F(1,len(x))]*len(x)
        if forced is not None:
            i=x.index(forced[len(out)])
        else:
            for i,p in enumerate(probs):
                q=p/sum(probs[i:])
                if draw(q.denominator)<q.numerator:
                    break
        atom*=probs[i]
        out.append(x.pop(i))
        y=y[1:]
    return tuple(out),atom

if __name__=="__main__":
    from decimal import Decimal as D, localcontext
    from random import Random
    for m in range(1,8):
        x=[F(2*i-m,3) for i in range(m)]
        y=[F(i*i-4,31) for i in range(m)]
        got=moments(x,y)
        vals=[sum(a*b for a,b in zip(s,y)) for s in permutations(x)]
        assert all(got[j]==sum(v**j for v in vals)/len(vals) for j in range(DEG+1))
    print("All 84 permutation moments, sizes 1 to 7 through degree 11, agree with brute force.")
    x=[-4,-1,0,2,3]
    y=[F(i,1000) for i in [2,-3,0,4,-5]]
    variance=F(20,3)
    with localcontext() as ctx:
        ctx.prec=60
        def dec(q):return D(q.numerator)/D(q.denominator)
        for k in [5,30,200,2000]:
            for z in map(F,[-13,-1,0,1,2,14]):
                assert abs(dec(exp_rat(z,k))/dec(z).exp()-1)<=D(1)/k**3
        atoms={s:order(x,y,variance,forced=s)[1] for s in permutations(x)}
        assert sum(atoms.values())==1 and min(atoms.values())>0
        true={s:dec(sum(a*b for a,b in zip(s,y))).exp() for s in atoms}
        norm=sum(true.values())
        worst=max(abs((dec(atoms[s])*norm/true[s]).ln()) for s in atoms)
        assert worst<D('0.001')
        print("Exact normalization of all 120 positive rational atoms. Largest toy log error %.6g."%worst)
        s,p=order(x,y,variance,draw=Random(5678).randrange)
        assert p==atoms[s]
        assert order(x,[1]*5,variance,forced=x)[1]==F(1,120)
        print("Fresh draw, reverse atom evaluation and the uniform fallback agree.")
