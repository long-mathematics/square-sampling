"""Finite rational checks and numerical comparisons. Use Python 3.10+."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial, lgamma, log, pi, prod
from random import Random
from magic_sampler import lines, plan, sample, ways, unrank

# W. Trump, https://www.trump.de/magic-squares/howmany.html, tables A and B
DATA = [(3,9,1),(4,68688,880),(5,579043051200,275305224),
        (6,94590660245399996601600,17753889197660635632)]


def check_fourth():
    for n in range(4, 9):
        labels = [2*i-n+1 for i in range(n)]
        var = F(n*n-1,3)
        mu = F(sum(x**4 for x in labels),n)/var**2
        for c in [[n-1]+[-1]*(n-1), labels, [1,1,-2]+[0]*(n-3)]:
            p = sum(b*b for b in c)
            q = sum(b**4 for b in c)
            exact = F(sum(sum(x*b for x,b in zip(u,c))**4
                          for u in permutations(labels)), factorial(n))/var**2
            pred = (mu*q+4*mu*q/(n-1)+3*(n-mu)*(p*p-q)/(n-1)
                    +6*(2*mu-n)*(2*q-p*p)/((n-1)*(n-2))
                    +(3*n-6*mu)*(3*p*p-6*q)/((n-1)*(n-2)*(n-3)))
            assert exact == pred
    print('Fourth moments: 15 exact tests passed')


def test_sampler():
    for n,a,b in DATA:
        L = lgamma(n*n+1)+log(n)-(n-1)*log(2*pi*n*n*n*(n*n+1)/12)-1
        D = log(2*pi*n*n*(n*n+1)/12)+0.5*log((n-1)**2-int(n%2==0))
        den, _ = plan(n)
        print(n, 'log residuals', round(log(8*a)-L,5),round(log(8*b)-L+D,5),
              'S/M',round(a/b,3),'asymptotic',round(pi*n**5/6,3),
              'baseline mean attempts',round(den/(8*b),3))
    rng = Random(1234)
    for n in (1,3,4):
        for magic in (False, True):
            sq, _ = sample(n,magic,rng.randrange)
            assert sorted(sq) == list(range(1,n*n+1))
            assert all(sum(sq[i] for i in line)==n*(n*n+1)//2 for line in lines(n,magic))
    print('Sample validity: 6 tests passed')


def check_small_tree(n):
    goal = n*(n*n+1)//2
    den, steps = plan(n)
    all_lines = lines(n,True)
    board = [0]*(n*n)
    seen = set()

    def visit(left,depth,den_so_far):
        if depth == len(steps):
            assert not left and den_so_far==den and tuple(board) not in seen
            seen.add(tuple(board))
            return
        line, cells, cap = steps[depth]
        k = len(cells)
        target = goal-sum(board[i] for i in line)
        cnt = ways(left,k,target)
        assert cnt<=cap
        for index in range(cnt):
            use = unrank(left,k,target,index)
            rest = tuple(v for v in left if v not in use)
            for order in permutations(use):
                for j,v in zip(cells,order):
                    board[j]=v
                if all(not all(board[j] for j in l) or sum(board[j] for j in l)==goal for l in all_lines):
                    visit(rest,depth+1,den_so_far*cap*factorial(k))
                for j in cells:
                    board[j]=0
    visit(tuple(range(1,n*n+1)),0,1)
    assert len(seen)==(8 if n==3 else 7040)
    print('Exact enumeration at order',n,len(seen),'squares, each mass 1/'+str(den))


@lru_cache(None)
def weight(x,ysum,r):
    z=F((x-5)*ysum,r)*F(3,20)
    return sum(z**j/factorial(j) for j in range(5))


@lru_cache(None)
def line_probs(vals,ys,r):
    # Multiset of all conditional ordered-line probabilities over position orders
    probs=Counter()
    for jlist in permutations(range(len(vals))):
        pool=list(vals)
        pr=F(1)
        for j in jlist:
            pr*=weight(vals[j],ys[j],r)/sum(weight(v,ys[j],r) for v in pool)
            pool.remove(vals[j])
        probs[pr]+=1
    return probs


def weighted_check():
    # By row and column relabeling every Lo Shu orientation has the same history law.
    a=((8,1,6),(3,5,7),(4,9,2))
    dist=Counter()
    for rr,cc in product(permutations(range(3)),repeat=2):
        grid=[[a[i][j] for j in cc] for i in rr]
        p=Counter({F(1):1})
        while grid and grid[0]:
            vals=tuple(grid[0])
            ys=tuple(sum(col)-5*len(grid) for col in zip(*grid))
            pool=sorted(v for row in grid for v in row)
            cnt=sum(sum(sub)==sum(vals) for sub in combinations(pool,len(vals)))
            nextp=Counter()
            for prob,freq in p.items():
                for lp,count in line_probs(vals,ys,len(grid)).items():
                    nextp[prob*lp/cnt]+=freq*count
            p=nextp
            grid=list(zip(*grid[1:]))
        dist.update(p)
    total=sum(dist.values())
    assert total==36*6*2*2
    # H=128 is used to test the capped identity, not as a universal analytic bound.
    H=128
    f=sum(freq*min(F(1),H*p) for p,freq in dist.items())/total
    g=sum(freq*p*min(F(1),1/(H*p)) for p,freq in dist.items())/total
    assert f==H*g and 0<f<1
    L=2+(H-1).bit_length()
    b=F(1,16*L)
    assert f>=1/L and g*b/f==b/H
    print('Weighted correction:',total,'histories, f =',float(f),'final per-square mass',b/H)


if __name__=='__main__':
    check_fourth()
    weighted_check()
    test_sampler()
    check_small_tree(3)
    check_small_tree(4)
