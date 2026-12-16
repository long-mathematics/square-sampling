"""Finite checks for the normal magic square paper. Python 3.10+ and sympy.
Run with python3 audit_polynomial.py (leave assertions enabled).
Toy geometries deliberately exercise identities below the analytic cutoff.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial as fac, perm, comb, prod, log
from random import Random
import sympy as sp
from tilt_check import order as tilt_order
from sympy.matrices.normalforms import smith_normal_form

def enumeration():
    N, u = sp.symbols("N u")
    a = (u + 4*u/(N-1) - 3*(N-u)/(N-1) + 12*(2*u-N)/((N-1)*(N-2))
         - 6*(3*N-6*u)/((N-1)*(N-2)*(N-3)))
    b = (3*(N-u)/(N-1)-6*(2*u-N)/((N-1)*(N-2))+
          3*(3*N-6*u)/((N-1)*(N-2)*(N-3))-3*N**2/(N-1)**2)
    u0 = (9*N**2-21)/(5*(N**2-1))
    assert sp.cancel(a.subs(u,u0)+6*N**2/(5*(N-1)**2)) == 0
    assert sp.cancel(b.subs(u,u0)+6*N*(2*N+3)/(5*(N-1)**2*(N+1))) == 0
    assert sp.limit((12*a.subs(u,u0)+4*N*b.subs(u,u0))/24,N,sp.oo)==-1
    # Mathewson, arXiv:2610.38386v2, Prop. 4.3, (17), A = bb^t.
    # Convert the raw quadratic-form variance to the fourth cumulant.
    rawvar=(N**2-1)/12
    varZ=N*(N+1)/12  # coefficient multiplying P2
    trace2=-N*(N+1)*(2*N+3)/360 + N*(N**2-1)*(5*N+6)/360
    diag2=-N**2*(N+1)**2/120
    assert sp.cancel(diag2/rawvar**2-a.subs(u,u0)) == 0
    assert sp.cancel((trace2-2*varZ**2)/rawvar**2-b.subs(u,u0)) == 0
    print("Rank-one specialization of Mathewson (17): both coefficients agree.")
    for m in range(4,9):
        x = tuple(2*i-m+1 for i in range(m))
        for y in (x,(m-1,)+(-1,)*(m-1),(1,1,-2)+(0,)*(m-3)):
            z = [sum(i*j for i,j in zip(t,y)) for t in permutations(x)]
            var = F(m*m-1,3)
            exact = (F(sum(q**4 for q in z),len(z))-3*F(sum(q*q for q in z),len(z))**2)/var**2
            assert exact == (-F(6*m*m,5*(m-1)**2)*sum(q**4 for q in y)
                              -F(6*m*(2*m+3),5*(m-1)**2*(m+1))*sum(q*q for q in y)**2)
    print("Fourth cumulant: both exact rational coefficients, limit -1 and 15 brute-force checks passed.")
    for n in range(3,13):
        for diag in (0,1):
            def cell(i,j):
                return ([int(i==r) for r in range(n-1)]+[int(j==c) for c in range(n-1)]
                        +[int(i==j),int(i+j==n-1)]*diag)
            C = sp.Matrix([cell(i,j) for i in range(n) for j in range(n)])
            G = C.T*C-sp.ones(C.cols,C.cols)
            assert G.det()==n**(2*n-4)*(((n-1)**2-int(n%2==0))**diag)
            # Span of differences of line vectors. Swaps of consecutive labels realize them.
            D = C-sp.ones(n*n,1)*C[0,:]
            S = smith_normal_form(D,domain=sp.ZZ)
            if not all(abs(S[j,j])==1 for j in range(C.cols)):
                print("Lattice exception:",n,diag,S.diagonal())
                assert n<5 and diag==1
            assert prod(abs(S[j,j]) for j in range(C.cols))==({3:3,4:2}.get(n,1) if diag else 1)
            for i,j in [(0,0),(n//2,n//2),(0,n-1),(0,1)]:
                w=C[n*i+j,:]-sp.ones(1,C.cols)/n
                assert 0 < (w*G.inv()*w.T)[0] <= sp.Rational(6,n)
    print("Gram determinants checked for orders 3 through 12. All lattice checks for n >= 5 passed.")

def normal(n):
    if n==6:
        a=[[35,1,6,26,19,24],[3,32,7,21,23,25],[31,9,2,22,27,20],
           [8,28,33,17,10,15],[30,5,34,12,14,16],[4,36,29,13,18,11]]
    else:
        assert n%4==0
        a=[[n*n-i*n-j if (i%4==j%4 or (i+j)%4==3) else 1+i*n+j
            for j in range(n)] for i in range(n)]
    assert sorted(sum(a,[]))==list(range(1,n*n+1))
    assert set(map(sum,a+list(zip(*a))))=={n*(n*n+1)//2}
    assert all(sum(a[i][j] for i,j in enumerate(p))==n*(n*n+1)//2
               for p in (range(n),reversed(range(n))))
    return a

def groups(n,k):
    d=k*(k-1)
    assert 2*d+k<=n
    def tr(block):
        return [((j,i),(l,h)) for (i,j),(h,l) in block]
    head=[]; tail=[]
    for e in range(k-1):
        r=range(k*e,k*(e+1))
        def block(i,shift):
            return [((i,j+shift),(i+1,j+shift)) for j in r]
        head.extend([block(2*e,0),tr(block(d+2*e,d))])
        tail.extend([block(n-k+e,0),tr(block(n-k+e,0))])
    touched=[p for b in head+tail for pair in b for p in pair]
    assert len(touched)==len(set(touched))
    return head,tail

def mask_counts(diff):
    counts=Counter({0:1})
    for x in diff:
        counts += Counter({s+x:c for s,c in counts.items()})
    return counts

def differences(a,block):
    return tuple(a[i][j]-a[r][c] for (r,c),(i,j) in block)

def swap(a,block,bits):
    for ((r,c),(i,j)),z in zip(block,bits):
        if z:
            a[i][j],a[r][c]=a[r][c],a[i][j]

@lru_cache(None)
def normalizer(N,k):
    a=Counter({0:1})
    step=Counter({d:N-abs(d) for d in range(1-N,N)})
    step[0]+=N*N
    for i in range(k):
        b=Counter()
        for x,c in a.items():
            for y,d in step.items():
                b[x+y]+=c*d
        a=b
    assert sum(a.values())==(2*N*N)**k
    return a[0]

def mark_tests():
    for N in range(2,6):
        for k in (1,2,3):
            z=sum(mask_counts(tuple(a[i+1]-a[i] for i in range(0,2*k,2)))[0]
                  for a in product(range(N),repeat=2*k))
            assert z==normalizer(N,k)
    print("Early copy normalizer: all 12 small exact comparisons passed.")

def path_tests():
    rng=Random(9827)
    total=0
    for n,k in [(6,2),(8,2),(16,3)]:
        root=normal(n)
        head,tail=groups(n,k)
        for test in range(4):
            rr,cc=[rng.sample(range(n),n) for _ in range(2)]
            a=[[root[r][c] for c in cc] for r in rr]
            want=[mask_counts(differences(a,group))[0] for group in tail]
            for bits in product(range(2),repeat=k*len(tail)):
                p=[line[:] for line in a]
                for q,group in enumerate(tail):
                    swap(p,group,bits[k*q:k*(q+1)])
                sums=[0,0]
                for q,group in enumerate(tail):
                    v=q%2
                    i=n-k+q//2
                    sums[v]+=n*(n*n+1)//2-(sum(p[i]) if not v else sum(t[i] for t in p))
                    d=differences(p,group)
                    assert sum(x*z for x,z in zip(d,bits[k*q:k*(q+1)]))==sums[v]
                    assert mask_counts(d)[sums[v]]==want[q]
                total+=1
    print("Cut transfers and multiplicities:",total,"complete mask configurations passed.")

@lru_cache(None)
def subset_counts(pool,k):
    F=[Counter() for _ in range(k+1)]
    F[0][0]=1
    for v in pool:
        for j in range(k,0,-1):
            for a,c in F[j-1].items():
                F[j][a+v]+=c
    return F[k]

def account(actual=False):
    tilted = uniform = 0
    # n=6,K=2,B=4 has no middle step. n=8 also exercises middle transitions.
    rng=Random(234)
    for n in ((8,) if actual else (6,8)):
        N=n*n; k=2; B=4; h=8; g=2
        root=normal(n); head,tail=groups(n,k)
        Z=normalizer(N,k)
        for rep in range(25):
            rr,cc=[rng.sample(range(n),n) for _ in range(2)]
            a=[[root[r][c] for c in cc] for r in rr]
            p=[x[:] for x in a]
            for group in tail:
                swap(p,group,[rng.randrange(2) for _ in group])
            W0=prod(mask_counts(differences(a,t))[0] for t in head)
            W1=prod(mask_counts(differences(a,t))[0] for t in tail)
            R=F(1,2**(k*g)*W0)
            Q=F(1,Z**g)
            pool=set(range(1,N+1))
            for block in head:
                for pair in block:
                    for r,c in pair:
                        pool.remove(p[r][c])
            terms=F(1)
            for j in range(n-k):
                for col in (False,True):
                    line=[p[r][j] if col else p[j][r] for r in range(n)]
                    vals=[v for v in line if v in pool]
                    l=len(vals); m=len(pool)
                    assert sum(line)==n*(N+1)//2
                    cnt=subset_counts(tuple(sorted(pool)),l)[sum(vals)]
                    # An arbitrary positive rational law also obeys the identity.
                    # Use sequential weights x at middle steps, uniform at early steps.
                    order=F(1,fac(l))
                    if j>=B and actual:
                        # Unfilled perpendicular lines have lower index j
                        # for a row step and j+1 for a column step.
                        start=j+int(col)
                        center=F(N+1,2)
                        variance=F(N*N-1,12)
                        fields=[]
                        for t in range(start,n):
                            cross=p[t] if col else [row[t] for row in p]
                            assert [v for v in cross if v in pool]==cross[j:]
                            # Required mean from the already placed entries,
                            # independently verified by reversing the swaps.
                            field=(j*center-sum(cross[:j]))/(n-j)/variance
                            final=a[t] if col else [row[t] for row in a]
                            delta=sum(final[:j])-sum(cross[:j])
                            assert delta==0 or t>=n-k
                            assert field*variance==(F(sum(final[j:])+delta,n-j)-center)
                            fields.append(field)
                        x=[v-center for v in vals]
                        assert len(fields)==l
                        _,order=tilt_order(sorted(x),fields,variance,forced=x)
                        if all((b*b*variance)**3*l*l<=1 for b in fields):
                            tilted+=1
                        else:
                            uniform+=1
                            assert order==F(1,fac(l))
                    elif j>=B:
                        order=prod(F(v,sum(vals[b:])) for b,v in enumerate(vals))
                    Q*=order/cnt
                    terms*=F(cnt,comb(m,l))/(order*fac(l))
                    pool.difference_update(vals)
            assert len(pool)==k*k
            Q/=fac(k*k)*W1
            formula=fac(N)*terms*F(N**h,perm(N,h))*F(Z,2**k*N**(2*k))**g*F(W1,W0)
            assert R/Q==formula
            for H in (10,10**50):
                assert Q*min(1,R/Q/H)==R*min(1,H*Q/R)/H
    if actual:
        assert tilted and uniform and tilted+uniform==100
        print(f"25 additional order-eight histories passed with {tilted} tilted and {uniform} fallback steps.")
    else:
        print("Forward/reverse ratio and capped atom identity: 50 exact histories passed.")

def inverse():
    # For three known coin biases solve the two-barrier recurrence.
    # Given the exact upper continuation value the stage must return Db/f.
    for f in (F(1,37), F(2,5), F(1)):
        b=F(1,16*37)
        D=F(1)
        for stage in range(4):
            m=32*2**stage
            a=1+F(1,2**(stage+2))
            down=D*b/(f+D*b)
            rho=D*b/f
            top=a**(-m)*(a*rho)**m
            assert top==rho**m
            # Start at 1 or at the previous barrier. Solve h[i] =
            # down*h[i-1] + (1-down)*h[i+1], h[0]=1, h[m]=top.
            j=m//2 if stage else 1
            B,C=F(1),F(0)
            coeff=[]
            for height in range(1,m):
                den=1-down*C
                B,C=down*B/den,(1-down)/den
                coeff.append((B,C))
            v=top
            for B,C in reversed(coeff[j-1:]):
                v=B+C*v
            assert v==rho**j
            D*=a
    print("Inverse coin: 12 exact two-barrier recurrences passed.")

def cancel():
    root=normal(6)
    head,tail=groups(6,2)
    orders=list(permutations(range(6)))
    # The two roles in each direction can use different early ranks.
    for u,v in zip(head,tail):
        def histogram(block):
            m=Counter()
            for r in orders:
                for c in orders:
                    (i,j),(h,l)=block[0]
                    (x,y),(z,w)=block[1]
                    d=root[r[i]][c[j]]-root[r[h]][c[l]]
                    e=root[r[x]][c[y]]-root[r[z]][c[w]]
                    m[1+int(d+e==0)]+=1
            return m
        a,b=histogram(u),histogram(v)
        assert a==b and a[2]>0
        print("Multiplicity histogram on all 6!^2 line orders, head = tail =",dict(a))

if __name__=="__main__":
    enumeration()
    mark_tests()
    path_tests()
    cancel()
    account()
    account(actual=True)
    inverse()
