from functools import lru_cache
from fractions import Fraction
import itertools, math, json, sys, time

@lru_cache(maxsize=None)
def permanent(rows):
    n=len(rows)
    dp={0:1}
    for bits in rows:
        nd={}
        for mask,v in dp.items():
            choices=bits&~mask
            while choices:
                b=choices&-choices; choices-=b
                nd[mask|b]=nd.get(mask|b,0)+v
        dp=nd
    return dp.get((1<<n)-1,0)
def per(rows):return permanent(tuple(sorted(rows)))

def analyze(A,B,exact=True):
    n=len(A); full=(1<<n)-1
    XY=[[None]*n for _ in range(n)]
    for r in range(n):
        for c in range(n): XY[A[r][c]][r]=B[r][c]
    def terminal(rs):
        r,s=rs
        invx={A[s][c]:c for c in range(n)}
        invy={B[s][c]:c for c in range(n)}
        edges=[[] for _ in range(2*n)]
        for c in range(n):
            for t in (c,invx[A[r][c]],invy[B[r][c]]):
                edges[c].append(n+t);edges[n+t].append(c)
        seen=set();cc=0
        for v in range(2*n):
            if v not in seen:
                cc+=1;todo=[v];seen.add(v)
                while todo:
                    x=todo.pop()
                    for y in edges[x]:
                        if y not in seen:seen.add(y);todo.append(y)
        return 1<<cc
    @lru_cache(None)
    def dp(mask):
        rs=[r for r in range(n) if mask>>r&1];d=len(rs)
        if d==2:
            t=terminal(rs);lt=math.log(t)
            return (Fraction(1,t) if exact else -lt,lt,lt,lt)
        Am=[sum(1<<A[r][c] for r in rs) for c in range(n)]
        Bm=[sum(1<<B[r][c] for r in rs) for c in range(n)]
        Dm=[sum(1<<XY[x][r] for r in rs) for x in range(n)]
        pa=per(Am);la=math.log(pa)
        terms=[];mean=0.;mi=math.inf;ma=-math.inf
        for r in rs:
            pf=per([Bm[c]&Dm[A[r][c]] for c in range(n)])
            assert pf
            lf=math.log(pf)
            q,mu,mn,mx=dp(mask^(1<<r))
            terms.append(q/pf if exact else q-lf)
            mean+=mu+lf;mi=min(mi,mn+lf);ma=max(ma,mx+lf)
        if exact:q=sum(terms)/(d*pa)
        else:
            mm=max(terms);q=mm+math.log(sum(math.exp(t-mm) for t in terms))-math.log(d)-la
        return q,la+mean/d,la+mi,la+ma
    q,mu,mn,mx=dp(full)
    logq=(math.log(q.numerator)-math.log(q.denominator)) if exact else q
    return {"n":n,"q":str(q) if exact else None,"log_q":logq,"uniform_reverse_mean_log_T":mu,"optimal_reverse_mean_log_R_over_Q":-logq,"uniform_reverse_KL_gap":mu+logq,"min_log_T":mn,"max_log_T":mx,"min_q_den_log":-logq,"order_variation_log":mx-mn,"number_subsets":dp.cache_info().currsize,"permanent_cache_size":permanent.cache_info().currsize}

def affine(p,a):
    return [[(r+c)%p for c in range(p)] for r in range(p)], [[(r+a*c)%p for c in range(p)] for r in range(p)]
def affine2(k,poly,a):
    n=1<<k
    def mul(x,y):
        z=0
        while y:
            if y&1:z^=x
            y>>=1;x<<=1
            if x&n:x^=poly
        return z
    return [[r^c for c in range(n)] for r in range(n)],[[r^mul(a,c) for c in range(n)] for r in range(n)]
def normalized_latins(n):
    perms=list(itertools.permutations(range(n)))
    rows=[tuple(range(n))];used=[1<<i for i in range(n)]
    def rec():
        if len(rows)==n:yield tuple(rows);return
        for p in perms:
            if any(used[c]>>p[c]&1 for c in range(n)):continue
            rows.append(p)
            for c in range(n):used[c]^=1<<p[c]
            yield from rec()
            for c in range(n):used[c]^=1<<p[c]
            rows.pop()
    return list(rec())
def allpairs(n):
    ls=normalized_latins(n);print(json.dumps({"n":n,"normalized_latin_count":len(ls)}),flush=True)
    out=[]
    for A in ls:
        for B in ls:
            seen=0;valid=True
            for r in range(n):
                for c in range(n):
                    b=1<<(A[r][c]*n+B[r][c])
                    if seen&b:valid=False;break
                    seen|=b
                if not valid:break
            if valid:out.append((A,B))
    return out
if __name__=='__main__':
    start=time.time()
    for n in (3,4,5):
        pairs=allpairs(n)
        metrics={}
        for A,B in pairs:
            m=analyze(A,B)
            key=(m['q'],round(m['uniform_reverse_KL_gap'],12),round(m['order_variation_log'],12))
            if key not in metrics:metrics[key]={'count':0,'metrics':m,'A':A,'B':B}
            metrics[key]['count']+=1
        print(json.dumps({'n':n,'normalized_euler_count':len(pairs),'labelled_euler_count':len(pairs)*math.factorial(n)**2,'classes_by_metrics':list(metrics.values()),'elapsed':time.time()-start}),flush=True)
    for n,a in [(7,2),(7,3),(7,4),(7,5),(7,6),(11,2),(11,3),(11,4),(11,5)]:
        A,B=affine(n,a)
        print(json.dumps({'family':'prime_affine','a':a,**analyze(A,B),'elapsed':time.time()-start}),flush=True)
    for k,poly,a in [(3,11,2),(3,11,3),(3,11,4),(3,11,5),(3,11,6),(3,11,7)]:
        A,B=affine2(k,poly,a)
        print(json.dumps({'family':'binary_affine','a':a,**analyze(A,B),'elapsed':time.time()-start}),flush=True)

