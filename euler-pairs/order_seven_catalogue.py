import sys,json,itertools,math,time
from fractions import Fraction
from euler_reverse_oracle import analyze
# Source: Egan & Wanless species catalogues, https://users.monash.edu.au/~iwanless/data/MOLS/{maxMOLS7.2,nmaxMOLS7.2}.txt
from urllib.request import urlopen

CATALOGUES = [
    "https://users.monash.edu.au/~iwanless/data/MOLS/maxMOLS7.2.txt",
    "https://users.monash.edu.au/~iwanless/data/MOLS/nmaxMOLS7.2.txt",
]
rows=[]
for url in CATALOGUES:
    with urlopen(url) as response:
        text=response.read().decode("ascii")
    for line in text.splitlines():
        line=line.strip()
        if len(line)==7 and set(line)<=set("abcdefg"):
            rows.append([ord(c)-97 for c in line])
assert len(rows)==98, "Unexpected catalogue format or count"
squares=[rows[i:i+7] for i in range(0,len(rows),7)]
pairs=list(zip(squares[::2],squares[1::2]))
perms=list(itertools.permutations(range(7)))
def transform(A,B,p):
    n=len(A);X=[[None]*n for _ in range(n)];Y=[[None]*n for _ in range(n)]
    for r in range(n):
        for c in range(n):
            t=(r,c,A[r][c],B[r][c]); rr,cc,x,y=(t[k] for k in p)
            assert X[rr][cc] is None
            X[rr][cc]=x;Y[rr][cc]=y
    return X,Y

def count_isotopies(A,B,X,Y,one=False):
    n=len(A);out=0
    invx=[[0]*n for _ in range(n)]
    for r in range(n):
        for c in range(n):invx[c][X[r][c]]=r
    for cp in perms:
        c0=cp[0]
        for u in range(n):
            sx=[0]*n;sy=[0]*n
            for c in range(n):sx[A[0][c]]=X[u][cp[c]];sy[B[0][c]]=Y[u][cp[c]]
            rp=[invx[c0][sx[A[r][0]]] for r in range(n)]
            good=True
            for r in range(n):
                v=rp[r]
                for c in range(n):
                    w=cp[c]
                    if sx[A[r][c]]!=X[v][w] or sy[B[r][c]]!=Y[v][w]:good=False;break
                if not good:break
            if good:
                out+=1
                if one:return out
    return out

start=time.time();N=0;success=Fraction(0);qs=[];output=[];logTmean_weighted=0;qsym=[];parclasses=[]
for idx,(A,B) in enumerate(pairs):
    assert all(len(set(row))==7 for row in A+B)
    assert len(set((A[r][c],B[r][c]) for r in range(7) for c in range(7)))==49
    ai=count_isotopies(A,B,A,B)
    multis={};fixcoords=0;means=[]
    for p in itertools.permutations(range(4)):
        X,Y=transform(A,B,p)
        fixcoords+=count_isotopies(A,B,X,Y,True)
        m=analyze(X,Y)
        q=Fraction(m['q']);qs.append(q);means.append(q)
        key=m['q']
        if key not in multis:multis[key]={'multiplicity':0,'metrics':m,'coordinate_permutation':p}
        multis[key]['multiplicity']+=1
    ap=ai*fixcoords
    weight=math.factorial(7)**4*24//ap
    avgq=sum(means)/24
    N+=weight;success+=weight*avgq
    qsym.append(avgq)
    avgmu=sum(x['multiplicity']*x['metrics']['uniform_reverse_mean_log_T'] for x in multis.values())/24
    logTmean_weighted+=weight*avgmu
    record={'species':idx+1,'maximal':idx<5,'autotopism_order':ai,'coordinate_stabilizers':fixcoords,'autoparatopism_order':ap,'labelled_count':weight,'isotopy_classes':24//fixcoords,'mean_q':str(avgq),'distinct_q_values':list(multis.values()),'elapsed':time.time()-start}
    output.append(record);print(json.dumps(record),flush=True)
minq=min(qs);maxq=max(qs);mins=min(qsym)
tv=Fraction(0);tvsym=Fraction(0)
for record,avgq in zip(output,qsym):
    weight=record['labelled_count']
    for item in record['distinct_q_values']:
        q=Fraction(item['metrics']['q']);cnt=Fraction(weight*item['multiplicity'],24)
        tv+=cnt*abs(q/success-Fraction(1,N))/2
    tvsym+=weight*abs(avgq/success-Fraction(1,N))/2
summary={'n':7,'E_n':N,'E_n_published':342480*math.factorial(6)*math.factorial(7)**2,'raw_success':str(success),'raw_success_float':float(success),'raw_expected_attempts':str(1/success),'raw_expected_attempts_float':float(1/success),'min_q':str(minq),'max_q':str(maxq),'qmax_qmin':str(maxq/minq),'qmax_qmin_float':float(maxq/minq),'best_corrected_expected_attempts':str(1/(N*minq)),'best_corrected_expected_attempts_float':float(1/(N*minq)),'conditional_TV':str(tv),'conditional_TV_float':float(tv),'symmetrized_conditional_TV':str(tvsym),'symmetrized_conditional_TV_float':float(tvsym),'symmetrized_best_corrected_expected_attempts_float':float(1/(N*mins)),'logT_uniform_target_reverse_mean':logTmean_weighted/N,'elapsed':time.time()-start}
print(json.dumps({'summary':summary}),flush=True)

