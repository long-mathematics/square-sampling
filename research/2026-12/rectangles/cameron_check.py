"""Run with Python 3.10+ and a C++17 compiler in the source directory."""
from collections import Counter
from fractions import Fraction as Q
from math import factorial as fac, prod
from pathlib import Path
import csv, subprocess, tempfile

def compute(source):
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/'run'
        subprocess.run(['g++','-O3','-std=c++17',source,'-o',str(exe)],check=True)
        data = subprocess.check_output([str(exe)],text=True)
    return {(int(n),t):int(v) for n,t,v in map(str.split,data.splitlines())}

def mass(n,t):
    return fac(n)//prod(l**m * fac(m) for l,m in Counter(map(int,t)).items())

def tv(p,q):
    return sum(abs(p[k]-q[k]) for k in p)/2

L={3:12,4:576,5:161280,6:812851200,7:61479419904000,8:108776032459082956800}
# Peter Cameron, Derangements, table for orders 7 and 8
tab={'7':6566400,'52':6604800,'43':6543360,'322':6635520,
     '8':181519810560,'62':182125854720,'53':181364244480,
     '44':182052126720,'422':183299604480,'332':181813248000,'2222':186042286080}
C=compute('cameron_count.cpp')
S=compute('cameron_probe.cpp')
assert all(C[sum(map(int,t)),t]==v for t,v in tab.items())
assert C.keys()==S.keys()
with open('cameron-types.csv','w',newline='') as out:
    w=csv.writer(out)
    w.writerow(['order','cycle_type','class_size','completions_per_derangement',
                'exact_latin_probability','derangement_probability','latin_decimal',
                'derangement_decimal','JM_count','JM_frequency'])
    print('n   max/min    decimal    TV(Latin,derangement)    TV(sample,Latin)    TV(sample,derangement)')
    for n in L:
        F={t:C[n,t] for r,t in C if r==n}
        A={t:mass(n,t) for t in F}
        D=sum(A.values())
        assert D==sum((-1)**j*(fac(n)//fac(j)) for j in range(n+1))
        assert sum(A[t]*F[t] for t in F)*fac(n)==L[n]
        assert sum(S[n,t] for t in F)==2000000
        P={t:Q(A[t]*F[t]*fac(n),L[n]) for t in F}
        U={t:Q(A[t],D) for t in F}
        J={t:Q(S[n,t],2000000) for t in F}
        assert sum(P.values())==sum(U.values())==sum(J.values())==1
        for t in F:
            w.writerow([n,'(' + ','.join(t) + ')',A[t],F[t],P[t],U[t],float(P[t]),float(U[t]),S[n,t],float(J[t])])
        R=Q(max(F.values()),min(F.values()))
        print(n,R, *(f'{float(x):.9f}' for x in (R,tv(P,U),tv(J,P),tv(J,U))))
