"""Independent exact forward-tree audit of the Euler row proposal, n <= 5.

Fix the first paired row to identities, which preserves total success by symbol
symmetry. Enumerate every subsequent proposal branch and complete the final two
rows by exhaustive permutation search. No subset DP or terminal graph theorem
is used in this audit.
"""
from fractions import Fraction
from itertools import permutations
from math import factorial
import json

def audit(n):
    ps=list(permutations(range(n)))
    first=tuple(range(n))
    terminal_prefixes=0
    terminal_successes=0
    branch_mass=Fraction(0)
    full_count=0
    def residual(A,B):
        ca=[set(range(n))-set(row[c] for row in A) for c in range(n)]
        cb=[set(range(n))-set(row[c] for row in B) for c in range(n)]
        used=set(zip(sum((list(r) for r in A),[]),sum((list(r) for r in B),[])))
        return ca,cb,used
    def terminal(A,B):
        ca,cb,used=residual(A,B)
        count=0
        for x in ps:
            if any(x[c] not in ca[c] for c in range(n)): continue
            xx=tuple(next(iter(ca[c]-{x[c]})) for c in range(n))
            if len(set(xx))<n: continue
            for y in ps:
                if any(y[c] not in cb[c] for c in range(n)): continue
                yy=tuple(next(iter(cb[c]-{y[c]})) for c in range(n))
                if len(set(yy))<n: continue
                pairs=list(zip(x,y))+list(zip(xx,yy))
                if len(set(pairs))!=2*n or set(pairs)&used: continue
                count+=1
        return count
    def rec(A,B,mass):
        nonlocal terminal_prefixes,terminal_successes,branch_mass,full_count
        if len(A)==n-2:
            terminal_prefixes+=1
            count=terminal(A,B)
            if count:
                terminal_successes+=1
                branch_mass+=mass
                full_count+=count
            return
        ca,cb,used=residual(A,B)
        xs=[x for x in ps if all(x[c] in ca[c] for c in range(n))]
        for x in xs:
            ys=[y for y in ps if all(y[c] in cb[c] and (x[c],y[c]) not in used for c in range(n))]
            if not ys: continue
            for y in ys:
                rec(A+[x],B+[y],mass/Fraction(len(xs)*len(ys)))
    rec([first],[first],Fraction(1))
    return dict(n=n,terminal_prefixes=terminal_prefixes,completable_prefixes=terminal_successes,
                normalized_targets=full_count,labelled_targets=full_count*factorial(n)**2,
                success=str(branch_mass),mean_trials=str(1/branch_mass))
if __name__=='__main__':
    for n in (3,4,5):print(json.dumps(audit(n)))

