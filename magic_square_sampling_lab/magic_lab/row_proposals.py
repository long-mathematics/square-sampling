#!/usr/bin/env python3
"""Exact row-prefix proposal masses, with and without random exposure order."""
from collections import Counter
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent
N=4
FULL=(1<<16)-1
ROWS=[sum(1<<(v-1) for v in a) for a in itertools.combinations(range(1,17),4) if sum(a)==34]
CACHE={}

def C(mask):
    if mask not in CACHE:
        CACHE[mask]=sum((r&mask)==r for r in ROWS)
    return CACHE[mask]

def W(masks,order=(0,1,2,3)):
    residual=FULL
    weight=math.factorial(4)**3
    for r in order[:3]:
        weight*=C(residual)
        residual^=masks[r]
    return weight

def asfrac(f):
    return {'exact':str(f),'decimal':float(f)}

def main():
    squares=[tuple(map(int,line.split())) for line in (HERE/'magic4.txt').read_text().splitlines()]
    prefixhist=Counter()
    maxprefix=None
    for r1 in ROWS:
        residual=FULL^r1
        for r2 in ROWS:
            if r2&residual != r2:
                continue
            residual2=residual^r2
            if not C(residual2):
                continue
            weight=24**3*C(FULL)*C(residual)*C(residual2)
            prefixhist[weight]+=1
            if maxprefix is None or weight>maxprefix[0]:
                maxprefix=(weight,r1,r2,C(residual),C(residual2))
    whist=Counter()
    symhist=Counter()
    orderstatshist=Counter()
    records=[]
    orders=list(itertools.permutations(range(4)))
    for a in squares:
        masks=[sum(1<<(v-1) for v in a[4*r:4*r+4]) for r in range(4)]
        weight=W(masks)
        whist[weight]+=1
        weights=[W(masks,p) for p in orders]
        probability=sum((Fraction(1,w) for w in weights),Fraction())/24
        symhist[probability]+=1
        meanlog=sum(map(math.log,weights))/24
        orderstatshist[(min(weights),max(weights),round(meanlog,12),str(probability))]+=1
        records.append({'square':a,'weight':weight,'order_min_weight':min(weights),
                        'order_max_weight':max(weights),'order_mean_log_weight':meanlog,
                        'order_averaged_proposal_probability':str(probability)})
    success=sum((Fraction(count,weight) for weight,count in whist.items()),Fraction())
    sym_success=sum((prob*count for prob,count in symhist.items()),Fraction())
    result={
        'meaning':{'W':'(4!)^3 times C(S0) C(S1) C(S2)',
                   'conditional_last_row':'Last row uniquely forced by column deficits; check it is exactly residual numbers and has both diagonals.',
                   'prefix_count':'Counts ordered pairs of first two row subsets for which a third legal row subset exists; row permutations excluded.'},
        'valid_row_subset_count':len(ROWS),
        'feasible_prefix_weight_histogram':dict(sorted(prefixhist.items())),
        'max_prefix':maxprefix,
        'output_weight_histogram':dict(sorted(whist.items())),
        'success_probability':asfrac(success),
        'magic_output_min_weight':min(whist),
        'magic_output_max_weight':max(whist),
        'magic_proposal_ratio':asfrac(Fraction(max(whist),min(whist))),
        'uniform_correction_success_probability_using_global_Wmax':asfrac(Fraction(len(squares),max(prefixhist))),
        'uniform_correction_success_probability_using_output_Wmax':asfrac(Fraction(len(squares),max(whist))),
        'random_exposure_success_probability':asfrac(sym_success),
        'random_exposure_proposal_probability_histogram':{str(p):count for p,count in sorted(symhist.items())},
        'random_exposure_proposal_ratio':asfrac(max(symhist)/min(symhist)),
        'random_exposure_uniform_correction_probability':asfrac(len(squares)*min(symhist)),
        'per_square_exposure_statistics_histogram':[
            {'min_weight':k[0],'max_weight':k[1],'mean_log_weight':k[2],
             'average_probability':k[3],'count':count}
            for k,count in sorted(orderstatshist.items())],
    }
    (HERE/'row_proposal_results.json').write_text(json.dumps(result,indent=2)+'\n')
    (HERE/'row_proposal_per_square.json').write_text(json.dumps(records,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':
    main()
