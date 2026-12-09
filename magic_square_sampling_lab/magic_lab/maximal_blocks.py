#!/usr/bin/env python3
"""Exact connectivity of full row/column heat baths on order-four magic squares.

Two squares are adjacent under a full-row heat bath exactly when every
corresponding column has the same multiset.  Transpose for full-column heat
baths.  Thus grouping enumerated squares is equivalent to generating all
(4!)^4 moves and is much faster.
"""
from collections import Counter
from pathlib import Path
import json
from analyze import latin

HERE=Path(__file__).resolve().parent

def main():
    squares=[tuple(map(int,l.split())) for l in (HERE/'magic4.txt').read_text().splitlines()]
    index={a:i for i,a in enumerate(squares)}
    parent=list(range(len(squares)))
    size=[1]*len(parent)
    def root(a):
        while parent[a]!=a:
            parent[a]=parent[parent[a]]
            a=parent[a]
        return a
    def join(a,b):
        a,b=root(a),root(b)
        if a!=b:
            parent[b]=a
            size[a]+=size[b]
    def hist():
        return dict(sorted(Counter(size[i] for i in range(len(parent)) if root(i)==i).items()))
    def component_summaries():
        reps={}
        for i,a in enumerate(squares):
            r=root(i)
            if r not in reps:
                reps[r]={'size':size[r],'representative':a,'both_digits_latin':0}
            reps[r]['both_digits_latin']+=latin(tuple((v-1)//4 for v in a),4) and latin(tuple((v-1)%4 for v in a),4)
        return sorted(reps.values(),key=lambda r:(r['size'],r['representative']))
    for trans in (False,True):
        seen={}
        for i,a in enumerate(squares):
            key=tuple(tuple(sorted(a[c::4] if not trans else a[c*4:c*4+4])) for c in range(4))
            if key in seen:
                join(i,seen[key])
            else:
                seen[key]=i
    result={'all_row_column_block_component_sizes':hist(),
            'all_row_column_block_components':component_summaries()}
    for i,a in enumerate(squares):
        for refl in range(2):
            for rot in range(4):
                b=[0]*16
                for r in range(4):
                    for c in range(4):
                        u,v=r,3-c if refl else c
                        for _ in range(rot):
                            u,v=v,3-u
                        b[u*4+v]=a[r*4+c]
                join(i,index[tuple(b)])
        join(i,index[tuple(17-v for v in a)])
    result.update({'plus_D4_and_complement_component_sizes':hist(),
                   'plus_D4_and_complement_components':component_summaries()})
    (HERE/'maximal_block_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k.endswith('sizes')},indent=2))
    print('component size / number with both digits Latin:',Counter((r['size'],r['both_digits_latin'])for r in result['plus_D4_and_complement_components']))

if __name__=='__main__':
    main()
