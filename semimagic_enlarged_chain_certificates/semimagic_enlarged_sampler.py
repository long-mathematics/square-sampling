#!/usr/bin/env python3
"""Exact transitions of an enlarged normal-semimagic Markov chain.

K = (H_three_rows + H_three_columns)/4 + H_three_by_three/2, followed
by independent uniform whole-row and whole-column permutations.

Every transition is exact given ideal independent uniform randrange draws.
Uniform stationarity follows from conditional heat baths and permutation
averaging. General connectivity/mixing and finite-run uniformity are NOT
claimed. A supplied PRNG seed is for reproducible experiments only.

Examples:
  python3 semimagic_enlarged_sampler.py --steps 20 --seed 20261119
  python3 semimagic_enlarged_sampler.py --input square.json --steps 20 --seed 7
  python3 semimagic_enlarged_sampler.py --square '[[8,1,6],[3,5,7],[4,9,2]]'

The public ThreeRowFiber class exposes total_count and sample_rows.
Public count/sample functions for row and rectangle fibers appear below.
Only Python's standard library is required.

With M=n*(n*n+1)//2, a three-row compilation stores at most
(n+1)*(M+1)**2 integer counts and takes O(n*M**2) arithmetic operations.
Each count is at most 6**n. The implemented bounds prune many states but
do not improve this worst-case estimate. Rectangle enumeration considers
9*8*7*6=3024 assignments, then forces the other five entries. Copying and
validating a whole square adds polynomial overhead.
"""
from __future__ import annotations

import argparse
from collections import Counter
import itertools
import json
from pathlib import Path
import random
import secrets
from typing import Callable,Sequence

RandBelow=Callable[[int],int]
Square=list[list[int]]
PERMUTATIONS3=tuple(itertools.permutations(range(3)))
DEFAULT_SQUARE=[[1,2,15,16],[12,14,3,5],[13,7,10,4],[8,11,6,9]]

def validate_square(square:Sequence[Sequence[int]])->int:
    """Validate normal semimagic conditions; diagonals are not imposed."""
    n=len(square)
    if n<3 or any(len(row)!=n for row in square):
        raise ValueError('Supply a square array of order at least three.')
    entries=[x for row in square for x in row]
    if any(type(x)is not int for x in entries) or sorted(entries)!=list(range(1,n*n+1)):
        raise ValueError('Entries must be the integers 1,...,n*n, each exactly once.')
    target=n*(n*n+1)//2
    if any(sum(row)!=target for row in square):
        raise ValueError('A row has the wrong sum.')
    if any(sum(square[r][c]for r in range(n))!=target for c in range(n)):
        raise ValueError('A column has the wrong sum.')
    return n

def _indices(indices:Sequence[int],n:int)->tuple[int,int,int]:
    result=tuple(indices)
    if len(result)!=3 or len(set(result))!=3 or any(type(i)is not int or not 0<=i<n for i in result):
        raise ValueError('Select exactly three distinct valid indices.')
    return result

def _draw(randbelow:RandBelow,stop:int)->int:
    if stop<=0:raise ValueError('Empty random choice.')
    if stop==1:return 0
    value=randbelow(stop)
    if type(value)is not int or not 0<=value<stop:
        raise ValueError('randbelow must return an integer in range(stop).')
    return value

def _subset(n:int,k:int,randbelow:RandBelow)->tuple[int,...]:
    pool=list(range(n))
    for i in range(k):
        j=i+_draw(randbelow,n-i)
        pool[i],pool[j]=pool[j],pool[i]
    return tuple(sorted(pool[:k]))

def _shuffle(order:list[int],randbelow:RandBelow)->None:
    for i in range(len(order)-1,0,-1):
        j=_draw(randbelow,i+1)
        order[i],order[j]=order[j],order[i]

class ThreeRowFiber:
    """Compile an exact three-row conditional fiber using integer suffix DP.

    Each column keeps its three labels. The DP tracks sums for two rows;
    the third sum is determined by the total remaining labels. Its suffix
    counts support exact weighted backtracking without rejection.
    """
    def __init__(self,square:Sequence[Sequence[int]],rows:Sequence[int]):
        self.n=validate_square(square)
        self.rows=_indices(rows,self.n)
        self.target=self.n*(self.n*self.n+1)//2
        self.columns=tuple(tuple(square[r][c]for r in self.rows)for c in range(self.n))
        prefix_min=[0]*(self.n+1)
        prefix_max=[0]*(self.n+1)
        self.suffix_total=[0]*(self.n+1)
        for c,column in enumerate(self.columns):
            prefix_min[c+1]=prefix_min[c]+min(column)
            prefix_max[c+1]=prefix_max[c]+max(column)
        for c in range(self.n-1,-1,-1):
            self.suffix_total[c]=self.suffix_total[c+1]+sum(self.columns[c])
        self.suffix=[{}for _ in range(self.n+1)]
        self.suffix[self.n]={(0,0):1}
        for c in range(self.n-1,-1,-1):
            counts={}
            lower=max(0,self.target-prefix_max[c])
            upper=min(self.target,self.target-prefix_min[c])
            column=self.columns[c]
            for (next_a,next_b),count in self.suffix[c+1].items():
                for permutation in PERMUTATIONS3:
                    a=next_a+column[permutation[0]]
                    b=next_b+column[permutation[1]]
                    third=self.suffix_total[c]-a-b
                    if not(lower<=a<=upper and lower<=b<=upper and lower<=third<=upper):
                        continue
                    counts[a,b]=counts.get((a,b),0)+count
            self.suffix[c]=counts
        self.total_count=self.suffix[0].get((self.target,self.target),0)
        if self.total_count<=0:
            raise AssertionError('A valid initial square must belong to its own conditional fiber.')

    def sample_rows(self,randbelow:RandBelow=secrets.randbelow)->Square:
        """Return three ordered replacement rows, exactly uniformly."""
        remaining_a=remaining_b=self.target
        output=[[]for _ in range(3)]
        for c,column in enumerate(self.columns):
            weights=[]
            for permutation in PERMUTATIONS3:
                key=(remaining_a-column[permutation[0]],remaining_b-column[permutation[1]])
                weights.append(self.suffix[c+1].get(key,0))
            total=sum(weights)
            assert total==self.suffix[c][remaining_a,remaining_b]
            draw=_draw(randbelow,total)
            chosen=None
            for permutation,weight in zip(PERMUTATIONS3,weights):
                if draw<weight:
                    chosen=permutation
                    break
                draw-=weight
            assert chosen is not None
            for r in range(3):output[r].append(column[chosen[r]])
            remaining_a-=column[chosen[0]]
            remaining_b-=column[chosen[1]]
        assert remaining_a==remaining_b==0
        assert all(sum(row)==self.target for row in output)
        return output

def count_three_row_fiber(square:Sequence[Sequence[int]],rows:Sequence[int])->int:
    return ThreeRowFiber(square,rows).total_count

def sample_three_row_fiber(square:Sequence[Sequence[int]],rows:Sequence[int],
                           randbelow:RandBelow=secrets.randbelow)->Square:
    fiber=ThreeRowFiber(square,rows)
    output=[list(row)for row in square]
    for r,replacement in zip(fiber.rows,fiber.sample_rows(randbelow)):
        output[r]=replacement
    return output

def count_three_column_fiber(square:Sequence[Sequence[int]],columns:Sequence[int])->int:
    validate_square(square)
    return count_three_row_fiber([list(column)for column in zip(*square)],columns)

def sample_three_column_fiber(square:Sequence[Sequence[int]],columns:Sequence[int],
                              randbelow:RandBelow=secrets.randbelow)->Square:
    validate_square(square)
    transposed=[list(column)for column in zip(*square)]
    updated=sample_three_row_fiber(transposed,columns,randbelow)
    return [list(column)for column in zip(*updated)]

def enumerate_three_by_three_fiber(square:Sequence[Sequence[int]],rows:Sequence[int],
                                  columns:Sequence[int])->list[tuple[int,...]]:
    """Return row-major nine-entry fills, not copies of the whole square."""
    n=validate_square(square)
    rows=_indices(rows,n);columns=_indices(columns,n)
    labels={square[r][c]for r in rows for c in columns}
    row_sums=[sum(square[r][c]for c in columns)for r in rows]
    col_sums=[sum(square[r][c]for r in rows)for c in columns]
    fills=[]
    # The remaining five entries are forced by the partial margins.
    for a,b,d,e in itertools.permutations(sorted(labels),4):
        c=row_sums[0]-a-b
        f=row_sums[1]-d-e
        g=col_sums[0]-a-d
        h=col_sums[1]-b-e
        i=row_sums[2]-g-h
        fill=(a,b,c,d,e,f,g,h,i)
        if len(set(fill))==9 and set(fill)==labels and c+f+i==col_sums[2]:
            fills.append(fill)
    assert tuple(square[r][c]for r in rows for c in columns)in fills
    assert len(fills)==len(set(fills))
    return fills

def count_three_by_three_fiber(square:Sequence[Sequence[int]],rows:Sequence[int],
                              columns:Sequence[int])->int:
    return len(enumerate_three_by_three_fiber(square,rows,columns))

def sample_three_by_three_fiber(square:Sequence[Sequence[int]],rows:Sequence[int],
                               columns:Sequence[int],randbelow:RandBelow=secrets.randbelow)->Square:
    rows=tuple(rows);columns=tuple(columns)
    fills=enumerate_three_by_three_fiber(square,rows,columns)
    fill=fills[_draw(randbelow,len(fills))]
    output=[list(row)for row in square]
    for i,r in enumerate(rows):
        for j,c in enumerate(columns):output[r][c]=fill[3*i+j]
    return output

def shuffle_rows_and_columns(square:Sequence[Sequence[int]],randbelow:RandBelow=secrets.randbelow)->Square:
    n=len(square)
    row_order=list(range(n));column_order=list(range(n))
    _shuffle(row_order,randbelow);_shuffle(column_order,randbelow)
    return [[square[r][c]for c in column_order]for r in row_order]

def transition(square:Sequence[Sequence[int]],randbelow:RandBelow=secrets.randbelow)->tuple[Square,str]:
    """One exact K update followed by uniform whole-row/column shuffles."""
    n=validate_square(square)
    choice=_draw(randbelow,4)
    if choice==0:
        kind='three_rows'
        output=sample_three_row_fiber(square,_subset(n,3,randbelow),randbelow)
    elif choice==1:
        kind='three_columns'
        output=sample_three_column_fiber(square,_subset(n,3,randbelow),randbelow)
    else:
        kind='three_by_three'
        output=sample_three_by_three_fiber(square,_subset(n,3,randbelow),_subset(n,3,randbelow),randbelow)
    output=shuffle_rows_and_columns(output,randbelow)
    validate_square(output)
    return output,kind

def run_chain(square:Sequence[Sequence[int]],steps:int,seed:int|None=None,
              randbelow:RandBelow|None=None)->dict:
    if type(steps)is not int or steps<0:raise ValueError('steps must be a nonnegative integer.')
    if seed is not None and randbelow is not None:raise ValueError('Supply seed or randbelow, not both.')
    n=validate_square(square)
    if randbelow is None:
        randbelow=secrets.randbelow if seed is None else random.Random(seed).randrange
    output=[list(row)for row in square]
    counts=Counter()
    for _ in range(steps):
        output,kind=transition(output,randbelow)
        counts[kind]+=1
    return {'order':n,'steps':steps,'seed':seed,'kernel_counts':dict(counts),'square':output,
            'kernel':'(H_three_rows+H_three_columns)/4+H_three_by_three/2, followed by independent uniform whole-row and whole-column permutations.',
            'guarantee':'Exact transitions given ideal independent uniform integer draws; uniform stationary distribution. Finite-run uniformity and general polynomial mixing are not established.',
            'seed_note':'A seeded PRNG is used only for reproducibility.'if seed is not None else'Uses secrets.randbelow unless a custom integer source was supplied.'}

def main()->None:
    parser=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--input',type=Path,help='JSON file containing a square or an object with a square field.')
    group.add_argument('--square',help='Explicit JSON square array, or an object with a square field.')
    parser.add_argument('--steps',type=int,default=10)
    parser.add_argument('--seed',type=int,default=None)
    args=parser.parse_args()
    if args.input is not None:data=json.loads(args.input.read_text())
    elif args.square is not None:data=json.loads(args.square)
    else:data=DEFAULT_SQUARE
    square=data['square']if isinstance(data,dict)else data
    print(json.dumps(run_chain(square,args.steps,args.seed),indent=2))

if __name__=='__main__':main()
