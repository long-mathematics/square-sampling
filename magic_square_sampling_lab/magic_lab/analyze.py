#!/usr/bin/env python3
"""Exact checks and digit-construction coverage for orders three and four."""
import itertools
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent

def magic(a, n):
    target = n * (n*n+1) // 2
    return (sorted(a) == list(range(1,n*n+1))
            and all(sum(a[n*r:n*r+n]) == target for r in range(n))
            and all(sum(a[c::n]) == target for c in range(n))
            and sum(a[i*n+i] for i in range(n)) == target
            and sum(a[i*n+n-1-i] for i in range(n)) == target)

def latin(a, n):
    target = set(range(n))
    return all(set(a[n*r:n*r+n]) == target for r in range(n)) and all(set(a[c::n]) == target for c in range(n))

def diagonal_balanced(a,n):
    target=n*(n-1)//2
    return sum(a[i*n+i] for i in range(n)) == target and sum(a[i*n+n-1-i] for i in range(n)) == target

def diagonal_latin(a,n):
    return set(a[i*n+i] for i in range(n)) == set(range(n)) and set(a[i*n+n-1-i] for i in range(n)) == set(range(n))

def analyze(squares,n):
    assert len(set(squares)) == len(squares)
    assert all(magic(a,n) for a in squares)
    counts=dict(total=len(squares),quotient_latin=0,remainder_latin=0,both_latin=0,
                both_latin_diagonals_digit_balanced=0,both_diagonal_latin=0)
    examples={}
    for a in squares:
        l=tuple((v-1)//n for v in a)
        m=tuple((v-1)%n for v in a)
        ll,ml=latin(l,n),latin(m,n)
        counts['quotient_latin'] += ll
        counts['remainder_latin'] += ml
        counts['both_latin'] += ll and ml
        counts['both_latin_diagonals_digit_balanced'] += ll and ml and diagonal_balanced(l,n) and diagonal_balanced(m,n)
        counts['both_diagonal_latin'] += ll and ml and diagonal_latin(l,n) and diagonal_latin(m,n)
        if not (ll and ml) and 'outside_orthogonal_latin_encoding' not in examples:
            examples['outside_orthogonal_latin_encoding'] = a
        if ll and ml and not (diagonal_balanced(l,n) and diagonal_balanced(m,n)):
            examples.setdefault('latin_encoding_with_diagonal_carries',a)
    return dict(counts=counts,examples=examples)

def main():
    squares3=[a for a in itertools.permutations(range(1,10)) if magic(a,3)]
    squares4=[tuple(map(int,line.split())) for line in (HERE/'magic4.txt').read_text().splitlines()]
    result={'n3':analyze(squares3,3),'n4':analyze(squares4,4)}
    (HERE/'digit_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':
    main()
