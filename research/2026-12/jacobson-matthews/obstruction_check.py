"""Exact ordered factorization counts for the degree-ten obstruction."""
from functools import lru_cache
from itertools import permutations
from math import factorial

# Delete one matching at a time, always starting at the first left vertex.
@lru_cache(None)
def count(rows):
    if not rows[0]:
        return 1
    def rec(i,used,remainder):
        if i==len(rows):
            return count(tuple(sorted(remainder)))
        total=0
        options=rows[i]&~used
        while options:
            bit=options&-options
            options-=bit
            total+=rec(i+1,used|bit,remainder+[rows[i]^bit])
        return total
    return rec(0,0,[])

def board(k,twist):
    return tuple(sorted(sum(1<<(j+k*(b^int(twist and i==j==0))) for j in range(k))
                        for b in range(2) for i in range(k)))

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    for k in range(2,6):
        f=count((2**k-1,)*k)
        h0,h1=board(k,False),board(k,True)
        assert all(m.bit_count()==k for m in h0+h1)
        for h in (h0,h1):
            assert sorted(((m>>k)|((m&((1<<k)-1))<<k)) for m in h)==sorted(((1<<(2*k))-1)^m for m in h)
        if k<=4:
            assert count(h0)==f*f and count(h1)*k==f*f
        # For k=5 enumerate the one-block matchings at a prescribed edge.
        c=count(tuple(sorted(((1<<k)-1)^(1<<i) for i in range(k))))
        assert factorial(k)*c==f and (factorial(k-1)*c)**2*k==f*f//k
        print('degree',2*k,'F(Kkk)',f,'F(untwisted)',f*f,'F(twisted)',f*f//k,'fiber ratio',k*k)
