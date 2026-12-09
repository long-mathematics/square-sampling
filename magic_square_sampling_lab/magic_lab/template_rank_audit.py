"""Exact Smith-form audit of distance-four magic-trade templates.

The mathematical isolation proof for all sufficiently large primes is
independent of this computation. This audit sharpens its exceptional primes.
Requires SymPy; input is produced by dump_trade_templates.cpp.
"""
from collections import Counter
from functools import lru_cache
from pathlib import Path
import argparse
import hashlib
import json
from sympy import Matrix, ZZ, factorint
from sympy.matrices.normalforms import smith_normal_form


@lru_cache(None)
def invariant_factors(size, flat):
    matrix = Matrix(size, size, flat)
    diagonal = smith_normal_form(matrix, domain=ZZ)
    return tuple(abs(int(diagonal[i, i])) for i in range(size) if diagonal[i, i])


def audit(path):
    counts = Counter()
    examples = {}
    records = []
    primes = set()
    template_count = 0
    for line in Path(path).read_text().splitlines():
        if not line.strip():
            continue
        data = list(map(int, line.split()))
        rows, columns, support_size, distance = data[:4]
        cells = data[4:4+support_size]
        permutation = data[4+support_size:]
        assert len(permutation) == support_size
        assert sorted(permutation) == list(range(support_size))
        assert all(i != permutation[i] for i in range(support_size))
        incidence = [[0]*support_size for _ in range(rows+columns)]
        for i, cell in enumerate(cells):
            incidence[cell//columns][i] = 1
            incidence[rows+cell % columns][i] = 1
        # L = B(I-P)B^T, with (P a)[i] = a[permutation[i]].
        size = rows+columns
        flat = tuple(sum(incidence[u][i]*(incidence[v][i]-incidence[v][permutation[i]])
                         for i in range(support_size))
                     for u in range(size) for v in range(size))
        factors = invariant_factors(size, flat)
        assert len(factors) <= distance <= 4
        counts[factors] += 1
        examples.setdefault(factors, data)
        for factor in factors:
            primes.update(int(p) for p in factorint(factor))
        records.append({'template': data, 'rank': len(factors),
                        'smith_nonzero_diagonal': factors})
        template_count += 1
    return {
        'templates': template_count,
        'distinct_matrices': invariant_factors.cache_info().currsize,
        'exceptional_primes': sorted(primes),
        'invariant_factor_histogram': [
            {'factors': key, 'templates': value, 'example': examples[key]}
            for key, value in sorted(counts.items())],
        'input_sha256': hashlib.sha256(Path(path).read_bytes()).hexdigest(),
        'method': 'Exact integer Smith normal forms of B(I-P)B^T; every nonzero invariant factor is recorded.',
    }, records


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('templates')
    parser.add_argument('--records')
    args = parser.parse_args()
    summary, records = audit(args.templates)
    if args.records:
        Path(args.records).write_text(json.dumps(records, separators=(',', ':'))+'\n')
    print(json.dumps(summary, indent=2))
