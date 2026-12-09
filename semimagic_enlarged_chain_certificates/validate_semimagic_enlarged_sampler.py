#!/usr/bin/env python3
"""Independent finite checks for the standalone enlarged transition simulator."""
from collections import Counter
import hashlib
import itertools
import json
from pathlib import Path
import random

import semimagic_enlarged_sampler as sampler
from semimagic_enlargement4 import build, matrix
from semimagic4_kernel_certificate import rectangle3_fiber

HERE = Path(__file__).resolve().parent


def unflatten(a, n=4):
    return [list(a[n*r:n*r+n]) for r in range(n)]


def flat(a):
    return tuple(x for row in a for x in row)


def apply_fill(a, rows, columns, fill):
    b = [row[:] for row in a]
    for i, r in enumerate(rows):
        for j, c in enumerate(columns):
            b[r][c] = fill[3*i+j]
    sampler.validate_square(b)
    return flat(b)


def main():
    affine_checks = []
    for p, expected in ((5, 90), (7, 1878)):
        a = [[p*((r+2*c) % p)+((r+3*c) % p)+1
              for c in range(p)] for r in range(p)]
        fiber = sampler.ThreeRowFiber(a, (0, 1, 2))
        assert fiber.total_count == expected
        rng = random.Random(1000+p)
        for _ in range(20):
            b = sampler.sample_three_row_fiber(a, (0, 1, 2), rng.randrange)
            sampler.validate_square(b)
            assert b[3:] == a[3:]
            for c in range(p):
                assert sorted(b[r][c] for r in range(3)) == sorted(a[r][c] for r in range(3))
        affine_checks.append({'order': p, 'rows': [0, 1, 2],
                              'fiber_count': fiber.total_count,
                              'expected_independent_forward_DP_count': expected,
                              'sample_support_checks': 20})

    parts, _, adjacent, states, _ = build()
    representatives = [0, 311, 312, 371, 373, 385, 387, 893, 894, 953]
    triples = list(itertools.combinations(range(4), 3))
    strip_checks = []
    rectangle_histogram = Counter()
    rectangle_checks = 0
    for state in representatives:
        p, q = states[state]
        a = unflatten(matrix(parts[p], parts[q]))
        for transposed in (False, True):
            b = [list(row) for row in zip(*a)] if transposed else a
            fixed_partition = p if transposed else q
            for rows in triples:
                unchanged = next(r for r in range(4) if r not in rows)
                block = sum(1 << (x-1) for x in b[unchanged])
                independent_count = 6*sum(block in parts[t] for t in adjacent[fixed_partition])
                count = sampler.count_three_row_fiber(b, rows)
                assert count == independent_count
                strip_checks.append({'state': state,
                                     'orientation': 'columns' if transposed else 'rows',
                                     'selected': rows, 'count': count})
        for rows in triples:
            for columns in triples:
                fills = sampler.enumerate_three_by_three_fiber(a, rows, columns)
                new_fiber = {apply_fill(a, rows, columns, fill) for fill in fills}
                old_fiber = set(rectangle3_fiber(flat(a), rows, columns))
                assert new_fiber == old_fiber
                rectangle_histogram[len(fills)] += 1
                rectangle_checks += 1

    witnesses = json.loads((HERE/'semimagic_3x3_bridge_certificates.json').read_text())
    bridge_checks = []
    for item in witnesses:
        witness = item['witnesses']['4']
        a = unflatten(witness['input'])
        rows, columns = witness['rows'], witness['columns']
        fills = sampler.enumerate_three_by_three_fiber(a, rows, columns)
        new_fiber = {apply_fill(a, rows, columns, fill) for fill in fills}
        assert tuple(witness['output']) in new_fiber
        assert new_fiber == set(rectangle3_fiber(flat(a), rows, columns))
        bridge_checks.append({'component': item['component'], 'from_state': witness['from_state'],
                              'to_state': witness['to_state'], 'fiber_count': len(fills)})

    chain_checks = []
    for n, steps in ((4, 64), (5, 16)):
        a = sampler.DEFAULT_SQUARE if n == 4 else [[
            n*((r+2*c) % n)+((r+3*c) % n)+1 for c in range(n)] for r in range(n)]
        seed = 20261119+n
        first = sampler.run_chain(a, steps, seed)
        second = sampler.run_chain(a, steps, seed)
        assert first == second
        sampler.validate_square(first['square'])
        assert set(first['kernel_counts']) == {'three_rows', 'three_columns', 'three_by_three'}
        chain_checks.append({'order': n, 'steps': steps, 'seed': seed,
                             'kernel_counts': first['kernel_counts'],
                             'seeded_reproducibility': True,
                             'all_intermediate_states_validated': True})

    result = {
        'source': 'semimagic_enlarged_sampler.py',
        'source_sha256': hashlib.sha256((HERE/'semimagic_enlarged_sampler.py').read_bytes()).hexdigest(),
        'affine_three_row_checks': affine_checks,
        'n4_strip_check_count': len(strip_checks),
        'n4_representative_orbit_indices': representatives,
        'n4_strip_count_reference': 'Six times the number of orthogonal row partitions retaining the unchanged block; computed independently from all 392 balanced partitions.',
        'n4_strip_checks': strip_checks,
        'n4_rectangle_check_count': rectangle_checks,
        'n4_rectangle_count_histogram': dict(sorted(rectangle_histogram.items())),
        'rectangle_reference': 'Independent implementation enumerating two full legal rows and then forcing the bottom row; compared entire fibers, not only counts.',
        'n4_small_component_escape_witness_checks': bridge_checks,
        'chain_checks': chain_checks,
        'scope': 'Exact finite support/count checks and reproducibility only. Uniformity of individual heat-bath draws follows from integer suffix counts and weighted backtracking; no empirical finite-run uniformity or general-order mixing claim.'
    }
    target = HERE/'semimagic_enlarged_sampler_validation.json'
    target.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'n4_strip_checks'}, indent=2))


if __name__ == '__main__':
    main()
