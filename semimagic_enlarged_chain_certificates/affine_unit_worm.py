#!/usr/bin/env python3
"""Construct and verify a unit-defect escape from an affine magic square.

For every order p >= 5 with gcd(p, 6) = 1, the path has p disjoint swaps of consecutive numerical
labels. Every strict intermediate array has one +1 and one -1 row defect,
and one +1 and one -1 column defect. The endpoint is a distinct normal
semimagic square outside the initial square's row/column permutation orbit.

This is an explicit escape certificate for one infinite family. It is NOT
a proof of general unit-defect connectivity, a mixing bound, or a uniform
sampler for all semimagic squares.

Examples:
    python3 affine_unit_worm.py          # brief order-seven certificate
    python3 affine_unit_worm.py 11 --json
    python3 affine_unit_worm.py --validate-suite
"""
from __future__ import annotations

import argparse
import json
import math


VALIDATION_ORDERS = (5, 7, 11, 13, 17, 25, 31, 35, 101)


def affine_square(p: int) -> list[int]:
    if p < 5 or math.gcd(p, 6) != 1:
        raise ValueError("the order must be at least five and coprime to six")
    return [p * ((i + 2*j) % p) + (i + 3*j) % p + 1
            for i in range(p) for j in range(p)]


def row_column_sums(square: list[int], p: int):
    rows = [sum(square[i*p:(i+1)*p]) for i in range(p)]
    columns = [sum(square[i*p+j] for i in range(p)) for j in range(p)]
    return rows, columns


def diagonals(square: list[int], p: int):
    return (sum(square[i*p+i] for i in range(p)),
            sum(square[i*p+p-1-i] for i in range(p)))


def construct_worm(p: int) -> dict:
    """Return a deterministic certificate, choosing the least missing residue."""
    initial = affine_square(p)
    m = (p-1)//2
    r = [0]
    for t in range(1, m+1):
        r.extend((2*t % p, -2*t % p))
    assert sorted(r) == list(range(p))
    raw_low_digits = [(r[c] + 3*c) % p for c in range(p)]
    missing = sorted(set(range(p)).difference(raw_low_digits))
    assert missing, "The squared-moment identity guarantees a missing residue."
    a = missing[0]
    beta = (p-1-a) % p
    lower_labels = []
    positions = []
    for c in range(p):
        start = ((r[c]+beta) % p)*p+c
        end = ((r[c]+beta-2) % p)*p+(c+1) % p
        v = initial[start]
        assert initial[end] == v+1
        lower_labels.append(v)
        positions.append([start, end])
    return {
        "order": p,
        "magic_sum": p*(p*p+1)//2,
        "zigzag_row_residues": r,
        "raw_low_digit_residues": raw_low_digits,
        "missing_residue": a,
        "row_translation": beta,
        "lower_labels_of_consecutive_swaps": lower_labels,
        "initial_flat_positions_of_swapped_pairs": positions,
    }


def transposition_distance(initial: list[int], final: list[int]) -> int:
    initial_position = {value: i for i, value in enumerate(initial)}
    permutation = [initial_position[value] for value in final]
    seen = set()
    cycles = 0
    for i in range(len(permutation)):
        if i not in seen:
            cycles += 1
            j = i
            while j not in seen:
                seen.add(j)
                j = permutation[j]
    return len(permutation)-cycles


def verify_worm(certificate: dict) -> tuple[dict, list[int]]:
    """Replay all swaps and verify each prefix directly with integer arithmetic.

    The verifier does not rely on the prefix-interval proof. It recomputes
    normality and every row and column sum at every step. Its output-orbit
    certificate uses uniqueness of labels and unchanged cells in every row
    and column; it does not enumerate row/column permutations.
    """
    p = certificate["order"]
    initial = affine_square(p)
    target = p*(p*p+1)//2
    labels = certificate["lower_labels_of_consecutive_swaps"]
    assert len(labels) == p
    all_swapped_labels = [value for v in labels for value in (v, v+1)]
    assert len(set(all_swapped_labels)) == 2*p
    assert all(1 <= v < p*p for v in labels)
    assert all(v % p != 0 for v in labels), "No selected pair crosses a digit carry."
    initial_position = {value: i for i, value in enumerate(initial)}
    expected_positions = [[initial_position[v], initial_position[v+1]]
                          for v in labels]
    assert expected_positions == certificate["initial_flat_positions_of_swapped_pairs"]
    assert len({i for pair in expected_positions for i in pair}) == 2*p

    r = certificate["zigzag_row_residues"]
    raw = certificate["raw_low_digit_residues"]
    a = certificate["missing_residue"]
    beta = certificate["row_translation"]
    assert sorted(r) == list(range(p))
    assert raw == [(r[c]+3*c) % p for c in range(p)]
    assert a not in raw and beta == (p-1-a) % p
    assert sum(v*v for v in raw) % p == 3*pow(2, -1, p) % p
    assert diagonals(initial, p) == (target, target)

    current = initial[:]
    position = initial_position.copy()
    required_labels = set(range(1, p*p+1))
    proper_prefixes = []
    prefix_defect_endpoints = []
    for k in range(p+1):
        assert len(current) == p*p and set(current) == required_labels
        rows, columns = row_column_sums(current, p)
        rd = [v-target for v in rows]
        cd = [v-target for v in columns]
        assert all(abs(v) <= 1 for v in rd+cd)
        row_nonzero = [i for i, v in enumerate(rd) if v]
        col_nonzero = [i for i, v in enumerate(cd) if v]
        assert len(row_nonzero) <= 2 and len(col_nonzero) <= 2
        if k in (0, p):
            assert not row_nonzero and not col_nonzero
            proper_prefixes.append(k)
        else:
            assert sorted(rd[i] for i in row_nonzero) == [-1, 1]
            assert sorted(cd[i] for i in col_nonzero) == [-1, 1]
            prefix_defect_endpoints.append({
                "prefix": k,
                "positive_row": rd.index(1),
                "negative_row": rd.index(-1),
                "positive_column": cd.index(1),
                "negative_column": cd.index(-1),
            })
        if k < p:
            v = labels[k]
            i, j = position[v], position[v+1]
            assert [i, j] == expected_positions[k], "Pairs must remain disjoint."
            current[i], current[j] = current[j], current[i]
            position[v], position[v+1] = j, i

    changed = {i for i, (x, y) in enumerate(zip(initial, current)) if x != y}
    assert len(changed) == 2*p
    changed_per_row = [sum(i*p+j in changed for j in range(p)) for i in range(p)]
    changed_per_col = [sum(i*p+j in changed for i in range(p)) for j in range(p)]
    assert changed_per_row == changed_per_col == [2]*p
    assert all(any(initial[i*p+j] == current[i*p+j] for j in range(p))
               for i in range(p))
    assert all(any(initial[i*p+j] == current[i*p+j] for i in range(p))
               for j in range(p))
    assert current != initial
    distance = transposition_distance(initial, current)
    assert distance == p
    # If final[i,j] = initial[rho(i),sigma(j)], any unchanged cell forces
    # rho(i)=i and sigma(j)=j because initial labels are unique. Every row
    # and column contains an unchanged cell, forcing rho=sigma=identity,
    # in contradiction with the nonempty changed support.
    report = dict(certificate)
    report.update({
        "verified_prefixes": p+1,
        "all_prefixes_normal_permutations": True,
        "all_prefixes_have_unit_row_and_column_defects": True,
        "strict_intermediate_defective_rows": 2,
        "strict_intermediate_defective_columns": 2,
        "proper_prefixes": proper_prefixes,
        "prefix_defect_endpoints_zero_based": prefix_defect_endpoints,
        "initial_is_normal_magic": True,
        "final_is_normal_semimagic": True,
        "final_is_distinct": True,
        "number_of_pairwise_disjoint_consecutive_label_swaps": p,
        "changed_cells": len(changed),
        "changed_cells_per_row": changed_per_row,
        "changed_cells_per_column": changed_per_col,
        "transposition_distance": distance,
        "unchanged_cell_in_every_row_and_column": True,
        "outside_initial_row_column_permutation_orbit": True,
    })
    return report, current


def validation_suite() -> dict:
    results = [verify_worm(construct_worm(p))[0] for p in VALIDATION_ORDERS]
    return {
        "construction": "Affine square with slopes 2 and 3; zigzag unit-defect worm",
        "verification": "Deterministic exact integer replay of every prefix",
        "admissible_orders": "Every order at least five and coprime to six",
        "orders": list(VALIDATION_ORDERS),
        "all_checks_passed": True,
        "scope": "Escape from the affine family only; no general connectivity or mixing claim",
        "results": results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("p", nargs="?", type=int, default=7)
    parser.add_argument("--json", action="store_true", help="print the full certificate as JSON")
    parser.add_argument("--validate-suite", action="store_true",
                        help="verify orders 5, 7, 11, 13, 17, 25, 31, 35, 101 and print JSON")
    args = parser.parse_args()
    if args.validate_suite:
        print(json.dumps(validation_suite(), indent=2))
        return
    report, final = verify_worm(construct_worm(args.p))
    if args.json:
        report["final_square"] = [final[i*args.p:(i+1)*args.p] for i in range(args.p)]
        print(json.dumps(report, indent=2))
        return
    p = args.p
    print(f"Order {p}: verified {p} disjoint adjacent-label swaps and all {p+1} prefixes.")
    print("Swap lower labels:", " ".join(map(str, report["lower_labels_of_consecutive_swaps"])))
    print(f"Each strict prefix has two unit-defect rows and two unit-defect columns.")
    print(f"Endpoint: normal semimagic, {2*p} changed cells, transposition distance {p}.")
    print("Endpoint lies outside the starting row/column permutation orbit.")
    print("Final square:")
    width = len(str(p*p))
    for i in range(p):
        print(" ".join(f"{v:{width}d}" for v in final[i*p:(i+1)*p]))


if __name__ == "__main__":
    main()
