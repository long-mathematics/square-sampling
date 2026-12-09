#!/usr/bin/env python3
"""Independent exact checks of regular_array_means.cpp (stdlib only).

Use literal, ordered column-capacity vectors; no histogram compression or
selection multiplicities from the C++ algorithm are used.  A second state
coordinate counts a selected perfect matching by its actual column bitmask.
Run: python verify_small_cases.py [TSV ...] [--max-n 6]
"""

import argparse
import csv
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import factorial
from pathlib import Path


def count(n, degree, *, zero_diagonal=False, marked_matching=False):
    """Count matrices, or pairs (matrix, a contained perfect matching)."""
    subsets = tuple(combinations(range(n), degree))
    choices = tuple(
        tuple(s for s in subsets if not zero_diagonal or row not in s)
        for row in range(n)
    )

    @lru_cache(None)
    def visit(row, capacities, used):
        if row == n:
            return int(not any(capacities))
        remaining = n - row
        if sum(capacities) != remaining * degree:
            return 0
        if any(c < 0 or c > remaining for c in capacities):
            return 0
        total = 0
        for columns in choices[row]:
            if any(capacities[j] == 0 for j in columns):
                continue
            next_capacities = list(capacities)
            for j in columns:
                next_capacities[j] -= 1
            next_capacities = tuple(next_capacities)
            if marked_matching:
                for j in columns:
                    if not (used >> j) & 1:
                        total += visit(row + 1, next_capacities, used | (1 << j))
            else:
                total += visit(row + 1, next_capacities, 0)
        return total

    return visit(0, (degree,) * n, 0)


def check(condition, description):
    if not condition:
        raise AssertionError(description)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tsv", nargs="*", type=Path)
    parser.add_argument("--max-n", type=int, default=6)
    args = parser.parse_args()
    check(1 <= args.max_n <= 6, "This verifier is intended for 1 <= max-n <= 6")
    paths = args.tsv or [Path(__file__).with_name("regular_array_counts.tsv")]
    check(bool(paths), "No result TSVs found")

    exact = {}
    identities = 0
    for n in range(1, args.max_n + 1):
        N = [count(n, d) for d in range(n + 1)]
        D = [count(n, d, zero_diagonal=True) for d in range(n + 1)]
        S = [count(n, d, marked_matching=True) for d in range(n + 1)]
        m = [Fraction(S[d], N[d]) for d in range(n + 1)]
        derangements = sum((-1) ** j * (factorial(n) // factorial(j))
                           for j in range(n + 1))
        check(m[n] == factorial(n), f"m_{{{n},{n}}} != n!")
        check(m[n - 1] == derangements, f"m_{{{n},{n - 1}}} != !n")
        check(m[0] == 0 and m[1] == 1, f"Endpoint means failed for n={n}")
        identities += 4
        for d in range(n + 1):
            check(N[d] == N[n - d], f"Complement count n={n},d={d}")
            check(S[n - d] == factorial(n) * D[d],
                  f"Complement permanent incidence n={n},d={d}")
            exact[n, d] = (N[d], factorial(n) * D[d])
            identities += 2
            if d:
                check(S[d] == factorial(n) * D[d - 1],
                      f"Fixed contained matching n={n},d={d}")
                check(N[d] * m[d] == N[d - 1] * m[n - d + 1],
                      f"Adjacent-degree incidence n={n},d={d}")
                identities += 2
        print(f"n={n}: all {n + 1} degrees verified; N={N}")

    comparisons = 0
    for path in paths:
        seen = set()
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                n, d = int(row["n"]), int(row["degree"])
                if n > args.max_n:
                    continue
                check((n, d) not in seen, f"Duplicate row in {path}: {(n, d)}")
                seen.add((n, d))
                expected_N, expected_Q = exact[n, d]
                check(int(row["regular_count"]) == expected_N,
                      f"Regular count mismatch in {path}: {(n, d)}")
                check(int(row["marked_complement_count"]) == expected_Q,
                      f"Marked complement mismatch in {path}: {(n, d)}")
                comparisons += 2
        required = {(n, d) for n in range(1, args.max_n + 1)
                    for d in range(n // 2 + 1)}
        check(seen == required, f"Missing or unexpected rows in {path}")
        print(f"{path.name}: {len(seen)} rows; both exact integer columns agree")
    print(f"PASS: {comparisons} TSV integer comparisons and {identities} "
          "independent identity/endpoint checks")


if __name__ == "__main__":
    main()
