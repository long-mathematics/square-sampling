#!/usr/bin/env python3
"""Exact counting and uniform completion of two rows with at most two targets.

All row indices are zero based.  ``column_deficits[j]`` is the required sum
of the two unfilled entries in column j.  ``diagonal_deficits`` contains the
remaining sums on the main and anti-diagonal, respectively.  Unused labels
must be distinct members of 1, ..., n**2.

Example::

    problem = TwoRowCompletion(
        n=4, row_indices=(2, 3),
        unused_labels=(5, 6, 7, 8, 9, 10, 11, 12),
        column_deficits=(18, 18, 16, 16),
        first_row_total=34, second_row_total=34,
        diagonal_deficits=(20, 14),
    )
    print(problem.total_count)  # 2
    print(problem.sample())

The output is a pair of row tuples, in the supplied row-index order.  Pass
``random.Random(seed).randrange`` as ``randbelow`` for reproducible sampling;
the default uses ``secrets.randbelow``.

Why this is polynomial
----------------------
The graph on unused labels with edges x+y in {u,v} has maximum degree two
and no cycles: an alternating 2k-cycle would force k*(u-v)=0.  Its components
are paths, whose perfect matching is unique if one exists.  After this forced
pairing, enumerate assignments on at most four diagonal-sensitive columns.
All other pair orientations are counted by a bounded subset-sum DP, and pairs
with the same sum can be bijected to their columns arbitrarily.  There are
O(n**4) sensitive cases and each DP takes O(n**4) arithmetic operations.
All arithmetic is integral; counts have O(n log n) bits.  The uniformity claim
is exact, not an MCMC or asymptotic claim.

This solves a restricted completion problem.  It is not an all-order uniform
sampler of all magic squares, nor a solver for arbitrary two-row targets.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
import itertools
import json
import math
from pathlib import Path
import random
import secrets
from typing import Callable, Iterable, Sequence


RandBelow = Callable[[int], int]
Rows = tuple[tuple[int, ...], tuple[int, ...]]


class UnsupportedTargetsError(ValueError):
    """The requested instance has more than two column target values."""


@dataclass(frozen=True)
class _Pair:
    low: int
    high: int

    @property
    def target(self) -> int:
        return self.low + self.high


@dataclass(frozen=True)
class _Case:
    pair_ids: tuple[int, ...]
    first_values: tuple[int, ...]
    remaining_ids: tuple[int, ...]
    remaining_first_total: int
    orientation_count: int


def _integers(values: Iterable[int], name: str) -> tuple[int, ...]:
    result = tuple(values)
    if any(type(x) is not int for x in result):
        raise ValueError(f"{name} must contain integers")
    return result


def _draw(randbelow: RandBelow, stop: int) -> int:
    if stop <= 0:
        raise AssertionError("cannot choose from an empty set")
    if stop == 1:
        return 0
    value = randbelow(stop)
    if type(value) is not int or not 0 <= value < stop:
        raise ValueError("randbelow(stop) must return an integer in range(stop)")
    return value


def _forced_pairs(labels: tuple[int, ...], targets: set[int]) -> tuple[_Pair, ...] | None:
    label_set = set(labels)
    adjacency = {
        x: tuple(sorted(t - x for t in targets if t - x in label_set and t - x != x))
        for x in labels
    }
    seen: set[int] = set()
    pairs: list[_Pair] = []
    for endpoint in labels:
        if endpoint in seen or len(adjacency[endpoint]) > 1:
            continue
        path: list[int] = []
        previous = None
        current = endpoint
        while current is not None:
            seen.add(current)
            path.append(current)
            following = [x for x in adjacency[current] if x != previous]
            previous, current = current, following[0] if following else None
        if len(path) % 2:
            return None
        for i in range(0, len(path), 2):
            low, high = sorted((path[i], path[i + 1]))
            pairs.append(_Pair(low, high))
    if len(seen) != len(labels):
        raise AssertionError("a graph with two distinct sum targets cannot have a cycle")
    return tuple(sorted(pairs, key=lambda pair: pair.low))


def _orientation_count(pairs: Sequence[_Pair], target: int) -> int:
    target -= sum(pair.low for pair in pairs)
    differences = [pair.high - pair.low for pair in pairs]
    maximum = sum(differences)
    if target < 0 or target > maximum:
        return 0
    # Complementing every orientation preserves the number of solutions.
    target = min(target, maximum - target)
    counts = [0] * (target + 1)
    counts[0] = 1
    for difference in differences:
        for subtotal in range(target, difference - 1, -1):
            counts[subtotal] += counts[subtotal - difference]
    return counts[target]


def _sample_orientations(pairs: Sequence[_Pair], total: int, randbelow: RandBelow) -> list[int]:
    target = total - sum(pair.low for pair in pairs)
    if target < 0:
        raise AssertionError("infeasible orientation target")
    differences = [pair.high - pair.low for pair in pairs]
    suffix: list[dict[int, int]] = [{} for _ in range(len(pairs) + 1)]
    suffix[-1] = {0: 1}
    for index in range(len(pairs) - 1, -1, -1):
        counts = dict(suffix[index + 1])
        difference = differences[index]
        for subtotal, count in suffix[index + 1].items():
            if subtotal + difference <= target:
                counts[subtotal + difference] = counts.get(subtotal + difference, 0) + count
        suffix[index] = counts
    if suffix[0].get(target, 0) == 0:
        raise AssertionError("sampled a case with no orientations")
    first_values: list[int] = []
    for index, pair in enumerate(pairs):
        low_count = suffix[index + 1].get(target, 0)
        high_count = suffix[index + 1].get(target - differences[index], 0)
        if _draw(randbelow, low_count + high_count) < low_count:
            first_values.append(pair.low)
        else:
            first_values.append(pair.high)
            target -= differences[index]
    if target != 0:
        raise AssertionError("orientation backtracking did not reach zero")
    return first_values


class TwoRowCompletion:
    """Compile a restricted two-row instance for exact counting and sampling.

    Malformed inputs raise ValueError.  More than two distinct column deficits
    raise UnsupportedTargetsError.  Well-formed but infeasible instances have
    total_count == 0; calling sample() on one raises ValueError.
    """

    def __init__(
        self,
        n: int,
        row_indices: Sequence[int],
        unused_labels: Iterable[int],
        column_deficits: Sequence[int],
        first_row_total: int,
        diagonal_deficits: Sequence[int],
        second_row_total: int | None = None,
    ) -> None:
        if type(n) is not int or n < 2:
            raise ValueError("n must be an integer at least 2")
        self.n = n
        self.row_indices = _integers(row_indices, "row_indices")
        if len(self.row_indices) != 2 or len(set(self.row_indices)) != 2:
            raise ValueError("row_indices must contain two distinct indices")
        if any(not 0 <= row < n for row in self.row_indices):
            raise ValueError("row indices must be in range(n)")
        self.unused_labels = tuple(sorted(_integers(unused_labels, "unused_labels")))
        if len(self.unused_labels) != 2 * n or len(set(self.unused_labels)) != 2 * n:
            raise ValueError("unused_labels must contain exactly 2*n distinct labels")
        if any(not 1 <= label <= n * n for label in self.unused_labels):
            raise ValueError("unused labels must be in 1, ..., n**2")
        self.column_deficits = _integers(column_deficits, "column_deficits")
        if len(self.column_deficits) != n:
            raise ValueError("column_deficits must have length n")
        targets = set(self.column_deficits)
        if len(targets) > 2:
            raise UnsupportedTargetsError("at most two distinct column deficits are supported")
        self.diagonal_deficits = _integers(diagonal_deficits, "diagonal_deficits")
        if len(self.diagonal_deficits) != 2:
            raise ValueError("diagonal_deficits must have length two")
        if type(first_row_total) is not int:
            raise ValueError("first_row_total must be an integer")
        if second_row_total is not None and type(second_row_total) is not int:
            raise ValueError("second_row_total must be an integer or None")
        self.first_row_total = first_row_total
        self.second_row_total = sum(self.unused_labels) - first_row_total
        self.total_count = 0
        self._cases: list[_Case] = []
        self._pairs: tuple[_Pair, ...] = ()
        self._assignment_factor = 1
        first_row, second_row = self.row_indices
        self._sensitive_columns = tuple(sorted({
            first_row, second_row, n - 1 - first_row, n - 1 - second_row,
        }))
        self._ordinary_columns = tuple(j for j in range(n) if j not in self._sensitive_columns)
        if second_row_total is not None and second_row_total != self.second_row_total:
            return
        if sum(self.column_deficits) != sum(self.unused_labels):
            return
        pairs = _forced_pairs(self.unused_labels, targets)
        if pairs is None or Counter(pair.target for pair in pairs) != Counter(self.column_deficits):
            return
        self._pairs = pairs
        ordinary_target_counts = Counter(self.column_deficits[j] for j in self._ordinary_columns)
        self._assignment_factor = math.prod(math.factorial(count) for count in ordinary_target_counts.values())
        by_target: dict[int, list[int]] = defaultdict(list)
        for pair_id, pair in enumerate(pairs):
            by_target[pair.target].append(pair_id)
        used: set[int] = set()
        chosen_ids: list[int] = []
        chosen_first: list[int] = []
        orientation_cache: dict[tuple[tuple[int, ...], int], int] = {}

        def visit(index: int, first_sum: int, main_sum: int, anti_sum: int) -> None:
            if first_sum > first_row_total or main_sum > self.diagonal_deficits[0] or anti_sum > self.diagonal_deficits[1]:
                return
            if index == len(self._sensitive_columns):
                if (main_sum, anti_sum) != self.diagonal_deficits:
                    return
                remaining_ids = tuple(pair_id for pair_id in range(n) if pair_id not in used)
                remaining_total = first_row_total - first_sum
                cache_key = (remaining_ids, remaining_total)
                if cache_key not in orientation_cache:
                    orientation_cache[cache_key] = _orientation_count([pairs[pair_id] for pair_id in remaining_ids], remaining_total)
                count = orientation_cache[cache_key]
                if count:
                    self._cases.append(_Case(tuple(chosen_ids), tuple(chosen_first), remaining_ids, remaining_total, count))
                return
            column = self._sensitive_columns[index]
            for pair_id in by_target[self.column_deficits[column]]:
                if pair_id in used:
                    continue
                pair = pairs[pair_id]
                used.add(pair_id)
                chosen_ids.append(pair_id)
                for first_value, second_value in ((pair.low, pair.high), (pair.high, pair.low)):
                    chosen_first.append(first_value)
                    main_increment = (first_value if column == first_row else 0) + (second_value if column == second_row else 0)
                    anti_increment = (first_value if column == n - 1 - first_row else 0) + (second_value if column == n - 1 - second_row else 0)
                    visit(index + 1, first_sum + first_value, main_sum + main_increment, anti_sum + anti_increment)
                    chosen_first.pop()
                chosen_ids.pop()
                used.remove(pair_id)

        visit(0, 0, 0, 0)
        self.total_count = self._assignment_factor * sum(case.orientation_count for case in self._cases)

    @property
    def sensitive_case_count(self) -> int:
        """Number of feasible assignments to diagonal-sensitive columns."""
        return len(self._cases)

    def sample(self, randbelow: RandBelow = secrets.randbelow) -> Rows:
        """Draw an exactly uniform completion using exact integer weights."""
        if not self.total_count:
            raise ValueError("the two-row instance has no completion")
        ticket = _draw(randbelow, self.total_count)
        case = self._cases[-1]
        for candidate in self._cases:
            weight = candidate.orientation_count * self._assignment_factor
            if ticket < weight:
                case = candidate
                break
            ticket -= weight
        first = [0] * self.n
        second = [0] * self.n
        for column, pair_id, first_value in zip(self._sensitive_columns, case.pair_ids, case.first_values):
            first[column] = first_value
            second[column] = self._pairs[pair_id].target - first_value
        remaining_pairs = [self._pairs[pair_id] for pair_id in case.remaining_ids]
        first_values = _sample_orientations(remaining_pairs, case.remaining_first_total, randbelow)
        oriented_first = dict(zip(case.remaining_ids, first_values))
        by_target: dict[int, list[int]] = defaultdict(list)
        for pair_id in case.remaining_ids:
            by_target[self._pairs[pair_id].target].append(pair_id)
        for target, pair_ids in by_target.items():
            # Fisher-Yates gives a uniform bijection from pairs to columns.
            for index in range(len(pair_ids) - 1, 0, -1):
                other = _draw(randbelow, index + 1)
                pair_ids[index], pair_ids[other] = pair_ids[other], pair_ids[index]
            columns = [j for j in self._ordinary_columns if self.column_deficits[j] == target]
            for column, pair_id in zip(columns, pair_ids):
                first[column] = oriented_first[pair_id]
                second[column] = target - first[column]
        return tuple(first), tuple(second)


def count_completions(**instance: object) -> int:
    """Convenience wrapper; compile once with TwoRowCompletion for reuse."""
    return TwoRowCompletion(**instance).total_count  # type: ignore[arg-type]


def sample_completion(*, randbelow: RandBelow = secrets.randbelow, **instance: object) -> Rows:
    """Convenience wrapper for an exact uniformly sampled row pair."""
    return TwoRowCompletion(**instance).sample(randbelow=randbelow)  # type: ignore[arg-type]


def _audit_catalog(path: Path, samples_per_prefix: int = 3) -> dict[str, object]:
    """Compare every supported order-four prefix against a complete catalog."""
    n = 4
    target = 34
    squares = [tuple(map(int, line.split())) for line in path.read_text().splitlines() if line.strip()]
    if len(squares) != 7040 or len(set(squares)) != 7040:
        raise ValueError("audit expects the complete set of 7,040 labeled order-four squares")
    for square in squares:
        if sorted(square) != list(range(1, 17)):
            raise ValueError("invalid catalog labels")
        lines = [square[i * n:(i + 1) * n] for i in range(n)]
        lines += [square[j::n] for j in range(n)]
        lines += [tuple(square[i * n + i] for i in range(n)), tuple(square[i * n + n - 1 - i] for i in range(n))]
        if any(sum(line) != target for line in lines):
            raise ValueError("nonmagic catalog entry")
    rng = random.Random(20261119)
    reports: list[dict[str, object]] = []
    for rows in itertools.combinations(range(n), 2):
        fixed_rows = [i for i in range(n) if i not in rows]
        groups: dict[tuple[int, ...], set[Rows]] = defaultdict(set)
        representative: dict[tuple[int, ...], tuple[int, ...]] = {}
        for square in squares:
            prefix = tuple(square[i * n + j] for i in fixed_rows for j in range(n))
            groups[prefix].add((square[rows[0] * n:(rows[0] + 1) * n], square[rows[1] * n:(rows[1] + 1) * n]))
            representative[prefix] = square
        distribution: Counter[tuple[int, int]] = Counter()
        case_distribution: Counter[int] = Counter()
        checked = 0
        sample_count = 0
        weighted_squares = 0
        for prefix, expected in groups.items():
            square = representative[prefix]
            deficits = tuple(target - sum(square[i * n + j] for i in fixed_rows) for j in range(n))
            distinct_targets = len(set(deficits))
            if distinct_targets > 2:
                continue
            problem = TwoRowCompletion(
                n=n, row_indices=rows,
                unused_labels=set(range(1, n * n + 1)) - set(prefix),
                column_deficits=deficits,
                first_row_total=target, second_row_total=target,
                diagonal_deficits=(
                    target - sum(square[i * n + i] for i in fixed_rows),
                    target - sum(square[i * n + n - 1 - i] for i in fixed_rows),
                ),
            )
            if problem.total_count != len(expected):
                raise AssertionError((rows, prefix, problem.total_count, len(expected)))
            for _ in range(samples_per_prefix):
                if problem.sample(randbelow=rng.randrange) not in expected:
                    raise AssertionError(("invalid sample", rows, prefix))
                sample_count += 1
            checked += 1
            weighted_squares += len(expected)
            distribution[(distinct_targets, len(expected))] += 1
            case_distribution[problem.sensitive_case_count] += 1
        reports.append({
            "row_indices": list(rows),
            "all_prefix_groups": len(groups),
            "supported_prefix_groups": checked,
            "supported_squares_with_multiplicity": weighted_squares,
            "verified_samples": sample_count,
            "target_and_completion_distribution": [
                {"distinct_targets": key[0], "completions": key[1], "prefixes": count}
                for key, count in sorted(distribution.items())
            ],
            "sensitive_case_distribution": {str(count): frequency for count, frequency in sorted(case_distribution.items())},
        })
    return {
        "catalog_squares": len(squares),
        "seed": 20261119,
        "row_pairs": reports,
        "total_supported_prefixes": sum(report["supported_prefix_groups"] for report in reports),
        "total_verified_samples": sum(report["verified_samples"] for report in reports),
        "all_counts_match": True,
        "all_samples_in_catalog_completions": True,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--audit", type=Path, help="audit against magic4.txt with all 7,040 labeled squares")
    parser.add_argument("--output", type=Path, help="write the audit JSON to this path")
    args = parser.parse_args()
    if args.audit is None:
        parser.error("supply --audit; import TwoRowCompletion for the reusable API")
    result = _audit_catalog(args.audit)
    encoded = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(encoded)
    print(encoded, end="")


if __name__ == "__main__":
    main()
