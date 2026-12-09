"""Independent small tests for the exact two-row completion sampler.

Run with: python3 -m unittest discover -s magic_lab -p test_two_row_completion.py
The full order-four catalog audit is a separate command in the sampler module.
"""

from collections import defaultdict
from fractions import Fraction
from itertools import permutations
import unittest

from two_row_completion import TwoRowCompletion, UnsupportedTargetsError


TWO_TARGET = dict(
    n=4, row_indices=(2, 3), unused_labels=tuple(range(5, 13)),
    column_deficits=(18, 18, 16, 16), first_row_total=34,
    second_row_total=34, diagonal_deficits=(20, 14),
)

ONE_TARGET = dict(
    n=4, row_indices=(0, 3), unused_labels=(1, 2, 7, 8, 9, 10, 15, 16),
    column_deficits=(17, 17, 17, 17), first_row_total=34,
    second_row_total=34, diagonal_deficits=(10, 24),
)


def brute_completions(instance):
    """Enumerate every permutation, without using the pairing theorem or DP."""
    n = instance["n"]
    row0, row1 = instance["row_indices"]
    result = set()
    for arrangement in permutations(instance["unused_labels"]):
        first, second = arrangement[:n], arrangement[n:]
        if sum(first) != instance["first_row_total"]:
            continue
        if "second_row_total" in instance and sum(second) != instance["second_row_total"]:
            continue
        if tuple(a + b for a, b in zip(first, second)) != instance["column_deficits"]:
            continue
        diagonal = (first[row0] + second[row1], first[n - 1 - row0] + second[n - 1 - row1])
        if diagonal == instance["diagonal_deficits"]:
            result.add((first, second))
    return result


class _NeedDraw(Exception):
    def __init__(self, stop):
        self.stop = stop


def exact_output_law(problem):
    """Explore the finite random-choice tree with rational branch weights."""
    outcomes = defaultdict(Fraction)
    stack = [((), Fraction(1))]
    while stack:
        decisions, mass = stack.pop()
        position = 0

        def choose(stop):
            nonlocal position
            if position == len(decisions):
                raise _NeedDraw(stop)
            value = decisions[position]
            position += 1
            return value

        try:
            result = problem.sample(randbelow=choose)
        except _NeedDraw as needed:
            for value in range(needed.stop):
                stack.append((decisions + (value,), mass / needed.stop))
        else:
            outcomes[result] += mass
    return dict(outcomes)


class TwoRowCompletionTests(unittest.TestCase):
    def test_two_target_count_and_exact_output_law(self):
        expected = brute_completions(TWO_TARGET)
        self.assertEqual(len(expected), 2)
        problem = TwoRowCompletion(**TWO_TARGET)
        self.assertEqual(problem.total_count, len(expected))
        self.assertEqual(exact_output_law(problem), {rows: Fraction(1, 2) for rows in expected})

    def test_one_target_dp_column_permutations_and_exact_output_law(self):
        expected = brute_completions(ONE_TARGET)
        self.assertEqual(len(expected), 8)
        problem = TwoRowCompletion(**ONE_TARGET)
        self.assertEqual(problem.total_count, len(expected))
        self.assertEqual(exact_output_law(problem), {rows: Fraction(1, 8) for rows in expected})

    def test_supplied_row_order(self):
        original = brute_completions(TWO_TARGET)
        instance = dict(TWO_TARGET, row_indices=(3, 2))
        expected = {(second, first) for first, second in original}
        problem = TwoRowCompletion(**instance)
        self.assertEqual(problem.total_count, 2)
        self.assertEqual(exact_output_law(problem), {rows: Fraction(1, 2) for rows in expected})

    def test_odd_order_center_cell_contributes_to_both_diagonals(self):
        # This is a two-row constraint instance, not a whole normal magic square:
        # unequal requested row totals exercise the reusable interface as well.
        instance = dict(
            n=3, row_indices=(1, 2), unused_labels=tuple(range(1, 7)),
            column_deficits=(7, 7, 7), first_row_total=6,
            second_row_total=15, diagonal_deficits=(6, 8),
        )
        expected = brute_completions(instance)
        self.assertEqual(expected, {((1, 2, 3), (6, 5, 4))})
        problem = TwoRowCompletion(**instance)
        self.assertEqual(problem.total_count, 1)
        self.assertEqual(exact_output_law(problem), {rows: Fraction(1) for rows in expected})

    def test_infeasible_diagonals(self):
        instance = dict(TWO_TARGET, diagonal_deficits=(21, 14))
        self.assertEqual(brute_completions(instance), set())
        problem = TwoRowCompletion(**instance)
        self.assertEqual(problem.total_count, 0)
        with self.assertRaisesRegex(ValueError, "no completion"):
            problem.sample()

    def test_infeasible_pairing_even_when_totals_match(self):
        instance = dict(
            n=4, row_indices=(0, 3), unused_labels=tuple(range(1, 9)),
            column_deficits=(6, 6, 12, 12), first_row_total=18,
            second_row_total=18, diagonal_deficits=(9, 9),
        )
        self.assertEqual(brute_completions(instance), set())
        self.assertEqual(TwoRowCompletion(**instance).total_count, 0)

    def test_second_row_and_column_total_consistency(self):
        self.assertEqual(TwoRowCompletion(**dict(TWO_TARGET, second_row_total=35)).total_count, 0)
        self.assertEqual(TwoRowCompletion(**dict(TWO_TARGET, column_deficits=(18, 18, 18, 16))).total_count, 0)
        inferred = dict(TWO_TARGET)
        del inferred["second_row_total"]
        self.assertEqual(TwoRowCompletion(**inferred).total_count, 2)

    def test_input_validation(self):
        with self.assertRaises(UnsupportedTargetsError):
            TwoRowCompletion(**dict(TWO_TARGET, column_deficits=(18, 17, 16, 17)))
        for labels in ((5, 5, 7, 8, 9, 10, 11, 12), (0, 6, 7, 8, 9, 10, 11, 12), (5, 6, 7, 8, 9, 10, 11, 17)):
            with self.assertRaises(ValueError):
                TwoRowCompletion(**dict(TWO_TARGET, unused_labels=labels))
        with self.assertRaises(ValueError):
            TwoRowCompletion(**dict(TWO_TARGET, row_indices=(2, 2)))
        with self.assertRaisesRegex(ValueError, "randbelow"):
            TwoRowCompletion(**TWO_TARGET).sample(randbelow=lambda stop: stop)


if __name__ == "__main__":
    unittest.main()
