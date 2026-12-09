#!/usr/bin/env python3
"""A reversible radius-two repair kernel for normal magic squares.

This is an exactly implemented Markov kernel with uniform stationary law.
General irreducibility is FALSE: order-seven and infinite-family isolated
states obstruct this fixed-radius kernel. Individual
steps are not claimed to produce uniform independent magic-square samples.

An ambient ball consists of permutations at transposition distance at most two:
identity, a transposition, a three-cycle, or two disjoint transpositions. Draw an
intermediate array uniformly from this ball, enumerate its magic repairs in the
same ball, and choose a repair uniformly. A fair hold makes the kernel lazy.
All random choices below use integer arithmetic; Python's random.Random supplies
pseudorandom bits and may be replaced by random.SystemRandom for operating-system
randomness.

Run --verify to exhaustively check the order-three transition matrix using exact
fractions, then demonstrate several valid order-four transitions.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import random
from collections import Counter
from fractions import Fraction
from pathlib import Path


def ball_size(N: int) -> int:
    return 1 + math.comb(N, 2) + 2 * math.comb(N, 3) + 3 * math.comb(N, 4)


def moves(N: int):
    """Each move is a unique tuple of (destination, source) assignments."""
    yield ()
    for a, b in itertools.combinations(range(N), 2):
        yield ((a, b), (b, a))
    for a, b, c in itertools.combinations(range(N), 3):
        yield ((a, b), (b, c), (c, a))
        yield ((a, c), (b, a), (c, b))
    for a, b, c, d in itertools.combinations(range(N), 4):
        yield ((a, b), (b, a), (c, d), (d, c))
        yield ((a, c), (c, a), (b, d), (d, b))
        yield ((a, d), (d, a), (b, c), (c, b))


def apply_move(square: tuple[int, ...], move):
    if not move:
        return square
    out = list(square)
    for dst, src in move:
        out[dst] = square[src]
    return tuple(out)


def cell_lines(n: int):
    result = []
    for i in range(n):
        for j in range(n):
            lines = [i, n+j]
            if i == j:
                lines.append(2*n)
            if i+j == n-1:
                lines.append(2*n+1)
            result.append(tuple(lines))
    return result


def defects(square: tuple[int, ...], n: int, memberships=None):
    memberships = memberships or cell_lines(n)
    S = n*(n*n+1)//2
    result = [-S]*(2*n+2)
    for value, lines in zip(square, memberships):
        for line in lines:
            result[line] += value
    return result


def is_magic(square: tuple[int, ...], n: int):
    return (len(square) == n*n and set(square) == set(range(1, n*n+1))
            and not any(defects(square, n)))


def valid_repair_moves(intermediate: tuple[int, ...], n: int):
    """Enumerate moves giving magic repairs, without copying full arrays.

    The membership check only updates lines touched by at most four cells.
    Every ambient candidate already has the correct multiset of entries.
    """
    memberships = cell_lines(n)
    original = defects(intermediate, n, memberships)
    bad = sum(value != 0 for value in original)
    for move in moves(n*n):
        delta = {}
        for dst, src in move:
            difference = intermediate[src]-intermediate[dst]
            for line in memberships[dst]:
                delta[line] = delta.get(line, 0)+difference
        changed_bad = bad
        for line, difference in delta.items():
            changed_bad += (original[line]+difference != 0)-(original[line] != 0)
        if changed_bad == 0:
            yield move


def repairs(intermediate: tuple[int, ...], n: int):
    """Materialize repairs when a caller actually needs each complete array."""
    for move in valid_repair_moves(intermediate, n):
        yield apply_move(intermediate, move)


def random_ball_member(square: tuple[int, ...], rng):
    """Exact uniform draw from the ball; no enumeration is required."""
    N = len(square)
    counts = (1, math.comb(N, 2), 2*math.comb(N, 3), 3*math.comb(N, 4))
    ticket = rng.randrange(sum(counts))
    kind = 0
    while ticket >= counts[kind]:
        ticket -= counts[kind]
        kind += 1
    if kind == 0:
        return square
    positions = sorted(rng.sample(range(N), kind+1))
    if kind == 1:
        a, b = positions
        move = ((a, b), (b, a))
    elif kind == 2:
        a, b, c = positions
        if rng.randrange(2):
            move = ((a, b), (b, c), (c, a))
        else:
            move = ((a, c), (b, a), (c, b))
    else:
        a, b, c, d = positions
        move = (
            ((a, b), (b, a), (c, d), (d, c)),
            ((a, c), (c, a), (b, d), (d, b)),
            ((a, d), (d, a), (b, c), (c, b)),
        )[rng.randrange(3)]
    return apply_move(square, move)


def step(square: tuple[int, ...], n: int, rng, lazy=True):
    if n < 1 or not is_magic(square, n):
        raise ValueError('The initial state must be a normal magic square.')
    if lazy and rng.randrange(2) == 0:
        return square
    intermediate = random_ball_member(square, rng)
    chosen = None
    count = 0
    # Reservoir sampling makes the repair exactly uniform without storing them.
    for move in valid_repair_moves(intermediate, n):
        count += 1
        if rng.randrange(count) == 0:
            chosen = move
    if chosen is None:
        raise AssertionError('The previous magic square must be a repair.')
    return apply_move(intermediate, chosen)


def all_magic3():
    answer = []
    for p in itertools.permutations(range(1, 10)):
        if (p[0]+p[1]+p[2] == 15 and p[3]+p[4]+p[5] == 15
            and p[0]+p[3]+p[6] == 15 and p[1]+p[4]+p[7] == 15
            and p[0]+p[4]+p[8] == 15 and p[2]+p[4]+p[6] == 15):
            answer.append(p)
    return answer


def verify():
    n = 3
    squares = all_magic3()
    assert len(squares) == 8
    assert all(is_magic(x, n) for x in squares)
    lookup = {x: i for i, x in enumerate(squares)}
    b = ball_size(n*n)
    matrix = [[Fraction(0) for _ in squares] for _ in squares]
    cache = {}
    fiber_sizes = Counter()
    for i, x in enumerate(squares):
        ambient = [apply_move(x, move) for move in moves(n*n)]
        assert len(ambient) == b and len(set(ambient)) == b
        for y in ambient:
            if y not in cache:
                cache[y] = tuple(repairs(y, n))
                assert len(cache[y]) == len(set(cache[y]))
                fiber_sizes[len(cache[y])] += 1
            fiber = cache[y]
            assert x in fiber
            for z in fiber:
                assert z in lookup
                matrix[i][lookup[z]] += Fraction(1, b*len(fiber))
    assert all(sum(row) == 1 for row in matrix)
    assert all(matrix[i][j] == matrix[j][i] for i in range(8) for j in range(8))
    reached = {0}
    while True:
        enlarged = reached | {j for i in reached for j in range(8) if matrix[i][j]}
        if enlarged == reached:
            break
        reached = enlarged
    assert len(reached) == 8
    x4 = (1, 2, 15, 16, 12, 14, 3, 5, 13, 7, 10, 4, 8, 11, 6, 9)
    if not is_magic(x4, 4):
        candidate_path = Path(__file__).with_name('magic4.txt')
        x4 = tuple(map(int, candidate_path.read_text().splitlines()[0].split()))
    assert is_magic(x4, 4)
    rng = random.Random(20261119)
    trajectory = [x4]
    for _ in range(20):
        x4 = step(x4, 4, rng)
        assert is_magic(x4, 4)
        trajectory.append(x4)
    # A deterministic nontrivial move changes both row and column memberships.
    witness_x = (1, 2, 15, 16, 12, 14, 3, 5, 13, 7, 10, 4, 8, 11, 6, 9)
    witness_z = (1, 6, 11, 16, 12, 10, 7, 5, 13, 3, 14, 4, 8, 15, 2, 9)
    witness_y = apply_move(witness_x, ((1, 14), (14, 1), (2, 13), (13, 2)))
    witness_fiber = tuple(repairs(witness_y, 4))
    assert is_magic(witness_x, 4) and is_magic(witness_z, 4)
    assert witness_x in witness_fiber and witness_z in witness_fiber
    report = {
        'order3_magic_count': len(squares),
        'order3_ball_size': b,
        'order3_distinct_intermediates': len(cache),
        'order3_intermediate_fiber_sizes': dict(sorted(fiber_sizes.items())),
        'order3_transition_rows_sum_exactly_one': True,
        'order3_transition_matrix_exactly_symmetric': True,
        'order3_kernel_connected': True,
        'order3_nonlazy_transition_matrix': [[str(v) for v in row] for row in matrix],
        'order4_ball_size': ball_size(16),
        'order4_demonstration_steps': 20,
        'order4_demonstration_distinct_states': len(set(trajectory)),
        'order4_demonstration_all_states_magic': True,
        'order4_nontrivial_transition_witness': {
            'start': witness_x,
            'intermediate': witness_y,
            'end': witness_z,
            'repair_fiber_size': len(witness_fiber),
            'both_endpoints_in_repair_fiber': True,
            'this_intermediate_lazy_transition_contribution': str(Fraction(1, 2*ball_size(16)*len(witness_fiber))),
        },
        'general_polynomial_mixing_proved': False,
    }
    print(json.dumps(report, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    if args.verify:
        verify()
    else:
        parser.print_help()


if __name__ == '__main__':
    main()
