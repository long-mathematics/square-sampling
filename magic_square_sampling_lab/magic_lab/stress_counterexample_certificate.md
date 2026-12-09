# Order-seven obstruction to distance-four magic-square sampling

## Result

The normal magic square of order seven

```
 1 18 35 45 13 23 40
 9 26 36  4 21 31 48
17 34 44 12 22 39  7
25 42  3 20 30 47  8
33 43 11 28 38  6 16
41  2 19 29 46 14 24
49 10 27 37  5 15 32
```

is isolated among normal magic squares under moves of entry-transposition
distance at most four. In fact, it has no other **semimagic** square within
that distance: the obstruction already holds before the two diagonals are
imposed. All its rows, columns, and principal diagonals sum to 175, and
each entry 1 through 49 occurs exactly once.

The square has the explicit formula

```
A[i,j] = 7*((i+2*j)%7) + ((i+3*j)%7) + 1,  i,j=0,...,6.
```

The standard Siamese order-seven square is also isolated:

```
30 39 48  1 10 19 28
38 47  7  9 18 27 29
46  6  8 17 26 35 37
 5 14 16 25 34 36 45
13 15 24 33 42 44  4
21 23 32 41 43  3 12
22 31 40 49  2 11 20
```

Thus the radius-two repair graph, equivalently the graph of magic squares
at Cayley distance at most four, is **not connected in general**. The
positive exhaustive connectivity result at order four and large-component
explorations at order five do not extend to arbitrary order.

## Two independent exhaustive implementations

The pre-existing general implementation `magic_trade_sampler.cpp` reports
degree zero for both squares. Its records are
`stress_n7_affine_initial_degree.json` and
`stress_n7_siamese_initial_degree.json`.

A second, standalone implementation, `stress_exhaustive.cpp`, does not
include or reuse `magic_trade_graph.hpp`, its pruned catalogue, or a cached
graph. It enumerates **32,693,094 candidate support/permutation pairs for
each seed**, and finds zero candidates preserving all row and column sums.
The full case counts and the exact input arrays are recorded in
`stress_n7_affine_independent.json` and
`stress_n7_siamese_independent.json`.

### Why the enumeration is exhaustive

Let a nonidentity permutation carry the entries of a square A into a
different square B, and suppose its minimum number of transpositions is
at most four. Restrict the permutation to its changed-cell support. It
has no fixed points there. If the support has size k and consists of c
cycles, its transposition distance is k-c, and c<=k/2. Consequently k<=8.

Any affected row or column must contain at least two changed cells: a
single changed entry would give a nonzero change to that line's sum.
Thus the exact affected row and column sets each have size at most four.

The verifier therefore enumerates:

1. Every exact affected row set and column set, each of size 2, 3, or 4.
2. Every support of size at most eight in that selected grid, containing
   at least two cells in every selected row and column.
3. Every fixed-point-free permutation of the support whose exact Cayley
   distance is at most four.

It computes the row and column changes directly from the integer entries.
It does not use the first implementation's symbolic pruning. If a candidate
passes, it checks diagonal changes and independently verifies the complete
resulting square and relative permutation distance. Distinct support and
permutation descriptions yield distinct neighboring arrays.

### Controls

The independent program also reproduces known nonzero neighborhoods:

| Input | Candidate descriptions | Semimagic neighbors | Magic neighbors |
|---|---:|---:|---:|
| First enumerated order-four square | 152,874 | 160 | 10 |
| Standard Siamese order-five square | 1,403,150 | 204 | 10 |
| Affine order-seven square | 32,693,094 | 0 | 0 |
| Standard Siamese order-seven square | 32,693,094 | 0 | 0 |

The order-four magic neighbors consist of two at distance two and eight
at distance four. All ten order-five neighbors have distance four. These
agree with the earlier independent full-graph and local-support results.

## Dihedral symmetries and complementation do not fix the obstruction

Board rotations/reflections and value complementation `A -> 50-A`
preserve both the magic-square property and Cayley distance. Therefore
every symmetry image of either isolated seed is also trade-isolated.

The affine square has a 16-element orbit under these operations; the
Siamese square has an eight-element orbit. The two orbits are disjoint.
Each orbit remains a closed component when the distance-four chain is
augmented with all these symmetry moves. A routine check of every listed
orbit member, normality, magic sums, and disjointness is provided by
`stress_verify_orbits.py`; the finite orbit lists are saved in
`stress_n7_symmetry_orbits.json`.

## Reproduction

From this directory:

```bash
g++ -O3 -std=c++17 stress_exhaustive.cpp -o stress_exhaustive
./stress_exhaustive 7 stress_n7_affine_seed.txt > stress_n7_affine_independent.json
./stress_exhaustive 7 stress_n7_siamese_seed.txt > stress_n7_siamese_independent.json
./stress_exhaustive 4 n4_seed.txt > stress_n4_independent_control.json
./stress_exhaustive 5 n5_siamese_seed.txt > stress_n5_siamese_independent_control.json
python3 stress_verify_orbits.py
```

This document records the finite exhaustive obstruction and its closed
symmetry orbits. A general symbolic theorem for larger orders is separate
from these computational certificates.
