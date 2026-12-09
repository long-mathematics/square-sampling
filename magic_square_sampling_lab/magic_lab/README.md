# Exact experiments for normal magic-square sampling

These programs concern **normal** squares: the entries are exactly
`1,...,n*n`, and every row, every column, and both principal diagonals sum to
`n*(n*n+1)/2`. Rotations and reflections are counted separately.

## Main result: fixed-radius trade graphs are disconnected

The proposed all-order connectivity target is now **refuted**. The affine
normal magic square

```
A[i,j] = p*((i+2*j)%p) + ((i+3*j)%p) + 1
```

has no distinct array with the same entries and row/column sums within
`k` entry transpositions whenever the prime order satisfies `p > 4**k`.
Equivalently, every nontrivial such trade has distance at least
`ceil(log(p)/log(4))`. This is a theoretical infinite-family result; its
proof does not use the enumeration programs.

The affine and standard Siamese order-seven squares are already isolated
at distance four. Two independent programs verify this. The fresh
standalone verifier checks **32,693,094 candidates for each square**, with
zero semimagic neighbors. Their dihedral/complement orbits have sizes 16
and 8 and are disjoint, so adjoining those symmetries does not fix
connectivity either.

An additional exact Smith-normal-form calculation over the complete
18,110-template list gives exceptional primes only 2, 3, 5, and 7.
Consequently the same affine family is isolated at distance four for
every prime at least 11, and the independent order-seven verification
extends this computer-assisted conclusion to **every prime at least 7**.
Two independent abstract-template enumerators produce byte-identical
lists. The analytic `p > 4**k` theorem remains independent of this audit.

Primary new sources and certificates:

- `theory_affine_obstruction.tex` and its snippet: complete energy,
  determinant, modular-rank, and digit-freezing proof.
- `stress_counterexample_certificate.md`: explicit order-seven examples,
  enumeration completeness, controls, and symmetry-orbit explanation.
- `stress_exhaustive.cpp`: independent direct numerical checker.
- `stress_n7_affine_independent.json` and
  `stress_n7_siamese_independent.json`: complete output records.
- `stress_verify_orbits.py` and `stress_n7_symmetry_orbits.json`:
  disjoint closed symmetry orbits.
- `dump_trade_templates.cpp`, `template_rank_audit.py`, and
  `template_rank_records.json`: complete template Smith audit (requires
  SymPy).
- `stress_dump_templates_independent.cpp`, `stress_compare_templates.py`,
  and `stress_distance4_template_comparison.json`: independent template
  completeness check.

No fixed move radius or fixed changed-cell bound can give an irreducible
chain for all orders. This does not rule out a different polynomial-time
uniform sampler using structured large moves, an enlarged state space,
or a non-Markov construction. The revised research note explains these
limits and the precise obstruction to one rare-large-radius mixture.

Reproduce the new obstruction checks from this directory:

```bash
g++ -O3 -std=c++17 stress_exhaustive.cpp -o stress_exhaustive
./stress_exhaustive 7 stress_n7_affine_seed.txt
./stress_exhaustive 7 stress_n7_siamese_seed.txt
python3 stress_verify_orbits.py
python3 stress_compare_templates.py
python3 template_rank_audit.py distance4_templates.txt
```

## Direct lazy Metropolis implementation (known to be reducible)

`magic_trade_graph.hpp` and `magic_trade_sampler.cpp` implement the graph
whose vertices are all normal magic squares and whose edges join pairs at
entry-transposition distance at most four. The implementation works for
general order `n`, subject to ordinary integer and resource limits; it does
not use the enumerated order-four database to propose moves.

**This kernel has proved uniform stationary distribution and polynomial
work per step, but it is reducible at order seven and infinitely many
orders. It is not a general uniform sampler.** The CLI reports this in
every chain result. The finite-order graph calculations below remain
valid.

Build and run from this directory:

```bash
g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic magic_trade_sampler.cpp -o magic_trade_sampler
./magic_trade_sampler degree 5 n5_siamese_seed.txt
./magic_trade_sampler neighbors 5 n5_siamese_seed.txt
./magic_trade_sampler chain 4 200 20261119 n4_seed.txt
./magic_trade_sampler validate4 magic4.txt magic4_cayley4_edges.tsv
./magic_trade_sampler checkpath 5 n5_connection_path.txt
```

The degree, neighbor, and chain commands accept `-` or an omitted filename
to read one square from standard input. Input is exactly `n*n` whitespace-
separated integers. The `chain` arguments are order, number of steps,
reproducible integer seed, and optional input file. JSON output includes
the final square and accepted/proposed move counts. Neighbor JSON prints
complete arrays, whose output size is additional to enumeration cost.

### Exact neighborhood enumeration

A nontrivial trade at Cayley distance at most four changes at most eight
entries. Each affected row and column contains at least two changed cells,
since one nonzero change could not preserve its sum. Thus its support
occupies at most four rows and four columns. Choose its **exact** affected
row and column sets, embed a constant-size support in their at-most-4-by-4
grid, and enumerate the fixed-point-free relative permutations of that
support with distance at most four.

The code precomputes 18,110 local templates, independently of `n`. It checks
row, column, and diagonal changes using only the at-most-eight affected
entries. A line equation that would equate two distinct entries is pruned.
Every valid neighbor occurs once because its affected row/column sets,
changed-cell support, and relative permutation are unique.

There are O(n^8) choices of the affected row and column sets, with a fixed
number of templates per choice. Therefore a complete neighborhood visit
takes **O(n^8) arithmetic operations**, with the usual polynomial logarithmic
bit overhead. `visit_moves` passes constant-size move records to a callback;
it does not copy an entire square for each neighbor. `degree` only counts,
and `select_neighbor` returns one selected record. A full array is copied
only when the chain actually proposes a new state. Streaming topology
enumerates row and column combinations on demand in length-four buffers,
so it uses **O(n^2) working storage** for the current/proposed arrays plus
a constant template catalog. For the small validation cases the CLI caches compiled
templates (`n <= 5`); it streams them for larger orders.

The convenience function `neighbors(square,n)` returns constant-size move
records. Returning or printing every full neighboring array necessarily
adds O(degree times n^2) output work, but the chain does not do that.

### Uniform stationarity and the implemented transition

Let `d(x)` be the exact graph degree. At each step:

1. With probability one half, stay at `x`.
2. Otherwise propose uniformly from `{x}` together with its neighbors.
3. If the proposal is `z != x`, accept with probability
   `min(1,(d(x)+1)/(d(z)+1))`.

For adjacent distinct states this gives

```
Q(x,z) = 1 / (2*max(d(x)+1,d(z)+1)) = Q(z,x).
```

The kernel is symmetric and lazy, hence the uniform distribution is
stationary. Current degree is cached, one neighbor is selected by its exact
index, and the proposed degree is counted in a second neighborhood scan.
Each step therefore has O(n^8) arithmetic work. Acceptance uses an exact
integer comparison against a uniform bounded integer; no floating-point
acceptance probability is used. The executable uses `std::mt19937_64` for
reproducible experiments and standard `uniform_int_distribution` draws.

### Verification completed

The implementation was compiled as C++17 with `-Wall -Wextra -Wpedantic`
without diagnostics. Its neighborhoods were checked for **all 7,040**
order-four squares against the independently computed pairwise Cayley
graph. Every degree and every one of its **56,384 undirected edges** agrees;
there are no duplicate generated neighbors, and each generated square and
exact distance was checked. This is saved in
`general_sampler_n4_validation.json`.

At order five, the full ten-neighbor Siamese neighborhood exactly matches
the independent changed-support enumeration. The general implementation
also generates every edge of the independently verified 13-edge seed
connection certificate. Cached and streaming enumeration give identical
complete neighborhoods for the order-four and order-five test seeds. A
200-step chain execution proposed 93 nonself moves, accepted 86, and ended
at a verified normal magic square. This execution is a functional check,
not a statistical uniformity or mixing test.

Validation records are `general_sampler_seed_validation.json`,
`general_sampler_n5_path_validation.json`,
`general_sampler_streaming_validation.json`, and
`general_sampler_chain_run.json`. The small streaming cross-check can be
reproduced with:

```bash
g++ -O3 -std=c++17 validate_streaming.cpp -o validate_streaming
./validate_streaming n4_seed.txt n5_siamese_seed.txt
```

## Reproduction

```bash
g++ -O3 -std=c++17 enumerate4.cpp -o enumerate4
./enumerate4 magic4.txt
python3 analyze.py
g++ -O3 -std=c++17 distances.cpp -o distances
./distances magic4.txt > distance_results.txt
g++ -O3 -std=c++17 semimagic4.cpp -o semimagic4
./semimagic4 > semimagic_results.txt
python3 row_proposals.py
g++ -O3 -std=c++17 block_moves.cpp -o block_moves
./block_moves magic4.txt 2 > block2_results.txt
./block_moves magic4.txt 3 > block3_results.txt
python3 maximal_blocks.py
g++ -O3 -std=c++17 cayley_moves.cpp -o cayley_moves
./cayley_moves magic4.txt magic4_cayley4_edges.tsv > cayley_results.txt
g++ -O3 -std=c++17 local_neighborhood.cpp -o local_neighborhood
./local_neighborhood > n5_local_results.txt
g++ -O3 -std=c++17 bfs5.cpp -o bfs5
./bfs5 2000 25 > n5_bfs_results.txt
# Optional larger stress test and independently checkable seed connection:
./bfs5 100000 25 > n5_bfs_large_results.txt
./bfs5 100000 30 certificate > n5_connection_run.txt
python3 verify_connection.py > n5_connection_validation.json
```

The basic enumeration and sampling Python programs use the standard
library. The Smith audit requires SymPy; spectral experiments require
NumPy and SciPy. C++17 suffices. Binary executables are generated locally
and are not distributed.

## Exhaustiveness of the order-four enumeration

Write the rows as `(a,b,c,d)`, `(e,f,g,h)`, `(i,j,k,l)`, `(m,n,o,p)`.
All first and second ordered rows with distinct entries and sum 34 are
enumerated. For each disjoint pair, enumerate `j` in `1,...,16`. The remaining
entries are forced by the linear equations:

```
j+k = (34-g+e-f+h)/2
i   = d+g+j-a-e
l   = a+f+k-d-h
m   = 34-a-e-i
n   = 34-b-f-j
o   = 34-c-g-k
p   = 34-d-h-l
```

Checking the range and pairwise distinctness then yields exactly 7,040
squares. Each square has a unique first two rows and entry `j`, so there
are no duplicates. `analyze.py` independently verifies every row, column,
diagonal, distinctness condition, and uniqueness. It also enumerates all
`9!` permutations for order three and obtains eight squares.

## Digit construction coverage

For every square, put `L=(A-1)//n` and `M=(A-1)%n`. Orthogonal Latin squares
with this digit map can produce a target only when both arrays are Latin.

| Property | Order 3 | Order 4 |
|---|---:|---:|
| All normal oriented squares | 8 | 7,040 |
| Quotient digits Latin | 8 | 2,432 |
| Remainder digits Latin | 8 | 2,048 |
| Both Latin | 8 | 1,536 |
| Both Latin, both diagonal digit sums balanced | 8 | 1,536 |
| Both digit arrays diagonal Latin | 0 | 1,152 |

Thus the standard orthogonal-Latin digit construction reaches only
`1536/7040 = 12/55` of order-four normal magic squares.

## All small-support moves

`distances.cpp` checks all 24,777,280 unordered pairs of squares. A move is
allowed whenever the squares differ in at most the specified number of
cells; no restriction is imposed on the numerical trade.

| Maximum changed cells | Component-size histogram (size : number) |
|---|---|
| 4 | 1:2816, 2:896, 4:608 |
| 6 | 1:2560, 2:768, 4:544, 8:96 |
| 8 | 7040:1 |

These are finite exhaustive results, not an asymptotic connectivity or
mixing theorem. Minimum distance between distinct squares is four.

## Cayley-distance repair graph

Distance here is the minimum number of arbitrary entry transpositions,
equal to `16 - number_of_cycles` of the relative entry permutation.
The graph joining magic squares at Cayley distance at most four is
**connected**. At threshold two or three it has the same 4,320 components
as the four-cell graph. Therefore radius two is the smallest radius whose
two-stage repair graph is connected at order four.

The two-stage repair kernel samples a permutation uniformly from the
radius-`r` ball of the current magic square, then samples uniformly among
magic squares in the radius-`r` ball of that intermediate permutation.
Its adjacency is exactly Cayley distance at most `2r`. These graph tests
establish finite-order irreducibility only, not rapid mixing or exact
stationarity after a finite deterministic run.

All pairwise Cayley distances at order four are even:

| Distance | Unordered pairs |
|---:|---:|
| 2 | 3,328 |
| 4 | 53,056 |
| 6 | 229,056 |
| 8 | 1,008,640 |
| 10 | 3,888,640 |
| 12 | 10,404,608 |
| 14 | 9,189,952 |

Thus all enumerated order-four magic squares have the same permutation
parity. The radius-two ball in the full permutation space on `N` entries
has size `1 + choose(N,2) + 2*choose(N,3) + 3*choose(N,4)`, which is 6,701
at `N=16`.

The order-four graph has 56,384 undirected edges, minimum degree five,
and maximum degree 27. The TSV lists zero-based endpoint indices in the
order of `magic4.txt`. The degree histogram is saved with the Cayley
results. At order three, Cayley threshold three is connected, while
threshold two has eight isolated vertices, so repair radius two is again
the smallest connected radius.

### An order-five neighborhood and bounded explorations

For the standard Siamese square

```
17 24  1  8 15
23  5  7 14 16
 4  6 13 20 22
10 12 19 21  3
11 18 25  2  9
```

there are exactly ten distinct magic neighbors at Cayley distance at most
four. Each has distance exactly four and changes eight cells. The result
is exhaustive for that one neighborhood: distance at most four moves at
most eight entries; a changed-cell support cannot contain exactly one
cell in an affected row or column; the program enumerates every remaining
support and every fixed-point-free relative permutation at the specified
distance. All ten output squares are independently checked.

The cached BFS implementation also prunes a move if a line constraint
would require two distinct entries to be equal. This reduces 1,403,150
raw support/permutation descriptions to 240,502 potentially valid move
templates. It preserves every possible normal-magic neighbor.

Two bounded BFS explorations stop after discovering 2,001 states:

| Seed | Vertices whose entire neighborhoods were processed | Maximum discovered BFS depth | Closed component? |
|---|---:|---:|---|
| Siamese square above | 231 | 4 | No |
| `A[i,j] = 5*((i+2*j)%5) + ((i+3*j)%5) + 1` | 537 | 5 | No |

All saved states were independently verified as normal magic squares.
The two discovered sets are disjoint at this exploration cap. Neither
result proves connectivity at order five, a lower bound on component
size beyond the explored states, or a mixing-time bound. In particular,
the existence of ten immediate moves does not by itself rule out a small
closed component; the bounded explorations check that additional risk
to the extent stated.

A subsequent exploration raised the discovery cap to 100,000 and allowed
25 seconds per seed. The Siamese search discovered 100,002 states after
processing 24,541 vertices (the cap was crossed while adding one complete
neighborhood); the affine search reached its time limit after processing
31,052 vertices and discovering 98,359 states. Their discovered sets
intersect in **64** squares, so the two seeds belong to the same component,
which has at least **198,297** vertices. Neither component exploration
closed. The Siamese discovered set contains 49,294 even and 50,708 odd
permutations; the affine set contains 48,805 even and 49,554 odd
permutations. Both searches encounter many Cayley-distance-three edges,
so permutation parity is not an invariant of this component.

The minimum exact degree among processed vertices is one in each search;
the maxima are 50 and 53, respectively. These are degree extrema only for
the processed vertices. The run's summary is in
`n5_bfs_large_summary.json`, and detailed console statistics are in
`n5_bfs_large_results.txt`. To avoid retaining redundant large data, only
2,001-state prefixes of the larger explorations are saved. The time cutoff
means that exact counts of a fresh run can depend on execution speed.

### Independently checkable connection certificate

A rerun retaining BFS parent pointers stops at the first intersection and
produces a **13-edge path with 14 normal magic squares** from the Siamese
seed to the affine seed. The exact successive Cayley distances are

```
4, 3, 4, 4, 4, 3, 4, 4, 3, 4, 4, 3, 4.
```

`n5_connection_certificate.json` includes every square, a shortest
transposition factorization for each edge, and an explicit intermediate
permutation within radius two of both endpoints. The independent standard
Python verifier checks distinctness and range, all row/column/diagonal
sums, both endpoint formulas, the exact Cayley distances, the stated
factorizations, and both repair-leg distances. The validation result is
saved in `n5_connection_validation.json`.

This compact certificate proves that these two particular seeds lie in
the same radius-two repair component without requiring the large search
to be rerun. It does not prove connectivity of the entire order-five graph.

## Row and column heat baths

A row-block move selects `b` rows and permutes their entries independently
inside each column, retaining the move only if the result is magic. The
column version is its transpose. For fixed `b`, the conditional update can
in principle be sampled by dynamic programming; the results here test
connectivity, not the dynamic program.

| Moves | Component-size histogram |
|---|---|
| Two-row and two-column blocks | 1:1536, 2:192, 4:800, 16:72, 24:32 |
| Those moves plus D4 and complement | 16:96, 32:76, 64:24, 96:8, 128:6 |
| Three-row and three-column blocks | 1:1280, 4:544, 8:64, 16:88, 32:32, 40:16 |
| Those moves plus D4 and complement | 16:80, 32:32, 64:44, 128:10, 160:4 |
| All four rows or all four columns | 32:48, 1344:2, 2816:1 |
| Those moves plus D4 and complement | 64:24, 1344:2, 2816:1 |

The maximal heat bath is checked by grouping squares with the same ordered
column multisets, and then with the same ordered row multisets. This is
exactly equivalent to enumerating all `(4!)^4` rearrangements, while being
much faster. Enlarging these block sizes therefore cannot establish
irreducibility even at order four. Complement means `A -> 17-A`.

Allowing arbitrary repartitions of the values in a two-row or two-column
rectangle, while retaining its row/column sums and magic diagonals, is
stronger than the within-column permutations just described. It still
does not connect all order-four squares. Its component-size histogram is
`16:40, 128:12, 896:2, 1536:2`; with D4 and complement it is
`32:12, 128:2, 512:3, 1792:1, 3072:1`. This is checked by the same complete
pairwise computation in `cayley_moves.cpp`.

## Semimagic squares and diagonal completion

There are exactly 549,504 oriented semimagic order-four squares (all rows
and columns sum to 34). Exactly 370,944 have **no** transversal summing to
34. Hence no row or column permutations can make even one required magic
diagonal for such an array.

The row/column permutation action is free because all entries are distinct.
Its orbits have size `(4!)^2=576`, giving 954 orbits. Their numbers of fully
magic squares are:

| Magic squares in an orbit | Number of orbits |
|---:|---:|
| 0 | 764 |
| 16 | 104 |
| 32 | 48 |
| 48 | 8 |
| 96 | 24 |
| 192 | 6 |

The weighted sum is 7,040, providing an independent consistency check on
the full magic-square enumeration.

## Sequential balanced-row proposal

At each of the first three rows, choose uniformly a four-element subset
of the residual values summing to 34, then choose its ordering uniformly.
Force the last row by column deficits and reject if it is not a normal
magic square. Let `C(S)` count valid four-element subsets of `S`. Every
output square has proposal probability `1/W(A)`, where

```
W(A) = (4!)^3 C(S0) C(S1) C(S2).
```

All calculations in `row_proposals.py` use exact integer and rational
arithmetic; only the requested mean log weights use floating point.

* `C(S0)=86`.
* Over magic outputs, `W` ranges from 104,620,032 to 313,860,096: ratio 3.
* The latter value is also the maximum over every extendable legal prefix.
* Raw success is exactly `14220902099/393902088652800`, approximately
  `0.00003610263186884199`.
* Accepting a valid output with probability `W(A)/313860096` yields an
  exactly uniform output and succeeds per trial with probability
  `5/222912`, approximately `0.000022430376112546656`.

For a uniformly randomized exposure order of the four labeled rows,
the proposal probability is the average of `1/W` over the 24 orders, not
the reciprocal of the average `W`:

* Raw success is `3935140171/109513437834240`, approximately
  `0.00003593294347088478`.
* The maximum-to-minimum proposal ratio becomes
  `563383/306774`, approximately 1.83648.
* Using the exact minimum proposal probability produces corrected success
  `1045/38786688`, approximately `0.00002694223337656466`.

The full output-weight histogram and per-square statistics for all 24
exposure orders are saved in the two `row_proposal_*.json` files. The
ideal averaged-proposal correction is a finite-order computation; summing
over `n!` exposure orders is not a polynomial algorithm for variable `n`.

For comparison, at order three the same proposal has `W=576` for every
output and raw success `1/72`.
