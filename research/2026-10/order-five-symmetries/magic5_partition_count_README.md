# Independent order-five magic-square count via two orthogonal set partitions

This method uses **neither the known order-five count nor an iteration over individual magic squares**. It computes the count using pairs of unordered 65-partitions and their magic perfect matchings. The method is an exact finite combinatorial enumeration of smaller structures, **not** a closed-form evaluation requiring no computation.

## The combinatorial identity

Let `V = {1,...,25}` and let `B` be the 1394 distinct five-element subsets of `V` whose sum is 65. A **65-partition** is an *unordered* partition of `V` into five members of `B`.

Let `P` be the set of 65-partitions. Direct memoized subset recursion gives `|P|=3,245,664`, with 19,147 distinct states, by using the least element in the remaining set to choose the next block. See `magic5_partition_dp.py`.

For two partitions `R,C in P`, call them **orthogonal** when each row block intersects each column block in exactly one element. After any independent ordering of the five blocks of `R` and `C`, their intersections form a 5x5 semimagic square. Conversely, every semimagic square gives exactly one ordered pair of such *unordered* partitions and a choice of 5! row and 5! column block orders.

For an orthogonal pair, a **matching** is a bijection `alpha: R -> C`. Its weight is the sum of the five unique elements in `R intersect alpha(R)`. A **magic matching** has weight 65.

Two ordered magic matchings `alpha,beta` can serve as the two principal diagonals of a 5x5 square precisely when the relative permutation `alpha^(-1) beta` on the five row blocks has cycle type `(2,2,1)`.

For any ordered pair of such matchings, the row order can be chosen in `2! * 2^2 = 8` ways: place the unique fixed row in the middle and the two transposed pairs in rows `(1,5)` and `(2,4)`, in either order and orientation. The column ordering is then uniquely determined by `alpha`. This construction is reversible.

It follows **exactly** that

```
N5 = 8 * sum_{R,C orthogonal 65-partitions}
         #{(alpha,beta): both are magic matchings,
           alpha^(-1) beta has cycle type (2,2,1)}.
```

This is a combinatorial identity, not a quotient inferred from the known total.

## Complement symmetry

Complementing every integer `v -> 26-v` maps each 65-partition `R` to another 65-partition `bar(R)`. The inner count is unchanged under simultaneous complementation of `R,C`.

The program processes each unordered complement orbit of *row partitions* only once and weights the result by two unless the partition is fixed by complementation.

Counts obtained:

```
65-sum five-element subsets:                    1,394
unordered 65-partitions:                    3,245,664
complement-fixed row partitions:                  900
row partition representatives:              1,623,282
weighted orthogonal partition pairs:       321,690,584
weighted ordered magic-matching pairs:      275,305,224
normal 5x5 magic squares:                 2,202,441,792
```

A cross-check for the partition action is `2*1,623,282 - 900 = 3,245,664`.

An **independent semimagic cross-check** follows by ignoring both diagonal conditions: every orthogonal pair yields `5!^2 = 14,400` ordered semimagic squares. Hence

```
321,690,584 * 14,400 = 4,632,344,409,600
(above) / 8 = 579,043,051,200 (up to rotations/reflections).
```

This reproduces the separately established order-five semimagic count reported by Walter Trump (https://www.trump.de/magic-squares/howmany.html). The magic-square count agrees with independent published counts by Schroeppel, Gaspalou, and Lin et al.

## Run

```sh
python3 magic5_partition_dp.py

g++ -O3 -march=native -std=c++20 magic5_partition_count.cpp -o magic5_partition_count
./magic5_partition_count
```

The code uses no number such as `2,202,441,792` or `275,305,224` internally. It evaluates the combinatorial identity and reports both quantities.

For parallel runs, the optional parameters are `last_row_partition_index` and `first_row_partition_index` (1-based). Disjoint intervals may be combined by summing weighted counts. Five partition intervals were independently run here:

| Interval | Magic matching pairs (weighted) |
| --- | ---: |
| 1–650,000 | 86,632,834 |
| 650,001–1,300,000 | 76,203,014 |
| 1,300,001–1,950,000 | 56,764,266 |
| 1,950,001–2,600,000 | 42,019,712 |
| 2,600,001–3,245,664 | 13,685,398 |
| **Total** | **275,305,224** |

Each entry is an integer sum of exact comparisons, with no floating-point arithmetic. Five processes completed in about 31 seconds wall time in this container; a single process may be substantially slower.

## Scope and qualification

This provides an independent *computational combinatorial* verification without building all magic squares, not a wholly analytic closed form. It enumerates pairs of orthogonal five-block partitions and tests possible diagonal matchings. A further independent algorithm or a formally checked implementation would raise assurance further.
