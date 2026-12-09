# Conditional row/column symmetries of normal 5x5 magic squares

This is a computational-combinatorial investigation of transformations **outside** the universal 32-element position group. The C++20 program `magic5_conditional_symmetries.cpp` computes all results below without taking the established magic-square count as an input. It extends the orthogonal-partition / diagonal-matching method of `magic5_partition_count.cpp`.

## 1. Simultaneous row and column permutations

For a square `A` and permutation `p in S5`, let `B[i,j] = A[p(i),p(j)]`. Every row and column sum, and the main diagonal sum, is preserved. The other diagonal of B has sum `sum_i A[i,q(i)]`, where `q = p r p^{-1}` and `r(i)=6-i`.

The conjugacy class of `r` comprises 15 involutions of cycle type `(2,2,1)`. Exactly 8 permutations p induce each q. A q with cycles `(a b)(c d)(e)` is magic iff

`A[a,b]+A[b,a]+A[c,d]+A[d,c]+A[e,e]=65`.

Under the eight-element centralizer `H=C_{S5}(r)`, these 15 q decompose into four orbits:

* Type 0: q=r (1 pattern; universal).
* Type 1: q fixes center 3 but differs from r (2 patterns).
* Type 2: q fixes another index e, and pairs center 3 with its original opposite r(e) (4 patterns).
* Type 3: q fixes e !=3, and pairs center 3 with neither e nor r(e) (8 patterns).

Representative examples:
* Type 1, p=(1 2): condition `A14+A41+A25+A52 = A15+A51+A24+A42`.
* Type 2, p=(3 4): condition `A23+A32+A44 = A24+A42+A33`.
* Type 3, p=(3 4 5): condition `A14+A41+A23+A32+A55 = A15+A51+A24+A42+A33`.

Counts of **squares satisfying each particular pattern**:

| Type | #patterns | Count per particular pattern |
| --- | ---: | ---: |
| 0 | 1 | 2,202,441,792 |
| 1 | 2 | 50,141,184 |
| 2 | 4 | 45,493,568 |
| 3 | 8 | 50,241,692 |

Since each q is induced by eight p, a square admitting k successful q allows exactly 8k simultaneous row-column permutations. The exact distribution of squares is:

| k | number of squares |
| -: | -: |
| 1 | 1,616,546,016 |
| 2 | 498,998,016 |
| 3 | 77,610,240 |
| 4 | 7,606,656 |
| 5 | 1,402,400 |
| 6 | 165,696 |
| 7 | 93,744 |
| 8 | 1,024 |
| 9 | 18,000 |

Thus 585,895,776 squares (26.60%) admit at least one non-universal simultaneous row-column permutation. The largest k is 9 (in this enumeration), corresponding to 72 successful p.

Square witnessing k=9:

```
13 25 23  3  1
 7  4  9 21 24
15 20 10  8 12
11 14 18 16  6
19  2  5 17 22
```

## 2. Intersections between Types 1,2,3

A bitmask with bits 1,2,4 records whether **at least one** conditional q of each type is magic. These are counts of *squares*, not q-incidences:

| mask | present types | # squares |
| ---: | --- | ---: |
| 0 | none | 1,616,546,016 |
| 1 | 1 only | 72,006,528 |
| 2 | 2 only | 138,804,064 |
| 3 | 1 and 2 only | 6,070,944 |
| 4 | 3 only | 326,161,824 |
| 5 | 1 and 3 only | 13,278,704 |
| 6 | 2 and 3 only | 28,385,120 |
| 7 | all three | 1,188,592 |

Together the seven nonzero masks sum to 585,895,776.

## 3. Individual opposite-row swaps

Swapping rows 1 and 5 **without swapping any columns** preserves all sums if and only if

`A11+A55=A15+A51`.

For any magic square, the equality of its two diagonal sums implies

`(A11+A55-A15-A51)+(A22+A44-A24-A42)=0`.

Thus the corner equality is equivalent to `A22+A44=A24+A42`. On this balanced family, each individual swap of rows 1/5, rows 2/4, columns 1/5, and columns 2/4 is valid and preserves the family. They generate `C2^4` (16 positional transformations). With simultaneous interchange `(1 2)(4 5)` of rows and columns and transposition, the family has a freely acting position subgroup of order 64, containing the usual universal group of order 32.

The exact family size is **90,136,192**, or **1,408,378** orbits under the family-specific position subgroup of order 64.

The partition-matching count is `11,267,024` weighted ordered magic diagonal-matching pairs satisfying the rectangle equality, multiplied by eight.

## 4. Counting method

The underlying method uses two unordered partitions of numbers 1..25 into five sum-65 subsets. A pair is orthogonal if every row-set intersects every column-set in one number, then the intersections define a semimagic array. Valid diagonal matchings are permutations alpha of the columns with `sum_i A[i,alpha(i)]=65`.

For each alpha, let k(alpha) be the number of other valid matchings beta such that `alpha^{-1} beta` has cycle type `(2,2,1)`. This gives

`N5 = 8 sum_{orthogonal (R,C)} sum_{alpha} k(alpha)`.

The code iterates alpha and the 15 matching neighbors, uses the weighted complement symmetry on row partitions, and accumulates all conditional type overlaps and rectangle tests. This **does not enumerate individual completed 5x5 squares**. The code also reproduces the original `N5=2,202,441,792` as an output, not an input.

The count of magic matching pairs is 275,305,224 (weighted), and the histogram of `k(alpha)` in this lower-dimensional count is:

```
k: weighted count
1: 202,068,252
2: 31,187,376
3: 3,233,760
4: 237,708
5: 35,060
6: 3,452
7: 1,674
8: 16
9: 250
```

The sum of k times those counts is 275,305,224. Squaring k and summing gives 360,828,996, matching the aggregate pattern-incidence counts 275,305,224 + 12,535,296 + 22,746,784 + 50,241,692.

## 5. Reproduce

```
g++ -O3 -march=native -std=c++20 magic5_conditional_symmetries.cpp -o magic5_conditional_symmetries
./magic5_conditional_symmetries
```

To parallelize over row partition enumeration indices 1..3,245,664, split into disjoint intervals and run

```
./magic5_conditional_symmetries END START
```

where END/START are inclusive 1-based indices. Sum the relevant outputs over disjoint intervals. The results above were computed using five intervals (1..650000, 650001..1300000, 1300001..1950000, 1950001..2600000, 2600001..3245664).

Scope: the computation supplies exact integer counts from a combinatorial identity and is independent of the published N5 constant. It is not a symbolic closed-form proof of the resulting large integers or an independently audited formal proof of the C++ implementation.
