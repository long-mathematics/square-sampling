# Counting order-six magic squares by families

**We counted 20,124,607,963,272 different order-six squares up to rotations and reflections from scratch.** The computation combines a family with complementary column pairs and 170 of Mino’s representative masks. It measures the overlap explicitly. It covers about 0.00011335% of the known total. The masks are the smallest, including many empty ones, so the fraction of masks is a poor measure of work.

A separate arithmetic check recovers the complete [OEIS A006052](https://oeis.org/A006052) value **17,753,889,197,660,635,632** from [Mino’s table](https://magicsquare6.net/doku.php?id=subtotals) and [his corrections](https://magicsquare6.net/doku.php?id=magicsquare6). This check depends on the published data. Our own enumeration does not yet cover all order-six squares. [The border calculation](borders.md) gives restricted counts in higher orders and proposed terms for a different sequence, A091990.

## Units and the global sum

All entries from 1 through 36 occur once. Every line sums to 111. A row-and-column class consists of two partitions of the labels into six sum-111 blocks. Each block on one axis meets each block on the other exactly once. The classes in this note are semimagic classes and can have zero magic realizations.

Two diagonal candidates of sum 111 are permutations $p,q$ of the columns indexed by row. Their relative permutation must be conjugate to reversal, hence a product of three disjoint transpositions. Conversely, ordering these transpositions symmetrically puts the two candidates on the diagonals. Each **unordered** compatible pair produces $2\cdot 2^3\cdot 3!=96$ labeled squares with the axes fixed. Interchanging the axes adds another 96 and no square has a nontrivial geometric symmetry because all labels differ. Each pair on a class modulo transpose therefore contributes **24** to A006052. See [Mino’s video](https://www.youtube.com/watch?v=PqksUOAwr58), the [author’s transcript](https://ms6.sakura.ne.jp/Manuscript.pdf), sections 23–25, 30–39 and 51–56, and [our expansion code](../transformations/expand.py).

If $E(R,C)$ counts the compatible pairs, the complete enumeration is

$$
a(6)=24\sum_{\{R,C\}} E(R,C).
$$

Uniform multiplication by the weight of one arbitrary class would give a wrong answer. The following two methods retain exact weights.

## A family of 148,171,161,600 classes in 285,824 sums

Use the involution $x\mapsto 37-x$. Consider exactly those classes whose columns can be paired so that every row has complementary entries in paired columns. The pairing is unique because every label has one partner. A transposed copy cannot also meet the condition in the same orientation, since then each label would have its sole complement in both its row and its column. We can thus use the column convention once for each class modulo transpose.

Choose an unordered partition of the 18 complementary label pairs into three groups of six. In each group take one label from each pair to make a column of sum 111. Its partners make the other column. Break the sign choice by taking the smaller label from the first pair in each group and order the groups by their least pair indices. [kits.hpp](kits.hpp) finds 8,729 candidate columns and 285,824 complete choices. It retains all choices for a given support. With the first column fixed in a prescribed order, the other two selected columns are arbitrary permutations. Completing their partners gives exactly $720^2=518,400$ classes per choice.

### Eliminate the row permutations

Name the six rows by the columns they meet on the first diagonal. For the second diagonal choose one of the 15 fixed-point-free involutions $h$ on the six columns. This gives a unique description of each class with an **ordered** compatible diagonal pair. A selected column $A$ at position $i$ with partner at $j$ contributes

$$
(37+A_i-A_j,\quad37+A_{h(i)}-A_{h(j)})
$$

to the two sums. For each column store the distribution of just the two differences over all 720 placements. If $h$ pairs $i$ to $j$, the second difference is minus the first. Otherwise the four positions are distinct. There are just **two tables per column**, denoted $S$ and $D$ for shared and disjoint positions.

For three histograms define $J(X,Y,Z)=\sum_{u,v} X(u)Y(v)Z(-u-v)$, with two-dimensional keys. This is the exact number of ways to make both totals 111. Relative to the three prescribed column pairs, one involution shares all three pairs, two share any specified single pair, and eight share none. So a triple $A,B,C$ contributes

$$
\frac{J(S_A,S_B,S_C)+2\sum_{\rm cyc} J(S_A,D_B,D_C)+8J(D_A,D_B,D_C)}{2}.
$$

The division by two forgets the order of the diagonals. No division by 720 is needed because the first diagonal already names the rows. Only the histograms are multiplied. The individual classes and diagonal pairs need never be listed.

[batch.cpp](batch.cpp) gave the following [full totals](batch.txt). These are ordered diagonal pairs before division by two.

| Shared pairs | Ordered diagonal pairs |
|---:|---:|
| 3 | 1,410,503,058,432 |
| 1 | 115,037,323,008 |
| 0 | 144,030,589,440 |

The run took about six seconds using six CPU threads on a Ryzen 9 5950X with GCC 15.2 and about 2.2 GiB of memory. [direct.cpp](direct.cpp) checked five complete choices by scanning the 720 transversals of each of their 518,400 classes. The results matched [individually](direct.txt). The three-shared case dominates. Assuming independent diagonal sums would be particularly misleading here.

## A second decomposition that covers every class

Encode a line by the sum of $2^{x-1}$ over its labels. Assign a class the largest mask among all its rows, columns and their complements. This is [Mino’s representative](https://magicsquare6.net/doku.php?id=defintion_of_subsets). This maximum is unique as a **value**, even when several sources give it. Only the lines through 36 and the complements of lines through 1 can attain it. We regenerate all 4,329 potential keys independently.

[tail.cpp](tail.cpp) constructs the small-key classes from the outside in.

1. If 1 and 36 are in different rows and different columns, orient by putting the larger mask through 36 on the row side. Pair these two lines with the two lines through 1. Require disjoint lines on the same side and single intersections across sides. Compare the sorted pair of masks through 36 with the sorted complemented pair through 1. Keep the larger pair first and weight by two for strict inequality. For a tie, enumerate the whole case with weight one, even if complementation is not a symmetry of the completed class.
2. If 1 and 36 share a line, make it a row. For that row $r$, the column $c$ through 36 and the complement $d$ of the column through 1, compare $(r,c,d)$ with $(\bar r,d,c)$. Again give ties weight one. Fix the second row uniquely by requiring it to contain the least other label of $c$. This row is not used to choose the representative.
3. The four boundary lines leave exactly 16 labels. Name each remaining row by its entry in the first column and each remaining column by its entry in the first row. Enumerate disjoint row covers satisfying the two pinned columns. Then complete three columns, choosing one unused entry per row for each. Total sums force the last column. The orders of the block names are fixed, so each completion occurs once.
4. For 32 classes at a time compute the 720 transversal sums and intersect bit masks over the 5,400 compatible unordered pairs. No sum can reach 256. This allows exact byte arithmetic with AVX2. Tag the complementary family by directly testing whether the same column pairing works in every row.

The program never reads the published counts. [Every bin of ranks 0–169](tail.txt), ordered by increasing mask, matched Mino’s table, including 32 nonempty bins. The first nonempty bin has rank 84. Its mask is `800107800`. Handling both extremes on the same line matters already in this bin. The run took 47 seconds on eight CPU threads. The program materializes a list of tasks suited to these small ranks. Using the same storage design for all ranks would be impractical.

| Set | Semimagic classes modulo transpose | Compatible pairs | A006052 contribution |
|---|---:|---:|---:|
| Complementary column pairs | 148,171,161,600 | 834,785,485,440 | 20,034,851,650,560 |
| First 170 masks | 3,679,598,798 | 3,740,669,899 | 89,776,077,576 |
| Intersection | 201,600 | 823,536 | 19,764,864 |
| **Union** | **151,850,558,798** | **838,525,331,803** | **20,124,607,963,272** |

All measured overlap is in rank 84. To continue, count each later mask while excluding any class with complementary column pairs in either orientation. There is no need for a global visited set. The output `jobs` counts tasks before weights, `row_covers` counts intermediate work with weights, and the last four columns give exact counted objects.

## Checking the published total

The table deliberately leaves three incorrect entries in place. [audit.py](audit.py) verifies its key set and sums the 4,329 entries. [Mino reports](https://magicsquare6.net/doku.php?id=magicsquare6) two corrections of 40 and 331,635,432 units. Thus

$$
24(739745382904224346+40+331635432)
=17753889197660635632.
$$

Multiplication by eight gives 142,031,113,581,285,085,056 labeled squares. The original table, aggregate adjustments and the final value are related evidence. The arithmetic does not identify the corrected values of the three particular bins or verify uncomputed bins independently.

## What scales further?

For **any** column partition, the first diagonal can name the rows in the same way. Fix its partner involution. For each column, histogram all permutations by their entries in five rows and their two diagonal contributions. Convolve columns, matching partial row sums and diagonal sums to 111. The sixth row is forced. Sum over involutions and divide by two. This is an exact unrestricted aggregation rule. A meet-in-the-middle version joins histograms for two triples of columns, in the spirit of [Ripatti’s semimagic calculation](https://arxiv.org/abs/1807.02983v1), §§1.2–1.4. Each column partition determines the jobs. Sum over all column partitions and divide by two for transpose, or use a unique axis rule.

The hard part is table size. Even before compression there are $720^3$ assignments per half per column partition and involution. In the complementary family the five row coordinates disappear identically and the two remaining coordinates have tiny support. At order six, two complementary column pairs already force the third because each row sums to 111. That leaves exactly one pair as the next partial case. With one pair, each row needs 74 from the other four columns. The 720 placements of the paired column can be counted by its two difference tables. Use the side with more complementary pairs, breaking ties by comparing the ordered lists of masks. This gives disjoint jobs. The four unpaired columns still need an efficient search.

### Will unrestricted histogram merging pay?

[profiles.cpp](profiles.cpp) measures the number of distinct keys **before** investing in a full join. Read the first three rows of each input as the first three lines of a half. Name the six positions by the entries of the first line. The other two lines have $720^2$ placements. Sort each six-vector of partial sums. A half can survive only if the other three lines have a complementary sorted profile, after subtracting their sums from 111. If the common profile has multiplicities $m_i$, each pair of anchored halves gives $\prod_i m_i!$ ways to match equal-sum positions. The resulting class counts agree with [the independent exact cover](../cross-class/bench.json).

To measure compression, restore all 720 position orders for each first half. For one fixed reversal, append the two partial diagonal sums from positions 1,2,3 and 6,5,4 respectively. Within each sorted profile the program groups position orders giving the same ordered sums, then counts distinct pairs of diagonal sums. It checks all 373,248,000 assignments per input. This is the case in which every reversal pair crosses the split.

| [Measurements](profiles.txt) | [Six](../cross-class/examples/six) | [Six, Ripatti](../cross-class/examples/six-ripatti) |
|---|---:|---:|
| Anchored first halves | 518,400 | 518,400 |
| Anchored halves with matching profile | 239,162 | 178,731 |
| Semimagic classes after accounting for ties | 5,656,553 | 518,299 |
| Distinct ordered sum vectors | 63,544,486 | 186,389,160 |
| Distinct keys including both diagonals | 344,897,790 | 362,752,954 |
| Fraction of full keys still distinct | 92.4% | 97.2% |

Eliminating unmatched profiles before introducing diagonal sums discarded 53.9% and 65.5% of anchored halves. These are state counts, not elapsed-time improvements. [All ten splits](splits.txt) reproduce the same exact semimagic count on each input. With the first row on the first side, changing its two partners reduces survivors from 239,162 to 209,826 on Six (rows 1, 4, 6) and from 178,731 to 54,845 on Ripatti (rows 1, 2, 6). The latter is an 89.4% reduction from 518,400. Running ten searches just to choose a split is expensive. The next test is to predict surviving work cheaply, preserve multiplicities of tied sums, then batch compatible diagonal tests on the survivors. Compare against the current exact-cover implementation on the same fixed partitions and a diverse sample of representative masks. Two examples and one reversal pattern cannot establish average-case behavior.

The [order-seven estimate](https://www.trump.de/magic-squares/normal.htm) is about $3.8\times10^{34}$ squares up to the eight symmetries. Even the 24-fold compatible-pair reduction would leave about $1.6\times10^{33}$ units. This estimate is a scale check, not an OEIS term. The [border method](borders.md) can sum some higher-order families exactly.

## Replay

Run from this directory on an AVX2 machine with GNU C++20, OpenMP and Python 3.10 or later. Keep assertions enabled. The [verification script](replay.sh) builds in temporary storage, compares the committed counts, and reads the current public subtotal table. Supply a saved HTML copy as the optional argument to replay offline.

```sh
bash replay.sh
```

The [arithmetic report](audit.txt) includes a SHA-256 over the normalized mask and count records. A changed table should be reviewed before applying the same corrections.
