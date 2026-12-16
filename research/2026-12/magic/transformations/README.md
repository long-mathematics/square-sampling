# Which reorderings connect magic squares?

A single row-and-column class can contain several families of magic squares that cannot reach each other if each move must keep at least one diagonal. At order five this happens in **10,992,480 of the 90,406,952 nonempty classes**. Those classes contain 496,087,680 labeled magic squares, about 22.52% of all of them.

This is a separate finite computation after the submission of Hexagon 2612.02747v1. The submitted sampler repairs provisional line sums. Its proof does not need a connected graph on completed squares.

## An example you can check by hand

Start with the left square. Take its rows in order 2, 3, 1, 4, 5 and exchange columns 3 and 4 as **one operation**. The result is on the right.

```text
 1 19 24 15  6         12 14 22  4 13
12 14  4 22 13         25 17  2 11 10
25 17 11  2 10          1 19 15 24  6
 9  8  5 23 20          9  8 23  5 20
18  7 21  3 16         18  7  3 21 16
```

Every line on both sides sums to 65. The two squares lie in different components under the rule that each reordering must retain one old diagonal as a set of entries, possibly as the opposite diagonal. The class contains 128 squares. Its six components have sizes 48, 16, 16, 16, 16 and 16. The program checks this by comparing all 14,400 row and column orders and connecting the resulting magic arrays by their actual diagonal sets.

## What the different operations can do

| Operation | Effect on enumeration |
| --- | --- |
| Reverse one axis, or simultaneously reorder both axes by a permutation commuting with reversal | Retains the unordered pair of diagonals. Expands a single pair into all its labeled realizations. |
| Reorder rows and columns to keep one matching and replace the other | Connects pairs along a component of the graph below. Test the new matching sum. |
| Change both diagonal matchings in one step | Can bridge components. Enumerating all compatible pairs covers the entire class. |
| Transpose or replace each label $x$ by $n^2+1-x$ | May change the class. Transposition exchanges the two partitions. Complementation maps each block to its complement in value. Account for fixed classes before multiplying by orbit size. |
| Trade entries across lines | Can change the partitions themselves. The earlier prime-order obstruction rules out a universal fixed bound on the number of entry transpositions needed even to leave certain squares by a nontrivial trade. |

Here a class fixes an unordered collection of row sets and an unordered collection of column sets, with the roles of rows and columns distinguished. All entries are distinct. Arbitrary row and column reorderings preserve semimagic sums. A move between completed squares must also pass both diagonal tests. The component counts below exclude transposition, complementation and trades changing these partitions.

## Count first, expand only when needed

Take two partitions $R,C$ of the labels into $n$ blocks of size $n$, each of sum $n(n^2+1)/2$. Require each row block and column block to meet in exactly one label. Their intersection table determines a whole class of $(n!)^2$ semimagic squares. This is the starting point of the October partition count.

Make a graph whose vertices are bijections $p:R\to C$ for which the selected labels sum to the target. Join two different vertices $p,q$ when $p^{-1}q$ has $m=\lfloor n/2\rfloor$ disjoint transpositions and $n-2m$ fixed points. This is the cycle type of position reversal. For $n\ge2$, if the graph has $e$ undirected edges, the number of labeled magic arrays in this class is

$$2^{m+1}m!\,e.$$

Indeed, pick which endpoint supplies the main diagonal, assign the transposed pairs to opposite row positions in $m!$ orders, orient each pair independently and place the possible fixed row in the center. The main matching then determines the column order. Reading the two diagonals and row order recovers every choice, proving uniqueness.

Two realizations share a diagonal exactly when their edges have a common endpoint, including when both use the same edge. Thus chains of moves preserving at least one diagonal correspond precisely to connected components containing edges. Isolated vertices produce no arrays. This is why the degree of a single chosen matching cannot count a whole class.

For counting, sum the edge counts multiplied by the displayed factor. For listing, generate the orientations only when emitting a square. For uniform sampling from a table of classes, weight each class by its edge count before choosing an edge and a uniform realization. Uniform selection among nonempty classes would bias the sample. Enumerating the partitions and matchings can still be expensive as the order grows.

## Computed counts

| Components with at least one edge | Order 4 classes | Order 5 classes |
| ---: | ---: | ---: |
| 0 | 764 | 231,283,632 |
| 1 | 128 | 79,414,472 |
| 2 | 54 | 10,534,214 |
| 3 | 8 | 445,230 |
| 4 | 0 | 12,684 |
| 5 | 0 | 348 |
| 6 | 0 | 4 |

At order five the 321,690,584 classes include 24,005,684 without any valid transversal and 207,277,948 with only isolated valid transversals. The remaining classes have 137,652,612 edges across 101,871,090 components. Multiplication by 16 gives **2,202,441,792 labeled squares**. The largest class has 106 edges and 1,696 squares, split into components of 768 and 928. These totals are computed without constructing all the completed squares.

## Reproduction

Run in this directory with Python 3.10 or later, assertions enabled and a C++20 compiler supporting the GNU built-ins.

```sh
python3 run.py --workers 4 --cross-check > replay.json
diff -u results.json replay.json
python3 expand.py
```

The first pass pairs complementary row partitions and traverses matching components with bit sets. The second visits all row partitions with unit weight and uses common cells, swapped pairs and disjoint-set unions. They share the partition generation and the test for a transversal of sum 65. Both gave the same complete histograms. The class and component histogram keys in results.json are edge counts. The groups keys count components containing edges. Each witness stores its edge count, component count and row-major table.

The separate Python expansion checks all 7,040 labeled squares from the order-four database against both the constructive formula and direct reordering. The zero class count at order four comes from the earlier semimagic enumeration. At order five the expansion checks the stored witnesses, including the example above, against direct reordering and diagonal-set connectivity. No formal verification or polynomial exact counting algorithm is claimed.

[The next computation](../cross-class/README.md) connects classes by changing row or column sets and by simultaneous swaps. At order five it checks all realizations of the exceptional classes for small trades. For larger orders it distinguishes searches from a particular array from counts over a whole class.
