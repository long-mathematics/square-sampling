# Exact counts for reduced magic borders

The [OEIS entry A091990](https://oeis.org/A091990) lists orders 3 through 13. Two implementations reproduce those terms and agree on these **nine proposed additional terms**. They count reduced borders. [A006052](https://oeis.org/A006052) counts all normal magic squares, including squares that have no such border.

| Order | Reduced borders |
|---:|---:|
| 14 | 122,505,829,164 |
| 15 | 25,830,719 |
| 16 | 22,712,083,971,556 |
| 17 | 501,729,013 |
| 18 | 4,364,757,368,921,676 |
| 19 | 9,780,794,215 |
| 20 | 863,864,349,340,045,396 |
| 21 | 190,350,857,551 |
| 22 | 175,101,219,875,667,509,742 |

[Full numerical table](borders.txt) · [First calculation](borders.cpp) · [Independent recurrence](side_check.cpp)

## What is being counted?

Take an order $n-2$ normal magic square. Add $2n-2$ to each label. The remaining labels for the border form the $2n-2$ pairs $(i,n^2+1-i)$ for $1\le i\le 2n-2$. Opposite entries in the top and bottom sides must form pairs, as must opposite entries on the left and right. The two opposite corner pairs are forced by the diagonal sums. Conversely these conditions and the correct top and left sums force every other line sum. Subtracting one from all labels gives the zero-based version of A091990.

Write $m=n-2$. Use a geometric symmetry to put the preferred member of each corner pair at the top, with the pair indices increasing from left to right. This is unique. The eight choices of ordering the two pairs and orienting each are permuted freely and transitively by the eight symmetries of the square. Sort the $m$ interior entries of the top and left sides separately. This gives one reduced border. Each reduced border restores exactly $8(m!)^2$ oriented borders. The normalization can use either the larger or smaller member as preferred.

## A signed-sum recurrence

Center each label by applying $x\mapsto 2x-(n^2+1)$. Every pair becomes $\pm z_i$ with $z_i=n^2+1-2i$. Let $T,L$ be the running sums on the top and left sides, and put $U=T+L$, $V=T-L$. Start with one state $(U,V,c,t)=(0,0,0,0)$. Here $c$ counts chosen corner pairs and $t$ counts interior entries on the top. Process indices in increasing order. Add the full multiplicity of each state to every applicable successor.

| Choice | Increment to $(U,V)$ | Counter change |
|---|---|---|
| Top | $(s,s)$ for $s=\pm z_i$ | Increase $t$ |
| Left | $(s,-s)$ for $s=\pm z_i$ | None |
| First corner pair, only if $c=0$ | $(2z_i,0)$ | Increase $c$ |
| Second corner pair, only if $c=1$ | $(0,2z_i)$ | Increase $c$ |

The first corner is top left. For the second pair, top right and bottom left have opposite signs. After index $i$ the number of left interior entries is $i-c-t$. Both side counts are bounded by $m$. The final answer is the multiplicity of $(0,0,2,m)$. Each canonical border selects one path. The code prunes states by checking whether the remaining pairs can cancel each projected sum separately. This necessary test can retain extra states but cannot remove a valid one.

The second calculation processes the pair indices in reverse. It uses the two ordinary centered side sums directly and tracks which corner pairs have been placed by position. Both signs and both orders of placement are allowed. It checks exact remaining side lengths against subset sums, then divides the final count by eight. It shares the border model but uses different states, transitions, symmetry handling and pruning. For $n\le22$, even the unrestricted branching bound $8^{42}=2^{126}$ fits unsigned 128-bit arithmetic. At most 42 terms of magnitude at most 483 enter a side sum. The two projected sums use at most two additional copies. All coordinate ranges fit the supplied bit sets.

## A discrepancy at order six

[OEIS A391687](https://oeis.org/A391687) gives 328,458,240 at order six. Its reference, Heinz and Hendricks, [Magic Square Lexicon: Illustrated](http://recmath.org/Magic%20Squares/Downloads/Lexicon_Sample.pdf#page=40), printed pp. 19–20, gives that number and cites an unpublished course. We verified the printed figure. The course itself was not available for this check.

For consecutive central labels 11 through 26, the following explicit construction already gives more than that figure. Fix the two smaller corner labels on the top in increasing order. Choose the four noncorner top labels, one from each of four more complementary pairs. The remaining four pairs supply the left side. Check both sums. [The list of 140 reduced borders](six-borders.txt) uses two corner labels, four top labels and four left labels on each line. The opposite labels are obtained by subtracting from 37.

For every listed border the $4!^2$ independent side permutations restore 80,640 placements in total with the corner convention fixed. [audit.py](audit.py) explicitly constructs all of them with one core and checks distinctness and all 14 line sums. There are 7,040 possible labeled order-four cores, by A006052 or the [complete listing test](../cross-class/verify.py). Their order is unrestricted because the corner convention has already fixed geometric symmetry. Hence the number for this consecutive-core convention is

$$
140\,(4!)^2\,7040=567705600.
$$

A [2008 Japanese discussion](https://mixi.jp/view_bbs.pl?comm_id=297396&id=35175862) also reports this product. We make no priority claim. The discrepancy deserves clarification of the historical convention. If a broader definition accepts additional inner label sets, the consecutive construction still supplies a lower bound. No change to A006052 follows from this discrepancy.

## How many larger squares does this settle?

Let $r_n$ be the reduced border count. Put $B_n=8((n-2)!)^2r_n$. Starting with an unrestricted core of order at least three, each additional border multiplies the number up to geometric symmetry by $B_n$. Indeed, a core orbit has eight labeled realizations. The outer corners select the unique orientation for the combined array. Stripping the outer layer recovers the core and the placement, so there is no overlap.

| Order | Construction | Count up to rotations and reflections |
|---:|---|---:|
| 7 | One border around any order-five core | 5,867,304,933,888,000 |
| 8 | One border around any order-six core | 2,097,688,195,202,532,978,770,436,096,000 |
| 9 | Two successive borders around any order-five core | 4,254,167,303,798,889,067,315,200,000 |
| 10 | Two successive borders around any order-six core | 112,319,062,021,416,157,089,072,295,511,552,813,118,259,200,000 |

These are exact family sizes and lower bounds for A006052. At orders eight and ten they use Mino’s published order-six value. If a single outer layer alone is required at order nine, its count still depends on the full order-seven count. The lower bounds are not proposed terms of A006052.

## Reproduction

Run with GNU C++20 and OpenMP. The two programs are separate and need no data downloads.

```sh
g++ -O3 -std=c++20 -fopenmp borders.cpp -o borders
g++ -O3 -std=c++20 -fopenmp side_check.cpp -o side_check
OMP_NUM_THREADS=5 ./borders 22 > first.txt
OMP_NUM_THREADS=4 ./side_check 22 | sort -n > second.txt
diff -u borders.txt first.txt
diff -u borders.txt second.txt
```
