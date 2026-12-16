# Transformations between magic-square classes

**At order five, every magic square can reach every other** if we allow arbitrary magic reorderings within a class, replacement of one partition at a time, and simultaneous swaps of up to four disjoint pairs of labels with a common difference. Four is sharp for this combination of rules. This is a computer-assisted finite result.

For larger orders we use the moves to organize exact counts. The [fixed-row program](fiber.cpp) reuses candidate diagonals across many classes. The [digit program](digits.cpp) counts an entire family of 86,400 order-seven classes by combining two small tables. Neither computation requires a connected graph at large orders. The two order-seven counts overlap at least in the seed class.

[The order-six follow-up](../six/README.md) computes an intersection explicitly and sums a family of 148,171,161,600 classes using two diagonal differences per column pair.

This research note and the programs are separate from the [Hexagon submission](../README.md). All counts here distinguish orientations and use every label from 1 to $n^2$ exactly once. The required line sum is $s=n(n^2+1)/2$.

## What a move changes

A class is an **ordered pair** $(R,C)$ of unordered partitions of the labels. Each block has size $n$ and sum $s$. Each row block meets each column block once, so the intersections determine the array up to ordering the two partitions. We keep classes admitting both diagonal sums simultaneously. The move size on a side is the number of old blocks missing from the new partition. A single missing block is impossible because the remainder is forced.

| Changed blocks | Description | How to generate the move |
|---|---|---|
| $(0,0)$ | Reorder inside a class | Choose any compatible pair of diagonals and order the rows and columns around it. |
| $(0,k)$ | Replace $k$ columns | Freeze the other column sets. Repartition the free labels into blocks meeting every row once. Check that a magic ordering exists. |
| $(k,0)$ | Replace $k$ rows | Apply the preceding procedure to the transpose and transpose back. |
| $(r,c)$ with both positive | Change both partitions | Use a balanced permutation of entries. Equal-gap swaps below give a particularly simple test. |

Only the endpoints of a move must be magic. With two free columns, one exchanges entries between them in a subset of rows. The two sums on that subset must agree. The empty and full subsets preserve the class, and a subset and its complement give the same unordered pair. For more free columns each row can use its own permutation. These descriptions are exhaustive for one-sided moves because each new column has exactly one label in each row. The final ordering can change both diagonals. Requiring one old diagonal to survive would give a different graph, as the [within-class calculation](../transformations/README.md) shows.

For any two labeled squares, write the permutation sending the old entry at each position to the new entry as disjoint cycles. Assign each cycle the vector of its signed changes on all rows, columns and diagonals. A group of cycles is legal exactly when its vectors sum to zero. The full sum vanishes. Repeatedly removing an inclusion-minimal nonempty zero-sum group gives a path of legal moves because the supports are disjoint. This description gives no bound on the size of a group.

**Equal-gap swaps.** Simultaneously exchange $x$ and $x+d$ for each of $t$ chosen lower labels, using disjoint pairs and a common positive $d$. Each line changes by $d$ times the number of lower endpoints minus $d$ times the number of upper endpoints. Equal incidences on every line are therefore necessary and sufficient. With two swaps the four cells must form a rectangle with the lower endpoints opposite. Both swaps run horizontally or both vertically, so a mixed change needs at least three swaps in this family.

In [the order-six example](examples/six), swapping **19 with 20, 22 with 23, and 25 with 26** changes both partitions and preserves every line sum. [Direct searches](mixed.txt) from that array find eight distinct mixed destinations with three swaps and six with four. The order-eight example gives 446 with four. These are searches from the displayed arrangements only. Other orderings can enable further moves.

## The complete order-five graph

Connect two different supported classes when they share one side and differ in at most $k$ blocks of the other. Here and below, “supported” means that some ordering is magic. Vertices represent all magic reorderings in their class.

| Maximum $k$ | Components | Isolated classes | Classes in largest component | Labeled squares there |
|---:|---:|---:|---:|---:|
| 2 | 10,250,609 | 7,161,004 | 73,553,658 | 1,837,770,880 |
| 3 | 340,825 | 316,894 | 90,038,626 | 2,195,419,648 |
| 4 | 1,553 | 1,524 | 90,405,372 | 2,202,412,352 |
| 5 | 13 | 12 | 90,406,940 | 2,202,441,600 |
| 5 plus transposition | 7 | 0 | 90,406,940 | 2,202,441,600 |

[The census](five.txt) covers 90,406,952 classes and 2,202,441,792 labeled squares. All 12 exceptions have 16 realizations each. Transposition pairs them off. Complementation also permutes the exceptions since it preserves adjacency and degree.

**One escape can be checked by hand.** On the left, simultaneously swap $(4,16),(6,18),(7,19),(9,21)$. Every affected line gains and loses the same number of twelves. The result on the right lies in the large component.

```text
 3 14 25 16  7           3 14 25  4 19
24 15  2 23  1          24 15  2 23  1
13  4 19 12 17          13 16  7 12 17
20 11 10  6 18          20 11 10 18  6
 5 21  9  8 22           5  9 21  8 22
```

[All 12 witnesses](bridges.json) enter the large component directly. Four use three swaps. Eight use four and have **no class-changing equal-gap trade of at most three swaps from any of their 16 realizations**. A single swap of distinct labels always spoils some row or column. Thus the three-swap limit leaves eight isolates, while the four-swap limit connects the graph. This minimality is specific to the stated family of trades.

### How to audit the graph

1. [five.cpp](five.cpp) generates sum-65 blocks in lexicographic order, then partitions by always covering the least uncovered label. It pairs each partition with every orthogonal partition and tests the diagonal criterion below. Five 11-bit block indices encode a partition. Store the smaller key first and recover the other direction by transposition.
2. [graph.cpp](graph.cpp) groups the classes by row partition. For a fixed row partition the distance between column partitions is five minus their number of shared blocks. Use shared-block lists to process distances 2, 3 and 4 in increasing order, keeping only joins of previously disconnected pieces. Join the survivors at distance 5. This local forest preserves components at each threshold. Union the stored edges and their transposes globally.
3. [incidence.cpp](incidence.cpp) separately checks the unrestricted case on the same generated data. Make a row copy and a column copy of each active partition, with one edge per supported class. One-sided steps are exactly adjacent edges. Among 6,407,302 active vertices the program finds 13 components, 12 consisting of two vertices each.
4. [bridges.py](bridges.py) decodes those exceptions, checks each fiber in both directions with a second enumerator, compares all reorderings with brute force, tests the smaller swap sizes, and verifies every destination. Its base-eight encoding counts at most four endpoints per line without carries.

## Counting many classes with fixed rows

For a semimagic table, represent a transversal by a permutation $p$ mapping columns to rows. Retain those of sum $s$. Two such permutations $p,q$ can be the diagonals exactly when $p^{-1}q$ is an involution with $n\bmod 2$ fixed points. In a magic ordering this permutation acts as reversal on columns. Conversely, order its two-cycles symmetrically around the center and let $p$ specify the row order. With $m=\lfloor n/2\rfloor$, each **unordered** compatible pair gives

$$
w_n=2^{m+1}m!
$$

labeled squares. There are two choices of main diagonal, $m!$ orders of the pairs and two orientations per pair. A labeled array determines all these choices uniquely. Thus one can count by adding weights or stream the actual squares without duplicate removal.

The representation and diagonal criterion have direct precedents in Hidetoshi Mino’s [enumeration description](https://ms6.sakura.ne.jp/Manuscript.pdf), especially sections 8–12, 23–25, 30–39 and 51–56. Artem Ripatti’s [order-six semimagic enumeration](https://arxiv.org/abs/1807.02983v1), §1, uses partitions and matching partial sums. The second order-six input here is the example on page 3. Our timing comparison is internal to the code here.

**Reuse across a whole family.** Fix the rows and optionally some column sets. Generate the sum-correct transversals of the rows that hit every pinned column once. Maintain this pool as a bit set. For each candidate free column, precompute which transversals meet it exactly once and which other columns are disjoint from it. Each branch intersects the two lists with the corresponding masks. An empty diagonal pool safely kills the branch. After choosing all but one column, the last is forced by the missing labels, and every surviving transversal meets it once. At a leaf, use the surviving permutations to count compatible pairs. Sparse lists are compared directly. Dense ones use cached lower-ranked neighbors.

For a complete sweep, generate row partitions once by least uncovered label. For each, choose the row containing 1 as the first row and order its labels increasingly. Assign each column to its label in that row. An independent job can pin the columns belonging to the first $n-k$ such labels, for each feasible choice of those blocks. Every class has exactly one such prefix. Choosing arbitrary pinned subsets instead would count each class $\binom nk$ times. [verify.py](verify.py) runs the unpinned decomposition on all 392 order-four row partitions and reproduces all 7,040 labeled squares once each.

### Measurements

Each row below is a separate job with the indicated number of free columns at the **end** of the input. The first two exhaust all columns for one fixed row partition each. The last two keep three and four column sets fixed respectively. Counts include all allowed reorderings of the pinned sets.

| Input | Free | Semimagic classes | Supported | Labeled squares | Per-class search (s) | Shared pool (s) | Ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| [Six](examples/six) | 6 | 5,656,553 | 4,771,285 | 1,445,143,296 | 8.829 | 1.932 | 4.57× |
| [Six, Ripatti](examples/six-ripatti) | 6 | 518,299 | 283,495 | 51,420,576 | 0.767 | 0.133 | 5.78× |
| [Seven](examples/seven) | 4 | 20,032 | 20,032 | 795,830,976 | 0.414 | 0.236 | 1.75× |
| [Eight](examples/eight) | 4 | 10,419 | 10,419 | 4,345,756,416 | 1.150 | 0.304 | 3.78× |

[Raw trials and checksums](bench.json) give three serial runs per mode, single-threaded on a Ryzen 9 5950X with GCC 15.2, `-O3 -march=native`. Medians include precomputation and exclude input, process launch and listing. Both timed modes use the same compatibility machinery. The baseline regenerates diagonal sums in each class. A separate audit disables pruning and compares the accelerated answer at **every** leaf against direct permutation sums and all pairs of valid diagonals. Even the two order-six inputs differ by a factor above 28 in labeled mass, so these timings should not be extrapolated to all row partitions.

**Which moves are worth trying?** The [exact neighborhoods](neighborhood.txt) exclude every unchanged free block, so the following counts are disjoint by changed subset and side. Each entry counts distinct destination classes with exactly $k$ column blocks replaced, keeping all rows. The file includes the reverse direction and labeled weights.

| Input | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|
| Six | 37 | 291 | 5,883 | 157,864 | 4,607,209 |
| Seven | 0 | 6,259 | 758,051 | — | — |
| Eight | 456 | 35,816 | 8,622,046 | — | — |

Dashes indicate unmeasured sizes. At six the entries sum to 4,771,284. Adding the seed class recovers the full count, with the same identity for labeled weights and for transposed input. At seven a two-block search cannot even start from the seed.

## A mixed move at every prime order

Let $p\ge5$ be prime. Use row and column indices in $\mathbb F_p$, evaluating digits by representatives from 0 through $p-1$. Put

$$
u=i+2j,\qquad v=i+3j,\qquad A_{ij}=1+pF(u)+G(v),
$$

where $F,G$ independently permute the digits. The linear map to $(u,v)$ is invertible. Each digit visits every value once on each row, column and principal diagonal, so every such array is magic. [The earlier trade analysis](../../../../magic_square_sampling_lab/research/magic_square_sampling_research.tex) uses the identity maps. For them a proper nonempty subset exchange between two rows changes a row sum modulo $p$ by a nonzero constant times the subset size. The same argument works for two columns.

**Sharp common-gap bound at the identity maps.** In any ordering of that class, a legal trade of $t$ pairs of gap $d$ has the same multiplicity of lower and upper endpoints in each original row and column. The sums of the linear forms $u$ and $v$ over the two endpoint sets therefore agree modulo $p$. Looking at $v$ gives $td=0$ modulo $p$. If $p$ divides $d$, the low digits are unchanged in each pair, and the high digits differ by $d/p$. Looking at $u$ now gives $t(d/p)=0$ modulo $p$. Since $0<d<p^2$, either way **$p$ divides $t$**. This lower bound uses no diagonal assumption. It applies before arbitrary nonlinear digit permutations.

The bound is attained on the displayed affine array. Swap the labels $1+pa$ and $2+pa$ for all $0\le a<p$. Every line exchanges two entries, one of each low digit. This changes both partitions. Indeed, the two labels in a pair agree in $u$ and differ in $v$, hence lie in different rows and columns. Each row and column retains $p-2$ labels, so none can become another old block. At seven these are the pairs $(1,2),(8,9),\ldots,(43,44)$.

The same construction transposes any two output digits on either side, with a common gap for all $p$ swaps. Such transpositions generate the entire family. They preserve magic on its displayed arrays. The connectivity statement here uses those realizations, with arbitrary legal reorderings allowed inside a class.

### How many classes does that give?

Write $H=F_2^{-1}F_1$ and $K=G_2^{-1}G_1$. Identical row and column partitions require the map $(u,v)\mapsto(H(u),K(v))$ to take each line of constant $v-u=j$ to another such line. Thus $K(u+j)-H(u)$ depends only on $j$. Setting $j=0$ first shows that $K-H$ is constant. Then $H(u+j)-H(u)$ depends only on $j$. Over the prime field this gives

$$
H(u)=au+b,\qquad K(v)=av+c,\qquad a\ne0.
$$

Conversely these maps preserve both line families because the row index is $3u-2v$. The stabilizer of the partition pair has size $p^2(p-1)$. Each class occurs exactly once with $F(0)=0,F(1)=1,G(0)=0$, by precomposing with the unique such affine pair sending 0 and 1 to the required inverse images. Consequently there are $(p-1)!(p-2)!$ distinct classes.

### Count a whole family together

For each transversal $D$ let $h_D(F)$ and $l_D(G)$ be the sums of its high and low digits minus $p(p-1)/2$, respectively. The sum condition is $p h_D(F)+l_D(G)=0$. For each compatible unordered pair $D,E$, form a histogram over normalized $F$ of the pair $(h_D,h_E)$. For each normalized $G$, look up $(-l_D/p,-l_E/p)$ if both coordinates are integral. Add these counts and multiply by $w_p$. This replaces a product of two permutation counts per pair by their sum. It counts every magic reordering of the classes, including arrangements that no longer have balanced digits separately on the diagonals.

| Order | Classes | Compatible pairs before sum tests | Accepted pairs across classes | Labeled squares |
|---:|---:|---:|---:|---:|
| 5 | 144 | 900 | 4,816 | 77,056 |
| 7 | 86,400 | 264,600 | 14,432,286 | 1,385,499,456 |

[digits.cpp](digits.cpp) checks the histogram against a direct traversal of the same tables by class. In three runs at seven the histogram step took 0.4033, 0.4038 and 0.4028 seconds. The class scans took 1.3673, 1.3670 and 1.4015 seconds, respectively. These timings exclude shared setup. [digit_check.py](digit_check.py) builds actual partition keys for all normalized inputs and independently expands all 144 classes at five. At seven the identity class alone has 13,204 pairs by both programs. The order-seven classes have between 74 and 13,664 pairs each, so multiplying one representative weight by the family size would give a wrong count.

## Reproduce the computations

Run from this directory with GNU C++20, Python 3.10 or later and assertions enabled. No external Python packages are required. Use an absolute path for the executable passed to Python, or include `./`.

```sh
g++ -O3 -march=native -std=c++20 -Wall -Wextra fiber.cpp -o fiber
./fiber 6 6 fast < examples/six
./fiber 6 2 list-fresh < examples/six > squares.txt
wc -l squares.txt                 # 288 distinct arrays
python3 -B verify.py
python3 -B benchmark.py > timing.json
python3 -B neighborhood.py ./fiber 10 > moves.txt
diff -u neighborhood.txt moves.txt
python3 -B mixed.py > trades.txt
diff -u mixed.txt trades.txt
g++ -O3 -march=native -std=c++20 -Wall -Wextra digits.cpp -o digits
(./digits 5 && ./digits 7) > family.txt
diff -u digits.txt family.txt
python3 -B digit_check.py
python3 -B census.py 12          # temporary shards total about 690 MiB, allow several GiB of RAM
python3 -B bridges.py ./fiber > escapes.json
diff -u bridges.json escapes.json
```

**Input and modes.** Supply order, number of free columns and mode, then the row blocks on standard input. The rows and pinned columns must have sum $s$, and the input must use all labels once. The free entries can be in any order within each row except in the three fresh modes, which use the input as a semimagic reference. Column order in the search is determined by the first row. Fixing a block fixes its membership only. The search handles orders 3 through 8, with at most six free columns at seven and five at eight. Some legal input sizes are expensive. Work above four free columns at orders seven and eight was outside this benchmark.

- `fast` reports counts on standard error. `flat` recomputes the transversal sums per cover. `plain` also checks all surviving pairs directly. `check` compares the two methods for each cover.
- `emit` writes a compatible-pair count followed by one row-major semimagic table per supported class. `list` streams each labeled magic square as one line. Avoid redirecting a full large listing unless sufficient storage is available.
- `fresh`, `emit-fresh` and `list-fresh` exclude any cover retaining even one of the original free blocks. The first-row label fixes where each such block would occur.
- `leaves` counts visited covers after pruning. `checksum` is an order-dependent 64-bit diagnostic, never a substitute for exact comparisons.

## Scope and next tests

[Mino’s corrected order-six total](https://magicsquare6.net/) is 17,753,889,197,660,635,632 up to the eight geometric symmetries. [Ripatti’s semimagic count](https://arxiv.org/abs/1807.02983v1) gives 1,459,732,411,194,444,392 ordered semimagic partition pairs after multiplying by eight and dividing by $(6!)^2$. A complete global calculation by processing each such pair individually remains very large. The measured ratios compare two versions of this implementation on specified jobs. They do not establish a speedup over Mino’s implementation, a new global count, rapid mixing or a polynomial-time exact counter.

The next practical test is to stratify order-six row partitions by the number of eligible column blocks, then compare the work of the shared pool with a meet-in-the-middle count on the same prefixes. For mixed moves, test the digit histogram on other pairs of orthogonal diagonal Latin squares. Before adding families, canonicalize both partitions and remove overlap. A graph traversal alone can miss entire components, even at order five.
