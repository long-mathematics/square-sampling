# Edge cuts and next-row bias in residual Latin graphs

Research note for audit · 15 December 2026

A labeled Latin square is an ordered factorization of the complete bipartite graph on columns and symbols. After a prefix of $n-d$ rows, write $G_d$ for the unused graph. Each row is a perfect matching. Every simple $d$-regular bipartite graph on the two labeled shores of size $n$ can occur, since both it and its complement decompose into perfect matchings by Hall's theorem.

Let $P_G$ be the first matching of a uniform ordered factorization of $G$, $Q_G$ a uniform legal matching, and $H_G$ the maximum-entropy matching law subject to edge probabilities $1/d$. The latter constraints are feasible by row exchangeability under $P_G$.

The [research-radar note](https://github.com/long-mathematics/research-radar/blob/fa31237a832c33ce778c692d328da5d48665b432/notes/latin-crossings.md) constructs disconnected worst cases and asks about their frequency. Here we prove a simultaneous cut bound in the uniform model and extend the obstructions to graphs with maximum edge connectivity (Theorem 4). We use no Latin-square enumeration asymptotic from Mira. The typical result uses two cited inputs, including a 2026 preprint. No priority claim is made.

## 1. Simultaneous edge connectivity

**Theorem 1.** In a uniform labeled Latin square, with probability tending to one, simultaneously for every $3\le d\le n$ the edge connectivity of $G_d$ is exactly $d$. Moreover the minimum nontrivial balanced cut has size $(2+o(1))d$ uniformly for $d\ge D(n)$ for any $D(n)\to\infty$ with $D(n)\le n$. A balanced cut has equal numbers of columns and symbols on its chosen side.

This concerns the nested suffixes of one random row order. It does not quantify over all subsets of row labels. At $d=2$, connectedness requires the relative permutation to be a single cycle, which has probability tending to zero by [1, Theorem 1.2].

### Three random rows

Let $\epsilon_n$ be the TV error in the two-row derangement approximation [1, Theorem 1.2]. Choose a constant $C$ so that the probability $\delta_n$ of some empty box of volume exceeding $Cn^2\log^2 n$ tends to zero by [2, Theorem 1.2]. An empty box is a product of sets of rows, columns and symbols containing no entry of the square. All logarithms are natural.

Write $p_n$ for the probability that the union of three distinct uniformly sampled rows admits a nontrivial balanced cut of size at most two. We claim

$$
p_n \le \delta_n+3\epsilon_n+O(n^{-1/100}).
$$

On such a cut, each matching crosses an even number of times. Two of the three rows must map the chosen columns $X$ exactly onto the chosen symbols $Y$. The third sends at most one element of $X$ outside $Y$. Complementing both sets if needed, take $1\le s=|X|=|Y|\le n/2$. There are three choices for the pair. The case $s=1$ is impossible because the two rows disagree in every column.

Fix the square and expose an ordered pair of distinct row maps $f,g$. Then $Y=f(X)$ and $X$ is invariant under $\pi=f^{-1}g$. For a fixed candidate $X$, let $R$ consist of all rows sending at most one element of $X$ outside $Y$. Counting entries in $X\times Y$ gives $|R|(s-1)\le s^2$. Also, a uniformly chosen $\lfloor s/2\rfloor$-subset $X'$ of $X$ avoids any specified exceptional column with probability at least one half. Some $X'$ therefore has at least $|R|/2$ rows sending all of $X'$ into $Y$. These rows, $X'$ and the complement of $Y$ give an empty box. Outside the exceptional event of probability $\delta_n$ this gives

$$
 |R|\le \min(2s,12 Cn\log^2 n/s).
$$

The third row is uniform among the other $n-2$ rows. Write $N_s(\pi)$ for the number of invariant $s$-sets. A union bound, capped at one before changing laws, gives

$$
 p_n\le\delta_n+3\epsilon_n+3\mathbb E_D\min\left(1,
 K\sum_{2\le s\le n/2}N_s(\pi)\min(s/n,\log^2 n/s)\right)
$$

for a fixed $K$ and a uniform derangement $D$. The cap is essential since TV does not control an unbounded count. We never condition the derangement approximation on the empty-box event.

### A cycle weight makes the sum converge to zero

For nonnegative expectations we can replace the derangement by a uniform permutation at a factor at most three. For a uniform permutation write $c$ for its number of cycles. The insertion recurrence gives

$$
 a_j(z)=\mathbb E_{S_j} z^c=\prod_{i=1}^j(1+(z-1)/i)=O_z((j+1)^{z-1})
$$

for each fixed $z>0$. A specified $s$-set is invariant with probability $1/\binom ns$. Given invariance, the permutations on it and its complement are independent and uniform, so

$$
 \mathbb E[N_s z^c]=a_s(z)a_{n-s}(z).
$$

For $b=6/5$, Markov's inequality with $z=b$ bounds $\Pr(c>b\log n)$ by $O(n^{-(b\log b-b+1)})$. On the remaining event use $z=2/3$ and majorize its indicator by $n^{b\log(3/2)} z^c$. The expectation of the uncapped sum on this event is at most a constant times

$$
 n^{b\log(3/2)-1/3}
 \sum_{2\le s\le n/2}s^{-1/3}\min(s/n,\log^2 n/s)
 =O(n^{b\log(3/2)-1/2}(\log n)^{5/3}).
$$

Split at $\sqrt n\log n$. Both $b\log b-b+1$ and $1/2-b\log(3/2)$ exceed $1/100$. This proves the claim, with the input errors still explicit.

### From a triple to the entire sequence

Fix the square and randomly order its rows. Removing the first row repeatedly gives a uniform deletion process. Call a triple bad if it has such a balanced cut. The fraction $Z_d$ of bad triples among the remaining $d$ rows is a nonnegative martingale in deletion order from $n$ to $3$. Each triple survives a deletion with probability $(d-3)/d$, precisely the ratio of the two denominators. The maximal inequality gives

$$
 \Pr\left(\max_{3\le d\le n} Z_d\ge u\right)\le p_n/u
$$

after averaging over the square. The extra permutation preserves the uniform square law.

For any nontrivial balanced cut of size $B$ in $G_d$, a uniform triple of the remaining rows contributes on average $3B/d$ edges. Every good triple contributes at least four. Thus $3B/d\ge 4(1-Z_d)$. Taking $u=1/4$ bounds the probability of any failure of maximum edge connectivity by $4p_n$. Indeed, an unbalanced cut with $s$ columns and $t$ symbols has size at least $d|s-t|$, and one vertex always gives a cut of size $d$.

For the sharper statement, if $r$ of the $d$ rows preserve the cut exactly then $\binom r3\le Z_d\binom d3$, hence $r\le 2+d Z_d^{1/3}$. All other rows contribute at least two. The minimum balanced cut lies between $2(d-2-dZ_d^{1/3})$ and $2d-2$, the latter by taking the endpoints of one edge. The maximal inequality gives the simultaneous asymptotic. This proves Theorem 1.

## 2. Frequency of a fixed component

For a fixed connected simple $d$-regular bipartite graph $B$ of side $s$, $d\ge3$ fixed, let $F(B)$ count ordered factorizations and let $A(B)$ count automorphisms preserving the shores. For a uniform square,

$$
 \Pr(G_d\text{ contains a component isomorphic to }B)
 \sim \frac{F(B)}{A(B)} n^{-(d-2)s}.
$$

Indeed the expected number equals $(n)_s^2 F(B)/A(B)$ times $(1+o(1))n^{-ds}$ by [1, Theorem 1.1] for the prescribed entries of the last $d$ rows. Here $(n)_s$ is a falling factorial. All incident edges are accounted for, so the copy is a component. Distinct components are disjoint, and applying the same theorem to two gives a second factorial moment of order at most $n^{-2(d-2)s}$. The first two Bonferroni bounds suffice. For $K_{4,4}$ minus a matching, $F=A=24$, so at degree three the probability is asymptotic to $n^{-4}$. This rate concerns a single fixed component type. It is not a bound for arbitrary causes of sampling bias.

## 3. A connected graph with nearly maximal greedy bias

**Theorem 2.** For $d\ge3$, $m=\lfloor(n-d)/(2d)\rfloor\ge2$, there is a legal prefix with connected residual graph such that

$$
 d_{\rm TV}(P_G,Q_G)\ge 1-\exp(-2m/225)-(2/3)^m.
$$

If $2d$ divides $n$ and $n\ge4d$, use $m=n/(2d)$. Thus the distance can approach one even with connectedness whenever $3\le d=o(n)$.

**Cyclic joining.** In each of at least two disjoint connected regular bipartite blocks of degree $d$, mark one edge $x_i y_i$. Replace these edges by $x_i y_{i+1}$ cyclically. A removed edge cannot be a bridge since it belongs to a cycle formed by two factors. Hence the resulting simple graph is connected. In any matching, balance in each block forces either all new edges or none. Call this bit $J$. Restoring the old edges when $J=1$ identifies each class with a product of local matching classes.

For an ordered factorization, the row containing all new edges is a common index. Given the index, local factorizations are independent uniform factorizations with each marked edge at that index. They have $F(B_i)/d$ possibilities each by exchangeability. Thus $P_G(J=1)=1/d$. Given $J=0$, local first rows under $P_G$ are independent with the original completion laws conditioned on missing the marked edge. Indeed the distribution of the first row is the same for every fixed marked index other than the first, by permuting the later rows. Given $J=1$ the analogous assertion holds for containing the edge. Under $Q_G$ the conditional laws are also independent, and the odds of $J=1$ are the product of the local odds of using the marked edge.

**Blocks.** In each of $m$ copies use the radar construction. Take two copies of $K_{d,d}$ and swap the sets of $k=\lfloor d/3\rfloor$ neighbors designated for exchange at one special left vertex in each copy. Put $a=d-k$. Both special vertices cross in a matching or neither crosses. Mark one noncrossing edge at the first special vertex. If needed use the remaining $n-2dm\ge d$ positions per shore for one additional connected block given by cyclic shifts $0,\ldots,d-1$. Mark an edge whose uniform matching probability is at most $1/d$, which exists by averaging.

Within an original signal block the two crossing probabilities under completion and greedy choice are $p=k/d$ and $q=k^2/(k^2+a^2)$ respectively. The first follows from row symmetry and the second by counting the two cases with common factor $((d-1)!)^2$. The marked edge has probabilities $1/d$ and $a/(a^2+k^2)\le 2/5$, since $a\ge2$ and $k\ge1$. In particular $Q_G(J=1)\le(2/3)^m$.

Condition on $J=0$. The two probabilities of a local crossing become

$$
 p'=\frac{k}{d-1},\qquad q'=\frac{k^2}{k^2+a(a-1)}.
$$

Both odds were multiplied by $a/(a-1)$. Therefore $p'-q'\ge p-q$, since increasing both log odds at equal speed increases the gap while $q'<p'\le1/2$ (differentiate the logistic function). For $t=k/d\in[1/5,1/3]$, the function $t^2/(t^2+(1-t)^2)$ is convex, so the minimum of the gap is attained at an endpoint and is at least $2/15$.

The overlap of the two conditional laws is bounded by the affinity of the projected independent crossing bits, at most $(1-(p'-q')^2)^{m/2}$ by Cauchy–Schwarz. The unconditional overlap from $J=0$ is no larger. The contribution for $J=1$ is at most $Q_G(J=1)$. This proves Theorem 2.

## 4. Maximum entropy with exact edge marginals

**Theorem 3.** At $d=3$, $n=4m$, $m\ge2$, a connected residual graph satisfies

$$
 d_{\rm TV}(P_G,H_G)
 =d_{\rm TV}(\operatorname{Bin}(m,1/2),\operatorname{Bin}(m,1/3))
 \ge 1-e^{-m/72}.
$$

Cyclically join $m$ copies of $K_{4,4}$ minus the diagonal, one marked edge per copy. The original matchings are nine derangements. Three double transpositions have four ordered completions each and six 4-cycles have two each, by the even cycles left over. Under the local completion and uniform laws the double-transposition masses are $1/2$ and $1/3$. Simultaneous relabeling acts transitively on the twelve legal edges while preserving type, so the marked-edge probability within either type is $1/3$. Conditioning on presence or absence of the edge leaves the type probabilities unchanged.

Every feasible entropy law has $J$ of mean $1/3$. Given either bit, uniformity on the corresponding product class maximizes conditional entropy. Mixing those two uniform laws with weights $1/3$ for presence and $2/3$ for absence is feasible since each restored block then has its original uniform matching law. This proves optimality. Under completion, use the conditional product description in Section 3. For both laws the restored types are independent given the bit, with the same probabilities as before conditioning. Within any given bit and type list the laws agree. Their likelihood ratio depends only on the number of double transpositions, giving the equality. The affinity estimate uses the gap $1/6$.

Both connected constructions have a cut of size two separating one block. By Theorem 1 these examples too are absent with high probability along a uniform prefix history. This does not imply that large edge connectivity controls TV, that a greedy history has the uniform cut law, or that the Jacobson–Matthews walk mixes rapidly. Section 5 imposes the stronger constraint of maximum edge connectivity.

## 5. Maximum edge connectivity still permits nearly maximal bias

**Theorem 4.** There is an absolute $c>0$ such that for every sequence $3\le d=o(n)$ and all sufficiently large $n$, some legal prefix has a residual graph of edge connectivity exactly $d$ with

$$
 d_{\rm TV}(P_G,Q_G)\ge 1-\exp(-cn/d).
$$

For $d=3$ the same graphs also satisfy this bound for $d_{\rm TV}(P_G,H_G)$. The constants need not be optimal.

### Attaching independent tests at vertices

Use a simple $d$-regular bipartite base graph of edge connectivity $d$. At selected right vertices delete the vertex and substitute a fresh bipartite block with a designated left vertex (the port) deleted. Join the $d$ former neighbors on one side to those on the other by a fixed bijection. This is the bipartite star product. Each new block contributes its side size minus one to each shore.

The operation preserves edge connectivity $d$ if the block also has it. If a cut splits both remaining pieces, within each piece there are at least $d/2$ cut edges, since restoring its deleted vertex on the cheaper side adds at most $d/2$ edges to the cut. If just one piece splits, contract the other to the deleted vertex. If neither splits, a nontrivial cut uses all $d$ joining edges.

Each matching uses exactly one joining edge per attached block by shore imbalance. Restoring the deleted vertices identifies a matching with a base matching and local matchings whose port choices it prescribes. Given the base matching, the local matchings under $Q_G$ are independent uniform matchings with those choices. Under $P_G$ they are independent local completion draws conditioned on those choices. Indeed, given an entire ordered base factorization, each block is assigned a bijection of row labels to port edges. It has exactly $F(B)/d!$ ordered factorizations with that assignment by row permutation. The local first-row laws depend only on the first assigned edge since permutations of the later labels act transitively on the remaining assignments. Marginalizing over later base rows preserves the claimed independence.

It thus suffices to have a binary test in each block with a conditional probability gap $\gamma>0$ uniform over all port choices and degrees. For $m$ attachments the affinity is at most $(1-\gamma^2)^{m/2}$. Indeed, sum over the common possible base matching, use the product bound for its conditional affinities and bound the base affinity by one. The two base distributions may differ.

### The cubic case

Use the cube $K_{4,4}$ minus the diagonal as the block. Its edge connectivity is three since a smaller side of a vertex cut partition has at most four vertices and $u$ vertices span at most $\lfloor u^2/4\rfloor$ edges. By Section 4 the local type test has gap $1/6$ for every prescribed port edge. Under $H_G$ the projected base matching must have all edge probabilities $1/3$, because the joining edges implement the deleted base edges. Given any such base law, independent uniform local matchings conditional on the prescribed ports are feasible. They average to the uniform matching in each cube since the three choices are equiprobable and have the same number of extensions. They attain the maximum conditional entropy for each base matching. The entropy chain rule therefore forces these conditional laws at the global maximum. The same affinity bound applies.

### Signal blocks for all higher degrees

For $4\le d\le9$ put $r=d-1$, $a=2$, $b=1$. For $d\ge10$ put $r=3$, $b=\lceil d/4\rceil$, $a=d-2b$. In both cases $a+(r-1)b=d$ and $1\le b<a\le d/2$.

Take $r$ right groups of size $d$. In each group place $d-1$ ordinary left vertices adjacent to the entire group. Add $r$ special left vertices. Partition each right group among them, giving special vertex $i$ exactly $a$ neighbors in group $i$ and $b$ in every other group. Use an ordinary vertex of group one as port.

The block has edge connectivity $d$. If ordinary vertices of one group are split, each of its $d$ right vertices contributes a crossing edge. Otherwise put each right group provisionally on the side of its ordinary vertices. Each departure costs $d-1$ ordinary edges, so a cut of size less than $d$ permits at most one. With exactly one departure the number of right vertices on a side is not divisible by $d$, forcing a crossing special edge since the special neighborhoods partition the right shore. With no departures, either all groups are together or there are groups on both sides. In the former case any nontrivial cut costs at least $d$. In the latter, for each special vertex $i$ write $u_i$ for its number of neighbors on one side. Its cost is at least $\min(u_i,d-u_i)$. For $r=3$ one side has a single group, so these minima sum to $d$. For the other construction, a smaller side of $\ell\le r/2$ groups gives each special vertex between $\ell$ and $\ell+1$ neighbors there. When $\ell=1$ the minima sum to $d$, and when $\ell\ge2$ each minimum is at least two, giving at least $2r\ge d$.

Each matching sends the special vertices bijectively to the groups. Test whether special vertex one goes to group one. Under uniform completion its probability is $p=a/d$ by row exchangeability. Under uniform legal choice the permutation of groups has weight $a^f b^{r-f}$ for $f$ fixed points, since the remaining multiplicity is $((d-1)!)^r$. Write $q$ for the test probability. For $r=3$,

$$
 q=\frac{a(a^2+b^2)}{a^3+3ab^2+2b^3}.
$$

Subtracting $p$ gives a positive numerator $2a^2b(a-b)$ over the common denominator. As $d$ grows, $q-p\to1/8$. For $4\le d\le9$, set $S_r=\sum_{j=0}^r1/j!$. Expanding $2^f$ over marked fixed points gives total weight $r!S_r$, hence $q=2S_{r-1}/(rS_r)>2/(r+1)=p$, since $S_{r-1}>r/r!$.

Finally condition on the specified port edge, ending at right vertex $y$ of group one. Under either law, given the incoming special vertex, its target in that group is uniform within its class by symmetry. The port is uniform on the remaining $d-1$ right vertices by ordinary-vertex symmetry. The other incoming special vertices are equiprobable conditional on test failure by simultaneous relabeling of indices other than one. Consequently the update to either test probability $x$ is

$$
 x\longmapsto \frac{u x}{u x+v(1-x)},\qquad
 (u,v)=
 \begin{cases}
 (1-1/a,1)&\text{if }y\text{ belongs to special vertex one},\\
 (1,1-1/((r-1)b))&\text{otherwise}.
 \end{cases}
$$

Both maps are strictly increasing. Both converge to the identity as $d$ grows. The conditional gaps thus have a positive common lower bound by the limiting gap and finitely many remaining cases.

### Fitting every sufficiently large order

Let $w$ be the side size of the block, so $w\le8d$. Take $m=\lfloor(n-d)/w\rfloor$ and base side $h=n-m(w-1)\ge d+m$. Use the union of shifts $0,\ldots,d-1$ modulo $h$ as base. It has edge connectivity $d$. An unbalanced cut costs at least $d$. For a nontrivial balanced cut, the shifts carrying its left subset exactly to its right subset, if any, form part of a coset of a proper subgroup. At most $\lceil d/2\rceil$ shifts in the interval can do so, and each other shift costs at least two. The only possible shortfall is for odd $d$ and equality in this count, requiring subgroup index two. The chosen left subset must then be a parity class. Each failing shift costs $h$, which suffices. Attach $m$ blocks at distinct right vertices. Since $m=\Omega(n/d)$ along the indicated sequences, the affinity bound proves Theorem 4.

**Implication.** Maximum edge connectivity alone cannot replace distributional control of a typical prefix. The last construction uses many unbalanced cuts of size $d$ that isolate entire attached blocks. A sharper test would constrain the expansion of large sets. No mixing-time implication follows from these examples.

## Verification and sources

Run the accompanying **check_latin_cuts.py** with Python 3.10 or later and assertions enabled. It directly enumerates matchings and factorizations of the joined degree-three examples for two and three blocks, checks the cycle-weight identity through order eight, checks the finite cut and deletion inequalities on the 56 reduced squares of order five, and checks the local inequalities up to degree 1,000. It also checks a cubic star product, small minimum cuts and the special-vertex permutation weights and port corrections through degree 1,000. These are finite consistency checks.

1. L. Kopfová, M. Kwan, R. Montgomery and K. Petrova, [Asymptotic probabilities in random Latin squares](https://arxiv.org/abs/2611.24564), Theorems 1.1 and 1.2. The connectivity argument uses only the two-row TV result. The fixed-component estimate uses the fixed-pattern theorem.
2. N. Linial and Z. Luria, [Discrepancy of high-dimensional permutations](https://arxiv.org/abs/1512.04123), Theorem 1.2, Discrete Analysis (2016), [doi:10.19086/da.845](https://doi.org/10.19086/da.845).
3. [Research-radar construction and original checks](https://github.com/long-mathematics/research-radar/blob/fa31237a832c33ce778c692d328da5d48665b432/notes/latin-crossings.md), 15 December 2026. See also the [greedy threshold draft](https://github.com/long-mathematics/square-sampling/blob/9bb2831f1585c3276078d2be588316f0bf76bf77/research/2026-12/rectangles/latin-square-greedy-threshold.tex) for the distinct question about the distribution of the prefix.
