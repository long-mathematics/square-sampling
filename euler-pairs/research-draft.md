# Euler square sampling

Research draft, 19 November 2026. Exact uniform sampling of all labelled ordered Euler pairs in polynomial expected time remains unresolved. The construction below gives an exact exp(o(n²)) sampler and an exact polynomial algorithm for completing two remaining rows. The continuation separates failure from output bias, proves a conditional survival transform, and develops a signed-array chain with an exhaustive order-three certificate. The full global sampler is a theoretical construction; the finite verification programs are included.

All logarithms are natural. Symbols, rows, and columns are labelled. Random bits in the mathematical algorithms are independent fair bits. Order 1 is trivial; orders 2 and 6 have empty target classes. The statements for nontrivial inputs concern nonempty classes with n at least 3. No claim of priority is made for the derived bounds.

# Main results

Write Eₙ for the number of labelled ordered Euler pairs. Define f on positive integers and its piecewise linear interpolation f̄ by

```math
f(k)=\frac{\log(k!)}{k},\qquad
\mu_d=1+\frac{(d-1)(d-2)}{n-2}.
```

The explicit envelope used for the proposal with a two-row terminal block is

```math
B_n=
n\sum_{d=3}^{n}\bigl(f(d)+\bar f(\mu_d)\bigr)
+\left\lfloor\frac n3\right\rfloor\log2.
```

The construction proves the following statements.

```math
E_n\le e^{B_n},\qquad
B_n=2n^2\log n-5n^2+O(n^{3/2}),
```

```math
\mathbb E[\mathrm{bit\ work}]
\le n^{O(1)}\frac{H_n}{E_n},
\qquad e^{B_n}\le H_n\le4e^{B_n}.
```

Known enumeration gives log Eₙ = 2n² log n − 5n² + o(n²) [1]. Consequently the expected work is exp(o(n²)). This does not establish a polynomial bound. It also does not establish exp(O(n^{3/2})): that stronger conclusion would require a correspondingly quantitative lower estimate for Eₙ.

# Two row completion theorem

The two-row completion problem was studied by Andersen and Hilton [6]. The argument here gives a direct forced-triangle formulation, its completion count, and an exact sampler; no novelty claim is made.

Let A and B be a valid pair of mutually orthogonal Latin rectangles with n−2 rows and n columns. The number of ordered two-row completions is zero or 2ᶜ, where 1 ≤ c ≤ floor(n/3). The count and an exactly uniform completion can be obtained in O(n²) word operations, including input validation, or O(n) graph operations once the residual pair graphs are available.

Form a tripartite graph with parts C, X, and Y representing columns and the two symbol sets. An edge records an unused pair. Each of the three bipartite layers is 2-regular. A missing cell is a triangle; a completion is a decomposition into triangles carrying two row colors, with each original vertex occurring once in each color.

Every residual edge must lie in exactly one candidate triangle. To prove necessity, suppose a completion uses (c,x,y₀), and (c,x,y₁) is another candidate triangle with y₁ different from y₀. The edges cy₁ and xy₁ must both lie in the other row. Since y₁ occurs once in that row, they must occur in the same triangle (c,x,y₁), which reuses edge cx. This is impossible. An edge in no triangle is also impossible.

If every residual edge has exactly one candidate triangle, the triangles are forced. There are 2n triangles and each original vertex belongs to two. Make a graph J whose vertices are these triangles, joining triangles that share an original vertex. J is simple and cubic. A completion exists precisely when J is bipartite. Its proper 2-colorings are in bijection with the ordered completions.

If J has c connected components, independently flip the two colors on each component. This samples all 2ᶜ completions exactly uniformly. Each simple cubic bipartite component has at least six vertices, so c ≤ floor(n/3). There are at most 4n candidate triangles to inspect, giving the claimed complexity.

## Sharpness and a limitation of local resampling

The exponential completion count is attained for infinitely many orders. Over the field with n=3ᵐ elements, take

```math
L(r,c)=r+c,\qquad M(r,c)=r+2c.
```

Delete any two rows with difference δ. The completion graph splits into n/3 copies of K₃,₃, indexed by cosets of the additive subgroup {0,δ,2δ}. Thus every two-row deletion has exactly 2^{n/3} completions. The count can be large while exact sampling stays fast.

The terminal routine also defines a two-row heat-bath move preserving the uniform Euler law. That move alone is reducible. For the same affine construction over a prime field, any nonzero row difference generates the additive group, so the completion graph is connected. Its only two completions keep or exchange the two rows. Starting from this pair, repeated two-row resampling can only permute its rows.

# A direct proposal using ordinary perfect matchings

Choose a uniformly random order π of the row labels. Maintain three availability boards A_d between C and X, B_d between C and Y, and D_d between X and Y. After n−d rows have been installed, all three boards are d-regular.

For each d from n down to 3:

1. Sample a uniform perfect matching σ from A_d.

2. Form the ordinary bipartite board F between columns and Y symbols:

```math
F_{d,\sigma}(c,y)=B_d(c,y)\,D_d(\sigma(c),y).
```

3. If F has no perfect matching, return a null outcome. Otherwise sample a uniform perfect matching τ from F.

4. Put the paired row (σ,τ) into the next label in π and delete its three used pair matchings.

Use the exact two-row routine when d=2. If it has no completion, return null; otherwise choose one uniformly for the two remaining ordered labels in π.

This proposal uses only ordinary bipartite matching primitives. Exact uniform sampling of a perfect matching in a general feasible bipartite graph has polynomial expected time [2]. The proposal itself is not asserted to be uniform conditional on success. Failed histories remain null outcomes; conditioning an internal step on eventual success would change the likelihood calculation.

# Exact forward and reverse probabilities

For a fixed full target S and row order π, reconstruct the availability boards by exposing S in that order. Let C₂(S,π) be its terminal completion count. Every factor below is positive, since the target supplies a valid matching at every step.

```math
T(S,\pi)=C_2(S,\pi)
\prod_{d=3}^{n}
\mathop{\mathrm{per}}\nolimits(A_d)\mathop{\mathrm{per}}\nolimits(F_{d,\sigma_d}).
```

The forward atom and normalized reverse atom are

```math
Q(S,\pi)=\frac{1}{n!\,T(S,\pi)},\qquad
R_S(\pi)=\frac1{n!}.
```

The reverse experiment only chooses a fresh uniform ordering of the rows of the prescribed target. It does not sample a new Euler square. The two physical row labels at the end are already counted by the 2-colorings; no additional factor of 2 belongs in C₂.

The ratio R/Q is exactly T. This supplies the likelihood input to an exact probability correction without evaluating the permanents.

# A degree identity valid for every target

Fix a target S, a current target row r, and a uniformly selected residual set of d rows containing r. In the compatible board F, the actual target entry in each column is always available.

For an off-target Y symbol y at column c, let u be the target row containing y in column c, and let v be the target row containing the ordered symbol pair (L(r,c),y). Both differ from r. They also differ from each other: if u=v, uniqueness of y within that row forces the pair to occur in column c, contradicting the column Latin condition for L.

The off-target edge is available if and only if both u and v remain. Thus

```math
\Pr((c,y)\in F\mid r)
=\frac{(d-1)(d-2)}{(n-1)(n-2)},\qquad
\mathbb E\deg_F(c)
=1+\frac{(d-1)(d-2)}{n-2}=\mu_d.
```

This identity is independent of the chosen Euler target. No random-target assumption or independence among the edges of F is used.

# The uniform likelihood envelope

The discrete function f(k)=log(k!)/k is concave. For Δₖ=f(k+1)−f(k), direct algebra gives

```math
\begin{aligned}
k(k+1)(k+2)(\Delta_k-\Delta_{k+1})
={}&2k\log(k+1)
-k(k+1)\log\!\left(1+\frac1{k+1}\right)
-2\log(k!).
\end{aligned}
```

AM–GM bounds log(k!) by k log((k+1)/2), and (k+1) log(1+1/(k+1)) ≤ 1. The displayed expression is therefore at least k(2 log 2−1)>0. Hence f̄ is concave.

Brégman's permanent bound and Jensen's inequality give

```math
\log\mathop{\mathrm{per}}\nolimits(A_d)\le n f(d),\qquad
\mathbb E_\pi\log\mathop{\mathrm{per}}\nolimits(F_{d,\sigma_d})
\le\sum_c\mathbb E_\pi f(\deg_F(c))
\le n\bar f(\mu_d).
```

Combining these bounds with log C₂ ≤ floor(n/3) log 2 proves

```math
\mathbb E_\pi\log T(S,\pi)\le B_n
\quad\text{for every labelled Euler pair }S.
```

In particular, the total forward mass at S satisfies

```math
q(S)=\mathbb E_\pi\frac1{T(S,\pi)}
\ge \exp\!\left(-\mathbb E_\pi\log T(S,\pi)\right)
\ge e^{-B_n}.
```

The proposal masses sum to at most one. Therefore Eₙ ≤ exp(Bₙ). This counting consequence does not depend on the exact probability correction.

# Asymptotic size of the envelope

Stirling's estimates give

```math
n\sum_{d=1}^{n}f(d)
=n^2\log n-2n^2+O(n\log^2 n).
```

For x≥1, the interpolant satisfies an absolute bound

```math
\bar f(x)\le \log x-1+C\frac{\log(2x)}x.
```

For n≥4, the degree means obey

```math
\mu_d\le\frac{1+d^2/n}{1-2/n},\qquad
\log\mu_d
\le 2\log d-\log n+\log(1+n/d^2)+O(1/n).
```

The relevant accumulated errors are

```math
\sum_{d=1}^{n}\log(1+n/d^2)=O(\sqrt n),
\qquad
\sum_{d=1}^{n}\frac{\log(2\mu_d)}{\mu_d}=O(\sqrt n).
```

The first follows by comparison with the integral of log(1+n/x²), equal to π√n on the positive half-line. For the second, μ_d is comparable to 1+d²/n; split the sum at √n and use dyadic intervals above that scale. Reversing the same Stirling estimates, with these summable errors, bounds the corresponding absolute remainder.

Thus

```math
n\sum_{d=1}^{n}\bar f(\mu_d)
=n^2\log n-3n^2+O(n^{3/2}),
```

and removing d=1,2 while adding the two-row bound changes only O(n). Consequently

```math
B_n=2n^2\log n-5n^2+O(n^{3/2}).
```

# Exact logistic gates for products of permanents

The correction uses exact coins of biases T/(T+a) and a/(T+a), where T is a known positive rational factor times O(n) ordinary permanents. This is the product-permanent gate from the Latin sampling manuscript [4]; its use here requires none of that manuscript's Latin-specific coverage or counting estimates.

For completeness, its relevant calculation is recorded below. In each board draw a fresh uniform anchor matching. Reveal its neighbors through binary choices, with conditional branch probabilities p. Their reciprocal product is the permanent for every anchor, and the expected reciprocal of a branch probability, averaged before seeing the branch, is at most two.

Let D be a deterministic bound on the number of branch sites and k=D+2. If Nₖ is the number of independent p-coin flips needed for k successes, the factors and their size-biased versions satisfy

```math
Y_j=\frac{N_k}{k},\qquad
\mathbb E Y_j=\frac1p,\qquad
\frac{\mathbb E Y_j^2}{(\mathbb E Y_j)^2}\le1+\frac1k,\qquad
Y_j^*\ \stackrel{d}{=}\ \frac{N_{k+1}-1}{k}.
```

Independent products, including the known terminal multiplier, give

```math
\mathbb E Y=T,\qquad \mathbb E Y^2\le eT^2.
```

The conditional mean is T for every choice of anchors, so size bias leaves the anchor distribution unchanged. Define

```math
l=\mathbb E\min(1,Y/a),\qquad
h=\mathbb E\min(1,a/Y^*).
```

Size bias and Paley–Zygmund imply

```math
Th=al,\qquad l+h\ge(8e)^{-1}.
```

A fair-side race between these two coins supplies the exact logistic gate. Its expected cost is polynomial: there are O(n² log n) branch sites, O(D²) expected matching probes per race round, and a constant expected number of rounds. Feasible restricted minors supply the branch probes. Fresh independent probe randomness is used throughout. Probability and counter bit lengths are controlled by p≥1/n! and the negative-binomial tails; no numerical permanent estimate is used as an exact probability.

# A single scale is sufficient for exact correction

Compute a certified rational upper approximation to Bₙ/log 2 with excess at most one, and let h be its ceiling. Set H=2ʰ and M=max(2,h). This gives exp(Bₙ)≤H≤4 exp(Bₙ), with polynomial bit length and polynomial preparation cost. Since T≥1, z=H/T satisfies

```math
\log z\le M,\qquad \mathbb E_{R_S}\log z\ge0.
```

Put a=H/M and define

```math
g_S=\mathbb E_{R_S}\frac{a}{a+T}
=\mathbb E_{R_S}\frac{z}{M+z}.
```

For t≤M and M≥2,

```math
\frac{e^t}{1+e^t/M}\ge\frac{1+t}{3}.
```

To verify the scalar inequality, use eᵗ/2 when t≤log M, treating a negative right side separately; when t≥log M use M/2 and t≤M. Averaging proves g_S≥1/(3M).

A forward proposal followed by the T/(T+a) gate puts mass

```math
\sum_\pi Q(S,\pi)\frac{T}{T+a}
=\frac{M}{H}g_S
```

on S. To make this constant, set c=1/(12M). A fair-side race between a known c-coin and a g_S-coin produces

```math
r=\frac{c}{c+g_S}\le\frac15
```

in O(M) expected reverse-coin calls. Huber's fixed-slack linear Bernoulli factory [3] gives a 2r-coin at bounded expected cost. Draw K≥1 with probability 2^{-K}, then accept if K independent 2r-coins all succeed. This has bias

```math
\sum_{k\ge1}2^{-k}(2r)^k
=\frac{r}{1-r}
=\frac{c}{g_S}.
```

The complete attempt therefore outputs each target with exactly the same mass:

```math
\frac{M}{H}g_S\frac{c}{g_S}
=\frac1{12H}.
```

Restart after a null or rejected attempt. The algorithm terminates almost surely for nonempty target classes, its output is exactly uniform, and its expected number of attempts is 12H/Eₙ. Renewal accounting gives polynomial(n) H/Eₙ expected bit work, even if the work of a trial correlates with its success. The algorithm never needs to know Eₙ.

# What remains for polynomial expected time

The current proof bounds log(H/Eₙ) by o(n²). Polynomial expected time through this correction would follow from log(H/Eₙ)=O(log n), possibly after changing the proposal and introducing auxiliary marks. Neither the present envelope nor the available enumeration lower bound establishes that stronger estimate.

Two obstructions identify where a refinement must work.

First, three independent uniform d-regular pair boards have expected d³ triangles. The union of d rows of a target Euler pair contains at least dn triangles. Thus at fixed d the uniform-triad probability of having at least dn triangles is at most d²/n, tending to zero, while the target-induced probability is one. A fixed-degree contiguity assertion between these two ensembles is false.

Second, structured targets cause large compatible-board permanents around d≈√n. Over a field of characteristic two, take L(r,c)=r+c and M(r,c)=r+ac, with a different from 0 and 1. For anchor row zero, normalize the target M matching to the identity. A shift Δ is permitted precisely when the two rows aΔ and aΔ/(1−a) remain. Every nonzero additive shift has n/2 disjoint 2-cycles, so a single permitted shift gives permanent at least 2^{n/2}. A random residual set of order √n contains such a pair with probability bounded away from zero, by the first and second moments of the number of retained pairs.

Thus a proof valid for every target must compensate for structured cycle families near a degree scale growing with n. Improving a typical-target estimate or relying on a bounded number of final rows is insufficient by itself.

A polynomial bound through the existing correction requires an explicitly calibrated proposal scale within a polynomial factor of Eₙ. The continuation below separates this requirement into survival and conditional-history losses, gives a capped potential transform with exact gates, and develops a separate signed-array route with explicit connectivity, density, and spectral-gap obligations.

# Further progress toward polynomial expected time

The general polynomial bound remains unresolved. The exact exp(o(n²)) sampler above is still the strongest general runtime guarantee obtained in this investigation. The continuation below identifies the dominant loss in the existing proposal, proves limitations on universal sparse completion, and gives a precisely defined signed-array chain whose missing estimates would imply a polynomial exact sampler. All new finite calculations use exact integer or rational arithmetic; decimal logarithms are diagnostics.

# Separating proposal failure from nonuniformity

Let q(S) be the total probability that one raw proposal trial produces target S, s the probability that the trial produces any Euler square, P the output law conditional on success, and U the uniform target law. Retain the forward history law Q and normalized reverse law R from above.

```math
q(S)=\sum_\pi Q(S,\pi),\qquad s=\sum_Sq(S),\qquad
P(S)=q(S)/s,\qquad U(S)=1/E_n.
```

For any normalized reverse law supported where Q is positive, an exact relative-entropy identity is

```math
\mathbb E_{R_S}\log\frac{R_S(\pi)}{Q(S,\pi)}
=-\log q(S)+D\!\left(R_S\middle\|Q(\,\cdot\,|S)\right).
```

Consequently the uniform-target average of the old likelihood envelope separates into three nonnegative losses:

```math
\boxed{\mathbb E_{S\sim U}\mathbb E_{R_S}\log T(S,\pi)-\log E_n
=-\log s+D(U\|P)
+\mathbb E_{S\sim U}D\!\left(R_S\middle\|Q(\,\cdot\,|S)\right).}
```

The first term is failure, the second is output bias after success, and the third is reverse-history mismatch. The optimal reverse law is the posterior Q(·|S); changing to it removes only the third term. This follows by writing Q(S,π)=q(S)Q(π|S) and averaging the displayed identity.

For any correction that only accepts or rejects the square produced by a raw trial, the accepted mass at S cannot exceed q(S). Exact uniformity therefore gives the information-theoretic benchmark

```math
\boxed{\mathbb E[\text{raw trials}]
\ge \frac{1}{E_n\min_Sq(S)}\ge\frac1s.}
```

Equality in the first bound is attained by an ideal rejection rule accepting S with probability min q/q(S). This benchmark assumes access to exact marginal probabilities; it is not a polynomial implementation.

## An exact marginal probability oracle

For a fixed target, reconstruct residual boards from a subset R of its rows. Write A_R for the column–first-symbol board and F_(R,r) for the compatible second-symbol board when target row r is next. With C₂(R) the terminal ordered completion count, define

```math
Z(R)=\frac1{C_2(R)}\quad(|R|=2),\qquad
Z(R)=\frac{1}{|R|\mathop{\mathrm{per}}\nolimits(A_R)}
\sum_{r\in R}\frac{Z(R\setminus\{r\})}{\mathop{\mathrm{per}}\nolimits(F_{R,r})}
\quad(|R|\ge3).
```

```math
\boxed{q(S)=Z([n]).}
```

Condition on the first remaining target row to prove the recurrence. At two rows, the two row-label orders have the same ordered completion count, so there is no additional factorial. The posterior reverse transition is proportional to Z(R without r)/per(F_(R,r)). There are 2ⁿ subsets; exact permanents give polynomial(n)·4ⁿ arithmetic work and singly exponential bit work. This is a finite research oracle, not a polynomial algorithm.

## Complete finite calculations

Orders 3, 4, and 5 were enumerated after normalizing the first row of each square. Order 7 was covered by all seven Egan–Wanless paratopy species and all 24 coordinate permutations. The proposal marginal is invariant under isotopy. Computed stabilizers give 34 isotopy classes and total labelled count matching Table 8 of Egan–Wanless [7]. The proposal probabilities and survival statistics below are new computations, not numbers reported in that paper.

| Order | Labelled Euler pairs | Raw success probability | Mean raw trials | Ideal corrected mean trials |
| --- | ---: | ---: | ---: | ---: |
| 3 | 72 | 1 | 1 | 1 |
| 4 | 6,912 | 1/6 | 6 | 6 |
| 5 | 6,220,800 | 474/24167 | 50.9852321 | 51.6388889 |
| 7 | 6,263,668,776,960,000 | 4.3862603904220573 × 10⁻⁷ | 2,279,846.40899 | 3,944,944.87685 |

At order 5, the 432 normalized targets split into 288 targets with q=1/321235200 and 144 with q=1/309337600. Thus max q/min q=27/26. The conditional output total-variation distance from uniform is exactly 2/237, and the ideal correction after successful generation costs only 79/78. At order 7, max q/min q=2.08716311581 and conditional total variation is 0.04673462013. Coordinate symmetrization reduces that distance to 0.01130172249 while leaving total survival and the worst-target correction benchmark unchanged.

The entropy identity quantifies the same effect. Values below are in nats.

| Order | Failure loss −log s | Conditional output KL | Mean reverse KL |
| --- | ---: | ---: | ---: |
| 3 | 0 | 0 | 0 |
| 4 | 1.79175946923 | 0 | 0 |
| 5 | 3.93153602349 | 0.000158916450 | 0.200174787853 |
| 7 | 14.6396186342 | 0.005936222860 | 0.333197126854 |

An independent forward-tree audit for orders 3–5 enumerated every proposal branch and completed the last two rows by brute force, without using the subset recurrence or the terminal graph theorem. It reproduced the exact survival probabilities and target counts. These finite results diagnose the existing proposal; they do not establish an asymptotic lower bound against it.

# A capped survival transform with exact correction

The following sufficient theorem supplies an implementable way to improve survival without evaluating a sum over all possible paired rows. It is conditional: no Euler-specific potential meeting its polynomial bounds has been constructed here.

View the old proposal as a process of depth at most m, including its row-order randomization if necessary. Let P(x,y) be an exactly sampleable original transition. Choose polynomial-bit rational functions v and b, evaluable in polynomial time, with v nonnegative, v=1 at valid terminal states, v=0 at null, v positive on every successful history, and b(x)>0 at least v(y) for every possible next state y.

The quantities below need not be evaluated numerically. A coin of bias p(x) can be sampled exactly by drawing Y from P(x,·) and accepting it with probability v(Y)/b(x).

```math
Z(x)=(Pv)(x)=\sum_yP(x,y)v(y),\qquad
p(x)=Z(x)/b(x),\qquad v_0=v(x_0).
```

Assume known polynomial bounds J,K,C satisfy the following conditions on every successful original history γ:

```math
p(x)\ge J^{-1},\qquad
W(\gamma):=\prod_{x\in\gamma}\frac{Z(x)}{v(x)}\le K,
\qquad v_0\le Cs.
```

The second condition follows, for example, from depth-dependent upper bounds Z(x)/v(x)≤exp(ε_d) whose errors sum to O(log n). A constant multiplicative error accumulated through n stages is insufficient. The true survival potential h(x)=Pr_x(success) has v₀=s and W=1, but it need not be efficiently evaluable or locally sampleable.

## The capped forward algorithm

Set L=ceil(J log(2m)). At x, make at most L independent original draws Y and accept each with probability v(Y)/b(x); keep the first accepted child. If all attempts fail, return null. The cap gives polynomial expected work on every prefix, including dead prefixes. Positive v on a dead prefix is allowed; no extendability oracle is required.

```math
a(x)=1-(1-p(x))^L,\qquad
P_v(x,y)=P(x,y)\frac{v(y)}{Z(x)}a(x).
```

Telescoping along a successful original history gives

```math
Q_v(S,\pi)=Q(S,\pi)\frac{A(\gamma)}{v_0W(\gamma)},
\qquad A(\gamma)=\prod_{x\in\gamma}a(x).
```

The local lower bound gives a(x)≥1−1/(2m), so A≥1/2. Therefore the new success probability satisfies

```math
\boxed{s_v\ge\frac{s}{2Kv_0}\ge\frac1{2KC}.}
```

Each new trial uses at most mL original draws and polynomial-time potential evaluations. Under the stated bounds, obtaining some valid Euler square therefore has polynomial expected cost. Uniformity still requires correction.

## Unknown normalizers can be removed exactly

Let δ(x)=p(x)/a(x). Generate L independent p(x)-coins, repeat the block if all fail, and otherwise return whether its first coin succeeded. This is an exact δ-coin. On a reverse successful history, a≥1/2, so its expected cost is at most 2L p-coin probes; also δ≥1/L by a≤Lp.

```math
T_v=\frac{R_S}{Q_v}
=\left[v_0\prod_{x\in\gamma}\frac{b(x)}{v(x)}\right]
T_0\prod_{x\in\gamma}\delta(x).
```

The bracketed factor is a known polynomial-bit rational. For each δ use an average Xᵢ of k=mL independent δ-coins. It has mean δ and relative second moment at most 1+1/m. Its explicit size-biased version is (1+Binomial(k−1,δ))/k. Combining independent factors with the existing permanent-product estimator gives an unbiased estimator of Tᵥ with constant relative second moment and an explicit size-biased sampler. Ordinary estimators may be zero; their size-biased versions are positive. The new work is O(m²L²) original-transition/potential probes in expectation, plus the old estimator cost.

Consequently the exact soft gates apply without calculating Z(x), weighted permanents, or weighted sums over all children. From A≥1/2 and W≤K,

```math
T_v\le2Kv_0T_0,\qquad
H_v=2Kv_0H_0,\qquad
\mathbb E_{R_S}\log T_v\le\log H_v.
```

For the uniform row-order reverse law, Tᵥ can be smaller than one, but Qᵥ≤1 implies Tᵥ≥1/n!. In the single-scale correction choose M at least max(2,log(Hᵥ n!)), with a certified integer upper bound. This changes only polynomial overhead.

```math
\mathbb E[\mathrm{work}]
\le\mathop{\mathrm{poly}}\nolimits(n,m,J,\log H_v)\frac{H_v}{E_n}.
```

If, in addition, the conditional-history envelope satisfies H₀s/Eₙ≤B for a known polynomial B, then Hᵥ/Eₙ≤2KCB and the exact sampler is polynomial. This remaining condition separates pointwise as

```math
\mathbb E_{R_S}\log T_0-\log(E_n/s)
=\log\frac{1}{E_nP(S)}
+D\!\left(R_S\middle\|Q(\,\cdot\,|S)\right).
```

Thus the explicit obligations are a tractable potential with polynomial local acceptance, polynomial accumulated Bellman error and root calibration, plus a polynomial conditional-history scale. None is supplied merely by the leading asymptotic count. In particular, accept/reject tilting cannot repair an exponentially small original probability of drawing any useful child without an additional change to the proposal.

# Sparse completion requires more than a larger terminal block

The two-row problem has antecedents in Andersen and Hilton [6]. Its elementary solution above does not extend to arbitrary three-row residuals. The following theorem concerns the three residual pair graphs as input.

Theorem. Deciding whether three 3-regular bipartite pair graphs on equal parts can be resolved into three labelled triangle factors is NP-complete, even when every available pair edge lies in exactly one candidate triangle.

## Reduction and exact multiplicity

Start from a simple cubic graph G; cubic edge-three-colourability is NP-complete [8]. Replace each edge uv by a fresh K₃,₃ with one edge ab removed, and attach u to a and v to b. The resulting cubic graph G′ is triangle-free and has an explicit proper vertex-three-colouring: old vertices have type 0, and the two sides of each gadget have types 1 and 2.

In any proper edge-three-colouring of G′, the two attachment edges of a gadget have the same colour, by parity across its six-vertex cut. Conversely a prescribed common colour admits exactly four gadget colourings. Thus EC₃(G′)=4^{|E(G)|}EC₃(G), where colours are labelled.

For each vertex v of G′ make copies v₀,v₁,v₂, retaining its vertex type. For each edge e=uv, introduce a new vertex zₑ of the missing type, and form three hyperedges

```math
h_{e,i}=\{u_i,v_i,z_e\},\qquad i=0,1,2.
```

This hypergraph is linear, 3-uniform, 3-partite, and 3-regular; each part has |E(G′)| vertices. It has no Berge triangle. Three hyperedges with one copy index would give a triangle in G′ or a repeated intersection vertex. With exactly two copy indices, two distinct edges would be forced to have the same underlying edge. With three indices, every intersection would be the same zₑ. Therefore its pair-shadow has exactly the planted triangles, and every pair layer is 3-regular.

Resolving the shadow into three triangle factors is exactly edge-three-colouring the hypergraph. A colouring restricts to one of G′ in each copy. Conversely, from a colouring φ of G′, assign colour φ(e)+i modulo 3 to h_(e,i). At any zₑ the colours are distinct, and each copied vertex also sees all three colours.

For a connected G′, once copy 0 is coloured, copy 1 must differ at every edge. At each cubic vertex the relative permutation is one of the two cyclic shifts of three colours; agreement along edges forces the same choice everywhere. Copy 2 is then forced. For a graph with κ connected components the exact completion multiplicity is

```math
\boxed{C_3=2^{\kappa}\cdot4^{|E(G)|}\mathop{\mathrm{EC}}\nolimits_3(G).}
```

The verifier checks the pair-shadow construction on K₄, K₃,₃, and the Petersen graph, giving part sizes 60, 90, and 150. It verifies degree three, unique candidate triangles, and lifted colourings when a base colouring exists. The NP-completeness conclusion uses the reduction, not those examples.

## These residuals are existentially realizable

Every sufficiently large degree-three triad is the residual of some valid (n−3)×n Euler prefix. To see this, add a row part of size n−3, join it completely to the three parts of size n, and use the complements of the residual pair graphs between those three parts. The four-partite graph is K₄-balanced: all six pair-edge counts are n(n−3), and each vertex has equal degree into its three opposite parts.

For any fixed t common-neighbour constraints, at most 3t vertices are excluded. Pair densities are 1 or 1−3/n, so the graph is (6/n,s)-typical for every fixed s once n is large enough. Its part sizes n−3,n,n,n meet Keevash's Theorem 2.4 [9], which gives a partite K₄-decomposition. That decomposition is the required prefix.

Thus the residual-only decision problem remains NP-complete even with an existential promise that the boards arise from a valid prefix. This argument does not provide a polynomial algorithm constructing the prefix, so it is not a polynomial many-one hardness proof for an input that must include the prefix itself.

There is nevertheless a precise consequence for explicit prefixes. If arbitrary (n−3)×n Euler-prefix completion could be decided deterministically in polynomial time, then NP=coNP. For a non-three-edge-colourable cubic G, a compatible prefix is a polynomial-length certificate: verify the prefix and its residual, then run the hypothetical decider and check that it returns no. Such a prefix exists by the preceding paragraph. If G is colourable, no verified prefix can yield no, since completion depends only on its residual. Finite small orders can be handled separately. This is a collapse consequence, not a claim of a polynomial reduction producing the prefix.

None of these statements rules out polynomial uniform sampling of unrestricted complete Euler squares.

## A positive completion theorem with controlled width

For d missing rows, give each column a variable describing assignments of its d available first symbols and d available second symbols to the d row labels. There are at most (d!)² domain values; locally discard forbidden symbol pairs. Join columns when they share an available symbol of either kind. Each constraint—row-symbol uniqueness or use of an available ordered symbol pair exactly once—has a clique scope in this interaction graph.

Given a tree decomposition of width w, integer dynamic programming counts completions and samples one exactly uniformly in

```math
\mathop{\mathrm{poly}}\nolimits(n,d)\,(d!)^{2(w+1)}
```

arithmetic work, with O(nd log(d+1))-bit counts. Fixed d and supplied width O(log n) give polynomial time. Components with O(log n) columns also suffice by direct enumeration. Bounded degree alone does not imply either condition.

For the affine pair L(r,c)=r+c and M(r,c)=r+ac over a field, deleting an additive subgroup U invariant under multiplication by a gives n/|U| disjoint complete tripartite blocks of size |U|. Its terminal completion count is E_|U| raised to n/|U|, and sampling factors over blocks. Arbitrary deleted row sets need not have this structure.

# A signed array walk with three units of negative mass

Represent an Euler square by its indicator array X on [n]⁴, with coordinates row, column, first symbol, and second symbol. Every two-coordinate margin equals one. Conversely, a nonnegative integer array with these six families of margins is an Euler array.

```math
\nu(X)=\sum_{z\in[n]^4}\max\{0,-X(z)\},\qquad
\Omega_3=\{X\in\mathbb Z^{[n]^4}:\text{all pair margins are }1,\ \nu(X)\le3\}.
```

Entries automatically lie between −3 and 4; positive entries equal to 2 or more are allowed. Total positive mass is n²+ν(X). A move fixes one coordinate and its value, chooses two values in each of the other three coordinates, and adds alternating signs on the resulting eight corners. Every pair margin is preserved.

The chain holds with probability one half. Otherwise it chooses a signed cube uniformly and applies it exactly when the new negative mass is at most three. It is symmetric and has the uniform stationary law on each connected component.

```math
M_n=8n\binom n2^3=n^4(n-1)^3
\quad\text{signed proposals}.
```

## Why three is the first viable cap

The four minus corners pairwise agree in two coordinates, so a proper Euler array can occupy at most one. Every departure therefore creates at least three negative cells. Caps one and two cannot leave a proper state using these moves. At cap three, an admissible departure has exactly one occupied minus corner.

```math
d_0=4n^2(n-1)^3,\qquad
\Pr(\text{leave a proper state in one lazy step})=\frac{2}{n^2}.
```

The degree count chooses the occupied point, the fixed coordinate, and an alternate value in each varying coordinate. No move counts two occupied minus corners.

There is also a useful lower bound on the signed-state overhead. A state one cube from a proper array has three negative cells. They share exactly the fixed coordinate and show both chosen values in every varying coordinate, so they determine the cube uniquely. A move returning to any proper array must add at all three negative cells, fixing the inverse orientation. Thus each immediate improper neighbour has exactly one proper neighbour.

```math
\boxed{\frac{|C_n|}{E_n}\ge1+4n^2(n-1)^3}
```

for any component Cₙ containing all Euler arrays. Uniform sampling from this signed component and then retaining only proper arrays therefore has an unavoidable Ω(n⁵) rejection overhead. That overhead is still polynomial.

## No additional linear invariant

The three-coordinate cubes span the entire integer kernel of the pair-margin map. In each coordinate use the integral basis consisting of e₀ and eᵢ−e₀. Vanishing pair margins eliminates all tensor terms of contrast degree at most two. Degree-three terms are fixed-coordinate cubes; each degree-four term is the difference of two such cubes at different fixed levels. This algebraic spanning statement does not prove connectivity under the negative-mass cap.

## A conditional polynomial theorem

Let Cₙ be the component of a specified proper seed. Suppose it contains every labelled Euler array, its size ratio |Cₙ|/Eₙ is at most nᵃ, and an effective lower bound n⁻ᵇ holds for the absolute spectral gap γₙ of the lazy chain. Then an exact uniform Euler sampler has polynomial expected bit work.

Indeed, ignoring the margins and disjointness of positive and negative supports gives

```math
|\Omega_3|\le\sum_{k=0}^3
\binom{n^4+k-1}{k}\binom{n^4+n^2+k-1}{n^2+k},
\qquad \log|\Omega_3|=O(n^2\log n).
```

The exactification theorem of Göbel–Liu–Manurangsi–Pappik [2, Theorem 1] samples uniformly from Cₙ in expected O(γₙ⁻¹ log|Cₙ|) chain-oracle work. Its slow exact oracle is available by exhaustive component enumeration and construction of the rational transition matrix. Retaining nonnegative samples then gives the uniform Euler law, with expected work

```math
\boxed{O\!\left(\frac{|C_n|}{E_n}\,\gamma_n^{-1}\,n^2\log n\right)}
```

in chain-oracle units, with polynomial overhead for representation and exact arithmetic. One also needs a polynomially obtainable proper seed when n alone is the input; in the theorem above the seed is supplied. Connectivity, polynomial size ratio, and polynomial gap are hypotheses, not established conclusions.

## Exhaustive order three certificate

Complete breadth-first enumeration from L=r+c and M=r+2c over the field of order three, with no truncation, gives:

| Quantity | Exact value |
| --- | ---: |
| Component states | 259,704 |
| Proper Euler states | 72 |
| Negative mass 1 states | 0 |
| Negative mass 2 states | 15,552 |
| Negative mass 3 states | 244,080 |
| Directed admissible cube transitions | 1,975,104 |
| Proper stationary mass | 1/3607 |
| Maximum seed-to-proper distance | 11 |
| Maximum distance to a nearest proper state | 6 |

The distance-to-nearest-proper histogram for distances zero through six is [72,20736,46656,69984,75168,46656,432]. The distance-one count is exactly 72×288, as predicted by the unique-neighbour lemma.

The C++ certificate independently verifies all six margins, negative mass, and entry bounds of every reached state; checks that every cube has zero pair margins; checks degree 288 at every proper state; independently enumerates the twelve Latin squares of order three and all seventy-two orthogonal ordered pairs; and confirms that all seventy-two are reached. All order-three Euler squares belong to one isomorphism class, so this finite certificate does not demonstrate crossings between distinct classes at larger orders or establish a general gap bound.

## Why constant length repair is insufficient

The observed repair radius six cannot remain an absolute constant if the proper states are connected for all prime orders. For an affine Euler pair over a prime field, both constituent Latin squares are isotopic to the cyclic square. Any distinct Euler array changes at least one constituent and hence contains a nonempty trade in that cyclic square. The trade bound recalled by Cavenagh–Donovan–Demirkale [10, Lemma 5] gives

```math
|T|>m p^{1/m}+2\ge e\log p+2.
```

A cube move has ℓ₁ norm eight, so the cube distance from the affine array S to any distinct proper array exceeds (e log p+2)/4. Assign every component state a nearest proper state. Along a path leaving the basin assigned to S, two adjacent assignments give distinct proper states at distance at most 2D+1, where D is the maximum nearest-proper distance. Therefore

```math
D>\frac{e\log p-2}{8}=\Omega(\log p).
```

A polynomial count comparison must control how many signed states share a repair encoding, rather than rely on a constant repair radius. A naive logarithmic-length encoding using only the polynomial degree bound is quasipolynomial. Neither conclusion rules out a more economical polynomial encoding or polynomial mixing.

## A short cleanup does not guarantee completion

For negative mass k, let B be the at most 6k pair-values appearing in negative cells. Delete every positive unit incident to B. The total deleted is at most 12k: each such pair has positive mass 1 plus its negative mass, and the sum of all negative pair incidences is 6k. The remaining partial Euler array has at least n²−11k cells.

These partial arrays need not be completable. Keevash's theorem also decomposes the complete four-partite graph with an aligned order-two hole, for sufficiently large n. In the hole insert +1 at binary tuples 1000,0100,0010,0001,1111 and −1 at 0000. This signed array has all pair margins one. Cleanup removes the four unit-vector tuples and retains 1111. The resulting partial Euler array has n²−3 cells but cannot complete, since filling the hole would produce an order-two Euler square. Whether these signed examples lie in a proper-containing cap-three component is not proved here.

# The remaining quantitative targets

The current row proposal can be improved only by addressing actual survival as well as likelihood variation. The exact finite diagnosis shows that improving reverse histories alone does not remove its dominant observed cost. A potential-based change of proposal must be efficiently simulable on failed prefixes and have a polynomial total likelihood correction; the conditional construction above makes those requirements explicit.

For the signed-array route, the first structural question is whether the cap-three component contains every proper Euler array. A polynomial comparison of signed and proper counts then needs a global repair encoding with controlled multiplicities, followed by a spectral-gap or conductance argument. The elementary move algebra, finite certificate, and conditional exactification are established; none of those three general estimates has yet been proved.

# Verification and implementation scope

The terminal solver below was executed in hosted JavaScript. Exhaustion after normalizing the first row of both squares to (0,1,...,n−1) gave:

| Order | Valid terminal prefixes | Completable prefixes | Normalized full pairs | All labelled full pairs |
| --- | ---: | ---: | ---: | ---: |
| 3 | 1 | 1 | 2 | 72 |
| 4 | 24 | 6 | 12 | 6912 |

Every produced completion in those checks was independently validated for row, column, and ordered-pair uniqueness. The count-two assertion for prime affine examples was checked for every deleted row pair at orders 5, 7, and 11. The formula for the general sampler and its exactification were checked algebraically; the full perfect-matching and Bernoulli-factory implementation is not provided here.

The callback fairBit in the code must supply independent fair bits for the exact sampling statement. No claim is made that JavaScript's Math.random supplies an ideal exact randomness source.

# Reference implementation

```javascript
"use strict";

/*
Exact counting and uniform completion of the last two rows of an Euler square.
Symbols are integers 0,...,n-1. A and B contain n-2 ordered rows.
Randomness is supplied by an independent fairBit() callback; no PRNG claim is made.
Reading/validating dense input takes O(n^2) word operations.
*/
function solveEulerLastTwoRows(A, B, n) {
  if (!Number.isInteger(n) || n < 2 || A.length !== n-2 || B.length !== n-2)
    throw new Error("Expected n >= 2 and two arrays of n-2 rows.");
  const matrix = () => Array.from({length:n}, () => Array(n).fill(0));
  const usedCA = matrix(), usedCB = matrix(), usedAB = matrix();
  for (let r=0; r<n-2; r++) {
    if (A[r].length !== n || B[r].length !== n)
      throw new Error("Incorrect row length.");
    const seenA = new Set(), seenB = new Set();
    for (let c=0; c<n; c++) {
      const a=A[r][c], b=B[r][c];
      if (!Number.isInteger(a) || !Number.isInteger(b) ||
          a<0 || a>=n || b<0 || b>=n ||
          seenA.has(a) || seenB.has(b) ||
          usedCA[c][a] || usedCB[c][b] || usedAB[a][b])
        throw new Error("Input is not a valid orthogonal Latin rectangle pair.");
      seenA.add(a); seenB.add(b);
      usedCA[c][a]=usedCB[c][b]=usedAB[a][b]=1;
    }
  }
  const ca=Array.from({length:n},(_,c)=>
    Array.from({length:n},(_,a)=>a).filter(a=>!usedCA[c][a]));
  const cb=Array.from({length:n},(_,c)=>
    Array.from({length:n},(_,b)=>b).filter(b=>!usedCB[c][b]));
  const nCA=matrix(), nCB=matrix(), nAB=matrix();
  const triangles=[];
  for (let c=0; c<n; c++) for (const a of ca[c]) for (const b of cb[c]) {
    if (!usedAB[a][b]) {
      triangles.push([c,a,b]);
      nCA[c][a]++; nCB[c][b]++; nAB[a][b]++;
    }
  }
  const impossible=reason=>({count:0n,components:0,reason});
  for (let i=0;i<n;i++) for(let j=0;j<n;j++) {
    if ((!usedCA[i][j] && nCA[i][j]!==1) ||
        (!usedCB[i][j] && nCB[i][j]!==1) ||
        (!usedAB[i][j] && nAB[i][j]!==1))
      return impossible("A residual pair edge does not lie in exactly one triangle.");
  }
  const atVertex=Array.from({length:3*n},()=>[]);
  triangles.forEach(([c,a,b],t)=>{
    atVertex[c].push(t); atVertex[n+a].push(t); atVertex[2*n+b].push(t);
  });
  const adj=Array.from({length:triangles.length},()=>[]);
  for(const ts of atVertex) {
    if(ts.length!==2) throw new Error("Internal residual-degree invariant failed.");
    adj[ts[0]].push(ts[1]); adj[ts[1]].push(ts[0]);
  }
  const color=Array(triangles.length).fill(-1);
  const component=Array(triangles.length).fill(-1);
  let components=0;
  for(let start=0; start<triangles.length; start++) if(color[start]===-1) {
    color[start]=0; component[start]=components;
    const queue=[start];
    for(let head=0; head<queue.length; head++) {
      const t=queue[head];
      for(const u of adj[t]) {
        if(color[u]===-1) {
          color[u]=color[t]^1; component[u]=components; queue.push(u);
        } else if(color[u]===color[t]) {
          return impossible("The forced-triangle intersection graph is not bipartite.");
        }
      }
    }
    components++;
  }
  const count=1n<<BigInt(components);
  return {
    count, components,
    complete(fairBit) {
      if(typeof fairBit!=="function") throw new Error("Supply independent fairBit().");
      const flips=Array.from({length:components},()=>{
        const bit=fairBit();
        if(bit!==0 && bit!==1) throw new Error("fairBit() must return 0 or 1.");
        return bit;
      });
      const rowsA=[Array(n).fill(-1),Array(n).fill(-1)];
      const rowsB=[Array(n).fill(-1),Array(n).fill(-1)];
      triangles.forEach(([c,a,b],t)=>{
        const r=color[t]^flips[component[t]];
        rowsA[r][c]=a; rowsB[r][c]=b;
      });
      return {A:A.map(r=>r.slice()).concat(rowsA),
              B:B.map(r=>r.slice()).concat(rowsB)};
    }
  };
}

```

# Reproduction scripts for the continuation

The scripts below reproduce the exact calculations. They are research and verification code; they do not implement a general polynomial Euler sampler. Use Python 3 for the Python files and a C++20 compiler for the cube audit. Save the marginal oracle and order-seven driver in the same directory. The order-seven driver retrieves the two primary catalogue text files linked in reference [7]; its exact computation was run using the same catalogue representatives. Other scripts need no external data.

## Marginal probability oracle

Save as `euler_reverse_oracle.py`.

```python
from functools import lru_cache
from fractions import Fraction
import itertools, math, json, sys, time

@lru_cache(maxsize=None)
def permanent(rows):
    n=len(rows)
    dp={0:1}
    for bits in rows:
        nd={}
        for mask,v in dp.items():
            choices=bits&~mask
            while choices:
                b=choices&-choices; choices-=b
                nd[mask|b]=nd.get(mask|b,0)+v
        dp=nd
    return dp.get((1<<n)-1,0)
def per(rows):return permanent(tuple(sorted(rows)))

def analyze(A,B,exact=True):
    n=len(A); full=(1<<n)-1
    XY=[[None]*n for _ in range(n)]
    for r in range(n):
        for c in range(n): XY[A[r][c]][r]=B[r][c]
    def terminal(rs):
        r,s=rs
        invx={A[s][c]:c for c in range(n)}
        invy={B[s][c]:c for c in range(n)}
        edges=[[] for _ in range(2*n)]
        for c in range(n):
            for t in (c,invx[A[r][c]],invy[B[r][c]]):
                edges[c].append(n+t);edges[n+t].append(c)
        seen=set();cc=0
        for v in range(2*n):
            if v not in seen:
                cc+=1;todo=[v];seen.add(v)
                while todo:
                    x=todo.pop()
                    for y in edges[x]:
                        if y not in seen:seen.add(y);todo.append(y)
        return 1<<cc
    @lru_cache(None)
    def dp(mask):
        rs=[r for r in range(n) if mask>>r&1];d=len(rs)
        if d==2:
            t=terminal(rs);lt=math.log(t)
            return (Fraction(1,t) if exact else -lt,lt,lt,lt)
        Am=[sum(1<<A[r][c] for r in rs) for c in range(n)]
        Bm=[sum(1<<B[r][c] for r in rs) for c in range(n)]
        Dm=[sum(1<<XY[x][r] for r in rs) for x in range(n)]
        pa=per(Am);la=math.log(pa)
        terms=[];mean=0.;mi=math.inf;ma=-math.inf
        for r in rs:
            pf=per([Bm[c]&Dm[A[r][c]] for c in range(n)])
            assert pf
            lf=math.log(pf)
            q,mu,mn,mx=dp(mask^(1<<r))
            terms.append(q/pf if exact else q-lf)
            mean+=mu+lf;mi=min(mi,mn+lf);ma=max(ma,mx+lf)
        if exact:q=sum(terms)/(d*pa)
        else:
            mm=max(terms);q=mm+math.log(sum(math.exp(t-mm) for t in terms))-math.log(d)-la
        return q,la+mean/d,la+mi,la+ma
    q,mu,mn,mx=dp(full)
    logq=(math.log(q.numerator)-math.log(q.denominator)) if exact else q
    return {"n":n,"q":str(q) if exact else None,"log_q":logq,"uniform_reverse_mean_log_T":mu,"optimal_reverse_mean_log_R_over_Q":-logq,"uniform_reverse_KL_gap":mu+logq,"min_log_T":mn,"max_log_T":mx,"min_q_den_log":-logq,"order_variation_log":mx-mn,"number_subsets":dp.cache_info().currsize,"permanent_cache_size":permanent.cache_info().currsize}

def affine(p,a):
    return [[(r+c)%p for c in range(p)] for r in range(p)], [[(r+a*c)%p for c in range(p)] for r in range(p)]
def affine2(k,poly,a):
    n=1<<k
    def mul(x,y):
        z=0
        while y:
            if y&1:z^=x
            y>>=1;x<<=1
            if x&n:x^=poly
        return z
    return [[r^c for c in range(n)] for r in range(n)],[[r^mul(a,c) for c in range(n)] for r in range(n)]
def normalized_latins(n):
    perms=list(itertools.permutations(range(n)))
    rows=[tuple(range(n))];used=[1<<i for i in range(n)]
    def rec():
        if len(rows)==n:yield tuple(rows);return
        for p in perms:
            if any(used[c]>>p[c]&1 for c in range(n)):continue
            rows.append(p)
            for c in range(n):used[c]^=1<<p[c]
            yield from rec()
            for c in range(n):used[c]^=1<<p[c]
            rows.pop()
    return list(rec())
def allpairs(n):
    ls=normalized_latins(n);print(json.dumps({"n":n,"normalized_latin_count":len(ls)}),flush=True)
    out=[]
    for A in ls:
        for B in ls:
            seen=0;valid=True
            for r in range(n):
                for c in range(n):
                    b=1<<(A[r][c]*n+B[r][c])
                    if seen&b:valid=False;break
                    seen|=b
                if not valid:break
            if valid:out.append((A,B))
    return out
if __name__=='__main__':
    start=time.time()
    for n in (3,4,5):
        pairs=allpairs(n)
        metrics={}
        for A,B in pairs:
            m=analyze(A,B)
            key=(m['q'],round(m['uniform_reverse_KL_gap'],12),round(m['order_variation_log'],12))
            if key not in metrics:metrics[key]={'count':0,'metrics':m,'A':A,'B':B}
            metrics[key]['count']+=1
        print(json.dumps({'n':n,'normalized_euler_count':len(pairs),'labelled_euler_count':len(pairs)*math.factorial(n)**2,'classes_by_metrics':list(metrics.values()),'elapsed':time.time()-start}),flush=True)
    for n,a in [(7,2),(7,3),(7,4),(7,5),(7,6),(11,2),(11,3),(11,4),(11,5)]:
        A,B=affine(n,a)
        print(json.dumps({'family':'prime_affine','a':a,**analyze(A,B),'elapsed':time.time()-start}),flush=True)
    for k,poly,a in [(3,11,2),(3,11,3),(3,11,4),(3,11,5),(3,11,6),(3,11,7)]:
        A,B=affine2(k,poly,a)
        print(json.dumps({'family':'binary_affine','a':a,**analyze(A,B),'elapsed':time.time()-start}),flush=True)

```

## Order seven catalogue analysis

Save as `euler7_catalogue_analysis.py`.

```python
import sys,json,itertools,math,time
from fractions import Fraction
from euler_reverse_oracle import analyze
# Source: Egan & Wanless species catalogues, https://users.monash.edu.au/~iwanless/data/MOLS/{maxMOLS7.2,nmaxMOLS7.2}.txt
from urllib.request import urlopen

CATALOGUES = [
    "https://users.monash.edu.au/~iwanless/data/MOLS/maxMOLS7.2.txt",
    "https://users.monash.edu.au/~iwanless/data/MOLS/nmaxMOLS7.2.txt",
]
rows=[]
for url in CATALOGUES:
    with urlopen(url) as response:
        text=response.read().decode("ascii")
    for line in text.splitlines():
        line=line.strip()
        if len(line)==7 and set(line)<=set("abcdefg"):
            rows.append([ord(c)-97 for c in line])
assert len(rows)==98, "Unexpected catalogue format or count"
squares=[rows[i:i+7] for i in range(0,len(rows),7)]
pairs=list(zip(squares[::2],squares[1::2]))
perms=list(itertools.permutations(range(7)))
def transform(A,B,p):
    n=len(A);X=[[None]*n for _ in range(n)];Y=[[None]*n for _ in range(n)]
    for r in range(n):
        for c in range(n):
            t=(r,c,A[r][c],B[r][c]); rr,cc,x,y=(t[k] for k in p)
            assert X[rr][cc] is None
            X[rr][cc]=x;Y[rr][cc]=y
    return X,Y

def count_isotopies(A,B,X,Y,one=False):
    n=len(A);out=0
    invx=[[0]*n for _ in range(n)]
    for r in range(n):
        for c in range(n):invx[c][X[r][c]]=r
    for cp in perms:
        c0=cp[0]
        for u in range(n):
            sx=[0]*n;sy=[0]*n
            for c in range(n):sx[A[0][c]]=X[u][cp[c]];sy[B[0][c]]=Y[u][cp[c]]
            rp=[invx[c0][sx[A[r][0]]] for r in range(n)]
            good=True
            for r in range(n):
                v=rp[r]
                for c in range(n):
                    w=cp[c]
                    if sx[A[r][c]]!=X[v][w] or sy[B[r][c]]!=Y[v][w]:good=False;break
                if not good:break
            if good:
                out+=1
                if one:return out
    return out

start=time.time();N=0;success=Fraction(0);qs=[];output=[];logTmean_weighted=0;qsym=[];parclasses=[]
for idx,(A,B) in enumerate(pairs):
    assert all(len(set(row))==7 for row in A+B)
    assert len(set((A[r][c],B[r][c]) for r in range(7) for c in range(7)))==49
    ai=count_isotopies(A,B,A,B)
    multis={};fixcoords=0;means=[]
    for p in itertools.permutations(range(4)):
        X,Y=transform(A,B,p)
        fixcoords+=count_isotopies(A,B,X,Y,True)
        m=analyze(X,Y)
        q=Fraction(m['q']);qs.append(q);means.append(q)
        key=m['q']
        if key not in multis:multis[key]={'multiplicity':0,'metrics':m,'coordinate_permutation':p}
        multis[key]['multiplicity']+=1
    ap=ai*fixcoords
    weight=math.factorial(7)**4*24//ap
    avgq=sum(means)/24
    N+=weight;success+=weight*avgq
    qsym.append(avgq)
    avgmu=sum(x['multiplicity']*x['metrics']['uniform_reverse_mean_log_T'] for x in multis.values())/24
    logTmean_weighted+=weight*avgmu
    record={'species':idx+1,'maximal':idx<5,'autotopism_order':ai,'coordinate_stabilizers':fixcoords,'autoparatopism_order':ap,'labelled_count':weight,'isotopy_classes':24//fixcoords,'mean_q':str(avgq),'distinct_q_values':list(multis.values()),'elapsed':time.time()-start}
    output.append(record);print(json.dumps(record),flush=True)
minq=min(qs);maxq=max(qs);mins=min(qsym)
tv=Fraction(0);tvsym=Fraction(0)
for record,avgq in zip(output,qsym):
    weight=record['labelled_count']
    for item in record['distinct_q_values']:
        q=Fraction(item['metrics']['q']);cnt=Fraction(weight*item['multiplicity'],24)
        tv+=cnt*abs(q/success-Fraction(1,N))/2
    tvsym+=weight*abs(avgq/success-Fraction(1,N))/2
summary={'n':7,'E_n':N,'E_n_published':342480*math.factorial(6)*math.factorial(7)**2,'raw_success':str(success),'raw_success_float':float(success),'raw_expected_attempts':str(1/success),'raw_expected_attempts_float':float(1/success),'min_q':str(minq),'max_q':str(maxq),'qmax_qmin':str(maxq/minq),'qmax_qmin_float':float(maxq/minq),'best_corrected_expected_attempts':str(1/(N*minq)),'best_corrected_expected_attempts_float':float(1/(N*minq)),'conditional_TV':str(tv),'conditional_TV_float':float(tv),'symmetrized_conditional_TV':str(tvsym),'symmetrized_conditional_TV_float':float(tvsym),'symmetrized_best_corrected_expected_attempts_float':float(1/(N*mins)),'logT_uniform_target_reverse_mean':logTmean_weighted/N,'elapsed':time.time()-start}
print(json.dumps({'summary':summary}),flush=True)

```

## Independent forward survival audit

Save as `forward_survival_audit.py`.

```python
"""Independent exact forward-tree audit of the Euler row proposal, n <= 5.

Fix the first paired row to identities, which preserves total success by symbol
symmetry. Enumerate every subsequent proposal branch and complete the final two
rows by exhaustive permutation search. No subset DP or terminal graph theorem
is used in this audit.
"""
from fractions import Fraction
from itertools import permutations
from math import factorial
import json

def audit(n):
    ps=list(permutations(range(n)))
    first=tuple(range(n))
    terminal_prefixes=0
    terminal_successes=0
    branch_mass=Fraction(0)
    full_count=0
    def residual(A,B):
        ca=[set(range(n))-set(row[c] for row in A) for c in range(n)]
        cb=[set(range(n))-set(row[c] for row in B) for c in range(n)]
        used=set(zip(sum((list(r) for r in A),[]),sum((list(r) for r in B),[])))
        return ca,cb,used
    def terminal(A,B):
        ca,cb,used=residual(A,B)
        count=0
        for x in ps:
            if any(x[c] not in ca[c] for c in range(n)): continue
            xx=tuple(next(iter(ca[c]-{x[c]})) for c in range(n))
            if len(set(xx))<n: continue
            for y in ps:
                if any(y[c] not in cb[c] for c in range(n)): continue
                yy=tuple(next(iter(cb[c]-{y[c]})) for c in range(n))
                if len(set(yy))<n: continue
                pairs=list(zip(x,y))+list(zip(xx,yy))
                if len(set(pairs))!=2*n or set(pairs)&used: continue
                count+=1
        return count
    def rec(A,B,mass):
        nonlocal terminal_prefixes,terminal_successes,branch_mass,full_count
        if len(A)==n-2:
            terminal_prefixes+=1
            count=terminal(A,B)
            if count:
                terminal_successes+=1
                branch_mass+=mass
                full_count+=count
            return
        ca,cb,used=residual(A,B)
        xs=[x for x in ps if all(x[c] in ca[c] for c in range(n))]
        for x in xs:
            ys=[y for y in ps if all(y[c] in cb[c] and (x[c],y[c]) not in used for c in range(n))]
            if not ys: continue
            for y in ys:
                rec(A+[x],B+[y],mass/Fraction(len(xs)*len(ys)))
    rec([first],[first],Fraction(1))
    return dict(n=n,terminal_prefixes=terminal_prefixes,completable_prefixes=terminal_successes,
                normalized_targets=full_count,labelled_targets=full_count*factorial(n)**2,
                success=str(branch_mass),mean_trials=str(1/branch_mass))
if __name__=='__main__':
    for n in (3,4,5):print(json.dumps(audit(n)))

```

## Exhaustive signed array certificate

Save as `euler_cube3_audit.cpp`.

```cpp
#include <array>
#include <cstdint>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>
#include <chrono>
#include <map>
#include <algorithm>
#include <stdexcept>

struct Move { std::array<int,8> ix; std::array<int,8> sign; };
struct State { const std::string *key; uint8_t neg; uint32_t parent; int move; };

int main(int argc,char**argv){
  int n=argc>1?std::stoi(argv[1]):3;
  int cap=argc>2?std::stoi(argv[2]):3;
  uint32_t limit=argc>3?std::stoul(argv[3]):2000000;
  if(n!=3 || cap!=3)throw std::runtime_error("This exhaustive certificate is restricted to n=3 and negative-mass cap=3.");
  int len=n*n*n*n;
  auto index=[&](const std::array<int,4>& a){ int z=0;for(int v:a)z=z*n+v;return z;};
  std::vector<std::array<int,4>> coordinates(len);
  for(int i=0;i<len;i++){int v=i;for(int j=3;j>=0;j--){coordinates[i][j]=v%n;v/=n;}}
  auto validate=[&](const std::string& key,int expectedNegative){
    int negative=0;std::array<std::array<int,9>,6> margins={};
    for(int i=0;i<len;i++){
      int value=int((unsigned char)key[i])-4;
      if(value < -cap || value > cap+1)throw std::runtime_error("Entry bound failed");
      negative+=std::max(0,-value);int m=0;
      for(int a=0;a<4;a++)for(int b=a+1;b<4;b++)margins[m++][coordinates[i][a]*n+coordinates[i][b]]+=value;
    }
    if(negative!=expectedNegative || negative>cap)throw std::runtime_error("Negative-mass check failed");
    for(auto m:margins)for(int v:m)if(v!=1)throw std::runtime_error("Pair-margin check failed");
  };
  std::vector<Move> moves;
  for(int fix=0;fix<4;fix++){
    std::array<int,3>d;for(int j=0,k=0;j<4;j++)if(j!=fix)d[k++]=j;
    for(int f=0;f<n;f++)
    for(int a=0;a<n;a++)for(int aa=a+1;aa<n;aa++)
    for(int b=0;b<n;b++)for(int bb=b+1;bb<n;bb++)
    for(int c=0;c<n;c++)for(int cc=c+1;cc<n;cc++){
      int pairs[3][2]={{a,aa},{b,bb},{c,cc}};Move m;
      for(int mask=0;mask<8;mask++){
        std::array<int,4>v={};v[fix]=f;int p=0;
        for(int j=0;j<3;j++){int bit=(mask>>j)&1;v[d[j]]=pairs[j][bit];p+=bit;}
        m.ix[mask]=index(v);m.sign[mask]=p%2?1:-1;
      }
      moves.push_back(m);
    }
  }
  std::string initial(len,char(4));
  for(int r=0;r<n;r++)for(int c=0;c<n;c++)initial[index({r,c,(r+c)%n,(r+2*c)%n})]++;
  validate(initial,0);
  for(const auto&m:moves){
    std::array<std::array<int,9>,6> margins={};
    for(int j=0;j<8;j++){int k=0;auto coord=coordinates[m.ix[j]];for(int a=0;a<4;a++)for(int b=a+1;b<4;b++)margins[k++][coord[a]*n+coord[b]]+=m.sign[j];}
    for(auto margin:margins)for(int v:margin)if(v)throw std::runtime_error("Cube fails margin preservation");
  }
  std::unordered_map<std::string,uint32_t> seen;seen.reserve(limit);
  auto ins=seen.emplace(initial,0);
  std::vector<State> states;states.reserve(limit);states.push_back({&ins.first->first,0,0,-1});
  std::vector<uint64_t> counts(cap+1,0),properDepths;
  std::vector<uint32_t> dist;dist.reserve(limit);dist.push_back(0);
  uint64_t directedEdges=0, processed=0; bool truncated=false;
  auto started=std::chrono::steady_clock::now();
  for(uint32_t cur=0;cur<states.size();cur++){
    State st=states[cur];counts[st.neg]++;processed++;
    if(!st.neg)properDepths.push_back(dist[cur]);
    const auto& key=*st.key;
    uint32_t degree=0;
    for(int mi=0;mi<(int)moves.size();mi++)for(int ss=-1;ss<=1;ss+=2){
      const auto&m=moves[mi];int delta=0;
      for(int j=0;j<8;j++){
        int v=int((unsigned char)key[m.ix[j]])-4;
        int nv=v+ss*m.sign[j];
        delta+=std::max(0,-nv)-std::max(0,-v);
      }
      int neg=st.neg+delta;if(neg>cap)continue;
      directedEdges++;degree++;
      std::string next=key;for(int j=0;j<8;j++)next[m.ix[j]]+=ss*m.sign[j];
      auto z=seen.emplace(std::move(next),states.size());
      if(z.second){
        states.push_back({&z.first->first,uint8_t(neg),cur,2*mi+(ss==1)});
        dist.push_back(dist[cur]+1);
        if(states.size()>=limit){truncated=true;break;}
      }
    }
    if(truncated)break;
    if(!st.neg && degree!=4*n*n*(n-1)*(n-1)*(n-1))throw std::runtime_error("Proper-state degree check failed");
    if(cur%50000==0){
      double secs=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
      std::cerr<<"processed="<<processed<<" states="<<states.size()<<" proper="<<properDepths.size()<<" seconds="<<secs<<"\n";
    }
  }
  std::cout<<"{\"n\":"<<n<<",\"cap\":"<<cap<<",\"moves\":"<<moves.size()<<",\"truncated\":"<<(truncated?"true":"false")<<",\"states\":"<<states.size()<<",\"processed\":"<<processed<<",\"directed_edges\":"<<directedEdges<<",\"counts\":[";
  for(int i=0;i<=cap;i++){if(i)std::cout<<",";std::cout<<counts[i];}
  std::cout<<"],\"proper_depths\":[";for(int i=0;i<(int)properDepths.size();i++){if(i)std::cout<<",";std::cout<<properDepths[i];}std::cout<<"]}\n";
  if(!truncated){
    for(auto st:states)validate(*st.key,st.neg);
    std::vector<std::array<int,3>> permutations;std::array<int,3> p={0,1,2};
    do{permutations.push_back(p);}while(std::next_permutation(p.begin(),p.end()));
    using Square=std::array<std::array<int,3>,3>;
    std::vector<Square> latin;
    for(auto a:permutations)for(auto b:permutations)for(auto c:permutations){
      Square sq={a,b,c};bool good=true;
      for(int j=0;j<3;j++)if(a[j]==b[j] || a[j]==c[j] || b[j]==c[j])good=false;
      if(good)latin.push_back(sq);
    }
    uint32_t euler=0;
    for(auto a:latin)for(auto b:latin){
      std::array<bool,9> pairs={};bool good=true;
      for(int r=0;r<3;r++)for(int c=0;c<3;c++){int j=3*a[r][c]+b[r][c];if(pairs[j])good=false;pairs[j]=true;}
      if(!good)continue;euler++;
      std::string key(len,char(4));for(int r=0;r<3;r++)for(int c=0;c<3;c++)key[index({r,c,a[r][c],b[r][c]})]++;
      if(!seen.count(key))throw std::runtime_error("A separately enumerated Euler square is absent");
    }
    if(latin.size()!=12 || euler!=72 || counts[0]!=euler)throw std::runtime_error("Independent proper-count check failed");
    std::cout<<"{\"validation\":\"all reached margins, negative masses, entry bounds, cube margins, proper degrees, and independent Euler enumeration passed\",\"independent_latin_count\":"<<latin.size()<<",\"independent_euler_count\":"<<euler<<"}\n";
    std::vector<int> near(states.size(),-1);std::vector<uint32_t> queue;queue.reserve(states.size());
    for(uint32_t i=0;i<states.size();i++)if(!states[i].neg){near[i]=0;queue.push_back(i);}
    for(uint32_t qi=0;qi<queue.size();qi++){
      uint32_t cur=queue[qi];State st=states[cur];const auto& key=*st.key;
      for(const auto&m:moves)for(int ss=-1;ss<=1;ss+=2){
        int delta=0;for(int j=0;j<8;j++){int v=int((unsigned char)key[m.ix[j]])-4;int nv=v+ss*m.sign[j];delta+=std::max(0,-nv)-std::max(0,-v);}
        if(st.neg+delta>cap)continue;
        std::string next=key;for(int j=0;j<8;j++)next[m.ix[j]]+=ss*m.sign[j];
        uint32_t ni=seen.at(next);if(near[ni]<0){near[ni]=near[cur]+1;queue.push_back(ni);}
      }
    }
    int mx=0;for(int d:near)mx=std::max(mx,d);
    std::vector<std::vector<uint64_t>> histogram(cap+1,std::vector<uint64_t>(mx+1));
    for(uint32_t i=0;i<states.size();i++)histogram[states[i].neg][near[i]]++;
    std::cout<<"{\"nearest_proper_max\":"<<mx<<",\"histogram_by_negative_mass\":[";
    for(int k=0;k<=cap;k++){if(k)std::cout<<",";std::cout<<"[";for(int d=0;d<=mx;d++){if(d)std::cout<<",";std::cout<<histogram[k][d];}std::cout<<"]";}
    std::cout<<"]}\n";
    std::map<std::string,uint64_t> patterns;
    for(auto st:states){
      if(!st.neg)continue;
      std::vector<std::array<int,4>> pts;std::vector<int> mags;
      for(int i=0;i<len;i++)if((unsigned char)(*st.key)[i]<4){
        int v=i;std::array<int,4> p;for(int j=3;j>=0;j--){p[j]=v%n;v/=n;}pts.push_back(p);mags.push_back(4-(unsigned char)(*st.key)[i]);
      }
      std::sort(mags.begin(),mags.end());std::vector<int> hd;
      for(int i=0;i<(int)pts.size();i++)for(int j=i+1;j<(int)pts.size();j++){int d=0;for(int k=0;k<4;k++)d+=pts[i][k]!=pts[j][k];hd.push_back(d);}
      std::sort(hd.begin(),hd.end());std::string pat="m";for(int x:mags)pat+=std::to_string(x);pat+="h";for(int x:hd)pat+=std::to_string(x);patterns[pat]++;
    }
    std::cout<<"{\"negative_patterns\":{";bool first=true;for(auto[p,c]:patterns){if(!first)std::cout<<",";first=false;std::cout<<"\""<<p<<"\":"<<c;}std::cout<<"}}\n";
  }
}

```

## Residual reduction verifier

Save as `sparse_residual_reduction.py`.

```python
"""Structural verification of the degree-three residual reduction.

This does not construct an Euler rectangle whose residual is the output triad.
"""
from collections import defaultdict


def replace_edges(edges):
    verts = sorted({u for e in edges for u in e})
    types = {u: 0 for u in verts}
    fresh = max(verts) + 1
    out = []
    edge_blocks = []
    for u, v in edges:
        aa = list(range(fresh, fresh + 3))
        bb = list(range(fresh + 3, fresh + 6))
        fresh += 6
        types.update({x: 1 for x in aa})
        types.update({x: 2 for x in bb})
        block = [(a, b) for i, a in enumerate(aa)
                 for j, b in enumerate(bb) if (i, j) != (0, 0)]
        block += [(u, aa[0]), (v, bb[0])]
        out.extend(block)
        edge_blocks.append((aa, bb, u, v))
    return out, types, edge_blocks


def build_hypergraph(edges, types):
    hyp = []
    for ei, (u, v) in enumerate(edges):
        missing = 3 - types[u] - types[v]
        for i in range(3):
            vertices = {types[u]: ('v', u, i), types[v]: ('v', v, i),
                        missing: ('e', ei)}
            hyp.append(tuple(vertices[t] for t in range(3)))
    return hyp


def verify(hyp):
    parts = [{t[i] for t in hyp} for i in range(3)]
    degs = [defaultdict(int) for _ in range(3)]
    pairs = [defaultdict(int) for _ in range(3)]
    for c, x, y in hyp:
        for i, v in enumerate((c, x, y)):
            degs[i][v] += 1
        for i, e in enumerate(((c, x), (c, y), (x, y))):
            pairs[i][e] += 1
    assert len({len(p) for p in parts}) == 1
    assert all(d == 3 for dd in degs for d in dd.values())
    assert all(m == 1 for pp in pairs for m in pp.values())
    cx = defaultdict(set)
    cy = defaultdict(set)
    for c, x in pairs[0]: cx[c].add(x)
    for c, y in pairs[1]: cy[c].add(y)
    triangles = {(c, x, y) for c in parts[0]
                 for x in cx[c] for y in cy[c] if (x, y) in pairs[2]}
    assert triangles == set(hyp)
    return dict(n=len(parts[0]), hyperedges=len(hyp),
                candidate_triangles=len(triangles),
                pair_edges=[len(p) for p in pairs])


def edge_coloring(edges):
    incident = defaultdict(list)
    for i, (u, v) in enumerate(edges):
        incident[u].append(i)
        incident[v].append(i)
    neigh = [{j for v in e for j in incident[v] if j != i}
             for i, e in enumerate(edges)]
    colors = [-1] * len(edges)
    def bt():
        if -1 not in colors: return colors.copy()
        todo = [(len({colors[j] for j in neigh[i] if colors[j] >= 0}), i)
                for i, c in enumerate(colors) if c < 0]
        _, i = max(todo)
        used = {colors[j] for j in neigh[i] if colors[j] >= 0}
        for c in range(3):
            if c not in used:
                colors[i] = c
                result = bt()
                if result is not None: return result
        colors[i] = -1
        return None
    return bt()


def extend_coloring(base_edges, phi, replacement, blocks, hyp):
    new_phi = {}
    for col, (aa, bb, u, v) in zip(phi, blocks):
        for i, a in enumerate(aa):
            for j, b in enumerate(bb):
                if (i, j) != (0, 0): new_phi[tuple(sorted((a, b)))] = (i+j+col) % 3
        new_phi[tuple(sorted((u, aa[0])))] = col
        new_phi[tuple(sorted((v, bb[0])))] = col
    colors = [(new_phi[tuple(sorted(e))] + i) % 3
              for e in replacement for i in range(3)]
    incidence = defaultdict(list)
    for h, col in zip(hyp, colors):
        for v in h: incidence[v].append(col)
    assert all(sorted(cc) == [0, 1, 2] for cc in incidence.values())


if __name__ == '__main__':
    cases = {
        'K4': [(i, j) for i in range(4) for j in range(i+1, 4)],
        'K33': [(i, j) for i in range(3) for j in range(3, 6)],
        'Petersen': [(i, (i+1)%5) for i in range(5)]
                    + [(i, i+5) for i in range(5)]
                    + [(5+i, 5+(i+2)%5) for i in range(5)]
    }
    for name, base in cases.items():
        replacement, types, blocks = replace_edges(base)
        hyp = build_hypergraph(replacement, types)
        phi = edge_coloring(base)
        if phi is not None:
            extend_coloring(base, phi, replacement, blocks, hyp)
        print(name, verify(hyp), 'base_3_colorable=', phi is not None)

```

## Recorded exact output

The order-three signed-array certificate returned:

```json
{"n":3,"cap":3,"moves":324,"truncated":false,"states":259704,"processed":259704,"directed_edges":1975104,"counts":[72,0,15552,244080],"proper_depths":[0,6,6,6,6,6,6,6,6,6,6,6,6,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,8,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,11,11,11,11,11,11,11,11]}
{"validation":"all reached margins, negative masses, entry bounds, cube margins, proper degrees, and independent Euler enumeration passed","independent_latin_count":12,"independent_euler_count":72}
{"nearest_proper_max":6,"histogram_by_negative_mass":[[72,0,0,0,0,0,0],[0,0,0,0,0,0,0],[0,0,15552,0,0,0,0],[0,20736,31104,69984,75168,46656,432]]}
{"negative_patterns":{"m111h122":7776,"m111h134":15552,"m111h144":5184,"m111h222":20736,"m111h223":31104,"m111h233":46656,"m111h234":31104,"m111h333":23328,"m111h334":62208,"m111h444":432,"m11h3":15552}}

```

The order-seven marginal calculation returned this summary:

```json
{
  "n": 7,
  "E_n": 6263668776960000,
  "E_n_published": 6263668776960000,
  "raw_success": "186656720524998553969098254217846368682355506527015689591589079824839/425548654002818954310972718085238617840109562345652676300977938828538880000",
  "raw_success_float": 4.3862603904220573e-7,
  "raw_expected_attempts": "425548654002818954310972718085238617840109562345652676300977938828538880000/186656720524998553969098254217846368682355506527015689591589079824839",
  "raw_expected_attempts_float": 2279846.4089902733,
  "min_q": "12223/302028228279140676009984000",
  "max_q": "1001996427288227592343409048843/11862589578859060683821425961403133112981913600000000",
  "qmax_qmin": "1001996427288227592343409048843/480075763939473980082004200000",
  "qmax_qmin_float": 2.087163115808852,
  "best_corrected_expected_attempts": "344043001874304/87211105",
  "best_corrected_expected_attempts_float": 3944944.8768514516,
  "conditional_TV": "24896386469441891597459139707428106218646893106762117109053921489387005/532718280378345873027806417537733536219442615628102778094395233820090506",
  "conditional_TV_float": 0.046734620129348745,
  "symmetrized_conditional_TV": "6020634172007434533723194187804262468651321257392489248101232453924915/532718280378345873027806417537733536219442615628102778094395233820090506",
  "symmetrized_conditional_TV_float": 0.011301722493418988,
  "symmetrized_best_corrected_expected_attempts_float": 3944944.8768514516,
  "logT_uniform_target_reverse_mean": 51.352294458860655
}
```

# References

1. S. Boyadzhiyska, S. Das, and T. Szabó, *Enumerating extensions of mutually orthogonal Latin squares*, Designs, Codes and Cryptography 88 (2020), 2187–2206. Theorem 1 gives the fixed-number MOLS logarithmic enumeration used for the runtime conclusion. [Article](https://link.springer.com/article/10.1007/s10623-020-00771-6).

2. A. Göbel, J. Liu, P. Manurangsi, and M. Pappik, *Perfect sampling from rapidly mixing Markov chains*, arXiv:2410.00882v2 (2024), Theorems 1 and 2. Supplies the rapid-chain-to-perfect-sampler conversion and exact uniform bipartite perfect-matching sampling. [Paper](https://arxiv.org/html/2410.00882v2).

3. M. Huber, *Nearly optimal Bernoulli factories for linear functions*, Combinatorics, Probability and Computing 25 (2016), 577–591. Supplies the fixed-slack linear factory used in the reciprocal coin. [Paper](https://arxiv.org/abs/1308.1562).

4. Mira Cult, *Exact uniform sampling of Latin squares*, research manuscript at commit 30ddaaad27b48df2002225c3e3f40cffd02c5253. The binary-prefix permanent gate and forward/reverse correction motivate the exactification. The Euler proposal, reverse-degree identity, envelope, and terminal theorem are derived here and do not assume the manuscript's claimed polynomial Latin-square theorem. [Correction source](https://github.com/Mira-Cult/math/blob/30ddaaad27b48df2002225c3e3f40cffd02c5253/notes/combinatorics/exact-latin-square-sampling/paper/flattening-v2.tex).

5. S. Bereg, *Computing random r-orthogonal Latin squares*, arXiv:2311.00992v3 (2024). Background and existence conventions for Euler pairs. [Paper](https://arxiv.org/html/2311.00992v3).

6. L. D. Andersen and A. J. W. Hilton, *Triangulations of 3-way regular tripartite graphs of degree 4, with applications to orthogonal latin squares*, Discrete Mathematics 167–168 (1997), 17–34. Antecedent for completing the last two orthogonal rows via parallel triangle classes. [Article](https://www.sciencedirect.com/science/article/pii/S0012365X96002142).

7. J. Egan and I. M. Wanless, *Enumeration of MOLS of small order*, arXiv:1406.3681v2 (2014), Table 8. Supplies the complete order-seven classification and reduced-list count used in the exact proposal audit. [Paper](https://arxiv.org/pdf/1406.3681). Primary representatives: [five maximal species](https://users.monash.edu.au/~iwanless/data/MOLS/maxMOLS7.2.txt) and [two nonmaximal species](https://users.monash.edu.au/~iwanless/data/MOLS/nmaxMOLS7.2.txt).

8. I. Holyer, *The NP-Completeness of Edge-Coloring*, SIAM Journal on Computing 10(4) (1981), 718–720. Supplies NP-completeness of cubic edge-three-colourability; the residual reduction is proved above. [Article](https://epubs.siam.org/doi/abs/10.1137/0210055).

9. P. Keevash, *Coloured and directed designs*, arXiv:1807.05770v2 (2020), Definition 2.3 and Theorem 2.4. The partite decomposition theorem is applied above to prove existential realizability of dense complements and aligned order-two holes. No polynomial prefix-construction runtime is assumed. [Paper](https://arxiv.org/pdf/1807.05770).

10. N. J. Cavenagh, D. M. Donovan, and F. Demirkale, *Orthogonal trades in complete sets of MOLS*, Electronic Journal of Combinatorics 24(3) (2017), P3.15. Lemma 5 supplies the cyclic trade bound used in the logarithmic repair-distance obstruction. [Paper](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v24i3p15/pdf/).
