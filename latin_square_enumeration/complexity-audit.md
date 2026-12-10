# Status of the Latin-square complexity improvement

### 1. What the previous discussion established

The original complexity decomposition was

$$
W(n)=\widetilde O(n^4P(n)+n^{12}),
$$

where $P(n)$ denotes the expected bit complexity of exact uniform sampling of a perfect matching in an arbitrary feasible bipartite graph of order at most $n$.

The original manuscript used

$$
P(n)=\widetilde O(n^{21}).
$$

Our later optimization proposed the following reductions:

| Modification | Matching exponent | Overall exponent |
|--------|--------|--------|
| Original finite-bit matching algorithm | 21 | 25 |
| Reuse calibration across endpoint attempts | 19 | 23 |
| Rounded hole-weight representation | 15 | 19 |
| One Markov trajectory per calibration phase | 14 | 18 |

The final proposed bounds are therefore

$$
\boxed{
P(n)=\widetilde O(n^{14}),\qquad
W(n)=\widetilde O(n^{18}).
}
$$

This preserves the distinction between the existing manuscript's $\widetilde O(n^{25})$ claim and our later, conditional improvement.

The GitHub version I retrieved still states $\widetilde O(n^{25})$, and its README explicitly says that the reference code does not implement the full theorem-scale algorithm.

## 2. Independent checks

### Exact-uniformity mechanism

**The telescoping correction identity checks out.**

The manuscript defines, for each target square $S$,

$$
f_j(S)=\mathbb E_{R_S}\frac{z}{1+z/2^j},
\qquad
r_j(S)=\frac{u}{u+f_j(S)}.
$$

The output contribution at level $j<J$ is

```math
\frac{u}{H}(1-r_j)\prod_{i\lt j}r_i,
```

and at the final level it is

```math
\frac{u}{H}\prod_{i\lt J}r_i.
```

Summing gives exactly $u/H$, independently of $S$. Thus the algebra establishing uniformity is valid, provided the stipulated forward and reverse distributions and exact Bernoulli factories are correctly implemented.

This is an important distinction: exactness does not require explicitly computing the number of Latin squares.

### Improved perfect-matching complexity

**The proposed $n^{14}$ exponent is arithmetically consistent.**

The earlier argument uses a Markov-chain spectral gap $\gamma=\Omega(s^{-6})$, minimum relevant class mass $\mu=\Omega(s^{-2})$, and confidence budget $u=\widetilde O(s^2)$.

Its proposed trajectory length is

$$
L=\widetilde O\left(
s^8[u+s\log(s+2)+\log(R(s^2+1)+2)]
\right)=\widetilde O(s^{10}).
$$

With $R=\widetilde O(s^2)$ calibration phases and $\widetilde O(s^2)$ bit work per transition, the total is

$$
\underbrace{\widetilde O(s^2)}_{\text{phases}}
\underbrace{\widetilde O(s^{10})}_{\text{steps}}
\underbrace{\widetilde O(s^2)}_{\text{bit cost}}
=\widetilde O(s^{14}).
$$

Reusing calibration across endpoint attempts is also compatible with the stationary-law argument: real perfect matchings retain equal stationary weight even if the auxiliary hole weights are rounded.

The underlying availability of expected-polynomial-time exact perfect-matching sampling is supported independently by Göbel, Liu, Manurangsi, and Pappik. 

## 3. What remains unverified

Three parts still need a substantially stronger audit.

| Component | Status | Critical requirement |
|--------|--------|--------|
| Uniform mean-log coverage | Not independently verified | The bound must hold for every target Latin square |
| Constant-loss counting lower bound | Not independently verified | The regular-board comparison errors must sum to a bounded quantity |
| Accelerated matching backend | Conditional complexity argument | Spectral concentration, finite-rational rounding, and rare exact correction must be proved together |

The third point is specific to our $n^{18}$ improvement. Replacing independent calibration samples by one long Markov trajectory introduces correlations. Spectral-gap concentration can potentially handle those correlations, but the proof must also demonstrate that the exact output distribution of the resulting finite procedure can be evaluated on the rare correction branch within the claimed computational budget.

The first two points are more fundamental. They determine whether the Latin-square construction has polynomial expected running time at all, independently of the exponent.

The published GitHub draft gives arguments for them, but they depend on intricate analytic expansions, switching estimates, and uniform error bounds. The earlier favorable review did not constitute a complete independent verification of those estimates.

## 4. Revised conclusion

My assessment is:

**There is no arithmetic inconsistency in the proposed $n^{18}$ complexity reduction, and the central telescoping identity for exact uniformity is sound. I have not established that the full sampling theorem is proved.**

The precise present claim should be

$$
\boxed{
\text{Proposed exact uniform Latin-square sampling in }
\widetilde O(n^{18})\text{ expected bit operations,}
}
$$

conditional on the remaining proof obligations.

The next priority should not be another exponent improvement. It should be an independent, line-by-line verification of the **all-target mean-log coverage theorem** and the **constant-loss counting theorem**, followed by a complete finite-bit proof of the accelerated matching routine.

Those are the components that determine whether we can confidently treat polynomial-time exact uniform Latin-square sampling as an established theorem and use it as the foundation for the other structures we have been discussing.
