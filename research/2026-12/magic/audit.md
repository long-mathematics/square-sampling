# Proof and citation audit · 16 December 2026 UTC

The review started from the polynomial manuscript in commit `d3d5e5802d2d1cbefd81cdd56299753b59a732d8`. The source also matched the research branch. The review found no unresolved gap in the two stated theorems. It is an automated mathematical review with finite tests. Independent review of the estimates for growing order remains valuable.

## Proof checks

- **Count.** Subtracting the grand mean leaves two anchored blocks of determinant $n^{n-2}$ each. The diagonal block has determinant $(n-1)^2-1$ for even orders and $(n-1)^2$ for odd orders. At $n\ge5$ comparison off both diagonals kills every extra lattice phase. The two fourth-cumulant contributions in the normalized central integral are $-3/5$ and $-2/5$. The rank-one specialization of Mathewson (17) agrees symbolically after conversion from raw labels.
- **Outer integral.** A global bound by pair exchanges alone can lose to the Gaussian volume when only one line is exceptional. After exchanging on that line, only boundedly many cells per retained line are deleted from the retained rectangle. The remaining-label variance changes by $O(\log n/n)$ uniformly in the exposed labels. The conditional Gaussian estimate then multiplies the pair bound. Choose the retained frequency tolerance after fixing the box width.
- **Fixed targets.** A terminal cut fixes the required signed transfer. Exclusive-or with the actual mask identifies all feasible masks with the zero-sum masks on the output. Matching the shapes of the early and terminal groups cancels their expected log multiplicities under the random orders. The groups need no joint independence. Rejecting repeated labels in the early proposal must count as a failed trial.
- **Line costs.** The without-replacement third-moment identity bounds the covariance correction in Section 6 by $O(k^{-2})$ before multiplying by $k$. In Section 8 the conditional next row is uniform only because the terminal row list is still hidden. Only the terminal column list and early rows are needed for the fields. The transpose has the same property. The error sums are $O(\log n+K)$ with $K=\Theta(\log n)$.
- **Exactness.** A trial reaches a given target after capping with mass $f_s/H$. Its reverse coin uses fresh histories and exactly evaluated rational proposal probabilities. The inverse walk gives the remaining multiplier $b/f_s$, so the joint mass is $b/H$ for each target. The mean log estimate and the pointwise lower bound on the reverse atom give $f_s\ge1/L$. A geometric sum of expected work allows dependence of cost and success within each trial.
- **Scope.** The semimagic-to-magic rejection ratio alone is asymptotic to $\pi n^5/6$. The explicit cutoff and polynomial exponent in this proof are too large for practical use. This audit does not extend to the separate paper on improved exponents or to unrestricted Latin-square mixing.

## Computational evidence

The two transcripts in this directory reproduce the Section 11 checks. The additional 25 histories evaluate provisional fields from the already assigned labels and independently reconstruct them from the final array and the undone swaps. All 100 middle steps used the ordering routine, with 72 tilted choices and 28 uniform fallbacks. The two-barrier tests solve 12 finite recurrences with a specified continuation value. Almost sure termination and the infinite sequence of stages rely on the drift and tail proofs. The earlier small-order script also reproduced its saved output, including all 7,040 labeled magic squares of order four. It is a different algorithm.

## Reference verification

Numbers follow the manuscript bibliography. The primary passages and bibliographic records were checked, including the destination of each link in the compiled PDF. The two publisher landing pages with automated-access challenges were checked against DOI metadata and accessible copies.

| Reference | Passage or data checked |
| --- | --- |
| [1] [Barvinok](https://arxiv.org/pdf/1405.1303v2) | Theorem 1.3 gives the radius 0.195. Section 2 uses log Taylor approximation. |
| [2] [Barvinok and Hartigan](https://arxiv.org/pdf/0910.2497v2) | Section 2 gives the Edgeworth framework. The paper here establishes the required permutation estimates directly. |
| [3] [Canfield and McKay](https://arxiv.org/pdf/math/0703600v2) | Definition and Theorem 1 concern nonnegative integer matrices with prescribed margins. |
| [4] [Hoeffding](https://doi.org/10.1080/01621459.1963.10500830) | The [original report](https://repository.lib.ncsu.edu/bitstreams/d0e6ed15-3e1c-432f-8419-e55ffb6f3171/download), equations (3.12)–(3.16), gives the factor 1/8. Section 1 also proves the conditional bound directly. |
| [5] [Huber](https://arxiv.org/pdf/1308.1562v2) | Lemma 2, second kernel, gives the multiplier decision. |
| [6] [Kitajima and Kikuchi](https://doi.org/10.1371/journal.pone.0125062) | Discussion of Figure 2 suggests the coefficient 5 numerically. |
| [7] [Mathewson](https://arxiv.org/pdf/2610.38386v2) | Proposition 4.3, equation (17), and the four-constraint estimate in Section 5.1. |
| [8] [Mino](https://magicsquare6.net/) | Corrected six-by-six magic count up to the eight symmetries. |
| [9] [Mira](https://hexagonmath.org/pdf/2612.02237v1) | Sections 3–4 and proof of Lemma 6.1, especially the terminal walk. The Latin-square theorem is not an input. |
| [10] [Pinn and Wieczerkowski](https://arxiv.org/pdf/cond-mat/9804109v1) | Monte Carlo estimation by parallel tempering. |
| [11] [Quist](https://arxiv.org/pdf/1306.0616v1) | Sections 3–4 and equation (52) for single lines. |
| [12] [Ripatti](https://arxiv.org/pdf/1807.02983v1) | Abstract gives the order-six semimagic count up to rotation and reflection. |
| [13] [Robbins](https://doi.org/10.2307/2308012) | [Journal scan](https://dornsife.usc.edu/sergey-lototsky/wp-content/uploads/sites/211/2024/02/Stirling-Robbins.pdf), equations (1)–(2), upper bound on log remainder. |
| [14] [Trump](https://www.trump.de/magic-squares/estimates/asymptotic%20approximation%20of%20the%20number%20of%20classic%20magic%20squares.pdf) | Last probability formula on page 1. The corresponding coefficient is $e^{-17/10}$ in place of the fitted 0.185. |

The older reference to Berger et al. concerns a separate small-order sampler. It was removed from the new paper together with the claim that this sampler accompanies the deposit. The [Trump tables](https://www.trump.de/magic-squares/howmany.html) agree with the earlier script for orders three through six. The revised paper cites the original order-six computations directly.
