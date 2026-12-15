# Latin square research for audit and publication

15 December 2026 • Working register • No submission or priority claim

## New Jacobson–Matthews results

Start with the [two-row draft](jacobson-matthews/jm-pivots.pdf) and its [audit register](jacobson-matthews/jm-pivots-audit.md). Two arguments merit separate review.

1. **Frozen degree-four counterexample.** Verify the strip transfer matrix, cap choices and symmetric test function. For side $n=18+24m$ with $m$ a positive multiple of 16, the conditional gap is at most $648(263/297)^{2m}$. This rules out the uniform degree-four hypothesis in the [earlier three-row criterion](jacobson-matthews/jm-three-rows.pdf), even at full update speed. In the global chain other rows can change the residual graph.
2. **Cubic matching comparison.** Verify the marked pairing in the weighted defect inequality, the reverse cycle order and the signed lift. The proposed comparison now uses ordinary single-row resampling on rectangles with two rows missing. Its global gap remains open.

Also retain the [residual cut note](jacobson-matthews/latin-residual-cuts.md) and the earlier draft’s tight-cut factorization for independent review. The new joint update leaves two questions in Section 10, the gap of full two-row resampling and a comparison of cycle-count tails under the uniform and labeled laws.

## First review

| Candidate | What the draft establishes or proposes | Review priority |
|---|---|---|
| Cameron’s derangement question | Conditional uniform asymptotic for every prescribed legal rectangle of height at most (2 − η) log₂ n. The two-row specialization gives the qualitative maximum-to-minimum limit. | Highest mathematical priority. Verify the analytic inputs before presenting the conjecture as resolved. |
| Relabeling a sparse forbidden board at density one half | The leading threshold for the relabeled avoiding law in Section 6 is 2 log₂ n. Below it the relative second moment tends to one. Above it the invariant laws separate. | Independent of Mira. Review as a possible standalone probability result, including overlap with prior spanning-subgraph literature. |
| Long cycle flips with one spare row | An order 1/h spectral gap on h-row rectangles for h ≤ 3 log n under the marginal of the uniform (h+1)-row law. The same order holds after the stated uniform-target correction. | Independent of Latin square enumeration. Check the cycle restriction, block coupling and relevant mixing literature first. |
| Long cycles on proper and signed squares | Under the two pointwise density bounds (9), inverse Rayleigh bounds of orders n, n² and n³ for the proper auxiliary walk, proper trace and half-lazy signed walk, respectively. | Conditional application of the preceding two lines of work. No bound for an arbitrary function on proper squares. |
| Rectangle heat bath and weighted support switches | For uniform rectangles of height at most n/100 the ideal row heat bath has gap at least 1/(2h). The support-switch comparison retains the true factorization multiplicities. | Independent for rectangle weights. Full-square support weights use the completion theorem. Check the cost of any proposed implementation separately. |

## Cameron and the counting argument

[Cameron's Problem 3](https://cameroncounts.wordpress.com/2023/10/06/some-challenges-on-latin-squares/) asks for the qualitative limit and a good rate. The rate is still missing. [Kopfová et al., Section 1.5](https://arxiv.org/abs/2611.24564) distinguish individual derangement probabilities from their total variation result. [Mira, Corollary 5.3](https://hexagonmath.org/pdf/2612.02237v1) gives total variation comparisons for rectangles. Neither TV statement by itself yields the desired relative error.

1. Check the healthy-board expansion, the fixed-square high-degree comparison and the quartic error in Mira v1. The normalized norm in Section 2.1 has a reciprocal square root. Proposition A.1 as displayed in the available text has a positive square root. The draft requires only the small-norm regime. Inspect the typeset original and any errata.
2. Verify the raw matching and cubic normalizers. The revised proof uses independent weighted blocks, one global conflict adjustment, and a uniform cubic terminal factorization. It needs no efficiency claim for the auxiliary draws.
3. Check [Greenhill and McKay, Corollary 2.1](https://arxiv.org/abs/math/0701600) at the shifted densities, including its power error. The component proof of (7) only needs the upper exponential moment. The identity relabeling and first moment give the complementary obstruction. This is a threshold for the comparison, with no inferred failure of completion uniformity above it.
4. Review the path estimate and simultaneous thinning in Mira Section 5.2. The lower count uses the two ordinary paths and relabeling. The upper count additionally needs entropy control, the shifted permanent ratios, and the later ordinary block.
5. Separate novelty of any results from prior work on graph overlaps, concentration of spanning copies and Latin rectangles. The finite values for orders 7 and 8 already appear in [Cameron's slides](https://maths.qmul.ac.uk/~pjc/slides/beamer/derang1.pdf).

## Earlier drafts worth retaining

- **Flux and entropy lower bounds.** Check the stationary entry law, the commuting cube moves, the finite drift certificate and the proper-start argument as one project. Preserve the distinction between the lazy and nonlazy clocks. The source for the sharper draft is [jm-cube.tex](jacobson-matthews/jm-cube.tex).
- **Reduction to the Hamiltonian slice.** Check the backward multiplicity of marked joins, the orbit measure with stabilizers, and the cost of taking a trace. Source in [jm-merge.tex](jacobson-matthews/jm-merge.tex).
- **Exponential upper bound.** The proposed exp(O(n)) bound in [jm-routing.tex](jacobson-matthews/jm-routing.tex) is separate from polynomial mixing. Check simultaneous admissibility of intermediate splits, the per-level losses and the signed lift before release.
- **Connected weighted-support example.** The product description and compulsory long jumps in the last part of the completion draft may fit the routing paper.

## Main unresolved question

The Jacobson–Matthews conjecture requires controlling the variance of every signed-state function. The slow part could depend on many rows. For an attempted induction, write f as its conditional mean given a tuple plus the remaining fluctuation. One must bound the energy of that mean in terms of the original energy and control the residual conditional variance without multiplying polynomial losses at each level. Conditioning on even first-column parity is a simple test of what marginal estimates alone cannot certify.

## Reproduction

Run from this directory with the [build dependencies](README.md#reproduction).

```sh
bash build.sh rectangles/cameron-completion.tex rectangles/long-cycles.tex
cd rectangles
python3 check_long_cycles.py
python3 pinned_check.py
python3 cameron_check.py
```

The first two Python tests require Python 3.10 or later with assertions enabled. The last uses g++ with C++17, recomputes all two-row counts through order eight and runs the empirical diagnostic. The observations are correlated. The tests check finite identities and implementation details. They cannot establish the asymptotic or analytic hypotheses.
