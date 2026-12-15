# Cameron's completion ratio and the Jacobson–Matthews diagnostic

For order n fix the first row of a labeled Latin square to be the identity. Let C(g) be the number of completions after prescribing a derangement g in row two. Write L for the total number of labeled squares, D for the derangement count and A(t) for the size of the conjugacy class of cycle type t. Relabeling the columns and symbols simultaneously makes C constant on each class. The two type laws are

    P(t) = n! A(t) C(t) / L,      U(t) = A(t) / D.

Here P comes from a uniform Latin square and U from a uniform derangement. Both are uniform within each class. Consequently the total variation of the type laws equals that of the full derangement laws. The ratio of the largest to the smallest P(t)/U(t) equals max C/min C.

## Conditional implication

Apply Theorem 1 of the [pointwise completion draft](cameron-completion.pdf) to H equal to the union of the identity and g. This is a simple spanning 2-regular board for every derangement. Its ordered complement factorizations are in bijection with the completions counted by C(g). Thus if the draft's uniform relative estimate holds, then

    C(g) = (1+o(1)) e L/(n!)² = (1+o(1)) L/(n! D)

uniformly, since D is asymptotic to n!/e. If the relative error in the first estimate is at most δ < 1 then max C/min C is at most (1+δ)/(1−δ). Conversely the mean C is L/(n! D), so convergence of the ratio to one implies the uniform equivalent. This gives the qualitative form of Cameron's question conditional on the draft. A useful quantitative rate remains to be proved. The estimates from Mira and their transfer to prescribed rows require independent verification.

## A limitation of any test based on these marginals

Condition a uniform labeled square on the first column being an even permutation. For any prescribed set of at most n−2 rows, swap two rows outside that set. This involution preserves every observed entry and reverses the first-column sign. Thus every such joint row marginal stays exactly unchanged. The conditioned law is still at total variation distance 1/2 from uniform on squares. In particular all the two-row histograms agree exactly for n at least 4. This is a statement about what observations can certify. It makes no assertion that the Jacobson–Matthews walk gets trapped in the even class or that the sign is a slow mode.

## Reproduction

Run `python3 cameron_check.py` with Python 3.10 or later and g++ supporting C++17. It builds two temporary executables. For n from 3 to 8 the exact program picks a representative of each cycle type and recursively removes perfect matchings. Sorting columns within the classes left by earlier rows and branching over tied rows gives an isomorphic representative for memoization. Each cycle of a remaining degree-two board contributes two choices. Python checks all sums against the labeled square totals and verifies every order-7 and order-8 entry against Cameron's table.

The second program starts at the cyclic square and uses the half-lazy signed cube walk. It warms up for 100 n² steps and continues to a proper state if necessary. Each of two million observations per order follows one step of the proper trace, including holds. Type is computed after normalizing the first row. The observations are dependent. The run is a diagnostic only. The exact columns reproduce independently of the random generator. Sample columns can vary with the C++ standard library. The CSV uses rational strings for the two exact probabilities and separate decimal columns.

## Sources

- [Research radar entry](https://github.com/long-mathematics/research-radar/blob/a1f3efb8ebd6fb663e10c9e37563b5c1031f008f/notes/blog-findings.md#some-challenges-on-latin-squares)
- [Peter Cameron, Problem 3](https://cameroncounts.wordpress.com/2023/10/06/some-challenges-on-latin-squares/)
- [Peter Cameron, Derangements, final table](https://maths.qmul.ac.uk/~pjc/slides/beamer/derang1.pdf)
- [Kopfová et al., Theorem 1.2 and Section 1.5](https://arxiv.org/abs/2611.24564)
- [Mira, Corollary 5.3](https://hexagonmath.org/pdf/2612.02237v1)
