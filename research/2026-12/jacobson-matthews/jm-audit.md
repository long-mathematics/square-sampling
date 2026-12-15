# Jacobson–Matthews and completion weights

15 December 2026 • Research register for independent audit

> **Later development.** The [two-row draft](jm-pivots.pdf) removes the cubic slowdown in Theorem 2 of [this manuscript](jm-three-rows.pdf) and disproves the uniform degree-four hypothesis of its Theorem 3. The original review questions below record the earlier stage of the argument. See the [updated audit register](jm-pivots-audit.md).

## What merits review

1. **Theorem 2, uniform rectangles.** Given a labeled Latin rectangle with two unused rows, choose a row and freeze the others. Among all words using available symbols in every column with either zero defects or one repeated symbol and one missing symbol, draw uniformly. Replace the row if the draw is a permutation, and otherwise hold. An inverse-polynomial gap for this precise reversible walk would imply rapid mixing for Jacobson–Matthews. The result is a sufficient condition. No efficient exact implementation of the row choice or gap bound is assumed.
2. **Theorem 4, tight cuts.** For the ordinary uniform law, gluing along one tight cut takes the minimum of the component three-row heat-bath gaps, and the maximum of the component top nonconstant two-row eigenvalues. The proof uses synchronized projections and a compression of an operator-valued Gram matrix. Review separately against the literature on matching covered graphs and block matrix products. A potential independent short note.
3. **Theorem 1 and Lemma 1.** Verify the complementary-word encoding and its cancellation against the cubic factorization denominator. This applies to the censored proposal. It is also the key counting step in Theorem 2.
4. **Theorem 3, expansion and conditional spectra.** The large-degree graph restriction holds pointwise in the original square by sampling labels without replacement. The matching eigenvalue estimates and the weighted degree-four estimate are hypotheses. Their joint feasibility should be investigated before proposing them as conjectures.
5. **Companion cut results.** The separate draft latin-residual-cuts.md contains simultaneous edge connectivity and maximally edge-connected counterexamples for greedy and entropy-corrected next rows. Theorem 4 here concerns different observables. In particular, a large next-row TV error under greedy sampling says little about the exact heat-bath gap.

## Audit priorities

- Recheck the distinct-donor move at a pivot, the temporary fourth row and reversal of the repair. In the same-donor case, two signed configurations lie in a common channel and need not be adjacent. Confirm the polynomial predecessor count for a single pivot step. The overall path can pass through many channels.
- Recheck that the word at the pivot restores the initial red symbol even while the square carries a negative entry. The red boundary row is a permutation. The complementary word has the opposite symbol defect. At the last blue flips the entire overlaid pair can be decoded by recording the other red matching.
- The test-function tail follows from a weighted joining flow. A stationary count of exceptional squares alone is insufficient. In the raw second moment inequality the function can be shifted by its tilted mean.
- Check all normalizers. The tilted measure is unnormalized and every rectangle has mass 1/L for L labeled squares. The terminal ordered pair has mass proportional to the inverse of the admissible-word count, multiplied by the two blue orientation penalties. These cancel exactly in the endpoint sums.
- Recheck applicability of the moment comparison for sampling matrices without replacement to the self-adjoint dilation. No assertion about a fixed adversarial residual graph follows from averaging over label sets.
- For the tight-cut proof, the two local indexed factorizations are independent only under the ordinary law. Under the tilt the two hidden blue port labels can couple them.

## Discarded argument

An attempted direct equivalence with the unrestricted three-row heat bath failed. A good start can redraw to a bad endpoint. The cost includes the squared value at the good start times the conditional bad probability. The weighted tail on the bad set alone does not bound that term. Conditioning the redraw to pass the cutoff also changes the denominator. Theorem 1 separates the two valid comparisons. Theorem 2 takes a different route.

## Next tests

- Optimize the cubic speed by counting only complementary words realizable at each record. Compare this with the unrestricted near-perfect matching count, particularly on Jerrum's graphs in Wanless, Example 1. A large count across inaccessible defects may have no relevance to congestion.
- Search for four-regular examples with two disjoint frozen matchings for which both cubic deletions have very small speed. Require a low-cycle witness for the four-regular host. Such examples could defeat the sufficient base test without deciding the rectangle walk.
- Test the weighted two-row kernel first on near-complete regular graphs. The relevant probability is proportional to the number of ways to fill the other free rows while leaving two unfilled. Typical-prefix TV estimates do not imply the required bound over all normalized eigenfunctions.
- Check prior art separately for Markov-basis connectivity, rate comparisons, factorization walks and the Kac induction. No priority claim, public submission or independent certification has been made.

## Reproduction

Run in the extracted directory with Python 3.10 or later, NumPy and assertions enabled. For TeX use pdfLaTeX with Latin Modern, AMS packages, geometry, microtype, xcolor, fancyhdr, booktabs and hyperref.

~~~sh
pdflatex -halt-on-error jm-three-rows.tex
pdflatex -halt-on-error jm-three-rows.tex
OPENBLAS_NUM_THREADS=1 python3 check_three_rows.py
OPENBLAS_NUM_THREADS=1 python3 check_tilt.py
OPENBLAS_NUM_THREADS=1 python3 check_rectangle.py
~~~

The three transcripts are checks.txt, tilt.txt and rectangle.txt. Counts are combinatorial. Matrix diagonalization uses floating point and is a consistency check. The first script checks 78,174 distinct path records through side five across boards containing a fixed matching. It tests the decoder and existence of a signed correction, without enumerating every signed path. The degree-four star example has 13,824 factorizations. Its heat-bath gap and the factor gap are both numerically 0.375. The second script checks tilted weights against direct enumeration through side five, and selected matrices through side six. The third checks the entire conditional-variance difference matrix on all 12 and 576 proper states at orders three and four.
