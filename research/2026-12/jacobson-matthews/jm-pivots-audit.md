# Latin square sampling | Audit register

15 December 2026 · Companion to jm-pivots.pdf · Research draft

## Conclusions to carry forward

1. The earlier three-row draft's Theorem 3 has a false degree-four hypothesis. Its implication remains conditional. The graph family in the new Theorem 2 has a factorization with all six cycle counts bounded by 36. The single-coordinate conditional gap is exponentially small even with unit update rates and row-label symmetry. This is a negative result about a proposed induction. A fixed four-row graph does not describe the full Jacobson–Matthews chain.
2. The earlier Theorem 2 can use ordinary single-row resampling. In the proof, choose the cycle pivot by ordering oriented defect counts. This removes the ratio of perfect matchings to all one-collision words. An implementation of the conditional draw is a separate issue.
3. Theorem 1 also compares the signed chain with an augmented rectangle chain. A joint support redraw has a state-dependent acceptance factor. Cycle randomization alone eliminates the displayed obstruction on the dominant class. Neither fact proves rapid mixing of the augmented walk.
4. The new Theorem 3 gives a conditional route via full two-row resampling. Both its gap premise and its tail premise require proof. For a uniform spanning two-factor with cycle count kappa, compare the tail under the uniform law with the tail under reweighting by 2^kappa. A rare high-cycle class carrying large labeled mass is the case to investigate.

## Priority for independent audit and possible papers

**First, the four-regular counterexample.** Sections 2–4 stand alone. Check the cap pairing at the two ends, the order of the two negatively displaced edges, and the zero-flux state concatenation. The row norm uses all formal states, including impossible ones. The mixed classes have relative weights 16 q² each. Counting all four branch choices of the second matching in a mixed class gives 16, correcting an early factor-of-two error. The final bound is 648 (263/297)^(2m), for m a positive multiple of 16 and side 18+24m. Reimplement the transfer independently before release. Check prior art for disjoint permutations, matching reconfiguration, block Gibbs dynamics and transfer matrices on strips.

**Second, the defect inequalities and the pivot.** Check the two choices of the marked pairing at the triple incidence, including common edges. The pivot is last in sink deletion order. Columns change in reverse cyclic order for the permutation N^(-1) M. The excess in the current word is the missing symbol in its complement. Reversing that inequality would charge an exponentially large class. Compare the weighted inequalities with earlier work on permanents, negative dependence, stable polynomials and switching. The cubic example comes from Jerrum as reported in Wanless, Example 1. Do not claim the example as new.

**Third, the signed lift and its normalization.** Review the two-trail pairing count, the cancellation of local factorials, and special cases of a repeated visit to the starting symbol. Check the red-row path of length two, the blue transfer of length one, and restoration of a temporarily used outside row. Reconstruct the boundary at the start of a single exchange only. A whole route can use linearly many channels. The sum over both endpoint colorings is one for fixed supports. Conditional labels versus supports matter in the last two sections.

**Fourth, the tail comparison.** The high-cycle estimate must hold for squared test functions. The global mean is zero for the tilted measure. In the first alternative of (5) the bad probability must be small relative to the proposed inverse gap. In the second alternative the uniform-support mass of bad points controls the square of the tilted fiber mean. Test graphs assembled from strips and small cuts for separation of the two tails.

The earlier tight-cut factorization, Cameron derangement notes and the high-degree projection bounds remain separate audit items. No novelty finding or public submission is implied.

## Reproduce

Use Python 3.10 or later with assertions enabled. All checks use the standard library. Run in the extracted directory.

~~~sh
python3 check_strip.py > strip.new
python3 check_pivot.py > pivot.new
python3 check_lift.py > lift.new
diff -u strip.txt strip.new
diff -u pivot.txt pivot.new
diff -u lift.txt lift.new
pdflatex -halt-on-error jm-pivots.tex
pdflatex -halt-on-error jm-pivots.tex
~~~

The strip certificate uses exact integers and rational hub weights. The pivot checks cover all 1, 9 and 216 labeled cubic graphs containing a fixed diagonal for side 3, 4 and 5, respectively, plus 150 seeded weighted tests and five Jerrum graphs. Every cubic graph admits a diagonal after relabeling. The order-four lift test enumerates 7,488 signed states, 9,792 temporary tables and 666 target supports. It tests reachability by breadth-first search. It does not certify the symbolic decoder, the congestion argument or orders above four. The finite examples support inspection of the proofs and do not replace them.
