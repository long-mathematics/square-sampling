# Sampling magic, semimagic, Latin and orthogonal Latin squares

## Normal magic squares

[Counting normal magic squares and sampling them exactly in polynomial expected time](research/2026-12/magic/magic-squares-polynomial.pdf) was submitted to Hexagon as **2612.02747v1**. [Manuscript, audit and reproducible checks](research/2026-12/magic/README.md). The proof covers labeled normal magic and semimagic squares and includes failed trials in the expected bit complexity.

[Which reorderings connect magic squares?](research/2026-12/magic/transformations/README.md) gives a separate order-five enumeration. Of 90,406,952 classes admitting a magic reordering, 10,992,480 split into multiple components if each move keeps at least one diagonal. The note gives an explicit example and code for expanding a class.

[Transformations between classes and exact enumeration](research/2026-12/magic/cross-class/README.md) gives the order-five connectivity calculation and its 12 exceptional classes. It includes a counter and a streaming enumerator for fixed row and column sets at orders six through eight, and a separate count of 86,400 classes at order seven.

[Order-six families](research/2026-12/magic/six/README.md) counts 20,124,607,963,272 squares up to geometric symmetry in two overlapping families and reconstructs the published full count separately. [Magic borders](research/2026-12/magic/six/borders.md) gives nine proposed new terms for OEIS A091990 and checks the order-six entry of A391687.

## December 2026 research

The [December research index](research/2026-12/README.md) links the manuscripts, verification programs and audit notes. Most are research drafts. **Polynomial mixing for the unrestricted Jacobson–Matthews walk remains open here.**

- [Two-row dynamics and a degree-four obstruction](research/2026-12/jacobson-matthews/jm-pivots.pdf) removes a cubic matching cost from the comparison with single-row resampling. The draft gives an exponentially slow example when all but four rows are frozen. The [audit register](research/2026-12/jacobson-matthews/jm-pivots-audit.md) explains which earlier hypotheses this rules out.
- [Partial transversals in every Latin square](research/2026-12/diagonals/partial-transversals.pdf) gives a relative counting estimate for sizes up to one twelfth of the order. [Diagonal observations and a pinned walk](research/2026-12/diagonals/jm-diagonal.pdf) applies the counting and overlap estimates to the signed chain.
- [Cameron’s derangement question](research/2026-12/rectangles/cameron-completion.pdf) has a proposed qualitative solution conditional on enumeration estimates. [Long cycle flips](research/2026-12/rectangles/long-cycles.pdf) treats a separate rectangle chain and identifies the extra assumptions needed for full squares.
- [The Jacobson–Matthews program](research/2026-12/README.md#jacobsonmatthews-walk) includes the entropy lower bound, cycle reductions and an exponential upper bound.
- [Sampling exponents](research/2026-12/exponents/square-exponents.pdf) records the computational models and hypotheses.

## Earlier work

* [Magic-square sampling](magic_square_sampling_lab/magic_square_sampling_research.pdf) gives a trade-rigidity lower bound for an explicit prime-order family. The laboratory includes the manuscript source, small-board enumeration, move generators and proof checks.
* [Enlarged semimagic chain](semimagic_enlarged_chain_certificates/README.md) gives an order-four connectivity and congestion certificate. Its scope is the specified finite state space.
* [Latin-square enumeration](latin_square_enumeration/README.txt) contains independent small-order enumeration and permanent calculations.
* [Euler-pair research draft](euler-pairs/research-draft.md) gives an exact subexponential expected-work sampler for labelled, ordered orthogonal pairs. Polynomial expected time remains open in the draft. Its four embedded computational appendices are also provided as executable Python files.

Run the finite checks from their respective directories with `python3 semimagic4_verify_congestion.py`, `python3 verify_small_cases.py`, or `python3 small_forward_audit.py`. The Euler draft specifies which perfect-matching and Bernoulli-factory primitives are mathematical inputs.

[October 2026 research sources and verification code](research/2026-10/README.md).
