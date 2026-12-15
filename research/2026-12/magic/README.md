# Normal magic squares, 15 December 2026

The manuscript is a research draft. Its main results are the sharp asymptotic counts for labeled normal semimagic and magic squares and a proposed expected polynomial-time exact sampler for both classes. The proof uses large absolute constants. Independent review is still needed.

## Manuscript

Compile magic-squares-polynomial.tex twice using pdfLaTeX with Latin Modern and the usual AMS, geometry, microtype, booktabs, fancyhdr and hyperref packages. Sections 1–3 give the counting proof. Sections 4–9 give the algorithm and proof of its expected running time. Section 10 gives conservative constants. Section 11 records the audit, including low-order lattice exceptions.

## Reproducing the checks

Use Python 3.10 or later. The audit uses SymPy. Run with assertions enabled.

    python3 audit_polynomial.py
    python3 tilt_check.py

The expected outputs are in latest_checks.txt and tilt_transcript.txt. The first script checks the enumeration identities and the swap construction. It uses toy block sizes and simple rational ordering laws for the history tests. The second implements the rational permutation subroutine and checks it separately. Neither finite test validates a limiting estimate. No complete large-order implementation is claimed.

## Small examples

The two older files are included to reproduce small samples and checks. They use the earlier small-order algorithms, distinct from the new polynomial construction. The section references inside these two files refer to the 14 December draft.

    python3 magic_sampler.py 4
    python3 magic_sampler.py 3 --semi
    python3 check_magic.py

The last command includes exhaustive enumeration at order four. Do not use the small sampler to estimate the runtime of the new theoretical algorithm.
