# Counting and sampling normal magic squares

[Read the manuscript](magic-squares-polynomial.pdf) · [LaTeX source](magic-squares-polynomial.tex)

**Research draft, 15 December 2026.** Independent review is pending. The manuscript gives proposed sharp asymptotic counts and an exact uniform sampler with polynomial expected bit cost. The code tests components of the proof. The complete polynomial sampler has yet to be implemented.

## Results under review

A normal square uses each integer from $1$ to $n^2$ exactly once. Semimagic squares have equal row and column sums. Magic squares also satisfy the two main diagonal constraints. We count labeled squares, including all orientations.

With $N=n^2$ and $v=N(N+1)/12$, the proposed counts for semimagic squares $S_n$ and magic squares $M_n$ satisfy

```math
S_n \sim \frac{N!}{e}\,n(2\pi n v)^{1-n},
\qquad
\frac{M_n}{S_n} \sim \frac{6}{\pi n^5}.
```

Sections 1–3 derive the counting formula by Fourier inversion. Sections 4–9 use reserved swaps, early marks, a rational permutation tilt and an exact Bernoulli correction. The construction adapts the forward and reverse histories in [Mira's Latin-square preprint](https://hexagonmath.org/pdf/2612.02237v1). Sections 10–11 give conservative constants and audit details. The constants make the polynomial guarantee theoretical.

## Reproduce the checks

Use Python 3.10 or later with SymPy installed. Run these commands in this directory with assertions enabled.

```sh
python3 audit_polynomial.py
python3 tilt_check.py
```

Compare with [the audit output](latest_checks.txt) and [the ordering output](tilt_transcript.txt). The audit checks the fourth cumulant, integral lattice, swap counts, and forward and reverse probabilities on finite examples. The ordering tests check permutation moments and normalization of the rational probabilities. Finite checks cannot establish the asymptotic bounds.

## Sample small squares

The earlier small-order sampler uses direct rejection. Its runtime is separate from the theorem in the manuscript. The section numbers in the two small-order scripts refer to the 14 December draft.

```sh
python3 magic_sampler.py 4
python3 magic_sampler.py 3 --semi
python3 check_magic.py
```

The last command includes exhaustive enumeration at order four.

## Build the manuscript

Use pdfLaTeX with Latin Modern, AMS packages, geometry, microtype, booktabs, fancyhdr and hyperref.

```sh
pdflatex -halt-on-error magic-squares-polynomial.tex
pdflatex -halt-on-error magic-squares-polynomial.tex
```
