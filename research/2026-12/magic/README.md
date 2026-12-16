# Counting normal magic squares and sampling them exactly in polynomial expected time

[Paper](magic-squares-polynomial.pdf) · [TeX](magic-squares-polynomial.tex) · [Verification scripts](../../../anc/magic) · [Audit and references](audit.md)

Submitted to Hexagon as **2612.02747v1** on 16 December 2026 UTC under CC BY 4.0. The server completed compilation and reported the submission under review. The [record link](https://hexagonmath.org/abs/2612.02747v1) may remain unavailable until publication.

[Deposited source revision](https://github.com/long-mathematics/square-sampling/tree/d5d975550e387c5f7290290321f001bfba4fb0a7) · [Operations and enumeration](transformations/README.md)

The deposited archive contains the TeX source and two scripts under `anc/magic/`. Its SHA-256 is `87824a13804939bda4d8abd4c0c0187266030cdb72a5fc2b682885ff48179449`. The operations note and histogram are separate follow-up work.

[Transformations between classes](cross-class/README.md) continues the enumeration work with the order-five graph, explicit connecting swaps, programs for counting and listing restricted families through order eight, and a prime-order construction. These results are independent of the submitted sampler.

[Counting order-six squares by families](six/README.md) combines a complementary family with an independent recount of 170 published subtotals. [Reduced borders](six/borders.md) extends the computation of a separate border sequence to order 22. Neither claims an unrestricted count beyond order six.

Theorem 1 gives asymptotic counts for labeled normal semimagic and magic squares. Theorem 2 gives exact uniform generation using fair bits in polynomial **expected** time in the order, including failures. No polynomial worst-case time or practical crossover is claimed. Independent proof review remains welcome.

## Reading the proof

Sections 1–3 compute the central and outer Fourier integrals. Sections 4–5 describe the forward and reverse choices. Sections 6–8 bound their mean log likelihood ratio for each fixed target. Section 9 gives the complete algorithm and the restart analysis. Sections 10–11 give parameter estimates and finite checks. Build with `latexmk -pdf magic-squares-polynomial.tex` in this directory.

## Reproducing the checks

Run from the repository root with Python 3.10 or later, SymPy and assertions enabled.

```sh
python3 anc/magic/audit_polynomial.py
python3 anc/magic/tilt_check.py
```

Compare [the audit transcript](latest_checks.txt) and [the ordering transcript](tilt_transcript.txt). The audit uses the ordering module in the same directory. The sample histories use toy sizes below the cutoff, including actual rational order probabilities. The checks do not implement the complete large-order sampler.

## Earlier small examples

In this directory run `python3 magic_sampler.py 4`, `python3 magic_sampler.py 3 --semi` or `python3 check_magic.py`. The last includes exhaustive order-four enumeration. These files refer to the [earlier paper](magic-squares.pdf) and use a different sampler.
