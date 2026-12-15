# Partial transversals and diagonal restrictions

15 December 2026 • Addendum to the square-sampling publication register

These are draft mathematical arguments for independent review. The main Jacobson–Matthews rapid-mixing question and the quantitative Cameron question remain open in this program. Neither paper assumes Mira’s asymptotic enumeration theorem. No priority claim or submission has been made.

## Proposed publication order

1. **Partial transversals in every Latin square at small positive densities.** Highest priority. The general result is for any fixed arity r at least 3 and any index-one orthogonal array of strength r−1. For Latin squares, compare Theorem 1 directly to Tang and Zhao, Theorem 1.3. The relative correction at density α is exp(−α²/2) in the proven range. The range is sufficient and has no claim of optimality. The distribution of the underlying square may be uniform on a single isotopy class.
2. **Reading a random partial diagonal.** The four-coordinate construction compares the word densities for any two fixed squares in a common product space. At small density, the two self terms and two cross terms cancel through the first correction. A separate likelihood comparison gives positive overlap for every fixed fraction below one. This could be part of paper 1 or a separate probability note if the estimates extend to very long diagonals.
3. **Diagonal restrictions of the signed walk.** The global variance inequality leaves a conditional variance inside the observed fibers. The comparison with the chain on marked states provides a second way to state the open problem. It needs the partial transversal count for the weight comparison. It does not require the conditional estimates for two whole rows from the Cameron program.

## Audit checklist

- Check the equality partitions using the number of independent merges rather than the number of graph edges. The cutoff in the proof is excess 2r−3. Inspect the four-point core and verify the bound after one vertex is removed.
- Check that the connected correction is the first variation of the independent exponential generating function. In particular its series is c z² U''/(2U). The factor 1/U removes the unmarked components. The no-collision event has a signed correction c times the number of pairs.
- Verify that each forbidden-edge expansion reaching the cutoff is estimated in absolute variation, even when some inequalities are still untested. The branch count must be polynomial in the number of samples at fixed arity.
- In extracting coefficients, keep the term linear in the correction exactly. At positive density in the three-coordinate case this correction is order one. The independent comparison is made with sampling with replacement, then passes to ordered matchings.
- In the long-diagonal argument the relative entropy goes from the stopped alternative law to the ordinary law. A bound the other way would not establish the displayed common overlap. Verify the drift and concentration up to the stop. No uniform constant as the remaining fraction tends to zero is asserted.
- In the signed chain check degree weighting, the two-channel count for each improper state, and the complete graph transposition coefficient. The normalization of marks must bias a state by its number of ordered positive matchings. On the quotient the stationary weight includes orbit size.
- For the lift, the overlap of compatible mark lists across a cube move loses at most four times k/N. This controls the difference of conditional means. The move that refreshes one mark can change the displayed labeling. A walk that only rejects changes to the pins has not been proved equivalent.

## Evidence and scope

Exact algebra tests use partition Möbius inversion over zero-sum arrays of orders 64 and 67. They cover arity 3 through sample size 5 and arity 4 through size 4. Color permutations are grouped with exact multiplicities. The largest tests represent 140,608 and 50,625 ordered tuples of partitions respectively. An independent enumerator checks the cross identity on the cyclic and elementary abelian squares of order 4, including the difference at full length.

The pinned walk tests use every signed state at orders 3 and 4, and one or two pins. They verify exact detailed balance and independence of labeled representative. These tiny examples are outside the claimed positive-density pin range and test only the transition rules. Neither numerical comparison verifies asymptotic estimates.

## Research targets after audit

- Seek the next term of the log count by retaining the connected four-point cores. At arity three this brings in intercalates, so a square-dependent term is plausible. Test it on elementary abelian and cyclic group tables.
- Extend the relative estimate to larger fixed densities. The present bound comes from absolute summation of the tree series, not from a counterexample beyond the displayed interval.
- For global mixing, control the conditional variance inside a revealed fiber, or bound the relaxation of the marked quotient directly. The mark refresh by itself controls only the conditional variance of the marks. A proof must also control the underlying signed square.
- Keep Cameron’s qualitative conjecture separate. Two complete rows repeat the same row labels many times. The new completion result applies when each of the three label types is used at most once.

## Sources for literature review

- [Tang and Zhao, Counting Near-Spanning Matchings in Latin Squares and Steiner Triple Systems](https://arxiv.org/abs/2609.11006), Theorem 1.3.
- [Lee, Matching statistics in regular hypergraphs and applications](https://arxiv.org/abs/2611.17197), total partial transversal counts.
- [Eberhard, Manners and Mrazović, Transversals in quasirandom latin squares](https://arxiv.org/abs/2209.02180), full transversals with additional hypotheses.
- [Kopfová, Kwan, Montgomery and Petrova, Asymptotic probabilities in random Latin squares](https://arxiv.org/abs/2611.24564), especially Theorems 1.1 and 1.2.
- [Caputo, Liggett and Richthammer, Proof of Aldous' spectral gap conjecture](https://arxiv.org/abs/0906.1238).

## Reproduction

Use Python 3.10 or later with assertions enabled. The scripts need only the standard library. The two papers compile using TeX Live with Latin Modern and the standard AMS packages. Run from this directory.

```sh
bash build.sh diagonals/partial-transversals.tex diagonals/jm-diagonal.tex
cd diagonals
python3 transversal_check.py
python3 pin_check.py
```

The text files with the same stems as the Python programs contain captured output. The previous publication register is included as historical context.
