# Square sampling research, December 2026

The normal magic square manuscript was submitted to Hexagon. The other manuscripts are working drafts for independent audit. The finite checks reproduce counts, transitions and certificates. They cannot establish the asymptotic estimates. The unrestricted Jacobson–Matthews rapid-mixing conjecture remains open in this collection.

The [publication register](square-publication-register.md) and [diagonal addendum](diagonal-publication-notes.md) distinguish the main claims, analytic dependencies and proposed review order.

## Partial transversals and diagonal observations

| Draft | Scope |
|---|---|
| [Partial transversals](diagonals/partial-transversals.pdf) · [source](diagonals/partial-transversals.tex) | Relative enumeration in every Latin square for $k\le n/12$, a general orthogonal-array estimate, and overlap of partial-diagonal laws. The count is independent of the proposed full-square enumeration. |
| [Diagonal observations and a pinned walk](diagonals/jm-diagonal.pdf) · [source](diagonals/jm-diagonal.tex) | A variance inequality for arbitrary functions leaves a conditional variance term. A separate comparison relates relaxation to a walk that refreshes individual pins. |

For a partial transversal of size $k$, no two entries share a row, column or symbol. The proposed uniform count is

$$
T_k(L)=\frac{(n)_k^3}{k!\,n^k}\exp\left(-\frac{\binom{k}{2}}{(n-1)^2}+O\left(\frac{k^3}{n^4}\right)\right).
$$

Here $(n)_k$ denotes a falling factorial. A partial diagonal can repeat symbols, and the overlap argument concerns that different observation.

## Latin rectangles and completion

| Draft | Scope |
|---|---|
| [Cameron’s derangement question](rectangles/cameron-completion.pdf) · [source](rectangles/cameron-completion.tex) | The proposed relative estimate for every legal rectangle of height at most $(2-\eta)\log_2 n$ would imply Cameron’s qualitative limit. Section 2 lists the inputs from [Mira](https://hexagonmath.org/pdf/2612.02237v1) awaiting audit. The logarithmic threshold applies to the midpoint comparison. |
| [Long cycle flips](rectangles/long-cycles.pdf) · [source](rectangles/long-cycles.tex) | The spare-row chain has a proposed gap of order $1/h$ for $h\le3\log n$. The transfer to observables of squares uses additional completion bounds. |
| [Greedy Latin squares](rectangles/latin-square-greedy-threshold.pdf) · [source](rectangles/latin-square-greedy-threshold.tex) | The obstruction for a bounded number of rows remaining is independent of Mira. The converse uses Mira’s Corollary 5.3. |

The [earlier pointwise argument](rectangles/earlier/jm-pinned.pdf) and [source](rectangles/earlier/jm-pinned.tex) preserve the original normalization for comparison. Use the Cameron draft for the revised argument. The [diagnostic notes](rectangles/cameron-notes.md) explain the normalization and a parity obstruction. The [exact type table](rectangles/cameron-types.csv) and [simulation results](rectangles/cameron-results.txt) distinguish a uniform Latin square from a uniform derangement. Samples from the proper trace are correlated.

## Jacobson–Matthews walk

| Draft | Scope |
|---|---|
| [Two-row dynamics and a degree-four obstruction](jacobson-matthews/jm-pivots.pdf) · [source](jacobson-matthews/jm-pivots.tex) · [audit](jacobson-matthews/jm-pivots-audit.md) | A defect inequality removes the holding factor in the single-row comparison. A frozen four-row family has exponentially small gap even with a bounded-cycle witness. The replacement criterion in Section 10 is conditional. |
| [Three-row resampling and completion weights](jacobson-matthews/jm-three-rows.pdf) · [source](jacobson-matthews/jm-three-rows.tex) · [audit](jacobson-matthews/jm-audit.md) | Earlier reduction, large-set expansion and tight-cut factorization. The degree-four premise of Theorem 3 fails by Theorem 2 of the two-row draft. |
| [Residual cuts and next-row bias](jacobson-matthews/latin-residual-cuts.md) · [check](jacobson-matthews/check_latin_cuts.py) · [output](jacobson-matthews/latin-cuts.txt) | Simultaneous edge connectivity for random suffix graphs and examples where maximum edge connectivity permits substantial bias. |
| [Clocks and flux](jacobson-matthews/jm-flux.pdf) · [source](jacobson-matthews/jm-flux.tex) | Stationary flux, channel weights, killed-chain estimates and comparison with a proper-square chain. |
| [Entropy lower bound](jacobson-matthews/jm-cube.pdf) · [source](jacobson-matthews/jm-cube.tex) | Commuting cube moves and a finite [drift certificate](jacobson-matthews/certificate.txt) strengthen the lower-bound coefficient. Includes a one-row inequality. |
| [Cycle merging](jacobson-matthews/jm-merge.pdf) · [source](jacobson-matthews/jm-merge.tex) | Reduction to a Hamiltonian slice. See the [transition example](jacobson-matthews/README-merge.md) and [included TeX file](jacobson-matthews/split-kernel.tex). |
| [Spectral routing](jacobson-matthews/jm-routing.pdf) · [source](jacobson-matthews/jm-routing.tex) | Proposed upper bound $\exp(O(n))$ at fixed accuracy. The [routing notes](jacobson-matthews/routing-notes.md) describe the finite tests. |
| [Earlier upper bound](jacobson-matthews/jm-upper.pdf) · [source](jacobson-matthews/jm-upper.tex) | Historical argument with the weaker exponent $O(n\log^2 n)$ and a separate obstruction to path encodings. Use the routing revision for the corrected same-donor construction. |

## Magic squares and sampling work

| Draft | Scope |
|---|---|
| [Normal magic and semimagic squares](magic/magic-squares-polynomial.pdf) · [source](magic/magic-squares-polynomial.tex) | Hexagon submission 2612.02747v1. Asymptotic enumeration and exact sampling in polynomial expected time. [Audit](magic/audit.md) and [code](magic/README.md). |
| [Reordering classes and diagonal moves](magic/transformations/README.md) | Separate enumeration and component counts for orders four and five. |
| [Transformations between classes](magic/cross-class/README.md) | Sharp four-swap bound for the specified order-five moves, fixed-row enumeration through order eight and a count by digit permutations. |
| [Order-six families](magic/six/README.md) and [reduced borders](magic/six/borders.md) | Exact counts with overlap removed, 170 independently recomputed subtotals and two border algorithms through order 22. |
| [Earlier counting draft](magic/magic-squares.pdf) · [source](magic/magic-squares.tex) | Background for the [small sampler](magic/magic_sampler.py) and its original section references. |
| [Sampling exponents](exponents/square-exponents.pdf) · [source](exponents/square-exponents.tex) | Conditional expected-work bounds for the modified magic-square construction and a conversion from a computable Latin-square mixing bound to exact sampling. |

## Reproduction

Run from this directory. Use TeX Live with pdfLaTeX, Latin Modern, the AMS packages, geometry, microtype, xcolor, fancyhdr, booktabs and hyperref. The build writes to an ignored build directory and leaves the checked-in PDFs untouched.

```sh
bash build.sh
bash build.sh diagonals/partial-transversals.tex diagonals/jm-diagonal.tex
```

Run the checks with Python 3.10 or later and assertions enabled. The magic-square audit uses SymPy. The three-row checks use NumPy. The optional flux spectrum also uses SciPy. The Cameron comparison and the lag diagnostic use g++ with C++17. Some exhaustive checks take several minutes.

```sh
(cd diagonals && python3 transversal_check.py && python3 pin_check.py)
(cd rectangles && python3 check_long_cycles.py && python3 pinned_check.py && python3 cameron_check.py)
(cd jacobson-matthews && python3 check_strip.py && python3 check_pivot.py && python3 check_lift.py)
(cd jacobson-matthews && python3 check_latin_cuts.py)
(cd jacobson-matthews && export OPENBLAS_NUM_THREADS=1 && python3 check_three_rows.py && python3 check_tilt.py && python3 check_rectangle.py)
(cd jacobson-matthews && python3 check_flux.py --spectrum && python3 check_diamonds.py && python3 cube_bound.py)
(cd jacobson-matthews && python3 merge_check.py && python3 hamilton.py)
(cd jacobson-matthews && python3 channel_check.py && python3 routing_check.py && python3 transfer_check.py && python3 obstruction_check.py && python3 switch_check.py)
python3 ../../anc/magic/audit_polynomial.py
python3 ../../anc/magic/tilt_check.py
(cd magic && python3 check_magic.py)
(cd exponents && python3 check_jm.py && g++ -O3 -std=c++17 jm_probe.cpp -o jm_probe && ./jm_probe)
```

The Cameron check regenerates its CSV. Numerical eigenvalues can vary in their last digits, and seeded samples can differ across standard libraries. The code for full squares distinguishes individual signed steps, returns to proper squares and auxiliary transitions.
