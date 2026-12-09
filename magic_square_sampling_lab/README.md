# Magic-square sampling: bounded-trade obstruction

The earlier all-order distance-four connectivity target is refuted. There are isolated normal order-seven squares. More generally, the explicit affine square of prime order p has no nontrivial row-and-column-sum-preserving trade within k transpositions whenever p > 4**k. Every such trade must therefore have distance at least ceil(log_4 p). The analytic proof is independent of enumeration.

An independently verified complete local-template list and exact Smith calculations sharpen the distance-four statement: the affine family is isolated at every prime order p >= 7. Two independent full order-seven enumerators and disjoint closed symmetry/complement orbits are included.

This disproves the fixed-radius local-chain route, not polynomial-time uniform sampling itself. The code's local kernels retain uniform stationary distribution but are reducible and must not be presented as general uniform samplers. The revised note retains the valid earlier finite-order experiments, conditional exactification calculation, and unconditional restricted two-row completion algorithm.

Contents:
- research/: revised PDF and complete editable LaTeX manuscript.
- magic_lab/: analytic proof sources, independent exhaustive checkers and certificates, Smith audit, all earlier source/data, and reproduction instructions.
- MANIFEST.json: SHA-256 hashes and byte lengths of every included source/data/report file.

Start with research/magic_square_sampling_research.pdf and magic_lab/README.md. C++17 is sufficient. The Smith audit requires SymPy; spectral_experiment.py requires NumPy and SciPy; other Python scripts use the standard library. Compiled executables and temporary renderings are excluded.
