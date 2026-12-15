# Sampling magic, semimagic and orthogonal Latin squares

* [Normal magic squares and semimagic squares](research/2026-12/normal-magic-squares/README.md) presents proposed sharp asymptotic counts and an exact sampler with polynomial expected running time. The December draft includes a proof audit and reproducible checks. Independent review is pending.
* [Magic-square sampling](magic_square_sampling_lab/magic_square_sampling_research.pdf) gives a trade-rigidity lower bound for an explicit prime-order family. The laboratory includes the manuscript source, small-board enumeration, move generators and proof checks.
* [Enlarged semimagic chain](semimagic_enlarged_chain_certificates/README.md) gives an order-four connectivity and congestion certificate. Its scope is the specified finite state space.
* [Latin-square enumeration](latin_square_enumeration/README.txt) contains independent small-order enumeration and permanent calculations.
* [Euler-pair research draft](euler-pairs/research-draft.md) gives an exact subexponential expected-work sampler for labelled, ordered orthogonal pairs. Polynomial expected time remains open in the draft. Its four embedded computational appendices are also provided as executable Python files.

Run the finite checks from their respective directories with `python3 semimagic4_verify_congestion.py`, `python3 verify_small_cases.py`, or `python3 small_forward_audit.py`. The Euler draft specifies which perfect-matching and Bernoulli-factory primitives are mathematical inputs.

[October 2026 research sources and verification code](research/2026-10/README.md).
