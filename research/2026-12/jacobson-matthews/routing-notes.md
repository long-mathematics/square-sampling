# Spectral control of alternating circuits and a mixing bound for Latin squares

Research draft of 15 December 2026. Independent mathematical review is still needed. The full signed-walk bound is exponential in the order. Polynomial mixing is obtained for the auxiliary uniform dense split walk in Section 10.

Build the standalone article with two runs of pdflatex on jm-routing.tex. For example, use a TeX Live installation with lmodern and microtype.

Run these programs in this directory with standard Python 3.10 or later, assertions enabled. Corresponding text files are captured outputs. No package installation is needed.

- python3 channel_check.py builds the signed graph through order four by cube moves and verifies the same-donor case of Appendix A. It checks reachability using only the two specified rows.
- python3 routing_check.py checks pairing probabilities, endpoint recovery from the traversed subset, the two exceptional pair bound, and rounding on two source representatives and all targets at order four. It imports transfer_check.py. It also verifies small instances of the block identities. This can take a few minutes.
- python3 transfer_check.py tests the two-palette transfer, including the intermediate defect, proper observations and changed matching count. All sources on all regular boards and all targets for a fixed initial palette are tested through order four. Larger sizes use deterministic pseudorandom samples through order twenty.
- python3 obstruction_check.py checks small instances of the two-sheet construction and the one-edge color counts used in Section 9. For degree ten it computes the twisted count from the crossing-color formula. For smaller degrees it also counts directly.

These tests do not certify the analytic bounds, asymptotic congestion estimates, or the unrestricted rapid-mixing conjecture.
