# Enlarged chains for normal semimagic squares

Research working package, 19 November 2026.

## Scope

This package defines an exact polynomial-cost Markov transition at every
nonempty order n >= 3, proves its symmetry reduction, and gives an independently
verified connectivity and canonical-path congestion certificate at order four.
It does NOT prove connectivity or polynomial mixing at arbitrary order.

The normal state space consists of permutations of 1,...,n^2 in an n by n
array whose rows and columns all sum to s = n(n^2+1)/2. Diagonals are unrestricted.
Arrays are labeled: different row or column orders are different states.

The general transition simulator is included, but a user-specified finite run
is not asserted to be a uniform sample. Its individual conditional updates are
exact when supplied with ideal uniform bounded-integer draws. A seeded PRNG is
provided for reproducibility, not as an additional probabilistic theorem.

## 1. The explicit enlarged kernel

Let H_r be the following heat bath. Choose three rows uniformly; freeze the
other rows and the three-element label set in each column. Uniformly resample
the assignments of those labels to the selected rows, subject to their row sums.
Let H_c be its transpose.

Let H_b choose three rows and three columns uniformly and resample the nine
entries of the resulting subrectangle, preserving the nine-label multiset
and its three partial row sums and three partial column sums.

Set

    K = (H_r + H_c)/4 + H_b/2.

After K, apply independent uniform permutations of all rows and all columns.
Write R for this averaging kernel and P = KR for the full transition.

### Exact polynomial implementation

For H_r, process the n columns. Each column has six possible assignments.
An integer dynamic program tracks the partial sums of the first two selected
rows. The third row total is forced because the selected entries sum to 3s.
The number of sum states per layer is at most (s+1)^2. Thus the direct algorithm
uses O(n s^2) = O(n^7) arithmetic additions. Counts are at most 6^n, hence have
O(n) bits, giving O(n^8) bit complexity with ordinary integer addition.
Weighted backtracking using the integer completion counts samples the entire
conditional fiber uniformly. The column heat bath is identical after transpose.

For H_b, assign the upper-left 2 by 2 entries from the nine labels. There are
at most 9*8*7*6 = 3024 choices. Force the other five entries using the partial
row and column sums, and retain exactly those assignments with the original
nine-label multiset. This enumerates the fiber without duplicates; choosing
uniformly from it implements the exact heat bath.

The row/column averaging R costs O(n^2) elementary operations.

## 2. An all-order symmetry and spectral theorem

The row/column permutation group acts freely on normal squares. Indeed, if a
positional permutation fixes the array, uniqueness of every label forces it
to fix every cell. Every orbit therefore has size g = (n!)^2.

For a fixed selected block, a conditional heat bath is an orthogonal
projection in L^2 of the uniform distribution. K is an average of these
projections, so K is self-adjoint and positive semidefinite. R is the
orthogonal projection onto functions invariant under row/column permutations.
Uniform choice of blocks makes K equivariant under that group, hence KR = RK.

Consequently P = KR is reversible and positive semidefinite. On the invariant
subspace P acts as the quotient chain Q; on its orthogonal complement P is zero.
Thus the nonzero spectrum of P is exactly the spectrum of Q. In particular,
when the quotient is connected, its spectral gap is also the full-chain gap.
There is no separate within-orbit mixing problem.

The quotient has an exact combinatorial description. Let B_n be the unordered
partitions of the labels into n blocks of size n and sum s. Form H_n by joining
P and Q when every block of P meets every block of Q in one label. An ordered
edge (P,Q) specifies one row/column orbit. Thus

    |S_n| = 2 (n!)^2 |E(H_n)|.

A k-row strip heat bath changes P, leaves Q fixed, and keeps at least n-k
blocks of P unchanged. A subrectangle heat bath can change both partitions.

## 3. The verified order-four certificate

There are 392 balanced partitions, 477 undirected edges in H_4, and 954
ordered-edge quotient states. This accounts for all 549504 labeled normal
semimagic squares, since each orbit has size 576.

For the specified kernel K, the exact rational quotient matrix has:

* 27670 undirected nonself edges;
* diameter 5;
* all row sums exactly one;
* exact detailed balance with the uniform distribution.

For each source, breadth-first search visits neighbors in increasing state
index. Its tree path to each target is the canonical path. All 954*953 =
909162 ordered source-target pairs are included.

For a directed edge (u,v), let L(u,v) be the sum of the FULL canonical-path
lengths over all ordered pairs whose path uses that directed edge. The
stationary capacity is Q(u,v)/954. Therefore the canonical-path congestion is

    rho = max_(u,v) L(u,v)/(954 Q(u,v))
        = 576224/159.

The Poincare bound gives

    gap(P_4) = gap(Q_4) >= 159/576224.

The maximizing directed edge is (205,229), with Q(205,229)=1/704 and integer
length-weighted load 4911.

The generator computes path loads by BFS subtree aggregation. An independent
standard-library-only verifier instead walks every source-target path
explicitly. It reproduces EVERY directed load and the exact congestion. The
checksums and rational capacities are saved with the certificate.

Other verification identities:

    sum of path lengths         = 2494586
    sum of squared path lengths = 7500518
    sum of directed edge loads  = 7500518.

An optional numerical eigensolve gave a gap near 0.01709557114. That number is
not used anywhere in the rigorous certificate.

### Why rectangles are needed

The three-row/three-column strip chain alone has quotient components

    946, 2, 2, 2, 2.

The small components arise from a K_(2,2) configuration in H_4. Two partition
vertices have degree two; their two common neighbors each have another
neighbor toward the main component. The required new partitions share no
block with the relevant old ones. A three-row update must preserve one row
block, so it cannot cross those edges.

The following upper-left 3 by 3 replacement is one explicit bridge:

    9  4 10 11       9  2 12 11
   12 14  2  6  ->   4 14 10  6
    5 13 15  1      13 15  5  1
    8  3  7 16       8  3  7 16.

All row/column sums remain 34. Bridges for all four exceptional components
are recorded in semimagic_3x3_bridge_certificates.json.

The tested 2 by 2, 2 by 3, and 2 by 4 subrectangles, linear cyclic shears, and
independent cyclic row/column shifts did not connect the exceptional union
to the main component. Those are finite order-four statements.

At order three H_b resamples the whole square, so the mixture has gap at least
1/2 directly. No enumeration is needed for that lower bound.

## 4. The affine obstruction is escaped at polynomial rate

For prime p >= 5, use

    A[i,j] = p*((i+2j) mod p) + ((i+3j) mod p) + 1.

Two-row columnwise heat baths only swap whole rows: swapping entries in a
column subset J changes a row sum modulo p by (r-s)|J|. Similarly, two-column
heat baths only swap whole columns. Their component is exactly the row/column
orbit of size (p!)^2.

For the three selected rows 0,1,2, put

    f(x,y) = x + x^-1 + y + y^-1 + x/y + y/x
    a_m    = constant term of f^m.

The exact strip-fiber count is

    F_p = 6 + 36 a_(p-4) + 12 a_(p-3) + a_(p-2).

Here is the counting mechanism. The four exceptional columns are
-1/2,-1,-1/3,-2/3 modulo p. Elsewhere the three entries are an arithmetic
progression with difference p+1. For any resulting row, write K for the sum
of assigned old-row indices and H,L for the high/low digit wrap counts.
Balance requires (p+1)K = p^2 H + p L. Since H,L are between 0 and 2,
this forces K=pt and H=L=t for t in {0,1,2}. The three t-values are either a
permutation of (0,1,2), producing the six whole-row permutations, or (1,1,1).
In the latter case each pair of high- or low-wrap exceptional columns
contributes the centered polynomial 6+f, while each ordinary column contributes
f. This proves the formula.

Only six fiber states stay in the old row/column orbit. With p-3=2t,
a_(2t) >= 6^t by retracing an arbitrary t-step walk, so F_p >= 78 and an exact
update of that triple escapes with probability at least 12/13.

For P, row updates occur with probability 1/4. At every point of the affine
orbit, one row triple corresponds to the original 0,1,2. Therefore

    P(A, outside its affine row/column orbit)
        >= 3 / (13 binom(p,3)).

The expected exit time is at most (13/3) binom(p,3). This is also a polynomial
lower bound on the conductance of this PARTICULAR cut. It is not a global
conductance bound.

## 5. A second route: unit row and column defects

For a permutation array A, define row and column defects as their sums minus s.
Let U_n consist of arrays for which EACH defect vector is either zero or
e_i-e_j for distinct i,j. The entries remain exactly 1,...,n^2.

A bounded-degree candidate chain:

1. Hold with probability 1/2.
2. Otherwise choose v uniformly in 1,...,n^2-1.
3. Swap the positions of labels v and v+1.
4. Accept if the result belongs to U_n; otherwise hold.

Every allowed directed transition has probability 1/[2(n^2-1)]. The proposal
is an involution, so the chain is reversible for uniform U_n. Membership and
updates are polynomial, and any such swap from a proper square belongs to U_n.

Full enumeration at n=3 gives:

    |U_3| = 1728, |S_3| = 72, |U_3|/|S_3| = 24.

The adjacent-value graph has 3168 undirected edges and is connected. These are
finite facts. All-order connectivity, near/exact counts, and mixing are open
within this investigation.

The broader space allowing arbitrary defect sizes in at most two rows and
two columns has 32544 states at n=3, with proper-state ratio 1/452, and is
connected under arbitrary transpositions. The unit restriction is therefore
a substantially smaller finite enlargement.

### Explicit affine escape in exactly p unit-defect steps

For every prime p >= 5, the affine square in Section 4 has an explicit
p-step adjacent-value path in U_p to a square outside its row/column orbit.
This is an all-prime theorem, not an extrapolation of the finite experiment.

Write p=2m+1 and set

    r_0=0, r_(2t-1)=2t, r_(2t)=-2t  (1 <= t <= m),

with residues interpreted modulo p. This is a permutation of the rows.
The p values R_c = r_c+3c miss at least one residue a. To prove this, note

    sum r_c^2 = sum c^2 = 0,
    sum r_c*c = -m(m+1) = 1/4,
    sum (r_c+3c)^2 = 3/2 != 0  (mod p).

If R_c ran through every residue its squared sum would be zero. Choose a
missing a and put beta=p-1-a.

At start cell (r_c+beta,c), the low digit is not p-1. Its label v_c and
the consecutive label v_c+1 therefore occupy

    (r_c+beta,c) and (r_c+beta-2,c+1).

Swap these pairs in the order c=0,...,p-1. All pairs are disjoint: a start
could equal an end only if r_(c+1)=r_c-2, which never occurs for the displayed
zigzag row order (including the cyclic wrap).

After the first k swaps, the column defect is e_0-e_k. The row starts form
one interval in the row cycle with step two, so their contributions telescope
to one +1 and one -1 as well. For 0<k<p the two endpoints are distinct. At
k=p both defect vectors vanish.

The endpoint differs in exactly two cells of every row and every column,
hence in 2p cells and by p disjoint transpositions. It is outside the old
row/column orbit. Indeed, every row and column retains an unchanged cell;
if a row/column positional permutation took the old array to this endpoint,
uniqueness of the unchanged labels would force every row and column fixed.

The standalone construction and verifier are affine_unit_worm.py and
affine_unit_worm_validation.json. The verifier checks every prefix.

The same proof works for every order n>=5 with gcd(n,6)=1; no primality
argument remains after checking that 2,3,4,6 are invertible. The replay suite
includes the composite orders 25 and 35 as well as the listed prime cases.

There is also an all-affine prime-order corollary. For

    A[i,j] = p*[a*i+b*j]_p + [c*i+d*j]_p + 1,

assume a,b,c,d and Delta=a*d-b*c are nonzero modulo p. Relabel
i=b*r/(2*Delta), j=a*s/Delta. The high form becomes q(r+2s), where
q=a*b/(2*Delta), and the low form becomes u*r+v*s, where
u=b*c/(2*Delta), v=a*d/Delta, and v-2u=1. Thus the step (-2,+1) still preserves
the high digit and increments the low digit by one. For the same zigzag,

    sum_s (u*r_s+v*s)^2 = u*v/2 != 0  (mod p).

Choose a missing low residue alpha and translate rows by
beta=(p-1-alpha)/u. All swaps then avoid carries, and the preceding proof
applies. Nonzero coefficients and determinant characterize the normal
semimagic squares of this two-linear-digit form. Affine constant terms can
be removed by a row/column translation. This corollary is algebraic; the
included implementation specializes to the slope-2, slope-3 family.

This does not prove polynomial expected escape under the local random walk:
following one prescribed p-step path may have exponentially small probability.
It establishes the required geometric escape for this family and supplies
a concrete route for a future fractional-flow construction.

### A sufficient combinatorial theorem, not yet proved

The following would complete this alternative route. Suppose:

(i) U_n has a directed repair forest, rooted at the proper squares. Its depth
    is at most H, and each root has at most B states in its repair fiber.
(ii) For every ordered pair of proper squares there is a path in U_n of
     length at most L. Each directed edge belongs to at most C*|S_n| such
     proper-pair paths.

If H,B,L,C are explicit polynomials, then:

* |U_n| <= B |S_n|, so uniform U_n has proper mass at least 1/B.
* U_n is connected.
* The lazy adjacent-value chain has

    gap >= 1 / [2(n^2-1)(2H+L)(2B+B^2 C)].

Proof: route arbitrary u,v through their forest roots, using the root-pair
path between them. Path length is at most 2H+L. For a fixed directed edge,
the two forest legs contribute at most 2B |U_n| endpoint pairs. Each
proper-pair path lifts to at most B^2 enlarged endpoint pairs, giving at most
B^2 C |S_n| <= B^2 C |U_n| more. Dividing the length-weighted load by the
uniform-chain edge capacity proves the displayed congestion bound.

An explicit polynomial gap permits approximately uniform sampling in
polynomial time. For this bounded-degree rational chain, the existing rare
residual-correction construction can convert it to expected-polynomial exact
sampling, after which rejection outside S_n has expected cost at most B.
The missing work is the forest and proper-pair path encoding; the finite
experiment does not prove either.

## 6. What a congestion proof for the proper-state chain must retain

For the quotient chain Q with m states, fractional paths must satisfy

    rho = max_(u,v) [
        sum_(x,y) sum_(gamma contains (u,v))
          f_xy(gamma) |gamma|
        ] / [m Q(u,v)].

Here f_xy is a probability distribution on x-to-y paths. Proving
rho <= n^C for an absolute constant C would give gap(P) >= n^-C.
Since log m <= log((n^2)!) = O(n^2 log n), that yields polynomial mixing.

The strip fibers can have exponentially many outcomes even though their
counts and uniform samples are computable in polynomial time. A congestion
argument must keep their actual probabilities. Bounding only the number of
paths through an unweighted edge can lose a factor as large as 6^n.

A fixed-distance repair neighborhood is also insufficient at all orders.
If its ambient moves have transposition distance at most a and every state
is within distance r of some proper square, a repair map turns a connecting
path into proper moves of distance at most 2r+a. The previously proved affine
isolation theorem excludes this when p > 4^(2r+a). Few defective lines,
however, do not imply a fixed repair distance.

## 7. Reproduction

Python 3.10 or later is sufficient for the exact Python checks; the core
verification uses only the standard library.

From this directory:

    python semimagic4_verify_congestion.py

To regenerate the entire rational quotient matrix and certificate:

    python semimagic4_kernel_certificate.py

The latter script optionally computes a numerical eigenvalue if NumPy and
SciPy are installed. They are not required for the exact certificate.

The general transition simulator and its validation report are
semimagic_enlarged_sampler.py and semimagic_enlarged_sampler_validation.json.
Use its --help output for the input-square format and run options.

The two defect-space enumerators are standalone C++17 programs:

    g++ -O2 -std=c++17 semimagic_defect3.cpp -o defect3
    ./defect3
    g++ -O2 -std=c++17 semimagic_unit_defect3.cpp -o unit_defect3
    ./unit_defect3

The JSON outputs in this package record the completed runs. They are exact
finite enumerations, not extrapolated performance claims.

## 8. Relevant primary references and their limits

* Morris and Sinclair, Random Walks on Truncated Cubes and Sampling 0-1
  Knapsack Solutions, SIAM J. Comput. 34 (2004), 195-226.
  https://people.eecs.berkeley.edu/~sinclair/knapsack.pdf
  Balanced random orderings and fractional flow are useful ideas. Their
  multiple-constraint theorem has dimension-dependent exponents, so it does
  not automatically handle the growing number of semimagic constraints.
* Erdos, Greenhill, Mezei, Miklos, Soltesz, Soukup, The Mixing Time of Switch
  Markov Chains: A Unified Approach, Eur. J. Combin. 99 (2022).
  https://arxiv.org/pdf/1903.06600
  P-stability is a useful analogy for the missing near/exact count comparison;
  their graph-specific switching theorem is not a semimagic theorem.
* Collevecchio, Garoni, Hyndman, Tokarev, The Worm Process for the Ising Model
  Is Rapidly Mixing, J. Stat. Phys. 164 (2016).
  https://arxiv.org/pdf/1509.03201
  This provides the model of an enlarged-state flow plus a near/exact ratio,
  with parity and correlation inputs that are not yet available here.
* Goebel, Liu, Manurangsi, Pappik, Perfect Sampling from Rapidly Mixing Markov
  Chains, arXiv:2410.00882v2 (2024).
  https://arxiv.org/html/2410.00882v2
  Approximate-to-perfect conversion also needs a sufficiently efficient
  exponential oracle for the finite output law. It supplies no missing
  connectivity or mixing bound. Our finite rational chains admit exhaustive
  law computation; a general polynomial gap is still the outstanding input.

All original proofs, finite computations, and explicit limitations used in
this package are stated above. No all-order uniform sampler is claimed.
