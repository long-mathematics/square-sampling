LATIN SQUARE ENUMERATION: EXACT ARRAY MEANS AND A REFINED HEURISTIC
================================================================

Status
------
The regular-array counts, sums of complement permanents, mean permanents,
and products in this archive are exact integers or exact rational numbers.
The displayed normalizations use 65-digit Decimal arithmetic.

The asymptotic conclusions below remain conditional on the stated analytic
and distributional estimates. This archive does not prove an asymptotic
formula for Latin squares or a polynomial-time uniform sampler.

Definitions
-----------
R(n,d): labeled n by n binary matrices with every row and column sum d.
N(n,d): cardinality of R(n,d).
m(n,d): mean permanent of a uniformly chosen member of R(n,d).
M(n): product of m(n,d) for d=1,...,n.
L(n): number of labeled Latin squares of order n.
X(n): (n!)^(2n) n^(-n^2) (2*pi*n/e)^(n/2) / n.
c_star: exp(11/12)/sqrt(2*pi) = 0.99773071219755983845...

Files
-----
regular_array_means.cpp: standalone C++17 histogram dynamic program.
regular_array_counts.tsv: exact counts for n=1,...,15, d=0,...,floor(n/2).
analyze_regular_arrays.py: Python 3.11+ reconstruction and normalization.
verify_small_cases.py: independent vector-capacity / matching-bitmask DP.
exact_mean_permanents.tsv: every m(n,d), as numerator and denominator.
exact_products.tsv: every M(n), as numerator and denominator.
comparison.tsv: normalized numerical comparisons.
verification.txt: output of the independent small-case checks.

Reproduce
---------
g++ -std=c++17 -O3 regular_array_means.cpp -o regular_array_means
./regular_array_means 15 > regular_array_counts.tsv
python3 verify_small_cases.py
python3 analyze_regular_arrays.py

The largest exact enumeration takes several minutes on the machine used
here. Set the first command's run argument to 10 or 11 for a quick run.
The verifier intentionally stops at n=6; it uses a different representation
from the compressed C++ recurrence and counts contained matchings directly.
The C++ program is limited to n<=15 by its packed histogram representation.

Exact counting method
---------------------
The plain DP records how many columns have each remaining capacity. Choosing
t_j columns in capacity class j contributes binomial(h_j,t_j); every row
uses exactly d columns. This is exact aggregation of labeled matrices.

The marked DP also chooses a perfect matching in the complement. Columns
are divided into those already used by the matching and those still to be
used. In each row it chooses an unused matching column, forces that entry
to be zero, and chooses d other columns for ones. Its total is

 Q(n,d) = sum_{A in R(n,d)} per(complement(A))
        = N(n,d) m(n,n-d).

Equivalently Q(n,d)=n! D(n,d), where D(n,d) counts matrices in R(n,d)
whose fixed main diagonal is zero.

Complement symmetry and matching incidence give the exact identities

 N(n,d)=N(n,n-d),
 N(n,d) m(n,d)=N(n,d-1) m(n,n-d+1).

The second identity counts a d-regular array together with a contained
perfect matching, then removes that matching. It reconstructs all means
from the computed upper-half means.

For t=floor(n/2), k=n-t, these identities also give

 M(n) = [product_{d=t+1}^n m(n,d)]
        [product_{d=k+1}^n m(n,d)] / N(n,t).

Refined dense calculation (conditional)
---------------------------------------
Put U=n/d-1. The proposed uniform expansion on n/2<=d<=n is

 log m(n,d) = log[n! (d/n)^n] + U/2 + (U^2-U)/(6n) + epsilon(n,d),

with sum_{d>=n/2}|epsilon(n,d)|=o(1). A sufficient error bound is
O(log(n)^C/n^2) for a fixed C, uniformly in d.

The low-order coefficients can be checked exactly. Put J_ij=1/n,
B=A/d-J, and tau4=tr((B^T B)^2). For the rook polynomial R_B(z),

 [z^2] log R_B = U/2,
 [z^3] log R_B = (2/3)(U^2-U)/n,
 [z^4] log R_B = -3U^2/(2n) + tau4/4 + O(n^-2).

The exact fourth coefficient also contains (3/2)sum B_ij^4, which is
O(n^-2) in this density range. The expected trace has leading term
E tau4 = 2U^2/n. The central Gamma saddle contributes (U+U^2)/(2n),
leaving the displayed (U^2-U)/(6n) after combining terms.

CAUTION: if T~Gamma(n+1,rate=1), the exact identity is
per(A)/[n!(d/n)^n] = E R_B(n/T). Replace the rook polynomial by its
exponential expansion ONLY on a central window. The untruncated
expectation E exp(U*n^2/(2*T^2)) diverges when U>0. A rigorous proof
must control the tails with the original polynomial or another valid bound.
It must also justify a summable uniform remainder and exceptional arrays.
These analytic issues have not been independently completed in this archive.

Canfield--McKay's midpoint array enumeration is

 N(n,n/2) ~ exp(-1/2) binom(n,n/2)^(2n)/binom(n^2,n^2/2)

for even n. Inserting the refined means into the exact midpoint identity
and using Stirling gives

 log(M(n)/X(n)) -> 11/12 - log(2*pi)/2.

The integral contributed by the order-1/n correction is
(1/3)integral_{1/2}^1 (p^-2 - 3p^-1 + 2) dp = 2/3 - log 2.
The odd-order midpoint identity gives the same constant.

Thus the conditional product asymptotic is M(n)~c_star X(n).

The remaining Latin-square comparison
-------------------------------------
Let F_d(A) count ordered decompositions of a d-regular array A into d
perfect matchings, and put f_d(A)=F_d(A)/product_{j=1}^d m(n,j).
For every d the exact identity is

 L(n)/M(n) = E_{A uniform in R(n,d)}[f_d(A) f_{n-d}(complement(A))].

In particular n=2r gives, with a=E f_r and v=Var(f_r)/a^2,

 a^2(1-v) <= L(n)/M(n) <= a^2(1+v).

Hence a->1 and v->0 are sufficient (not necessary) for L(n)/M(n)->1.
Those growing-degree moment estimates have not been proved here. Directly
controlling the complementary covariance may require less than bounding
the full variance. Good concentration of a single permanent alone does
not establish either statement for the full factorization weight.

Combining the two conditional statements predicts

 L(n) ~ c_star X(n)
      ~ (n!)^(3n)/(n^2)! * exp(-n/2+5/6).

The last expression agrees with the displayed Eberhard--Manners--Mrazovic
conjecture reported by Alimohammadi--Diaconis--Roghani--Saberi. That paper
attributes the conjecture to a personal communication in April 2021.
No novelty claim is made for this conjectural constant.

Numerical scope
---------------
M(n) is calculated exactly through n=15. L(n) is taken only from published
exact reduced Latin-square counts through n=11, multiplying by n!(n-1)!.
Blank L columns for n>=12 mean no exact Latin count is used in this archive.
The comparison is evidence at finite n, not an asymptotic error bound.

Selected references
-------------------
McKay and Wanless, On the Number of Latin Squares, Table 1:
https://users.monash.edu.au/~iwanless/papers/LS11AC.pdf

Canfield and McKay, Asymptotic Enumeration of Dense 0-1 Matrices with
Equal Row Sums and Equal Column Sums, Electronic Journal of Combinatorics
12 (2005), R29:
https://emis.de/ft/7048

Bollobas and McKay, The Number of Matchings in Random Regular Graphs
and Bipartite Graphs, Journal of Combinatorial Theory B 41 (1986), 80-91:
https://users.cecs.anu.edu.au/~bdm/papers/BollobasMcKayMatchings.pdf

Alimohammadi, Diaconis, Roghani and Saberi, Sequential Importance Sampling
for Estimating Expectations over the Space of Perfect Matchings,
Annals of Applied Probability 33 (2023), 999-1033; displayed EMM conjecture
on printed page 21 of the arXiv PDF, bibliography entry 24:
https://arxiv.org/pdf/2107.00850

Greenhill, Hasheminezhad, Iliffe and McKay, Asymptotic enumeration of
constrained bipartite, directed and oriented graphs by degree sequence,
arXiv:2601.04822v1, Theorem 4.5 in HTML:
https://arxiv.org/html/2601.04822v1

The user-linked manuscript and commit:
https://github.com/Mira-Cult/math/tree/30ddaaad27b48df2002225c3e3f40cffd02c5253/notes/combinatorics/exact-latin-square-sampling
