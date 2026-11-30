# Certified Peter--Weyl truncation of the Wilson pressure

Follow-up to PR #5. Rather than introduce another conjectural
decay criterion, this note gives a finite-volume verification
procedure with an explicit, positive representation tail.
The executed example is an SU(2) gauge-invariant cycle, NOT a
four-dimensional box or evidence of a uniform continuum bound.

## 1. Positive finite-rank approximation of the physical transfer matrix

Use normalized Haar measure, with temporal Wilson weight
exp(b Re Tr(g)/2), b>=0. On SU(2), write n=2j for the
nonnegative integer representation label, with dimension n+1.
The central convolution C_b has eigenvalue

    c_n(b) = 2 I_(n+1)(b)/b
           = sum_{k>=0} (b/2)^(n+2k)/(k! (n+k+1)!).

At b=0 interpret the convergent power series directly.
The multiplicity on L^2(SU(2)) is (n+1)^2. This is the
standard Wilson character expansion and Schur orthogonality
(see e.g. the lattice gauge theory notes of Axel Maas,
https://static.uni-graz.at/fileadmin/_Pers%C3%B6nliche_Webseite/maas_axel/lattice2020.pdf, and the original transfer-matrix
construction by M. Luescher, Commun. Math. Phys. 54 (1977),
283-292, https://doi.org/10.1007/BF01614090).
In particular c_n>=0, c_n<=c_0 (by the character bound),
and sum_n (n+1)^2 c_n=exp(b), by evaluation at the identity.
These statements can also be obtained directly from the SU(2)
class integral and the Bessel power series.

On a finite spatial lattice with E oriented links, let C=C_b^tensor E.
Let P be the orthogonal gauge projection, and M_a multiplication
by a=exp(b_s W_s/2), where W_s is the sum of normalized
spatial plaquette traces. The physical Wilson transfer matrix,
represented on the full link Hilbert space, is

    K=M_a P C P M_a.

Here C commutes with gauge transformations and a is gauge
invariant. The null space outside the gauge-invariant sector
does not contribute to thermal traces. Overall one-step
normalization factors cancel from the pressure. The same
construction works with the additional orthogonal neutral
center projection in place of P, since all these projections
commute with C and M_a.

Let Q_J retain only representation labels n<=J on every link.
It commutes with C and the gauge/center projections. Define

    C_J=Q_J C Q_J,
    K_J=M_a P C_J P M_a.

Then K_J is positive and finite rank, and

    0 <= K_J <= K,       R_J=K-K_J >=0.

This is an operator inequality, not entrywise positivity of
the truncated kernel. It is preserved by projection and by
multiplication on both sides. No assumed spectral gap enters.

## 2. Explicit representation tail

If b_s>=0 and there are S spatial plaquettes, set
A=exp(b_s S); then ||M_a||^2<=A. For n>=0 termwise comparison
of the positive Bessel series gives

    c_(n+1)(b) <= [b/(2(n+2))] c_n(b).

Put t_n=(n+1)^2 c_n. For n>=J+1,

    t_(n+1) <= r t_n,
    r=b(J+3)/(2(J+2)^2).

The ratio bound decreases as n increases. For r<1,

    sum_{n>J} t_n <= (J+2)^2 c_(J+1)/(1-r) = u_J.

For E>=1 the full tensor product tail is bounded by a union
bound over the links,

    Tr(C-C_J) <= E exp(b(E-1)) u_J.

The trace on the physical projected subspace can only be smaller.
Cyclic trace and positivity now give

    Tr R_J <= A E exp(b(E-1)) u_J = delta_J,
    ||K|| <= A c_0(b)^E = M.

These are finite-volume upper bounds. More refined gauge-invariant
representation counting may reduce the tail substantially.

For integer T>=1, assuming b and b_s finite, telescoping the
noncommuting powers and applying the trace-norm inequality gives

    0 <= Tr K^T - Tr K_J^T <= T M^(T-1) delta_J.

For the lower inequality use eigenvalue monotonicity for positive
compact operators, not operator monotonicity of the map x^T.
For the upper inequality expand K^T-K_J^T as a sum of
K^r R_J K_J^(T-1-r) and bound the absolute trace of each term.

All coefficients and scalar exponential bounds at rational
coupling can be enclosed by rational partial sums and geometric
remainder estimates. In particular the coefficient series above
has ratio (b/2)^2/((k+1)(n+k+2)) between consecutive terms,
decreasing in k. Use the first omitted term divided by one
minus an upper bound on the subsequent ratio.

## 3. A finite-dimensional pressure certificate

Choose an orthonormal spin-network basis in the projected
cutoff space, retaining only positive convolution eigenvalues.
Let D be the diagonal matrix of their convolution eigenvalues.
Let G be the Gram matrix of M_a applied to these basis vectors:

    G_uv = integral conj(u(x)) v(x) exp(b_s W_s(x)) dx.

The nonzero eigenvalues of K_J equal those of
D^(1/2) G D^(1/2) by the standard factorization LL* and L*L,
where L=M_a restricted to the cutoff space times D^(1/2).
Equivalently the trace powers can be computed using DG,
without evaluating square roots.

Suppose a certified finite-matrix upper bound U_J on
Tr((DG)^T) and a certified positive lower bound ell_J on
the largest eigenvalue of D^(1/2) G D^(1/2) are available.
For example any nonzero trial vector v gives a lower bound

    ell_J <= v* G v / (v* D^(-1) v) <= lambda_max(K_J).

The pressure Y=log(Tr K^T/lambda_max(K)^T) then obeys

    0 <= Y <= log((U_J + T M^(T-1) delta_J)/ell_J^T)
          <= (U_J + T M^(T-1) delta_J)/ell_J^T - 1.

The last expression is directly amenable to exact rational
certification. The trial-vector search need not be certified:
only its final Rayleigh quotient needs an outward enclosure.
The Gram entries can in principle be enclosed by Taylor
expansion of the bounded spatial Wilson weight and polynomial
Haar moments; this note does not implement that general
spin-network integration algorithm. Entrywise interval arithmetic
must handle signs and cancellations on general graphs; positivity
of all Gram entries is NOT assumed in the general theorem.

For fixed E, b, b_s and T, delta_J tends to zero by the
factorial tail. Also K_J tends to K in trace norm and the
top eigenvalue converges. Thus arbitrarily accurate finite-volume
certificates are available in principle with accurate Gram
integration and trial vectors. This is not a uniform-in-E
complexity or error bound.

## 4. Executed gauge-invariant SU(2) cycle

Take a spatial cycle of L=4 links, one spatial plaquette
with holonomy around the cycle, and periodic Euclidean time.
Gauge-invariant states are class functions of that holonomy,
with orthonormal basis the characters chi_n. Each edge carries
the same representation, hence D_n=c_n(b)^L.
The spatial weight is exp(b_s Re Tr(g)/2). The SU(2)
tensor-product rule gives

    G_nm = sum_{r=|n-m|, step 2}^{n+m} (r+1) c_r(b_s).

Every entry is nonnegative for b_s>=0; consequently entrywise
rational bounds can be multiplied to enclose Tr(K_J^2)
in this particular model. For the cycle the sharper physical
tail is

    Tr R_J <= exp(b_s) c_(J+1)(b)^L /
              (1-[b/(2(J+3))]^L),

because each physical character occurs once. In the script
the trial vector is chosen by five rational, rounded power
iterations, and its generalized Rayleigh quotient is bounded
from below using the lower D and G entries. The vector is
nonnegative; this justifies the entrywise lower bound here.

At b=b_s=1, T=2 the locally executed script printed:

    J=1: Y <= 3.60348501e-05; tail trace <= 1.05065433e-05
    J=2: Y <= 8.69720904e-06; tail trace <= 2.44136879e-09
    J=3: Y <= 8.69085515e-06; tail trace <= 2.36199506e-13
    J=4: Y <= 8.69085454e-06; tail trace <= 1.11244923e-17
    exact cycle pressure and tail thresholds passed

The printed decimals are rounded for presentation; the
assertions use exact fractions and establish Y<1/28684 and
tail<1e-14 at J=4. This is a genuine compact SU(2) integral
test with gauge projection and a nontrivial spatial Wilson
weight, not a toy arbitrary transfer spectrum. It is still
a one-cycle model, not a 4D lattice, and its small pressure
does not imply anything about the four-dimensional orbit.

Run python3 research/peter_weyl_check.py.

## 5. Scaling and the next nonperturbative obligation

The full tensor bound has factors exp(b E) and exp(b_s S).
The finite-rank unprojected space has dimension
(sum_{n=0}^J (n+1)^2)^E. Both features make the naive method
unsuitable for the intended dyadic four-dimensional sequence.
Gauge projection and physical normalization are essential,
but their mere presence does not prove sufficient savings.
One cannot take a fixed cutoff J along b->infinity and simply
discard the positive remainder. Nor may a finite collection of
certified boxes be extrapolated into a uniform pressure bound.

The concrete next algorithmic problem is a certified spin-network
Gram and tail contraction on the smallest genuinely three-dimensional
spatial box, followed by a multiscale bound on the NORMALIZED
tail and low-rank trace contribution. A sufficient uniform
bound on the displayed pressure ratio along the tuned trajectory
would establish the pressure input; no such uniform bound is
derived here. A nontrivial continuum limit satisfying the required
axioms is independently unresolved.

Reference for character expansion: Axel Maas, lattice gauge theory
lecture notes,
https://static.uni-graz.at/fileadmin/_Pers%C3%B6nliche_Webseite/maas_axel/lattice2020.pdf.
No claim of literature priority, independent review, or Lean
verification is made. The original theorem status is unchanged.
