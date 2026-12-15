# Localized, volume-normalized Peter--Weyl remainder

This note strengthens the positive-tail method in the merged
[peter_weyl_pressure.md](peter_weyl_pressure.md) (PR #6).
It removes the extensive spatial multiplier from the normalized
representation-truncation error, not from the interacting low-spin
spectrum itself. No continuum pressure or existence theorem is claimed.

## 1. Setup

Let the finite spatial graph have E links and ordinary spatial Wilson
plaquettes, with at most s plaquettes incident to any link (s=4 on the
usual three-dimensional periodic cubic lattice with sides >=3).
Use normalized Haar measure and normalized fundamental trace w in [-1,1].
Temporal coupling b>0 and spatial coupling b_s>=0 may differ.
Write C for the tensor product of single-link central convolutions
C_b, P for gauge averaging, and a=exp(b_s W_s/2) for the spatial
half-weight. On the full link Hilbert space

    K = M_a P C P M_a.

Its nonzero spectrum is physical. P commutes with C and M_a.
The standard Wilson transfer matrix construction is the one used
in PR #6; see M. Luescher, Commun. Math. Phys. 54 (1977), 283--292,
https://doi.org/10.1007/BF01614090.

The single-link eigenvalues c_n(b)>0 have multiplicity (n+1)^2,
where n=2j. Write r_n=c_n/c_0. Recall the termwise Bessel-series
bound r_(n+1)<=b r_n/[2(n+2)] and r_0=1.
For cutoff J>=0, Q_J is the tensor product of linkwise projections
onto n<=J, and K_J=M_a P Q_J C Q_J P M_a.
Thus 0<=K_J<=K. All these operators are trace class at finite
volume (the single-link trace is exp(b)); the spatial multipliers
are bounded.

For an integer p>=2 let ||A||_p=(Tr |A|^p)^(1/p).
The purpose of the new argument is to control the normalized
Schatten remainder rather than its absolute trace.

## 2. Remove only the plaquettes incident to one link

For a specified link e, define R_e by replacing its temporal
convolution C_b by the positive high-spin part C_b,>J, leaving
the other links untruncated. Keep the gauge projection and spatial
weight unchanged. Let K' and R'_e be the full and one-link-tail
operators obtained after deleting only spatial plaquettes
incident to e. If their number is s_e<=s, the old and new
spatial half-weights satisfy a=a' d with

    exp(-b_s s_e/2) <= d <= exp(b_s s_e/2).

For any positive compact A and positive bounded invertible
multiplication M_d, the nonzero eigenvalues of M_d A M_d
equal those of A^(1/2) M_d^2 A^(1/2). Min-max therefore
sandwiches them between exp(-b_s s_e) lambda_j(A) and
exp(b_s s_e) lambda_j(A). This yields

    ||R_e||_p <= exp(b_s s_e) ||R'_e||_p,
    ||K||_p >= exp(-b_s s_e) ||K'||_p.                 (1)

Crucially, the exponent counts only the deleted plaquettes,
not the spatial volume.

## 3. Gauge-projected one-link trace ratio

Because the deleted spatial half-weight is independent of the link
variable U_e, the unprojected transfer matrix factorizes as
C_b tensor B, where B is the interacting unprojected transfer
operator on the remaining links. In the high-spin case replace
C_b by C_b,>J. Both factors commute with the respective endpoint
gauge actions. Denote the unitary gauge action on the two tensor
factors by U_e(g), U_rest(g), with g in the product gauge group.
For integer p>=2, P is Haar averaging of these simultaneous
unitaries; it is an orthogonal projection, and commutation gives

    Tr (R'_e)^p
      = integral Tr(C_b,>J^p U_e(g))
                 Tr(B^p U_rest(g)) dg.

The second factor f(g)=Tr(B^p U_rest(g)) is nonnegative.
Indeed B has a real strictly positive continuous kernel:
it is the product temporal Wilson convolution sandwiched by
positive spatial weights on the remaining links. For p>=2,
the trace with gauge insertion is the integral of the positive
iterated kernel between configurations identified by that gauge
transformation. This formula follows by factoring the trace as
a product of Hilbert-Schmidt kernels and integrating the two
variables, using Haar invariance. It does not require positivity
of the character-truncated kernel.

On the first factor use the absolute unitary trace bound

    |Tr(C_b,>J^p U_e(g))| <= sum_{n>J} (n+1)^2 c_n^p.

The trivial representation, on the other hand, contributes
exactly c_0^p, independent of g. Its projected trace with the
same B is c_0^p integral f(g) dg, a positive contribution
to Tr (K')^p by orthogonal invariant decomposition in the
link's representation label. Hence

    Tr (R'_e)^p <= tau_p(J) Tr (K')^p,
    tau_p(J) = sum_{n>J} (n+1)^2 r_n^p.                (2)

All sums and trace integrals converge absolutely by trace
class and compactness. Equations (1)--(2) prove

    ||R_e||_p / ||K||_p <= exp(2 b_s s_e) tau_p(J)^(1/p).

In particular, there is no use of an unprojected denominator
in place of the physical denominator. The comparison uses
the trivial representation in the same deleted, projected
model. It also does not require positivity for any other
truncated link, since the other links in R_e remain full.

## 4. Union bound for simultaneous truncation

In the common Peter--Weyl diagonal basis of C, the complement
of the all-links cutoff is bounded by the sum of single-link
high-spin projections. Congruence by M_a P gives the positive
operator inequality

    0 <= K-K_J <= sum_e R_e.

Min-max monotonicity of Schatten norms on positive operators
and the triangle inequality yield

    ||K-K_J||_p / ||K||_p
         <= sum_e exp(2 b_s s_e) tau_p(J)^(1/p)
         <= E exp(2 b_s s) tau_p(J)^(1/p).             (3)

This argument never compares two different truncated Gibbs
measures. In particular it avoids a positivity problem which
would arise if the other links had already been truncated
before the gauge-inserted trace calculation.

There is a simple bound valid for every integer p>=2, since
the l^p norm is bounded by the l^1 norm and 2/p<=1:

    tau_p(J)^(1/p) <= sum_{n>J} (n+1) r_n.

Writing N=J+1, the ratio of successive terms in this sum is
at most b/[2(n+1)] for n>=N. Iterating the Bessel coefficient
bound from r_0=1 gives r_N<= (b/2)^N/(N+1)!.
If b/[2(N+1)]<1, it follows that the single uniform remainder
parameter

    alpha = E exp(2 b_s s) (b/2)^N /
                  [N! (1-b/[2(N+1)])]                (4)

bounds the left side of (3) for every p>=2.
It also bounds the operator-norm ratio by taking the integer
p->infinity limit at a fixed finite lattice; the convergence
of Schatten norms to operator norm follows from trace class.
No lattice-spacing limit is exchanged with this limit.

## 5. Pressure error rather than absolute trace error

Assume alpha<1. Let Z=Tr K^T, Z_J=Tr K_J^T, for integer
T>=2, and lambda,lambda_J be the largest eigenvalues.
The triangle inequality for the Schatten T-norm and
min-max monotonicity give

    1 <= Z/Z_J <= (1-alpha)^(-T).

The operator-norm bound similarly gives

    1 <= lambda/lambda_J <= (1-alpha)^(-1).

The cutoff includes the trivial representation, so both
denominators are positive. Therefore, with
Y=log Z-T log lambda and Y_J=log Z_J-T log lambda_J,

    |Y-Y_J| <= -T log(1-alpha).                        (5)

The two terms being subtracted lie in the SAME interval
[0,-T log(1-alpha)]; hence no factor of two is needed here.
If 0<=alpha<=1/2, the right hand side is at most 2T alpha.

A certified bound on the interacting truncated pressure can
now be transferred to the exact Wilson pressure with a
specified additive error. Neither a physical spectral gap nor
a lower bound on the full vacuum eigenvalue independent of
volume is assumed in this truncation argument.

## 6. Explicit logarithmic cutoff for dyadic refinement

For any target 0<eta<=1, choose an integer N>=1 with

    N >= 3b,
    N >= ceil(3 b_s s) + ceil(log_2(4 E T / eta)).

Then J=N-1 suffices for |Y-Y_J|<=eta.
To verify this, N! >= (N/e)^N, e<3, so
(b/2)^N/N! <= 2^(-N) under the first inequality.
The denominator in (4) is at least 1/2.
Since log 2 > 2/3, exp(2 b_s s) <= 2^ceil(3 b_s s).
Substituting these inequalities gives alpha <= eta/(2T).
The same calculation applies with a larger chosen integer N.
The b=0 case has only the trivial temporal representation.

In particular if a is the lattice spacing, E=O(a^-3),
T=O(a^-1), b,b_s=O(log(1/a)), and s is fixed, then a
sufficient cutoff J is O(log(1/a)+log(1/eta)).
This remains valid for a positive error tolerance eta(a)
that decays as a fixed positive power of a.
It is a uniform *truncation error* result, not a uniform
pressure bound. It does not use the actual trajectory's
nonperturbative dynamics. The local deletion is exact and
the error bound retains all high-spin labels.

The attached exact arithmetic example uses the illustrative
dyadic family L=2024*2^i, T=1012*2^i, E=3 L^3,
b=b_s=i+1, s=4 and eta=1e-6. These couplings are an explicit
example of logarithmic growth, not a derivation of the actual
renormalized Wilson trajectory. Sufficient cutoffs:

| i | b | J |
|---:|---:|---:|
| 0 | 1 | 78 |
| 5 | 6 | 158 |
| 10 | 11 | 238 |
| 25 | 26 | 478 |
| 50 | 51 | 878 |
| 100 | 101 | 1678 |

The script uses exact factorial and rational bounds to
independently check alpha<=eta/(2T) at every listed row.

## 7. Validation and remaining problem

Run python3 research/local_tail_check.py. It was executed
locally; all assertions passed. In addition to the six cutoff
examples, the script constructs the full four-dimensional
physical Hilbert space of a finite Z2 graph of two squares
sharing an edge (the dimension here is Hilbert-space dimension,
not spacetime dimension). It checks the deletion ratio,
local multiplier comparison, union remainder and normalized
trace bounds exactly at p=2,3,4,8. This auxiliary model tests
the gauge-projected mechanism and noncommuting spatial factors;
it is not a numerical simulation of SU(2).

This eliminates one obstacle of the earlier absolute-trace
tail estimate: a cutoff of order log(1/a) can be used even
on very large lattices, without an extensive multiplier in
the normalized error budget. But the dimension of the
remaining unprojected cutoff space is still
(sum_{n<=J}(n+1)^2)^E. Gauge projection, tensor contraction
and multiscale compression have not been shown to control
the interacting truncated pressure. Specifically, neither
small high-spin weight nor the logarithmic cutoff ensures
suppression of low-spin collective neutral excitations.

The next substantive target is a certified, volume-uniform
upper bound for the normalized low-spin transfer spectrum
with spatial interactions included, or a proof that a
suitable coarse transfer approximation retains its pressure
with controlled error. Nontrivial continuum existence is
a separate obligation. No Lean build, peer review or priority
assertion is made.
