# Direct local-action interpolation on a common fine lattice

Companion to [orbit_pressure_frontier.md](orbit_pressure_frontier.md).
This is a finite-volume reduction, not a proof of (A) or (P).
It uses the dyadic orbit and vacuum subtraction in upstream
[OrbitBound.lean](../YangMills/OrbitBound.lean) at 5e50d670.

## 1. Avoid the effective-action locality problem

Let Lambda be an even periodic fine lattice, with all lengths twice
the corresponding coarse lengths (at least four fine sites per direction).
Let H_f and H_c denote normalized product Haar measures on the respective
positively oriented link spaces. The straight two-link blocking map B
from the earlier note satisfies B_* H_f = H_c and is gauge equivariant.

Write A_f = b_f W_f and A_c = b_c W_c for the two unnormalized Wilson
log-weights (same trace normalization; no configuration-dependent measure
factors). Use the actual reference coupling b_c of the orbit, not a
coupling chosen to match some observable or physical scale. Then

    Z_c = integral exp(A_c(B U)) dH_f(U).

This equality is exact for the coarse reference lattice of half the
site counts even if its inferred physical size differs from the fine
box's. Thus the separate geometry correction needed by a same-physics
comparison is not required for this direct comparison. The cost is
that no closeness of the two actions or their Gibbs states is implied.

Define the interpolating action on the fine link space

    A_u = (1-u) A_c o B + u A_f,     0 <= u <= 1,
    D = A_f - A_c o B.

In four dimensions, A_u is a sum of ordinary fine plaquettes and
coarse plaquettes pulled back to 2-by-2 fine Wilson loops. It is
gauge invariant, finite range in fine lattice units (independent of
spacing), and invariant under translation by two fine sites.
No locality estimate for the integrated blocked log-density is needed.
No transfer positivity is asserted for the mixed action: all
interpolation identities below are finite-dimensional integrals.

## 2. Exact reduction to one cell's finite-time bias

For time extent T and MT (M a positive integer), use the same fine
spatial lattice, corresponding dyadic coarse lattices, and the same
couplings and interpolation parameter on the two geometries. Here T
is even and denotes the fine time extent; the coarse extents are T/2
and MT/2. Let Q_{s,u} be the normalized Gibbs measure for A_u on the
fine s-torus. Differentiating the log partition function gives

    F_f - F_c
      = integral_0^1 [ E_{Q_{T,u}} D_T
                       - E_{Q_{MT,u}} D_MT / M ] du.       (1)

Here F is log Z at the shorter extent minus log Z at the longer extent
divided by M, for each respective resolution. Compactness and bounded
Wilson actions justify differentiation. All four partition functions
are those of the actual endpoint lattices.

Partition fine sites into cells indexed by coarse sites. Attribute
each positive-orientation fine plaquette to the cell containing its
base site and each pulled-back coarse plaquette to its base coarse
site. Denote by r_x the difference of these two sums of terms, so that
D_s = sum_x r_x. All r_x are translates by two fine sites.
Let N be the number of coarse cells on the fine T-torus. The long
torus has MN cells. Translation invariance gives

    F_f - F_c = N integral_0^1 [
         E_{Q_{T,u}} r_0 - E_{Q_{MT,u}} r_0 ] du.            (2)

One may identify the links in the fixed support of r_0 between the
two tori, provided the support does not self-identify across a
periodic direction (e.g. all fine side lengths >= 6).
The actual orbit sizes are much larger. For small exceptional tori
use (1) without this local-marginal identification.

The support has bounded size independent of T, M, and the lattice
spacing. For the normalized Wilson plaquette trace in [-1,1],

    ||r_0||_infinity <= C := 96 |b_f| + 6 |b_c|.             (3)

There are 16 fine sites per cell, six positive-orientation plaquettes
per site and six coarse plaquettes per cell. Additive plaquette
constants cancel in the expectation difference when the same
convention is used on both tori.

For the local marginals mu_{s,u} on this common support define
TV(mu,nu) = sup_A |mu(A)-nu(A)|. Then (2) gives the sufficient estimate

    [F_f-F_c]_+ <= 2 N C integral_0^1 TV(mu_{T,u},mu_{MT,u}) du.

More sharply, define

    B = integral_0^1 [ E_{Q_{T,u}} r_0 -
                       E_{Q_{MT,u}} r_0 ] du.

The signed local bias B satisfies the exact equality F_f-F_c=N B.
Positive parts may be taken AFTER integration, retaining cancellations
between u values; taking positive parts inside is a stronger condition.
This is preferable to asking for a global bound on D or its variance.

## 3. Vacuum correction and a rigorous summable target

For the endpoint positive transfer operator, with largest eigenvalue
lambda_0>0, let Y_s=log Tr((K/lambda_0)^s), assuming the traces are
finite and the largest eigenvalue is attained. Then

    0 <= d_s = Y_{Ms}/M <= Y_s/M,
    Y_s = F_s + d_s.

The coarse and fine operators need not live on the same Hilbert
space. Only their Euclidean link integrals were compared. At a
single orbit rung, choose the SAME replication integer M for both
endpoints (it can differ from the integer chosen at another rung).
This implies

    [Y_f-Y_c]_+ <= N [B]_+ + d_f.                            (4)

No positive coarse vacuum remainder needs to be paid.
For each fixed finite endpoint box M may also be sent to infinity
using d_f <= Y_f/M and d_c <= Y_c/M; this is not an exchange with the
continuum limit. If B depends on M, retain that dependence in (4).

In the notation of the previous note, the repository's vacuum
remainder bound for rung i is d_i <= K 2^{-i}, K < 4.17e-11
when the indicated large replication integers are chosen. For
comparisons from i to i+1 choose M_{i+1} for both endpoints, which
is allowed since only the fine remainder is charged. Thus

    V_+(Y) <= sum_i N_i [B_i]_+ + K,

with i starting at zero and sum_i 2^{-(i+1)} <= 1.
It suffices, for example, to establish uniformly on all admissible
orbits that

    N_i [B_i]_+ <= (1/10000) 2^{-i}.                         (5)

The resulting sum of local errors is <= 2e-4, but to retain the
five-doubling certificate at the original 2e-4 budget including
the vacuum remainder, reserve K explicitly. A convenient
strict target is

    N_i [B_i]_+ <= (9999/10^8) 2^{-i},

whose sum plus K is < 2e-4. This is one sufficient allocation,
not a necessary condition. The exact signed criterion with M
sent to infinity avoids this small vacuum allowance altogether
if its bounds are uniform in M.

Because the dyadic N_i grows as 2^{4i} (fixed box shape), a
pointwise absolute local bias bound strong enough for (5)
decays on the order of 2^{-5i}. A TV-based route must additionally
account for C_i, which grows with the coupling. Generic decay of
correlations in lattice units is not enough unless its constants
and rate yield this summability on the tuned family.

## 4. What this does and does not buy

This route eliminates two auxiliary obstacles: proving locality of
the effective action after integrating out links, and converting a
same-physics comparison to the actual reference coupling. It turns
the needed pressure comparison into a local finite-time bias for a
specific finite-range, gauge-invariant mixed plaquette action.

However, multiplying by N is essential. Merely proving convergence
of each local marginal, or small local error with no quantitative
rate, does not control the pressure. Nor may an existing gap of
the mixed action be assumed to establish the gap of the endpoints.
The open nonperturbative step is a volume- and spacing-uniform
estimate on the SIGNED integrated finite-time local bias, or a
different proof of (A)/(P). No such estimate for the weak-coupling
four-dimensional SU(2) orbit is proved here.

## 5. Validation model

The accompanying local_action_z2_check.py checks exact endpoint
normalizations and the one-cell identity for an auxiliary 2D Z2
model at three interpolation points with rational weights. This
is a combinatorial test of the change-of-measure and counting
mechanism, not physical evidence for the four-dimensional estimate.
No Lean build is claimed. No theorem status in the original
repository is changed.
