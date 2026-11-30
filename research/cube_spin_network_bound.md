# Interacting SU(2) spatial cube: gauge-invariant spectral domination

Follow-up to [peter_weyl_pressure.md](peter_weyl_pressure.md), merged
in PR #6. This contribution avoids explicit spin-network Gram
integration for a class of finite-volume upper pressure certificates.
It includes a fully interacting open spatial cube, not merely a
cycle and not a periodic three-torus. Time is periodic. It does not
establish the uniform pressure bound or continuum existence.

## 1. Compare the excited spectrum before computing Gram matrices

Use the conventions of PR #6. On a finite spatial graph with E
links and S spatial plaquettes, let P project onto gauge invariants,
C be the tensor product of temporal SU(2) convolutions at coupling
b>0, and D=P C P on the physical Hilbert space. Set
a=exp(b_s W_s/2), with W_s the sum of normalized plaquette traces
and b_s>=0. The physical transfer operator is K=M_a D M_a.
All traces use the physical Hilbert space. Since D is positive
trace class, K is positive trace class as well.

The nonzero eigenvalues of K coincide, with multiplicities, with
those of D^(1/2) M_a^2 D^(1/2). Since W_s<=S, the latter operator
is bounded above by exp(b_s S) D in the quadratic-form order.
The min-max principle therefore gives

    lambda_j(K) <= exp(b_s S) lambda_j(D)       (j>=0),

where eigenvalues are in decreasing order, including multiplicity.
This does not use operator monotonicity of powers.

The all-trivial spin network is the constant unit vector 1 and
has eigenvalue c_0(b)^E for D. It is a largest eigenvalue of D
because c_n(b)<=c_0(b). Removing this one rank-one contribution
from D leaves a positive operator. Thus K dominates the rank-one
operator c_0(b)^E |a><a|. If every plaquette traverses distinct
links, the Haar expectation of every normalized plaquette trace
is zero. By Jensen,

    lambda_0(K) >= c_0(b)^E integral exp(b_s W_s) dH
                 >= c_0(b)^E.

In particular the pressure Y_T of K obeys

    exp(Y_T)-1 = sum_{j>=1} (lambda_j(K)/lambda_0(K))^T
       <= exp(b_s S T) sum_{j>=1} (lambda_j(D)/c_0(b)^E)^T.

Hence the same right hand side bounds Y_T, using log(1+x)<=x.
There is no truncation of the interacting operator in this argument.
The comparison deliberately retains the spatial weight penalty:
it has not been canceled by vacuum normalization.

The same inequality also bounds each excited eigenvalue ratio
by its corresponding normalized D eigenvalue times exp(b_s S).
It gives a useful finite-volume gap bound when this product is
less than one. The bound is in inverse time-step units.

## 2. Exact support expansion on trivalent spatial graphs

For each link label n>=0 let V_n be the SU(2) irrep of dimension
n+1, and put r_n=c_n(b)/c_0(b). Gauge projection acts separately
at every vertex on the tensor product of the incident endpoint
representation factors (dual factors are isomorphic for SU(2)).
Thus a label assignment has physical multiplicity

    m(n)= product_v dim Inv(tensor_{ell incident v} V_(n_ell)).

On a trivalent graph the invariant space at a vertex has
dimension either 0 or 1 by the SU(2) Clebsch--Gordan rule:
three labels must satisfy the triangle inequalities and have
even sum. Degree-two and degree-one vertices may be padded
with zero labels. This is ordinary spin-network counting,
not an assumption about the interacting eigenvectors.

If the support H of the positive link labels has any degree-one
vertex, its invariant multiplicity is zero. In particular every
nonempty admissible support contains a cycle. For a finite simple
graph of maximum degree three, let N_k count all k-edge subsets
with no vertex of degree one in the subset. Some of these subsets
or label assignments may fail further invariant conditions; retaining
them only overestimates the positive sum. With

    t_T = sum_{n>=1} r_n^T,

the excited relative trace of D is bounded by

    sum_{j>=1} (lambda_j(D)/c_0(b)^E)^T
       <= sum_{k>=1} N_k t_T^k.

The all-zero assignment has multiplicity one and is excluded.
For b<6, the positive character coefficient series from PR #6
gives c_(n+1)/c_n<=b/[2(n+2)]<=b/6 for n>=1, so

    t_T <= r_1^T / (1-(b/6)^T).

This includes *all* positive representation labels, without
cutting off the high spins. For rational b, the coefficient
series and exp(b_s S) can be rigorously enclosed by positive
partial sums and geometric remainder estimates.

For graphs of degree greater than three, the formula with m(n)
still holds, but m(n)<=1 does not. A possible general upper bound
is the product of the incident representation dimensions at each
vertex, giving m(n)<=product_ell (n_ell+1)^2 (for ordinary links
with two endpoints). One can then replace t_T by the corresponding
dimension-weighted sum. This loses much of the gain from gauge
projection and is not a scalable four-dimensional certificate.

## 3. Executed certificate: one open elementary spatial cube

Take the spatial graph of a cube, eight vertices, twelve links,
six square Wilson plaquettes, all spatial plaquette weights
included. Use periodic time and equal couplings b_s=b.
There are no spatial winding sectors for this open graph.

An exhaustive enumeration of its 4096 edge subsets gives the
following support polynomial, including the empty support:

    1 + 6 t^4 + 16 t^6 + 12 t^7 + 33 t^8 + 52 t^9
      + 42 t^10 + 12 t^11 + t^12.

Each retained subset has no degree-one vertex. This is a
combinatorial upper count rather than the exact invariant
partition function (some positive-label assignments are forbidden).
No explicit Gram matrix or Monte Carlo is needed.

The executed script uses exact Fraction arithmetic for all
certificate inequalities. Its printed rounded results:

| Isotropic coupling | Temporal extent | Upper bound on Y |
|---:|---:|---:|
| 3/4 | 8 | 6.76850198753e-8 |
| 9/10 | 16 | 8.57428293831e-5 |
| 9/10 | 24 | 3.24131389157e-7 |
| 19/20 | 80 | 9.7862490566e-7 |

The first, third and fourth rows are strictly below the numerical
reference threshold 1/28684; the second is NOT certified below it.
This is a comparison to a numerical threshold, not an application
of the upstream periodic-box ascent theorem to an open cube.

At b=19/20 the separately checked rational coefficient/exponential
enclosures give exp(6b) r_1^4 < 823/1000. Every nontrivial support
has at least four edges, and r_n<=r_1 for n>=1 at this coupling.
The eigenvalue comparison therefore also proves
lambda_1(K)/lambda_0(K)<823/1000, and a dimensionless gap greater
than 177/1000 by -log(x)>=1-x. This includes all representation
labels. It is an elementary finite-graph bound, not an extension
of the periodic volume-uniform gap band in the upstream project.

Run python3 research/cube_spin_network_check.py.
The script was executed locally and the displayed pressure
assertions passed. The last eigenvalue ratio was checked separately
using the same rational helper functions.

## 4. Where the bound fails in the continuum problem

The comparison incurs exp(b_s S T), an extensive action bound.
Along isotropic dyadic spatial refinement, S grows as the spatial
volume and b_s=b grows logarithmically in the inverse spacing.
Even the four-edge support estimate retains this extensive
penalty, while its local temporal suppression is controlled
by r_1^4. The available bound therefore cannot be transferred
directly from the open cube to the tuned family of large periodic
boxes. At b>=6 the simple geometric tail used above also ceases
to be useful (the exact Bessel series still converges).

The next substantive attack is to replace the global spatial
multiplier penalty by a cost attached to the *support of the
excitation*, with the extensive vacuum contribution canceled.
The min-max argument here does not provide such a localized
comparison. The fact that the temporal convolution is diagonal
in spin networks does not make the interacting transfer matrix
diagonal. A localized estimate must control off-diagonal
plaquette transitions and collective neutral modes; neglecting
those transitions would be an uncontrolled approximation.

This note establishes finite-volume upper bounds for an interacting
SU(2) Wilson transfer matrix. It does not supply a periodic-box
uniform pressure bound, a nontrivial continuum limit, Lean
verification, independent review, or a claim of literature priority.
