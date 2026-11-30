# Sector-resolved seam control and an unconditional finite-lattice bound

Follow-up to PR #4 (positive temporal seam certificate) and PR #3
(contractive orbit). We separate two physical obligations, derive an
explicit Wilson-kernel bound without a gap assumption, and identify
precisely why that bound is not sufficient on the tuned trajectory.
No unconditional continuum mass-gap or existence result is claimed.

## 1. Electric-flux decomposition: do not discard the neutral spectrum

On a periodic spatial three-torus, the pure SU(2) Wilson transfer
operator K on the gauge-invariant Hilbert space commutes with the
three center transformations C_j, j=1,2,3, each of order two. These
multiply the spatial links crossing a dual coordinate plane by -1.
The spatial plaquette weights and simultaneous temporal weights
are invariant; the center transformations commute with gauge averaging.
Write C(k)=product C_j^k_j for k in (Z/2)^3.

Use the usual transfer trace at fixed coupling and spatial volume,
Z(T)=Tr K^T, and temporal center-twisted traces

    Z_k(T)=Tr(C(k) K^T),   R_k(T)=Z_k(T)/Z(T).

These are temporal insertions only, with the spatial twist held
trivial; they are not the magnetic or dyonic partition functions.
The Fourier projection onto electric sector e is

    P_e = (1/8) sum_k (-1)^(k.e) C(k),
    w_e(T)=Tr(P_e K^T)/Z(T)
          = (1/8) sum_k (-1)^(k.e) R_k(T).

P_e are mutually orthogonal projections summing to identity, so the
w_e are nonnegative and sum to one. These facts follow directly from
character orthogonality. The twist/flux Fourier relation is standard:
P. de Forcrand and L. von Smekal, Phys. Rev. D 66, 011504 (2002),
https://doi.org/10.1103/PhysRevD.66.011504 (hep-lat/0107018).
See also the upstream README entries on flux and twisted boxes;
the claims here do not use a weak-coupling expansion.

Let epsilon=1-w_0. The exact charged-sector probability is

    epsilon = 1-(1/8) sum_k R_k(T).

A useful one-sided test uses only the three generators:

    epsilon <= (1/2) sum_j (1-R_{unit_j}(T)).

Indeed (1-R_{unit_j})/2 is the probability that e_j=1, and the
union bound controls the probability of a nonzero e. The inequality
is sharp as a probability inequality when the charged mass is
supported on the three unit sectors.

Define q_e=Tr((P_e K^T)^2)/Tr(P_e K^T)^2 when w_e>0, and
d_e=1-q_e. Terms involving a zero-weight sector are zero.
For rho=K^T/Z, q=Tr rho^2, d=1-q, block orthogonality gives

    q = sum_e w_e^2 q_e,
    d = 2 sum_{e<f} w_e w_f + sum_e w_e^2 d_e.

Thus, without assuming the vacuum sector,

    2 epsilon(1-epsilon) <= d
      <= 2 epsilon-epsilon^2 + (1-epsilon)^2 d_0.        (1)

If the neutral weight vanishes, the upper bound is simply 1.
In particular, small charged probability is not enough: even
w_0=1 leaves the full neutral-sector defect d_0 uncontrolled.
For example a two-level neutral spectrum with relative weights
1 and 1/2 has every R_k=1 but d=4/9. No claim about the spectrum
of actual Wilson theory follows from this abstract example.

For the strictly positive finite-volume Wilson kernel in section 3,
the top eigenfunction is positive and simple by the standard
compact positive-kernel Perron theorem (Jentzsch). Its center
transforms are also positive top eigenfunctions, so normalization
and uniqueness make it center invariant. Therefore the global top
eigenvalue belongs to the neutral sector and

    Y = Y_0 - log(1-epsilon),                             (2)

where Y_0 is the vacuum-normalized thermal pressure of the
neutral sector (not merely a twisted partition ratio).
Even without vacuum neutrality the right hand side is an upper
bound on Y, since the global top eigenvalue is at least the
neutral top eigenvalue when the neutral sector is nonempty.

The neutral q_0 is itself an exact two-temperature observable
from projected traces Z_e(T):

    q_0 = Z_0(2T)/Z_0(T)^2.

Here the subscript 0 means electric projection, not the untwisted
trace. Do not confuse the two. Each Z_0 is the average of the
eight temporal twisted traces at its respective time extent.

## 2. Explicit split budget for the direct pressure target

By sharp purity inversion (PR #4), for 0<z_0<1 the rational cap

    d_0 <= 2 z_0/(1+z_0)^2

implies that the largest eigenvalue of the normalized neutral
thermal operator is at least 1/(1+z_0). Consequently the global
largest normalized eigenvalue is at least

    (1-epsilon)/(1+z_0).

The choices

    epsilon <= 1/100000,  z_0 = 1/50000,
    d_0 <= 100000/2500100001

give (1-epsilon)/(1+z_0) >= 1/(1+34/1000000), hence

    Y <= log(1+34/1000000) <= 34/1000000 < 1/28684.

All constants are rational except the logarithm, bounded by its
argument minus one. The first cap follows, for example, from

    sum_j (1-R_{unit_j}(T)) <= 1/50000.

This splits the direct pressure datum into a charged-sector bound
and a neutral seam bound; neither cap is established uniformly
along the physical tuned trajectory here. The sector projection
onto the neutral subspace can itself be represented by averaging
the center transforms of the physical transfer kernel, which
preserves nonnegative entries and operator positivity on the
projected subspace. The replica seam identities then apply there.

## 3. Actual Wilson kernel: an unconditional finite-lattice bound

Take a finite periodic spatial lattice of side lengths >=3,
with E positively oriented spatial links. Normalize Haar
measure and the fundamental trace so w(g)=Re Tr(g)/2 in [-1,1].
For isotropic Wilson log-weight beta times the sum of such
plaquette traces, beta>=0, the physical transfer kernel can be
written, up to an overall scalar, on spatial-link configurations
x,y as

    k(x,y)=a(x) a(y) J(x,y),
    J(x,y)=integral prod_ell exp(beta w(x_ell
                       (g.y)_ell^(-1))) dg,

where a is the positive spatial half-weight and the integral is
over the gauge group at every spatial vertex. This is the
temporal-gauge transfer kernel averaged over slice gauge
transformations. Haar invariance ensures gauge projection and
the equality of projected thermal traces with the Wilson
partition function, with the same normalization in T and 2T.
The kernel formula follows by integrating the temporal links
between the two slices; each temporal plaquette contributes one
term in the product. Spatial weights split equally between the
two adjacent temporal steps. Any overall one-step scalar cancels
from the pressure. Standard positive transfer-matrix construction:
M. Luescher, Commun. Math. Phys. 54 (1977), 283-292,
https://doi.org/10.1007/BF01614090.
M. Creutz, Phys. Rev. D 15 (1977), 1128,
https://doi.org/10.1103/PhysRevD.15.1128.

The kernel is continuous and strictly positive on a compact
configuration space. The physical operator is positive
self-adjoint; on the full link space it acts as zero on the
orthogonal complement of the gauge-invariant subspace. The
bounds below only count nonzero eigenvalues. For T even and
>=2, the thermal trace is finite because K is Hilbert-Schmidt.
No weak-coupling expansion or mass-gap hypothesis enters.

By the elementary pointwise Wilson action bound,

    exp(-beta E) <= J(x,y) <= exp(beta E).

For a strictly positive kernel L, define its log cross-ratio
diameter D(L)=sup log[L(x,z)L(y,w)/(L(x,w)L(y,z))], supremum
over all four configurations. The supremum is nonnegative
and also bounds the absolute log ratio by swapping z,w.
The spatial half-weights cancel, so

    D(K) <= 4 beta E.

The same bound holds for the neutral kernel (center averaging
only changes J by averaging, because a is center invariant).
For a strictly positive continuous kernel on a compact space,
Birkhoff-Hopf contraction for the Hilbert projective distance
gives contraction coefficient at most tanh(D(K)/4).
Reference: Lawson and Lim, "A Birkhoff contraction formula
with applications to Riccati equations", SIAM J. Control
Optim. 46 (2007), 930-951,
https://www.cmap.polytechnique.fr/~gaubert/COURSM2/DENJOY/FURTHERREADING/SJC000930lawsonlimcontraction.pdf.
In the Hilbert metric the distance between two positive
columns is the oscillation of the logarithm of their ratio.
Applying the contraction to K's columns m-1 times yields

    D(K^m) <= 4 beta E tanh(beta E)^(m-1),  m>=1.

For beta=0, K is rank one and the diameter is zero.
This argument also works for the center-projected neutral
kernel, iterated on the full configuration space.

Take m=T/2 and A=K^m. For its normalized kernel h,
write P=h(x,z)^2 h(y,w)^2 and Q=h(x,w)^2 h(y,z)^2
as in PR #4. If r=h(x,z)h(y,w)/(h(x,w)h(y,z)), then

    2 sqrt(PQ)/(P+Q) = 2r/(1+r^2).

Since |log r|<=D(A), the right hand side is at least
sech(D(A)). Integrating with the probability density
(P+Q)/2 gives the unconditional finite-volume inequality

    d(T) <= 1 - sech(4 beta E tanh(beta E)^(T/2-1)).       (3)

The same bound holds for d_0(T) with the center-projected
kernel. This estimate is an explicit finite-lattice application
of projective contraction to the positive seam identity; it
does not assume a gap. For a fixed finite E and beta, the
right hand side tends to zero exponentially in T (in fact
quadratically in the contracting diameter for small diameter).
Combining with sharp purity inversion eventually gives a
finite-lattice pressure bound. Finite-volume gap existence
itself is already classical; the value of (3) is its explicit
normalization and its visible scaling failure.

## 4. Why this does not remove the regulator

Along the intended dyadic family, E grows like 2^(3i),
T like 2^i, and beta grows at least linearly in i for the
asymptotically free logarithmic tuning (up to subleading terms).
Put x=beta E and m=T/2. Since

    1-tanh(x) <= 2 exp(-2x),
    tanh(x)^(m-1) >= 1-2(m-1) exp(-2x),

the product tanh(x)^(m-1) tends to 1 along this trajectory.
The upper diameter envelope 4x tanh(x)^(m-1) diverges, and
the right hand side of (3) tends to 1, not to a useful small
constant. This is a failure of this *upper estimate*, not
a lower bound on the actual diameter or defect. It does not
exclude better projective bounds after blocking, or estimates
in the weighted replica measure rather than in the worst case.

Accordingly, two concrete routes remain:
- Charged flux: prove a spacing-uniform lower bound on the
  three generator twist ratios strong enough for section 2.
  Confinement language or a spatial Wilson-loop area law alone
  is not a derivation of this thermal estimate.
- Neutral seam: bound the average crossed/direct dependence
  of the center-projected half-cylinder kernel. A worst-case
  one-step action oscillation estimate has the wrong scaling;
  any successful multiscale estimate must control the neutral
  collective modes, not just the charged flux sectors.

Both tasks require genuine Wilson-measure estimates at tuned
weak coupling. Even if the pressure input is established,
the construction of a nontrivial four-dimensional continuum
limit with the required axioms remains an independent obligation.
Do not claim the Millennium problem from this reduction.

## 5. Executed verification

Run python3 research/sector_seam_check.py (Python >=3.10).
The exact Fraction checks cover 6561 eight-sector spectra,
81 positive kernels, the rational split budget, and the dyadic
link-count scaling. No stochastic gauge simulation, Lean build,
independent review or publication-priority assertion is made.
