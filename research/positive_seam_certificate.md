# Positive seam certificate, sharp purity inversion, and locality obstruction

Companion to the two-temperature bootstrap in PR #3. This note derives
finite-volume identities and sufficient criteria, not a uniform
four-dimensional Wilson bound. The original proof-status table is unchanged.

## 1. Spectral input and normalization

Let K be a positive self-adjoint transfer operator on the physical
Hilbert space at fixed finite spatial volume, lambda_0>0 its attained
largest eigenvalue, and K^T trace class, T a positive even integer.
Write A=K^(T/2), Z=Tr K^T=||A||_HS^2, and Z2=Tr K^(2T).
The normalized operator rho=K^T/Z has largest eigenvalue p=exp(-Y),
where Y=log(Z/lambda_0^T). Define

    q = Tr rho^2 = Z2/Z^2,     d = 1-q,
    F = -log(q)/2.

For the kernel arguments below suppose A has a real nonnegative
Hilbert-Schmidt kernel a(x,z) on a common spatial slice measure space.
One can work on the full spatial-link Haar space with a gauge projection:
the standard temporal-gauge Wilson kernel is a positive Boltzmann
kernel multiplied by spatial half-weights, and averaging gauge
transformations preserves entrywise nonnegativity. The projected
operator must have the physical thermal traces, with zeros on the
complement; do not count unprojected gauge-noninvariant states. The
operator positivity input is separate from kernel entrywise positivity.
For standard Wilson transfer positivity see M. Luescher,
Commun. Math. Phys. 54 (1977), 283-292,
https://doi.org/10.1007/BF01614090
and M. Creutz, Phys. Rev. D 15 (1977), 1128,
https://doi.org/10.1103/PhysRevD.15.1128.
For any different action or twist sector the kernel hypotheses and
normalization must be checked anew.

## 2. Sharp inverse bound from two temperatures

Since the eigenvalues p_j of rho are nonnegative and sum to one,

    q <= p,        q <= p^2+(1-p)^2.

If q>1/2, the first inequality implies p>1/2, so the second gives

    p >= (1+sqrt(2q-1))/2,
    Y <= -log((1+sqrt(1-2d))/2).

This is optimal at every q in (1/2,1]: a two-level spectrum with
eigenvalues p and 1-p attains equality. At q=1 the rank is one.
The bound is sharper than the earlier rational majorant in PR #3;
the latter is still convenient for its simple polynomial certificate.
No spectral gap or vacuum uniqueness is assumed. In particular q>1/2
itself forces the largest eigenvalue to be simple.

A sufficient rational condition for a pressure ceiling z in (0,1) is

    d <= 2z/(1+z)^2  ==>  p >= 1/(1+z)  ==>  Y <= log(1+z) <= z.

Indeed d<1/2 and d>=2p(1-p); on p>1/2 that quadratic decreases.
This uses only exact arithmetic in the final threshold. With
z=34e-6 the sufficient seam cap is 17000000/250017000289;
for z=60e-6 it is 300000/2500300009. The cap is on the *whole*
spatial slice, not per plaquette.

## 3. Exact nonnegative seam identity

Normalize the half-cylinder kernel h=a/sqrt(Z), so ||h||_HS=1.
The Gram kernel of rho is integral h(x,z)h(x',z) dz. Expanding a
square and applying Tonelli/Cauchy-Schwarz (each term integrable) gives

    d = (1/2) integral [
      h(x,z) h(x',z') - h(x,z') h(x',z)
    ]^2 dx dx' dz dz'.                                      (S1)

This is an exact squared-minor representation of the thermal defect,
with no sign cancellation. It also expresses the exterior-square
trace of rho as d/2. It holds for real kernels; complex kernels
require absolute squares and conjugation. The following classical
probability representation specifically needs h>=0.

Let mu(x,z)=h(x,z)^2, the joint boundary law of two half cylinders
glued to make the T-torus. Let P=mu(x,z)mu(x',z') and
Q=mu(x,z')mu(x',z) be normalized densities on the four slices.
Then

    q = integral sqrt(P Q),
    d = (1/2) integral (sqrt(P)-sqrt(Q))^2.                   (S2)

The geometric-mean gluing gives the 2T thermal trace, not an
assertion that Q alone is the 2T law. P and Q are both two-replica
boundary laws, related by a coordinate permutation.

With mixture M=(P+Q)/2 and t=P/(P+Q) (arbitrary on the null set),

    d = E_M [1 - 2 sqrt(t(1-t))].                           (S3)

The integrand lies in [0,1]. Thus a rigorous *upper* expectation
bound gives a pressure certificate without subtracting two extensive
log partition functions. Evaluating the half-cylinder kernel or
sampling its exact boundary laws remains nontrivial; this identity
alone gives neither an efficient algorithm nor a statistical
confidence bound. Do not treat approximate Monte Carlo results as
certificates without quantified sampling and integration errors.

## 4. Conditional bridge affinity and variational alternatives

Let pi(x)=integral mu(x,z) dz, and nu_x(dz)=mu(x,z) dz/pi(x)
for pi-almost every x. Symmetry gives the same marginal at either
boundary. Define affinity alpha(nu_x,nu_y)=integral sqrt(dnu_x dnu_y).
Then the Gram kernel identity yields

    d = E_{x,y iid pi} [1-alpha(nu_x,nu_y)^2].

In particular d <= 2 E TV(nu_x,nu_y), since
1-alpha <= TV and alpha<=1. Also
1-alpha^2 <= D_KL(nu_x || nu_y), by Jensen's inequality
alpha >= exp(-D_KL/2) and 1-exp(-s)<=s.
All KL statements use extended values if absolute continuity fails.

Another sufficient route is a product trial function. For any unit
vectors u,v on the two slice spaces,

    p = ||h||_op^2 >= |<u,h v>|^2.

Take u=v=sqrt(pi). Then <u,h v> is the classical Hellinger
affinity between mu and pi tensor pi. Jensen yields

    Y <= -2 log affinity(mu, pi tensor pi)
      <= D_KL(mu || pi tensor pi).                          (S4)

Thus mutual information across half the thermal circle controls Y
without an assumed transfer gap. The chain rule of relative entropy
can bound this mutual information by a sum of conditional information
terms for individual link variables, but these terms condition on
earlier links; pairwise unconditional correlations cannot replace
them. No spacing-uniform estimate of the conditional terms is proved.

Equivalently, if a computable rank-one operator B satisfies
||h-B||_HS^2 <= epsilon^2<1, then p>=1-epsilon^2, because
the best rank-one approximation error is 1-p. A direct proof uses
projection onto the one-dimensional range of B: the orthogonal
residual has squared norm at least 1-p and at most ||h-B||_HS^2.
Hence Y<=-log(1-epsilon^2). This is a variational certificate
for an upper pressure bound; it is not a claim that a suitable
rank-one approximation is already known for SU(2).

## 5. A no-go example for unconditional local decorrelation

Take m>=2 bits on each slice, n=2^m, and a symmetric kernel
A(x,z)=3 if the parities agree, 1 otherwise.
It has strictly positive entries and is positive semidefinite:
A=2*11^t + ss^t, with s the vector of parity signs.
Its nonzero eigenvalues are 2n and n, with all others zero.
For K=A and T=2,

    p=4/5,   q=17/25,   d=8/25,   Y=log(5/4).

The law mu is proportional to A(x,z)^2. For any proper subset
of the bits on each slice, each partial assignment has equally many
even and odd completions. Thus the joint marginal of those two
proper subsets is uniform and independent. This holds even for
subsets of m-1 bits on each slice, while d remains 8/25.

The example is an abstract positive transfer kernel, not a local
Wilson action or a counterexample to Yang--Mills. It falsifies
a purely spectral inference from unconditional local marginals.
Its global dependence is an analogy for the need to control
extended or sector-sensitive observables; no identification with
a particular gauge-theory flux sector is asserted.

## 6. Implication for the contractive bootstrap

On the smaller orbit box at b_i, suppose Y<=c. Then
d<=1-exp(-2c)<=2c. If the coupling increment obeys

    d(b_{i+1})-d(b_i) <= 2z/(1+z)^2 - 2c,

with positive right hand side, the rational threshold in section 2
gives X_i(b_{i+1})<=z. If the physical fixed-coupling ascent is
valid at that coupling and pressure, and H(z)<=c for the
rational ascent majorant H of PR #3, induction preserves c.

For c=34e-6 and z=90e-6 a uniform sufficient increment is
111e-6; for c=60e-6 and z=120e-6 it is 119e-6.
Both are conservative rational allocations. This is an alternative
criterion in nonnegative seam observables, not a proof that the
actual Wilson orbit satisfies the increment bound.

The next meaningful analytical work is to bound full-slice
conditional bridge dependence or the increment of (S3) with
gauge constraints and sector effects included. A bound that
assumes the desired continuum gap would be circular.

## 7. Validation and limitations

Run python3 research/positive_seam_check.py. Exact rational tests
cover 81 Gram kernels, 500 sharp two-level examples, rational
threshold identities, and all pairs of proper-subset marginals
in the three-bit obstruction. These are algebraic regression
tests, not physical simulations. No Lean build, independent peer
review, or literature-priority assertion is made. The spectral,
kernel and information inequalities have elementary proofs above;
their use as a particular orbit criterion is the proposed
contribution.
