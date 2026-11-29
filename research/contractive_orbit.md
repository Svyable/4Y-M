# Contractive orbit bootstrap from a two-temperature response

A separate sufficient route to the pressure datum, complementary to
[orbit_pressure_frontier.md](orbit_pressure_frontier.md) and the
local-action interpolation in PR #2. All conclusions here are
conditional on the corresponding physical hypotheses. No unconditional
Yang--Mills existence or gap is asserted.

## 1. Spend contraction at each rung instead of summing rises

Use the dyadic orbit of [OrbitBound.lean](../YangMills/OrbitBound.lean).
Write X_i(b) for the nonnegative vacuum-normalized thermal pressure of
box i at coupling b, b_i for its actual reference coupling, and
Y_i = X_i(b_i). The box at rung i+1 doubles the spatial and temporal
extents. The fixed-coupling ascent bound used in OrbitBound and
TwoDoublings is

    X_{i+1}(b) <= f(X_i(b)),  f(x)=(exp(64x)-1)^2.

Apply it at b=b_{i+1}, **after** changing the coupling on the smaller
box. The physical ascent bound must hold at the coupling and pressure
range where it is invoked; this note uses it only at X_i(b) <= 1.2e-4,
below the one-cube sufficient pressure threshold 1/8194. The source's
Lean arithmetic lemma alone is not a proof of the underlying lattice
ascent inequality. All conclusions inherit its geometric hypotheses.

For 0<=64z<1, the repository's rational majorant gives

    f(z) <= H(z) := (64z/(1-64z))^2.

If Y_0 <= c, X_i(b_{i+1}) <= Y_i + delta at every rung, and
H(c+delta)<=c, induction gives Y_i<=c for every i. No summability
of the coupling errors is required. Unlike (A), this controls
a coupling change at fixed box size, not the actual mixed
size-and-coupling pressure increments. Neither is claimed to follow
from the other.

## 2. Two time extents suffice: an exact purity bound

At a fixed spatial box and coupling, let K be the endpoint positive
transfer operator, with largest eigenvalue lambda_0>0 attained and
K^T trace class. Count multiplicity, reserve one largest eigenvalue,
and let r_j=(lambda_j/lambda_0)^T in [0,1]. Write

    Y = log sum_j r_j,
    Y_2 = log sum_j r_j^2,
    F = log Z_T - (1/2)log Z_{2T} = Y - Y_2/2.

All partition functions use the same spatial box and coupling.
The additive vacuum term cancels exactly. This is half the
order-two Renyi entropy of K^T/Tr(K^T), where defined.

Since r_j^2<=r_j, we have 0<=Y_2<=Y and F<=Y<=2F.
Separating the selected largest eigenvalue gives

    sum_j r_j^2 <= 1 + (sum_{j>=1} r_j)^2
                = 1 + (exp(Y)-1)^2.

Hence log(1+z)<=z and Y<=2F imply the sharper, global bound

    Y <= F + (exp(2F)-1)^2/2.

For 0<=2F<1 this yields

    Y <= J(F) := F + 2F^2/(1-2F)^2.

No eigenvalue gap, simplicity, continuity in coupling, or
interchange of limits is used. Degenerate top eigenvalues are
included among the remaining r_j. The argument also holds for a
positive compact transfer operator with infinitely many eigenvalues
when the thermal traces are finite. J is increasing on [0,1/2).
Unlike a vacuum-removal construction with an enormous replication
factor, only T and 2T occur.

## 3. Two explicit invariant regions

In the table all entries are in units of 10^-7.

| target | c | eta (allowed rise of F) | z (cap before doubling) |
|---|---:|---:|---:|
| direct pressure (P) | 340 | 559 | 900 |
| one-cube datum | 600 | 599 | 1200 |

In each row the following rational inequalities hold:

    J(c+eta) < z,
    H(z) < c.

Here c, eta, z are the table entries multiplied by 10^-7.
The companion integer certificate checks both without approximating
transcendental functions.

Assume Y_i<=c and only the endpoint response estimate

    F_i(b_{i+1}) - F_i(b_i) <= eta,                        (C2)

where F_i is the two-temperature quantity for the SMALLER box i.
Since F_i(b_i)<=Y_i, we obtain F_i(b_{i+1})<=c+eta, then
X_i(b_{i+1})<=J(c+eta)<z. Applying fixed-coupling doubling
gives Y_{i+1}<c. Induction starts with Y_0<=3.36e-5.

The direct-pressure row gives Y_i<=3.4e-5<1/28684<=x_*.
Under the original orbit size/tuning, cube, ascent and continuum
hypotheses this supplies the uniform pressure datum, without
proving (A). The datum row gives Y_i<=6e-5 and psi<=2Y_i<1/4097;
under the same ascent hypotheses it already supplies the one-cube
datum at the orbit box, with no terminal extra doublings.
The corresponding physical lower bound uses the original orbit
time scale (log(63/32)/tau if tau denotes that datum's time).
Do not identify tau with a physical scale without checking the
original rung-count and normalization conventions.

The allowance eta is independent of the rung. For comparison,
the previous local-action sufficient allocation charged a
geometrically decaying positive error in the mixed-size increment.
A uniform (C2) is a different test, not automatically easier in
the actual Wilson measure. Its advantage is that the estimate is
at one resolution, in the ordinary Wilson action, and at two
moderate time extents.

For an abstract counterexample to the necessity of summing positive
rises, consider the recurrence Y_{i+1}<=f(Y_i+6e-5).
The sequence alternating 3.36e-5 and 3.5e-5 satisfies this
recurrence since f(x)>=(64x)^2; the positive variation grows
without bound. This is only a scalar example, not a Wilson
trajectory or a counterexample to the physical conjecture.

## 4. The next analytical target: ordinary plaquette response

For the unnormalized Wilson weight exp(b W) with W the sum of
normalized plaquette traces, let V be the number of sites on
the T-torus, with the spatial geometry fixed. Let w_0 be the sum
of the six positively oriented plaquette traces based at one site.
Translation invariance and differentiability of finite Haar
integrals give

    F_i'(b) = <W_T>_b - (1/2)<W_2T>_b
            = V (<w_0>_{T,b} - <w_0>_{2T,b}).

Consequently (C2) is exactly the one-sided bound

    V integral_{b_i}^{b_{i+1}}
        (<w_0>_{T,b} - <w_0>_{2T,b}) db <= eta.

Keep the signed integral; demanding a pointwise absolute bound is
stronger. No mixed action, blocked effective interactions, or
geometry correction enters this expression. If couplings are
increasing and the interval is nonempty, an upper estimate by
eta/[V(b_{i+1}-b_i)] on the plaquette bias suffices.
The requisite local scale is O(1/V) for fixed-size coupling
steps, not the O(2^{-i}/V) from a summable orbit allocation.
Anisotropy of the torus poses no issue since w_0 sums all six
orientations; one cannot replace them by six times a single
orientation without an additional symmetry.

This reduction has not proved the response bound. The obstacle
remains nonperturbative: ordinary short/long thermal plaquette
differences, including vacuum cancellation, must be controlled
along the tuned family. Free or perturbative ultraviolet
estimates alone do not supply a uniform infrared statement.
A clustering theorem that already presupposes a physical mass gap
would be circular. A possible next investigation is a bound
through center-twist or temporal seam observables which does not
assume a gapped transfer spectrum.

## 5. Verification

Run python3 research/contractive_orbit_check.py. The assertions
check the exact rational invariant regions, the scalar
counterexample, and finite rational spectra underlying the purity
estimate. They are not a Monte Carlo or 4D simulation. No Lean
build or independent literature priority check has been performed.
