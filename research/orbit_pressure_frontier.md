# Scalar doubling frontier and exact blocking residual criterion

This is an additive research contribution to 4Y-M. Its inputs are the
fixed-coupling doubling inequality, base pressure certificate and one-cube
ascent hypotheses of [OrbitBound](../YangMills/OrbitBound.lean),
[OrbitBoundSix](../YangMills/OrbitBoundSix.lean) and
[TwoDoublings](../YangMills/TwoDoublings.lean), as at upstream 5e50d670.
It does not prove the orbit hypothesis, the underlying lattice inequality,
nontrivial continuum existence, or publication priority.

## 1. Five doublings suffice at the existing orbit budget

For nonnegative t < 2, the factorial inequality j! >= 2^(j-1)
for j >= 1 gives exp(t)-1 <= t/(1-t/2) by summing the geometric
majorant. Hence for nonnegative x < 1/32,

    f(x) = (exp(64x)-1)^2 <= (64x/(1-32x))^2.

Let the base pressure be <= 0.0000336 and total positive orbit rise
<= 0.0002. Telescoping gives X[0] <= 0.0002336.
The following rational upper chain has denominator 10^12 throughout:

    233600000 -> 226893937 -> 213961296
              -> 190106892 -> 149849674 -> 92863837.

Each arrow follows by substituting the preceding bound into the increasing
rational map above and rounding upwards. At the end,
2*92863837/10^12 < 1/4097, so psi <= 2 X[5] meets the strict
one-cube datum criterion. Under the same physical-scale ascent hypotheses,
the resulting conditional gap lower bound is log(63/32)/(32 tau) rather
than log(63/32)/(64 tau). Four doublings cannot guarantee the datum using
only the exact scalar inequality; the companion script certifies that
the equality recurrence at X[0]=0.0002336 fails in four steps.
This is not a lower bound on the actual physical pressure.

## 2. Exact scalar frontier

The exact map f has inverse g(y)=log(1+sqrt(y))/64 on nonnegative reals.
For the strict datum threshold h=1/8194, k doublings suffice for every
admissible sequence precisely when X[0] < c_k = g^k(h).
At or above c_k the equality recurrence is a counterexample to the scalar
guarantee, not to the physical Wilson-family assertion.

For m >= 1 and 0 <= t < m+2,

    L_m(t) = sum_{j=1}^m t^j/j!
    U_m(t) = L_m(t) + t^(m+1)/((m+1)! (1-t/(m+2))).

Then L_m(t) <= exp(t)-1 <= U_m(t), because successive omitted terms
have ratio at most t/(m+2). Both bounds increase on their domain.
Squaring and rounding outwards on a grid of denominator 10^18 gives
rational enclosures. The Python script uses m=8 and no floating point.
The cutoff 0.0003 exceeds the positive fixed point, where the exact map
is expansive; a lower iterate above the cutoff cannot return below h.
An upper iterate crossing the cutoff only fails that sufficient certificate.

| Doublings | Certified sufficient orbit rise | Conditional gap denominator |
|---:|---:|---:|
| 0 | 0.000088440517451793 | tau |
| 1 | 0.000138065944624980 | 2 tau |
| 2 | 0.000169791321624108 | 4 tau |
| 3 | 0.000187662405286647 | 8 tau |
| 4 | 0.000197108524385655 | 16 tau |
| 5 | 0.000201945202474470 | 32 tau |
| 6 | 0.000204382822872965 | 64 tau |
| 8 | 0.000206208841026290 | 256 tau |
| 10 | 0.000206660545711544 | 1024 tau |
| 21 | 0.000206808187409867 | 2097152 tau |

The ratio f(x)/x has a power series with positive coefficients for x>0,
strictly increases from zero to infinity, and crosses one exactly once.
The script brackets that positive fixed point c:

    0.000240408253708408 < c < 0.000240408253708409.

Below c, repeated application of f decreases to zero; at or above c,
the equality recurrence never reaches h. The supremum of sufficient
orbit budgets from this scalar method is therefore c-0.0000336 (not
attained). Improving constants alone cannot remove the orbit hypothesis.

## 3. Exact blocking density on an even periodic lattice

For a compact group with normalized Haar measure, take an even periodic
fine lattice with side lengths at least four, coarse sites at even
coordinates, and coarse oriented links defined by products of the two
fine links on the corresponding straight path. The selected fine-link
pairs are disjoint for positively oriented coarse edges, so the blocking
map pushes product Haar measure to product Haar measure. Gauge
transformations at intermediate sites cancel in each product; the map
is equivariant under restriction of gauge transformations to coarse sites.

For a coarse link V, the variables (U1,U2) can be parametrized as
(U1,U1^{-1}V) with product Haar measure dU1 dV by invariance.
Integrate over one free variable for each pair and over all unused fine
links, denoted collectively by w. If the unnormalized fine weight is
exp(b_f W_f), the exact blocked density is

    B_s(V) = integral exp(b_f W_f(U(V,w))) dw.

At finite volume this is positive and continuous by compactness.
For coarse Wilson action b_c W_c, define the residual

    R_s(V) = log B_s(V) - b_c W_c(V).

This includes all induced interactions and the normalization constant.
Gauge invariance of B_s follows by equivariance and Haar invariance.
This is an exact finite-dimensional construction, not a locality,
smallness or uniform weak-coupling estimate. It applies to matched
dyadic geometries; the physically larger coarse reference in the
actual orbit additionally needs a controlled geometry correction,
not just same-physics matching.

## 4. Vacuum-free pressure and entropy comparison

At paired extents T and MT, M a positive integer, suppose the
unnormalized fine measure pushes to density exp(R_s) relative to the
unnormalized coarse measure on the corresponding configuration space.
Write Q_s for the normalized coarse measure and define

    G_s(u) = log E_{Q_s} exp(u R_s).
    dQ_{s,u}/dQ_s = exp(u R_s - G_s(u)).

For F = log Z_T - log Z_MT/M at each resolution, change of measure
and differentiation (bounded residuals suffice) give

    F_f - F_c = G_T(1) - G_MT(1)/M
      = integral_0^1 [ E_{Q_{T,u}} R_T
                       - E_{Q_{MT,u}} R_MT/M ] du.

Additive residual constants proportional to time cancel. Arbitrary
normalization constants do not.

Writing P_s=Q_{s,1}, the two directions of the relative entropy identity
give the exact formula

    F_f-F_c = E_{P_T} R_T - E_{Q_MT} R_MT/M
              - D(P_T || Q_T) - D(Q_MT || P_MT)/M.

Both entropy terms are nonnegative. The residual expectation difference
is thus an upper bound; its smallness does not follow from entropy alone.

A further exact form follows from G_s''(u)=Var_{Q_{s,u}}(R_s):

    F_f-F_c = E_{Q_T} R_T - E_{Q_MT} R_MT/M
      + integral_0^1 (1-u) [
          Var_{Q_{T,u}}(R_T) - Var_{Q_{MT,u}}(R_MT)/M ] du.

In particular, a bound on the positive part of the first expectation
difference plus the weighted positive variance difference gives a
sufficient pressure estimate. This explicitly exposes which extensive
terms must cancel; neither difference is known uniformly in spacing.

For a positive transfer operator K with largest eigenvalue lambda_0
and finite thermal traces, Y_s=log Tr((K/lambda_0)^s) satisfies
0 <= Y_MT <= Y_T. Thus Y_T=F+d with d=Y_MT/M.
For any exact paired comparison,

    [Y_f-Y_c]_+ <= [F_f-F_c]_+ + d_f.

If the blocked comparison uses a matched coarse geometry instead of
the actual reference, insert its pressure difference to the reference
before taking positive parts. That geometry defect must also be
controlled. Summable bounds on the positive residual integrals, geometry
defects and vacuum remainders would suffice for the orbit budget.

## Verification and limits

Run python3 research/orbit_pressure_frontier.py for the exact scalar
thresholds and five-versus-four check. The separate rational chain
can be verified with integer cross multiplication. No Lean verification
or nonperturbative residual estimates are claimed. The proof-status
table is deliberately unchanged. The next target is a uniform bound
on the finite-time expectation/variance differences and the geometry
defect along the actual Wilson orbit.
