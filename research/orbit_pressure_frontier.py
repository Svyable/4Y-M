"""Rigorous rational enclosure of the scalar doubling frontier; Python 3 stdlib only.

Assumptions: nonnegative X, X[k+1] <= (exp(64 X[k])-1)^2 and psi <= 2 X[k].
Not a proof of the orbit hypothesis, the lattice inequality, or continuum existence.
"""
from fractions import Fraction as Q
from math import factorial

D = 10**18
BASE = Q(336, 10**7)
TARGET = Q(1, 8194)
ORDER = 8


def exp_bounds(t):
    """Bound exp(t)-1 by a partial sum and a geometric remainder."""
    assert 0 <= t < ORDER + 2
    lo = sum((t**k / factorial(k) for k in range(1, ORDER + 1)), Q(0))
    hi = lo + t**(ORDER + 1) / factorial(ORDER + 1) / (1 - t / (ORDER + 2))
    return lo, hi


def map_bounds(x):
    lo, hi = exp_bounds(64*x)
    return lo*lo, hi*hi


def floor(q):
    return q.numerator // q.denominator


def ceil(q):
    return -floor(-q)


def propagate(start, k, upper):
    n = start
    for _ in range(k):
        bound = map_bounds(Q(n, D))[int(upper)]
        n = (ceil if upper else floor)(D*bound)
        # Above this cutoff the exact map is expansive. An upper
        # enclosure crossing it is only a failed sufficient certificate.
        if n > 300_000_000_000_000:
            return n
    return n


def last_true(pred, lo, hi):
    assert pred(lo) and not pred(hi)
    while hi-lo > 1:
        m = (lo+hi)//2
        if pred(m):
            lo = m
        else:
            hi = m
    return lo


def threshold(k):
    """Bracket the exact scalar threshold, not a physical pressure."""
    cap = 300_000_000_000_000
    safe = last_true(lambda n: Q(propagate(n,k,True),D) < TARGET, 0, cap)
    fail = last_true(lambda n: Q(propagate(n,k,False),D) < TARGET, 0, cap)+1
    assert Q(propagate(safe,k,True),D) < TARGET
    assert Q(propagate(fail,k,False),D) >= TARGET
    assert safe < fail
    return safe, fail


def fixed_point_bracket():
    lo, hi = 200_000_000_000_000, 300_000_000_000_000
    safe = last_true(lambda n: map_bounds(Q(n,D))[1] < Q(n,D), lo, hi)
    fail = last_true(lambda n: map_bounds(Q(n,D))[0] < Q(n,D), lo, hi)+1
    assert map_bounds(Q(safe,D))[1] < Q(safe,D)
    assert map_bounds(Q(fail,D))[0] > Q(fail,D)
    return safe,fail


def decimal_grid(n):
    return f'{n//D}.{n%D:018d}'


def main():
    lo, hi = fixed_point_bracket()
    assert hi < 300_000_000_000_000
    assert (lo, hi) == (240408253708408, 240408253708409)
    print('k, safe_start, failing_start, safe_orbit_allowance, gap_denominator_factor')
    prev = 0
    for k in (0,1,2,3,4,5,6,8,10,15,20,21,25,30):
        safe, fail = threshold(k)
        assert safe >= prev
        prev = safe
        print(k, decimal_grid(safe), decimal_grid(fail), decimal_grid(safe-int(BASE*D)), 2**k, sep=', ')
    start = int((BASE + Q(2,10**4))*D)
    assert Q(propagate(start,5,True),D) < TARGET
    assert Q(propagate(start,4,False),D) >= TARGET
    assert prev < hi
    print('fixed point bracket:', decimal_grid(lo), decimal_grid(hi))
    print('all exact arithmetic checks passed')


if __name__ == '__main__':
    main()
