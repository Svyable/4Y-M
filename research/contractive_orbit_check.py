"""Exact rational checks for the abstract contractive orbit bootstrap.
Not a computation of 4D SU(2) pressure or proof of the physical input.
"""
from fractions import Fraction as Q
from itertools import product


def H(z):
    assert 0 <= 64*z < 1
    return (64*z/(1-64*z))**2


def J(F):
    assert 0 <= 2*F < 1
    return F+2*F**2/(1-2*F)**2


def main():
    unit = Q(1,10**7)
    for label, a, b, d in [('pressure',340,559,900),('datum',600,599,1200)]:
        c, eta, z = (v*unit for v in (a,b,d))
        assert 336*unit <= c
        assert J(c+eta) < z
        assert H(z) < c
        assert z < Q(1,8194)
        if label == 'pressure':
            assert c < Q(1,28684)
        else:
            assert 2*c < Q(1,4097)
        print(label, ': both invariant region inequalities passed')
    lo, hi, delta = (v*unit for v in (336,350,600))
    assert hi <= (64*(lo+delta))**2
    assert lo <= (64*(hi+delta))**2
    # Every selected spectrum has a top eigenvalue 1, including degeneracy.
    for tail in product([Q(0),Q(1,10),Q(1,2),Q(1)],repeat=4):
        s = 1+sum(tail)
        s2 = 1+sum(x*x for x in tail)
        assert 1 <= s2 <= s
        assert s2 <= 1+(s-1)**2
        # exp(2F)=s^2/s2 >= exp(Y)=s.
        assert s*s/s2 >= s
    print('scalar oscillation and 256 finite-spectrum checks passed')


if __name__ == '__main__':
    main()
