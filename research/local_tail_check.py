"""Exact tests of localized normalized tail bound; no 4D pressure estimate.
Python standard library only. The finite model is Z2, not SU(2).
"""
from fractions import Fraction as Q
from math import factorial
from itertools import product


def ceilq(x):
    return -((-x.numerator)//x.denominator)


def cutoff(E, T, b, bs, s, eta):
    """Return J from the elementary dyadic sufficient bound (b>0)."""
    assert E >= 1 and T >= 2 and b > 0 and bs >= 0 and 0 < eta <= 1
    k = 0
    while (1 << k)*eta < 4*E*T:
        k += 1
    n = max(1, ceilq(3*b), ceilq(3*bs*s)+k)
    return n-1


def tail_alpha(E, b, bs, s, J):
    """Rational upper bound on relative Schatten remainder for all p>=2."""
    n = J+1
    r = b/(2*(n+1))
    assert r < 1
    return E*(1 << ceilq(3*bs*s))*(b/2)**n/factorial(n)/(1-r)


def mm(A, B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]


def trace_power(A, p):
    B=A
    for _ in range(p-1):
        B=mm(B,A)
    return sum(B[i][i] for i in range(len(B)))


def diag(a):
    return [[v if i==j else Q(0) for j in range(len(a))] for i,v in enumerate(a)]


def finite_gauge_test():
    # Two adjacent squares, shared edge 0. Fourier basis indexed by
    # the two independent Z2 cycle characters; Gauss law is exact.
    cycles=(0b0001111, 0b1110001)
    labels=[(i*cycles[0])^(j*cycles[1]) for i,j in product((0,1),repeat=2)]
    assert len(set(labels))==4
    incidence=[sum((c>>e)&1 for c in cycles) for e in range(7)]
    r=Q(1,1000)
    D=[r**n.bit_count() for n in labels]
    # a=2 on positive plaquette, 1 on negative plaquette;
    # in Fourier basis multiplication by a is (3I+shift)/2.
    I=diag([Q(1)]*4)
    def multiplier(active):
        A=I
        for c in active:
            B=[[Q(3,2) if x==y else Q(1,2) if x^y==c else Q(0) for y in labels] for x in labels]
            A=mm(A,B)
        return A
    def sandwich(A,d):
        return mm(mm(A,diag(d)),A)
    A=multiplier(cycles)
    K=sandwich(A,D)
    K0=sandwich(A,[D[0],Q(0),Q(0),Q(0)])
    R=sandwich(A,[Q(0)]+D[1:])
    alpha=sum(4**s*r for s in incidence)
    assert alpha==Q(1,25)
    for p in (2,3,4,8):
        Z=trace_power(K,p)
        Z0=trace_power(K0,p)
        assert 0<=trace_power(R,p)<=alpha**p*Z
        assert (1-alpha)**p*Z<=Z0<=Z
        for e,s in enumerate(incidence):
            tail=[d if n>>e&1 else Q(0) for n,d in zip(labels,D)]
            Ap=multiplier([c for c in cycles if not(c>>e&1)])
            Kp=sandwich(Ap,D)
            Rp=sandwich(Ap,tail)
            Re=sandwich(A,tail)
            # One-link removal and the local multiplier comparison.
            assert trace_power(Rp,p)<=r**p*trace_power(Kp,p)
            assert trace_power(Re,p)<=(4**s*r)**p*Z
        print('Z2 two-plaquette graph, p =',p,': exact relative-tail checks passed')


def main():
    finite_gauge_test()
    eta=Q(1,10**6)
    print('Illustrative dyadic family: i, b=bs=i+1, J (sufficient), relative pressure error budget')
    for i in (0,5,10,25,50,100):
        L=2024*(1<<i); T=1012*(1<<i); E=3*L**3
        b=Q(i+1); s=4
        J=cutoff(E,T,b,b,s,eta)
        alpha=tail_alpha(E,b,b,s,J)
        assert 0<=alpha<=eta/(2*T)<=Q(1,2)
        print(i, int(b), J, '1e-6')
    print('all exact assertions passed')


if __name__=='__main__':
    main()
