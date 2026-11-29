"""Exact 2D Z2 periodic-plaquette test of direct local interpolation.
Not an estimate for 4D SU(2). No floating-point arithmetic.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod


def block_states(fine_base, coarse_base, k):
    # k=0,1,2 corresponds to u=0,1/2,1; endpoint weights are squared.
    for p in product((-1, 1), repeat=4):
        parity = prod(p)
        nf = p.count(1)
        nc = int(parity == 1)
        w = fine_base**(k*nf) * coarse_base**((2-k)*nc)
        yield parity, nf, nc, w


def exact_moments(n, states):
    # Periodic plaquette signs are uniform subject to total parity +1.
    # Accumulate total weight, sum of fine-plus counts, coarse-plus counts.
    dp = {1: (1, 0, 0), -1: (0, 0, 0)}
    for _ in range(n):
        nxt = {1: [0, 0, 0], -1: [0, 0, 0]}
        for p, (z, f, c) in dp.items():
            for q, nf, nc, w in states:
                a = nxt[p*q]
                a[0] += z*w
                a[1] += (f+z*nf)*w
                a[2] += (c+z*nc)*w
        dp = nxt
    z, f, c = dp[1]
    return Q(z, 2**(4*n-1)), Q(f,z), Q(c,z)


def first_cell(n, states):
    a = sum(w for p, nf, nc, w in states)
    b = sum(p*w for p, nf, nc, w in states)
    z = a**n + b**n
    f = sum(nf*w*(a**(n-1)+p*b**(n-1)) for p,nf,nc,w in states)
    c = sum(nc*w*(a**(n-1)+p*b**(n-1)) for p,nf,nc,w in states)
    return Q(z,16**n), Q(f,z), Q(c,z)


def main():
    n, m, fbase, cbase = 4, 3, 2, 3
    for k in range(3):
        states = list(block_states(fbase,cbase,k))
        z,f,c = exact_moments(n,states)
        zl,fl,cl = exact_moments(n*m,states)
        z0,f0,c0 = first_cell(n,states)
        z1,f1,c1 = first_cell(n*m,states)
        assert (z,zl) == (z0,z1)
        assert (f,c) == (n*f0,n*c0)
        assert (fl,cl) == (n*m*f1,n*m*c1)
        # Coefficients of log(fbase), log(cbase) in the residual derivative
        # agree separately, so no numerical logarithms are needed.
        assert f-fl/m == n*(f0-f1)
        assert c-cl/m == n*(c0-c1)
        for count, zz in ((n,z),(n*m,zl)):
            if k == 0:
                # Coarse endpoint: n coarse plaquettes with global parity +1.
                assert zz == Q((cbase**2+1)**count+(cbase**2-1)**count,2**count)
            if k == 2:
                # Fine endpoint: 4n fine plaquettes with global parity +1.
                assert zz == Q((fbase**2+1)**(4*count)+(fbase**2-1)**(4*count),2**(4*count))
        print('u =', Q(k,2), ': exact endpoint/one-cell checks passed')
    print('all checks passed (2D Z2 auxiliary model only)')


if __name__ == '__main__':
    main()
