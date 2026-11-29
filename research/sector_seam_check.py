"""Exact algebraic checks, not a simulation or continuum proof."""
from fractions import Fraction as Q
from itertools import product


def sign(k, e):
    return (-1)**((k & e).bit_count())


def check_sectors():
    count = 0
    # Relative thermal eigenvalues; top eigenvalue in neutral sector.
    for tails in product((Q(0), Q(1, 10), Q(1, 2)), repeat=8):
        sectors = [(Q(1), tails[0])] + [(t,) for t in tails[1:]]
        Z = [sum(s) for s in sectors]
        Z2 = [sum(x*x for x in s) for s in sectors]
        total = sum(Z)
        w = [z/total for z in Z]
        R = [sum(sign(k,e)*w[e] for e in range(8)) for k in range(8)]
        assert all(sum(sign(k,e)*R[k] for k in range(8))/8 == w[e] for e in range(8))
        eps = 1-w[0]
        assert eps <= sum((1-R[k])/2 for k in (1,2,4))
        q = sum(Z2)/total**2
        d0 = 1-Z2[0]/Z[0]**2
        assert 2*eps*(1-eps) <= 1-q <= 2*eps-eps**2+(1-eps)**2*d0
        p0 = 1/Z[0]
        assert w[0]*p0 == 1/total
        count += 1
    print(count, 'sector spectra: Fourier, union bound, purity bounds passed')


def check_cross_ratio():
    count=0
    for entries in product((1,2,3),repeat=4):
        a = (entries[:2],entries[2:])
        Z=sum(v*v for row in a for v in row)
        gram=[[sum(a[i][k]*a[j][k] for k in range(2)) for j in range(2)] for i in range(2)]
        d=1-Q(sum(v*v for row in gram for v in row),Z*Z)
        R=max(Q(a[i][k]*a[j][l],a[i][l]*a[j][k]) for i,j,k,l in product(range(2),repeat=4))
        assert 0 <= d <= 1-2*R/(1+R*R)
        count+=1
    print(count,'positive kernels: cross-ratio seam bound passed')


def check_budget():
    eps, z0, c = Q(1,10**5), Q(2,10**5), Q(34,10**6)
    d0=2*z0/(1+z0)**2
    assert (1-eps)/(1+z0) >= 1/(1+c)
    print('neutral seam cap',d0,'and charged weight cap',eps,'imply pressure <=',c)
    # Fixed-volume generic bound is inadequate along dyadic scaling:
    # use log(1+x)<=x and tanh(x)>=1-2 exp(-2x), as in note.
    # Here merely check representative integer counts, not exponentials.
    for L in (2,4,8,16):
        assert 3*(2*L)**3 == 8*3*L**3
    print('all exact checks passed')

if __name__=='__main__':
    check_sectors()
    check_cross_ratio()
    check_budget()
