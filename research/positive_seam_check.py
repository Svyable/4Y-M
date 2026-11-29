"""Exact finite-matrix checks; not a computation in four-dimensional SU(2)."""
from fractions import Fraction as Q
from itertools import product


def check_kernel(a):
    n = len(a)
    z = sum(x*x for row in a for x in row)
    gram = [[sum(a[i][k]*a[j][k] for k in range(n)) for j in range(n)] for i in range(n)]
    z2 = sum(x*x for row in gram for x in row)
    defect = 1-Q(z2,z*z)
    minors = sum((a[i][k]*a[j][l]-a[i][l]*a[j][k])**2
                 for i,j,k,l in product(range(n),repeat=4))
    assert defect == Q(minors,2*z*z)
    assert 0 <= defect < 1
    return defect


def parity(bits):
    return sum(bits)%2


def main():
    # Symmetric PSD kernels A=B B^T, strictly positive entries.
    count = 0
    for values in product((1,2,3),repeat=4):
        b = [values[:2],values[2:]]
        a = [[sum(b[i][k]*b[j][k] for k in range(2)) for j in range(2)] for i in range(2)]
        check_kernel(a)
        count += 1
    # Two-eigenvalue distributions saturate the sharp inversion.
    for j in range(501,1001):
        p = Q(j,1000)
        d = 1-(p*p+(1-p)**2)
        assert 1-2*d == (2*p-1)**2
    for z in (Q(34,10**6),Q(60,10**6),Q(120,10**6)):
        d = 2*z/(1+z)**2
        assert d < Q(1,2)
        p = 1/(1+z)
        assert d == 2*p*(1-p)
        assert (1-p)/p == z
        print('pressure ceiling',z,'rational seam defect cap',d)
    # A nonnegative PSD half-slab with invisible global parity dependence.
    m=3
    states=list(product((0,1),repeat=m))
    a=[[3 if parity(x)==parity(y) else 1 for y in states] for x in states]
    assert check_kernel(a) == Q(8,25)
    z=sum(v*v for row in a for v in row)
    assert Q((2*len(states))**2,z)==Q(4,5)
    # Every choice of proper subsets on both sides has uniform joint marginal.
    subsets=[tuple(i for i in range(m) if mask>>i&1) for mask in range(2**m-1)]
    for s,t in product(subsets,repeat=2):
        totals={}
        for i,x in enumerate(states):
            for j,y in enumerate(states):
                key=(tuple(x[k] for k in s),tuple(y[k] for k in t))
                totals[key]=totals.get(key,0)+a[i][j]**2
        assert len(totals)==2**(len(s)+len(t))
        assert all(Q(v,z)==Q(1,len(totals)) for v in totals.values())
    print(count,'Gram kernels; 500 sharpness examples; parity obstruction passed')


if __name__=='__main__':
    main()
