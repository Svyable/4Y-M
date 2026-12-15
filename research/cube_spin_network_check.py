"""Exact upper bound on Wilson pressure for an open spatial cube.
The time direction is periodic. All assertions use rational arithmetic.
This is NOT a spacing-uniform continuum certificate.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial
from collections import Counter


def coeff(b, n, m=18):
    x=b/2
    lo=sum(x**(n+2*k)/ (factorial(k)*factorial(n+k+1)) for k in range(m+1))
    nxt=x**(n+2*m+2)/(factorial(m+1)*factorial(n+m+2))
    r=x*x/((m+2)*(n+m+3))
    assert 0<=r<1
    return lo,lo+nxt/(1-r)


def exp_upper(x,m=40):
    r=x/(m+2)
    assert 0<=r<1
    return sum(x**k/factorial(k) for k in range(m+1))+x**(m+1)/factorial(m+1)/(1-r)


def support_counts():
    vertices=list(product((0,1),repeat=3))
    edges=[(x,y) for x in vertices for y in vertices if x<y and sum(a!=b for a,b in zip(x,y))==1]
    assert len(edges)==12
    counts=Counter()
    for mask in range(1<<len(edges)):
        deg=Counter()
        for i,(x,y) in enumerate(edges):
            if mask>>i&1:
                deg[x]+=1;deg[y]+=1
        if all(d!=1 for d in deg.values()):
            counts[mask.bit_count()]+=1
    assert counts[0]==1 and min(k for k in counts if k)==4
    return counts


def certificate(b,bs,T):
    # r_n <= r_1 (b/6)^(n-1) for n>=1, by the coefficient ratio.
    r1=coeff(b,1)[1]/coeff(b,0)[0]
    assert b/6<1
    t=r1**T/(1-(b/6)**T)
    # Upper bound e^(bs*S*T) by taking T-th power of a small argument enclosure.
    factor=exp_upper(6*bs)**T
    counts=support_counts()
    return factor*sum(count*t**k for k,count in counts.items() if k)


if __name__=='__main__':
    counts=support_counts()
    print('support counts:',sorted(counts.items()))
    for b,T in [(Q(3,4),8),(Q(9,10),16),(Q(9,10),24),(Q(19,20),80)]:
        p=certificate(b,b,T)
        print(f'b={b}, T={T}: Y <= {float(p):.12g}')
        if (b,T) in [(Q(3,4),8),(Q(9,10),24),(Q(19,20),80)]:
            assert p<Q(1,28684)
    print('all exact assertions passed')
