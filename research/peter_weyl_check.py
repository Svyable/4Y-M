"""Rational certificates for a gauge-invariant SU(2) cycle model.
Not a four-dimensional pressure certificate. Python standard library.
"""
from fractions import Fraction as Q
from math import factorial
from functools import lru_cache

@lru_cache(None)
def coeff(b,n,kmax=18):
    x=b/2
    terms=[x**(n+2*k)/ (factorial(k)*factorial(n+k+1)) for k in range(kmax+1)]
    nxt=x**(n+2*kmax+2)/(factorial(kmax+1)*factorial(n+kmax+2))
    r=x*x/((kmax+2)*(n+kmax+3))
    assert 0<=r<1
    return sum(terms),sum(terms)+nxt/(1-r)

def exp_upper(x,k=24):
    r=x/(k+2)
    assert 0<=r<1
    return sum(x**j/factorial(j) for j in range(k+1))+x**(k+1)/factorial(k+1)/(1-r)

def roundq(x, up=False, scale=10**30):
    v=x*scale
    return Q(-((-v.numerator)//v.denominator) if up else v.numerator//v.denominator,scale)

def cycle(b,s,L,J):
    # On a cycle, gauge invariants have one character per n, and the
    # temporal convolution eigenvalue is c_n(b)^L.
    Dlo=[roundq(coeff(b,n)[0]**L) for n in range(J+1)]
    Dhi=[roundq(coeff(b,n)[1]**L,True) for n in range(J+1)]
    Glo=[]; Ghi=[]
    for n in range(J+1):
        Glo.append([roundq(sum((r+1)*coeff(s,r)[0] for r in range(abs(n-m),n+m+1,2))) for m in range(J+1)])
        Ghi.append([roundq(sum((r+1)*coeff(s,r)[1] for r in range(abs(n-m),n+m+1,2)),True) for m in range(J+1)])
    # Trace of K_J^2 = sum_{n,m} D_n D_m G_nm^2.
    zlo=sum(Dlo[n]*Dlo[m]*Glo[n][m]**2 for n in range(J+1) for m in range(J+1))
    zhi=sum(Dhi[n]*Dhi[m]*Ghi[n][m]**2 for n in range(J+1) for m in range(J+1))
    # Positive tail trace and a global operator norm upper bound.
    r=b/(2*(J+3)); assert r<1
    amax2=exp_upper(s)
    tail=amax2*coeff(b,J+1)[1]**L/(1-r**L)
    norm=amax2*coeff(b,0)[1]**L
    # Tr(K^2)-Tr(K_J^2) <= 2 ||K|| Tr(K-K_J).
    zhi+=2*norm*tail
    # Pick a rational trial for the generalized Rayleigh quotient.
    # Approximate iteration only chooses the vector; the quotient is certified.
    v=[Q(1)]+[Q(0)]*J
    for _ in range(5):
        w=[Dlo[n]*sum(Glo[n][m]*v[m] for m in range(J+1)) for n in range(J+1)]
        v=[roundq(a/w[0]) for a in w]
    lam=sum(v[n]*Glo[n][m]*v[m] for n in range(J+1) for m in range(J+1))/sum(v[n]**2/Dlo[n] for n in range(J+1) if Dlo[n]>0)
    assert all(d>0 or a==0 for d,a in zip(Dlo,v))
    pressure=zhi/lam**2-1  # log(zhi/lam^2) <= this
    assert pressure>=0
    return pressure,tail,zlo,zhi,lam

if __name__=='__main__':
    # Isotropic couplings on a four-link cycle with one spatial plaquette.
    for J in (1,2,3,4):
        p,tail,*_=cycle(Q(1),Q(1),4,J)
        print(f'J={J}: Y <= {float(p):.9g}; tail trace <= {float(tail):.9g}')
    p,tail,*_=cycle(Q(1),Q(1),4,4)
    assert p<Q(1,28684)
    assert tail<Q(1,10**14)
    print('exact cycle pressure and tail thresholds passed')
