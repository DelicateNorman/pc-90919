"""Rational interval check of the one-dimensional compression bound."""
from fractions import Fraction as Q
from math import isqrt, factorial

A=Q(1479,2500)
B=Q(3,10)
r=Q(733,1000)
s=Q(34,1000)
R=Q(5,9)
pi0=Q(314159,100000)
bound=Q(1894,1000)
def root(x):
    return Q(1+isqrt((x.numerator*10**24)//x.denominator),10**12)
def H(x):
    z=2*x/(1+x*x)
    return pi0/2*(1+A-(1-x*x)/(1+x*x)-root(max(0,A*A-z*z)))

def mlog(w):
    q=(1-w)/(1+w)
    return -2*(q+q**3/(3*(1-q*q)))

def intervals(N=10000,r=r,s=s,R=R):
    for outside in (False,True):
        low=Q(3,5) if outside else Q(0)
        for j in range(N):
            a=low+(1-low)*j/N
            b=low+(1-low)*(j+1)/N
            if outside:
                x=B*(b+1/b)/2
                U=bound+mlog(a)-r*b*b/2-s*b**4/4
            else:
                x=B*a
                U=bound-r*(2*b*b-1)/2-s*(8*b**4-8*b*b+1)/4
            yield H(x)+2*R*U,outside,j

def run():
    assert 0<r+s<1 and r>2*s>0
    assert pi0*(1+A)>5
    # log(1.995/0.3)>1.894 using a geometric bound on the exponential tail.
    assert sum(bound**j/factorial(j) for j in range(16))+bound**16/factorial(16)/(1-bound/17)<Q(1995,1000)/B
    assert (1-(Q(328,1000)*B)**2)>Q(995,1000)**2
    assert 2*Q(328,1000)/(1+Q(328,1000)**2)>A
    assert B*(Q(3,5)+Q(5,3))/2>Q(328,1000)
    vals=list(intervals())
    for branch in (False,True):
        z,b,j=min(v for v in vals if v[1]==branch)
        print('outside' if b else 'inside','min at cell',j,'floor at 1e-6',int(z*10**6))
        assert z>Q(2501,1000)
if __name__=='__main__':
    if not __debug__:raise RuntimeError("enable assertions")
    run()
