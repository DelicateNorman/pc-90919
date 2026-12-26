"""Polynomial root-count replay. Eliminate logarithms and radicals first."""
import sympy as s
Rational=s.Rational
x=s.Symbol("x")
def prove_positive(f,lo,hi):
    num,den=s.fraction(s.cancel(f))
    assert num.subs(x,lo)>0 and den.subs(x,lo)>0
    line=[]
    for h in [num,den]:
        p=s.Poly(h,x,domain='QQ')
        assert p.count_roots(lo,hi)==0
        line.append(p.degree())
    return line
def verify(r=733,t=34,target=2501):
    A=Rational(1479,2500)
    B=Rational(3,10)
    r=Rational(r,1000);t=Rational(t,1000)
    a=Rational(314159,200000)
    out=[]
    for outside in (False,True):
        if outside:
            y=B*(1+x*x)/(2*x)
            u=(1-x)/(1+x)
            logbound=-2*u*(3-2*u*u)/(3*(1-u*u))
            P=logbound-r*x**2/2-t*x**4/4
        else:
            y=B*x
            P=-r*s.chebyshevt(2,x)/2-t*s.chebyshevt(4,x)/4
        D=a*(A+2*y*y/(1+y*y))+Rational(10,9)*(Rational(947,500)+P)-Rational(target,1000)
        lo=Rational(3,5) if outside else 0
        for h in (D,D**2-a*a*(A**2-4*y*y/(1+y*y)**2)):
            out.append(prove_positive(h,lo,1))
    return out
if __name__=='__main__':
    if not __debug__:raise RuntimeError("enable assertions")
    print('Positive root-free numerator/denominator degrees',verify())
    for name,kw in [('no modulation',dict(r=0,t=0)),('wrong sign',dict(t=-34)),('too large',dict(target=2520))]:
        try:verify(**kw)
        except AssertionError:print('rejected',name)
        else:raise RuntimeError(name)
