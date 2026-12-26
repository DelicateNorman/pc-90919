"""Independent ball-arithmetic and finite exterior-power diagnostics."""
from flint import arb,ctx
from fractions import Fraction as F
from itertools import permutations,combinations
from math import prod
ctx.prec=256

p=arb.pi()
a=arb(251)/250
b=arb(10001)/10000
s=arb(7)/2500
e=arb(1).exp()
v=8*a*arb.const_catalan()/p**2
lam=arb(5)/(2*p)
alpha=arb(1)/200000
eps=arb(1)/10000

def certify(K=500000,H=27000,den=4000):
    if not K*alpha>2: return False
    # Minimum of the exponent quadratic in the real Fock radius.
    d=(a-1)/arb(2).sqrt()
    w=arb(9)*K/20
    r=d/(1+w*alpha)
    if not (d-r)**2/alpha+w*r*r>lam: return False
    # Maximum half-exponent in the other two coordinates.
    u=arb(2).sqrt()*b/(K-2/alpha)
    if not arb(2).sqrt()*b*u-(arb(K)/2-1/alpha)*u*u<eps: return False
    if not s*H**2/4>K: return False
    cost=eps+b*v+(arb(2)+H*v/2).log()*s+s/e
    value=(1-cost/lam)*p*s
    if not value*den>1: return False
    print("Lower estimate from (13) =",value)
    return True

assert certify()
assert not certify(K=390000)    # divergent frequency integral
assert not certify(K=410000)    # insufficient physical decay
assert not certify(H=26500)     # insufficient curvature
assert not certify(den=3700)    # excess target
print("Four altered parameter choices rejected.")

def green(k,j,n):
    return F(min(k,j)*(n-max(k,j)),n)

for n in (2,3,8,21,50):
    for k in range(1,n):
        for j in range(1,n):
            assert 2*green(k,j,n)-green(k-1,j,n)-green(k+1,j,n)==int(k==j)
    d1=sum((arb(n)/i).log()*i/n for i in range(1,n))
    assert d1*e < n-1
print("Discrete Green identity and first-row bound checked through size 50 (five samples).")

def det(A,I,J):
    def sign(t):
        return (-1)**sum(x>y for i,x in enumerate(t) for y in t[i+1:])
    return sum(sign(t)*prod(A[i][j] for i,j in zip(I,t)) for t in permutations(J))

def exterior_tests(P,Q):
    n=len(P)
    M=[[int(abs(x-y)<=1) for y in Q] for x in P]
    test_count=0
    for direction in (-1,1):
        N=[[M[i][j]*F(2)**(direction*(y-x)) for j,y in enumerate(Q)] for i,x in enumerate(P)]
        gram=[[sum(a*b for a,b in zip(u,v)) for v in N] for u in N]
        for k in range(1,n+1):
            sets=list(combinations(range(n),k))
            total=0
            for I in sets:
                for J in sets:
                    D=det(M,I,J)
                    shifted=det(N,I,J)
                    delta=sum(Q[j] for j in J)-sum(P[i] for i in I)
                    assert shifted==D*F(2)**(direction*delta)
                    assert abs(shifted)<=2**k*abs(D)
                    total+=shifted**2
                    test_count+=1
            assert total==sum(det(gram,I,I) for I in sets)
    return test_count

x=(-4,0,1,4,7)
y=tuple(i+1 for i in x)
assert exterior_tests(x,x)+exterior_tests(x,y)==1004
# The second mask is triangular. All diagonal shifts equal 2 in one direction.
J=tuple(range(5))
N=[[int(abs(i-j)<=1)*F(2)**(j-i) for j in y] for i in x]
assert abs(det(N,J,J))==2**5>2**4
# A rank-one matrix can acquire rank three by band truncation.
I=tuple(range(3))
assert det([[1]*3 for _ in I],I,I)==0
assert abs(det([[int(abs(i-j)<=1) for j in I] for i in I],I,I))==1
# A period of 20000 intersects the preceding same-color column interval.
assert 20000*F(1,10000)<2+F(1,10000)
print("1004 exact minor transformations, squared-norm sums and mask controls passed.")
