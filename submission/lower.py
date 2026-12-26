"""Exact checks for the lower bound, using only rational arithmetic."""
from fractions import Fraction as F
from math import factorial

def atan_part(x,n):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n+1))

def exp_part(x,n):
    return sum(x**j/factorial(j) for j in range(n+1))

P, Q = F('3.14159'), F('3.14160')
# Machin identity and alternating partial sums
assert P < 16*atan_part(F(1,5),7)-4*atan_part(F(1,239),6)
assert 16*atan_part(F(1,5),6)-4*atan_part(F(1,239),7) < Q
G = F('0.916')
assert sum(F((-1)**j,(2*j+1)**2) for j in range(101)) < G
E = F('0.37')
assert E*exp_part(F(1),6)>1
L,U = 5/(2*Q),5/(2*P)
s,eps = F('0.0028'),F('0.0001')
a,b = F('1.004'),F('1.0001')
alpha,K,H = F(1,200000),500000,27000
v = 8*a*G/P**2
log_max = F('9.23')
assert 2+H*v/2 < exp_part(log_max,30)
assert (b-1)*20001 == b+1
assert (a-1)**2/2/(alpha+1/(F('0.45')*K)) > U
assert K > 2/alpha
assert b*b/(K-2/alpha) < eps
assert H*H*s > 4*K
result = P*s/U*(L-eps-b*v-s*(log_max+E))
assert result > F(1,4000)
print("Machin, Catalan, exponential, support, Fock and curvature checks passed.")
print("Lower bound rounded down to 9 places: 0.%09d" % (result*10**9//1))
