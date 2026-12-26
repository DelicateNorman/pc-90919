"""Supplementary Gaussian and integral checks with mpmath."""
import mpmath as m
if not __debug__:raise RuntimeError("enable assertions")
m.mp.dps=100
A=m.mpf(1479)/2500
B=m.mpf(3)/10
r=m.mpf(733)/1000
s=m.mpf(34)/1000
def cost(x):
    d=m.sqrt(1-B**2*x**2)
    v=B*x/(1+d)
    H=m.log((1+d)/B)+r*v**2/2+s*v**4/4
    if x<=B:return H-r*m.chebyt(2,x/B)/2-s*m.chebyt(4,x/B)/4
    w=x/B-m.sqrt((x/B)**2-1)
    return H+m.log(w)-r*w*w/2-s*w**4/4
def integral(x):
    def f(t):
        u=B*m.cos(t)
        if x==u:return 0
        return m.log(abs((1-u*x)/(x-u)))*(1-r*m.cos(2*t)-s*m.cos(4*t))/m.pi
    nodes=[0,m.pi]
    if x<B:nodes.insert(1,m.acos(x/B))
    return m.quad(f,nodes)
for x in [0,B/2,B,m.mpf(307)/1000,A/(1+m.sqrt(1-A*A))]:
    assert abs(integral(x)-cost(x))<m.mpf('1e-43')
print("Five logarithmic-potential integrals passed.")
def test(m2):
    c=m.pi*m2; h=2/m2
    J=int(m.floor(A/h))+2
    z=[j*h for j in range(-J,J+1) if abs(j*h)<A]
    a=[m.sqrt(1-u*u)+1j*u for u in z]
    w=[m.exp(c*(m.sqrt(A*A-u*u)+v.real-1-A)/2) for u,v in zip(z,a)]
    x=[u/(1+v.real) for u,v in zip(z,a)]
    mat=m.matrix(len(z))
    norm=0
    for i,u in enumerate(a):
        for j,v in enumerate(a):
            gram=m.conj(u**m.mpf('.25'))*v**m.mpf('.25')/m.sqrt(m.conj(u)+v)
            mat[i,j]=m.sqrt(w[i]*w[j])*((1+x[i]**2)*(1+x[j]**2))**m.mpf('.25')/m.sqrt(2*(1-x[i]*x[j]))
            assert abs(gram*m.sqrt(w[i]*w[j])-mat[i,j])<m.mpf('1e-85')
            norm+=m.sqrt(u)*m.sqrt(v)*w[i]*w[j]/(u+v)
    rank=int(m.ceil(5*m2/9))
    ev=list(m.eigsy(mat,eigvals_only=True))
    assert min(ev)>0 and abs(sum(y*y for y in ev)-norm)<m.mpf('1e-80')
    err=m.sqrt(sum(y*y for y in ev[:-rank]))
    assert err<=sum(ev[:-rank])
    # Direct phase evaluation of the radial squared norm beyond threshold.
    tail=sum(m.sqrt(u)*m.sqrt(v)*wu*wv*m.exp(-c*(u+v)/2)/(u+v)
             for u,wu in zip(a,w) for v,wv in zip(a,w))
    assert tail.real>0 and abs(tail.imag)<m.mpf('1e-80')
    print("m^2",m.nstr(m2,8),"nodes",len(z),"kept",rank,
          "omitted norm",m.nstr(err,6),"radial rate",m.nstr(-m.log(abs(2*tail/norm))/m2,7))
for v in [m.mpf('16'),m.mpf('25.25'),m.mpf('36'),m.mpf('49')]:test(v)
