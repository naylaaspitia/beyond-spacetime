"""Exact algebra for the moments and the nearly straight isosceles expansion."""
import sympy as s
from itertools import product
from math import prod
x,y,z=s.symbols('nx ny nz',real=True)
def av(poly):
    def df(i):return prod(range(i,0,-2))
    a=0
    for deg,c in s.Poly(s.expand(poly),x,y,z).terms():
        if all(k%2==0 for k in deg):
            a+=c*s.Rational(prod(df(k-1) for k in deg),df(sum(deg)+1))
    return s.factor(a)

def check():
    a,b,c,d=s.symbols('a b c d',real=True)
    # General symmetric planar cubic, independent components xxx, xxy, xyy, yyy.
    S=s.Matrix([[a*x+b*y,b*x+c*y,0],[b*x+c*y,c*x+d*y,0],[0,0,0]])
    n=s.Matrix([x,y,z])
    P=s.eye(3)-n*n.T
    q=av(2*(S*P*S*P).trace()-(S*P).trace()**2)
    norm=a*a+3*b*b+3*c*c+d*d
    trace=(a+c)**2+(b+d)**2
    assert s.expand(q-s.Rational(4,21)*(norm-s.Rational(3,5)*trace))==0
    assert s.expand(norm-s.Rational(3,4)*trace-((a-3*c)**2+(3*b-d)**2)/4)==0
    print("Planar cubic TT sky power and trace identity verified.")
    # An arbitrary closed triangle in the plane
    vectors=[(a,b),(c,d),(-a-c,-b-d)]
    v=[u+s.I*w for u,w in vectors]
    assert s.expand(sum(i**3 for i in v)-3*prod(v))==0
    assert s.expand(sum(i**2*s.conjugate(i) for i in v)-
          sum(s.conjugate(v[i])*v[i-1]*v[i-2] for i in range(3)))==0
    # Polarization contraction for the small-angle problem.
    h,g,j=s.symbols('hxx hxy hyy',real=True)
    def sky_power(r):
        F=s.Matrix([[r.coeff(h),r.coeff(g)/2,0],[r.coeff(g)/2,r.coeff(j),0],[0,0,0]])
        return av(2*(F*P*s.conjugate(F)*P).trace()-(F*P).trace()*(s.conjugate(F)*P).trace())
    assert sky_power(x*h)==s.Rational(8,105)
    assert sky_power(g)==s.Rational(2,5)
    assert sky_power(j-h)==s.Rational(8,5)
    assert sky_power(x*g-y*h/2)==s.Rational(4,21)
    # Expand the endpoint formulas in a truncated polynomial algebra.
    # t is the dimensionless frequency. V_y = r*t.
    t,r=s.symbols('t r',real=True)
    def trunc(f,N=3):
        return sum(s.expand(f).coeff(t,i)*t**i for i in range(N+1))
    i=s.I
    def expt(p):return trunc(1+p+p**2/2+p**3/6)
    def pair(u,v,mx,my):
        # dL= (u,v), L coalesces to 1 or 2. sinc numerator is even.
        L2=trunc(u*u+v*v)
        L0=s.sqrt(L2.subs(t,0))
        L=L0+(L2-L0**2)/(2*L0)
        invL2=1/L0**2-(L2-L0**2)/L0**4
        H=trunc((u*u*h+2*u*v*g+v*v*j)*invL2)
        dot=u*x+v*y
        sinc_p=trunc(1-t**2*(L-dot)**2/24)
        sinc_b=trunc(1-t**2*(L+dot)**2/24)
        phase=expt(-i*t*(mx*x+my*y))
        S=trunc(trunc(phase*H)*trunc((sinc_p+sinc_b)*(1+t*t*L2/24))/4)
        Hc=trunc(trunc(phase*H)*trunc((sinc_p-sinc_b)*i*t*L/4))
        return S,Hc
    S1,H1=pair(s.Integer(1),r*t,-s.S.Half,r*t/2)
    S2,H2=pair(s.Integer(1),-r*t,s.S.Half,r*t/2)
    S3,H3=pair(s.Integer(-2),s.Integer(0),0,0)
    W=trunc(-H1-H2-H3)
    O=trunc(S2-S1-(H1+H2)/2,1)
    E=trunc(S1+S2-2*S3+(H2-H1)/2,2)
    assert s.expand(W-i*t**3*x*h/4)==0
    assert s.expand(O+t*(2*r*g+i*x*h/2))==0
    assert s.expand(E-t**2*(r*r*(j-h)+i*r*(x*g-y*h/2)))==0
    print("W, O, E:",W,O,E)
    p,q=s.symbols('p q',real=True)
    odd=s.factor(sky_power(s.expand((W/t**3+(p+i*q)*O/t)))*s.Rational(2,3))
    even=s.factor(sky_power(s.expand(E/t**2))*s.Rational(2,3))
    station=s.solve([s.diff(odd,p),s.diff(odd,q)],[p,q],dict=True)[0]
    assert s.simplify(station[p]-1/(2*(1+84*r*r)))==0 and station[q]==0
    value=s.factor(odd.subs(station))
    assert s.simplify(value-4*r**2/(15*(1+84*r**2)))==0
    assert s.simplify(even-8*r**2/63-16*r**4/15)==0
    print('Odd, even and difference:',value,even,s.factor(even-value))
if __name__=='__main__':check()
