"""A leading ambiguity for stochastic powers and its next-order lifting."""
import sympy as sp
from algebra import x,y,z,av
import numpy as np
from scalars import Quadrature
from geometry import response,edges3,cycle,verts,sky,save

R=sp.Rational

def exact(side):
    s=side
    a=1/(2*s**2)
    h=sp.sqrt(s*s-a*a)
    p=[sp.Matrix([-a,0]),sp.Matrix([0,h]),sp.Matrix([a,0])]
    e=[p[i-2]-p[i] for i in range(3)]
    mid=[(p[i-2]+p[i])/2 for i in range(3)]
    L=[v.dot(v) for v in e]
    n=sp.Matrix([x,y])
    u=[v.dot(n) for v in e]
    b=[(4*l-v**2)/40 for v,l in zip(u,L)]
    q=(1/s**6-1)**2
    B=1+13*q/27
    H=1+q
    leading=0
    correction=0
    for i in range(3):
        for j in range(3):
            r,s0=u[i],u[j]
            K=(2*(e[i].dot(e[j])-r*s0)**2-7*(L[i]-r**2)*(L[j]-s0**2)+R(8,3)*r**2*s0**2)
            term=r*s0*K
            leading+=term
            correction+=term*(b[i]+b[j]-((mid[i]-mid[j]).dot(n))**2/2-sum(L)/12)
    assert av(leading)==0
    coeff=sp.factor(R(70,9)*av(correction))
    return [coeff,B,H]

def full(s,k,angular):
    pts=verts([s,s,1/s**2])
    G=angular.gram(pts,k)
    rt,_=response(pts,edges3(),k,sky(18))
    T=np.linalg.norm(rt@cycle(pts,k))**2*6720/k**6
    return [T,G[0,0],G[1,1]]

def run():
    s=sp.symbols('s',positive=True)
    c=-(1856*s**18-5664*s**12+3128*s**6-307)/(4860*s**16)
    assert sp.simplify(exact(s)[0]-c)==0
    print('Isosceles contrast coefficient C(s)',c)
    sides=[R(1),sp.root(2,6),sp.root(R(2,3),6)]
    M=sp.Matrix([exact(s) for s in sides])
    v=sp.factor(M.det())
    assert sp.simplify(v-R(7,54)*(M[2,0]-M[1,0]))==0 and abs(float(v))>.001
    print('Exact [next order contrast, leading B, leading L]',M)
    print('Determinant coefficient',v,float(v))
    g=Quadrature(18)
    rows=[]
    for k in [.3,.1,.05,.03,.02,.01,.005]:
        mat=np.array([full(float(s),k,g) for s in sides])
        diff=mat@np.array([1,-6,8/3])
        det=np.linalg.det(mat)/k**2
        sv=np.linalg.svd(mat,compute_uv=False)
        print('x, det/x^2, condition number, max contrast deviation',
              k,det,sv[0]/sv[2],max(abs(diff/k**2-np.array(M[:,0],dtype=float).ravel())))
        for s,vals,gap,c in zip(sides,mat,diff,M[:,0]):
            rows.append(dict(x=k,s=float(s),tensor=vals[0],breathing=vals[1],longitudinal=vals[2],
                         contrast=gap,contrast_over_x2=gap/k**2,contrast_limit=float(c),
                         det_over_x2=det,det_limit=float(v),condition=sv[0]/sv[2]))
        if k==.01: assert abs(det/float(v)-1)<.001
    save('mixtures.csv',rows)
if __name__=='__main__':run()
