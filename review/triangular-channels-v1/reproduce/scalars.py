"""All-sky responses of the specified normalized circulation to scalar templates.
A numerically stable difference of sinc functions, plus a separate direct-link test.
"""
import numpy as np
from scipy.optimize import brentq
from geometry import sky, verts, analytic, save, cycle, edges3
from algebra import av, x, y, z
import sympy as s

alpha0=np.degrees(np.arccos((1-3/np.sqrt(5))/2))
def iso(angle):
    return verts([1,1,2*np.sin(np.radians(angle)/2)])

def limiting(q):
    return np.array([[1+13*q/27,-1+5*q/9],[-1+5*q/9,1+q]])

def symbolic():
    # The full planar symmetric cubic with four independent coefficients.
    a,b,c,d=s.symbols('a b c d',real=True)
    norm=a*a+3*b*b+3*c*c+d*d
    v2=(a+c)**2+(b+d)**2
    T=a*x**3+3*b*x**2*y+3*c*x*y**2+d*y**3
    V=(a+c)*x+(b+d)*y
    assert s.expand(av(T**2)-(6*norm+9*v2)/105)==0
    assert s.expand(av(T*V)-v2/5)==0
    assert s.expand(av(V**2)-v2/3)==0
    # g^6 written via the spin-3 part of T
    g6=(4*norm-3*v2)/9
    patterns=[V-T,T]
    G=s.Matrix(2,2,lambda i,j:av(patterns[i]*patterns[j])*s.Rational(6720,864))
    q=s.symbols('Q',real=True)
    K=s.Matrix(limiting(q).tolist())
    assert all(s.simplify(a0)==0 for a0 in G-g6*K.subs(q,v2/g6))
    assert s.simplify(K.det()-14*q*(15+q)/81)==0
    assert K[0,1].subs(q,s.Rational(9,5))==0
    print('Scalar moments and determinant verified',s.factor(K.det()))

class Quadrature:
    def __init__(self,m,angular_bias=0.0):
        self.n,_,_,self.sw=sky(m)
        # Optional normalized anisotropy around the normal to the triangle.
        self.sw=self.sw*np.sqrt(1+angular_bias*(3*self.n[:,2]**2-1)/2)
        assert abs(self.sw@self.sw-1)<1.e-13
        self.u,self.wt=np.polynomial.legendre.leggauss(12)
        self.u=(1+self.u)/2
    def evaluate(self,r,k):
        e=np.roll(r,-1,axis=0)-r
        L=np.linalg.norm(e,axis=1)
        X=k*L
        mu=self.n@(e/L[:,None]).T
        mid=r+e/2
        C=np.cos(X/2)
        # Integral 2 int_0^1 sin(u X/2) sin(u X mu/2) du.
        delta=np.sum(self.wt*np.sin(self.u*X[:,None]/2)*
                     np.sin(self.u*X[:,None]*mu[:,:,None]/2),axis=2)
        w2=np.sum(1/(2*C*C))
        A=(-.25j*X/C)*delta*np.exp(-1j*k*(self.n@mid.T))/np.sqrt(w2)
        patterns=np.column_stack([np.sum((1-mu**2)*A,axis=1),np.sum(mu**2*A,axis=1)])
        return self.sw[:,None]*patterns
    def gram(self,r,k):
        A=self.evaluate(r,k)
        G=A.conj().T@A*6720/k**6  # g = 1
        assert np.max(abs(G.imag))<1e-12
        return G.real
    def direct(self,r,k):
        # Construct all six links instead of forming their antisymmetric difference.
        i,j=np.array(edges3()).T
        e=r[j]-r[i]
        L=np.linalg.norm(e,axis=1)
        mu=self.n@(e/L[:,None]).T
        X=k*L
        A=.5j*X*np.exp(-.5j*(X+k*(self.n@(r[i]+r[j]).T)))*np.sinc(X*(1-mu)/(2*np.pi))
        return self.sw[:,None]*np.column_stack([((1-mu**2)*A)@(-cycle(r,k)),(mu**2*A)@(-cycle(r,k))])
    def crossing(self,k):
        return brentq(lambda a:self.gram(iso(a),k)[0,1],80.,118.,xtol=1e-12)

def corr(G):
    return G[0,1]/np.sqrt(G[0,0]*G[1,1])
def run():
    symbolic()
    grids=[Quadrature(10),Quadrature(18),Quadrature(26)]
    standard=grids[1]
    tilted=Quadrature(18,1.)
    rows=[]
    for angle in [40.,60.,80.,90.,alpha0,105.,120.,145.]:
        pts=iso(angle)
        Q=15*(analytic(pts)[0]-1)
        assert abs((1-2*np.cos(np.radians(angle)))**2-Q)<1e-12
        K=limiting(Q)
        for k in [1.e-5,.001,.01,.1,.5,1.]:
            G=standard.gram(pts,k)
            error=np.max(abs(G-K))
            if k<.01:assert error<10*k*k
            direct_error=''
            if k>=.01:
                reference=standard.evaluate(pts,k)
                direct_error=np.linalg.norm(reference-standard.direct(pts,k))/np.linalg.norm(reference)
                assert direct_error<1e-8
            rows.append(dict(angle_deg=angle,x=k,Q=Q,BB=G[0,0],BL=G[0,1],LL=G[1,1],rho=corr(G),
                       rho_leading=corr(K),max_entry_error=error,direct_relative=direct_error))
    save('scalar_checks.csv',rows)
    print('Largest relative direct-link discrepancy',max(v['direct_relative'] or 0 for v in rows))
    cross=[]
    for k in [1e-5,.001,.01,.03,.1,.3,.5,1.]:
        aa=[q.crossing(k) for q in grids]
        p=iso(aa[1])
        v=standard.gram(p,k)
        changed=tilted.crossing(k)
        assert abs(corr(v))<1.e-12 and v[0,0]>0 and v[1,1]>0
        assert np.ptp(aa)<1.e-8
        assert abs(aa[1]-alpha0)<10*k*k
        cross.append(dict(x=k,apex_m10=aa[0],apex_m18=aa[1],apex_m26=aa[2],limiting_deg=alpha0,
                    shift_over_x2=(aa[1]-alpha0)/k**2,
                    BB=v[0,0],BL=v[0,1],LL=v[1,1],anisotropic_deg=changed,
                    anisotropic_at_uniform_apex=corr(tilted.gram(p,k))))
        print('x, uniform root, weighted root',k,aa[1],changed)
    save('scalar_angles.csv',cross)
    # Generic scalene shapes, normalized to g=1.
    rng=np.random.default_rng(169)
    extras=[]
    for idx in range(50):
        pts=np.column_stack((rng.normal(size=(3,2)),np.zeros(3)))
        factor,g=analytic(pts)
        pts=pts/g
        Q=15*(factor-1)
        k=1.e-4
        G=standard.gram(pts,k)
        err=np.max(abs(G-limiting(Q)))
        extras.append(dict(index=idx,Q=Q,x=k,entry_error=err,det=np.linalg.det(G),
                          det_leading=14*Q*(15+Q)/81))
        assert np.linalg.det(G)>0 and err<1.e-5
    save('scalar_random.csv',extras)
    print('Max entry error in scaled matrix, random triangles',max(v['entry_error'] for v in extras))
if __name__=='__main__':run()
