"""Branch comparison by independent parity and unstructured SVD calculations."""
import numpy as np
from geometry import sky,save,edges3,response,optimum,cycle,norm,pi
from scipy.optimize import brentq
from scipy.linalg import qr
root=np.sqrt((np.sqrt(924**2+4*7056*11)-924)/(2*7056))
def leading(r):
    return (8*r**2/63+16*r**4/15, 4*r**2/(15*(1+84*r**2)))
def tri(t,r):
    return np.array([[-1.,0.,0.],[0.,t*r,0],[1.,0.,0.]])
def branches(t,r,grid):
    pts=tri(t,r)
    X,B=response(pts,edges3(),t,grid)
    D=np.exp(-1j*t*np.array([np.hypot(1,r*t),np.hypot(1,r*t),2.]))
    u=np.eye(6,dtype=complex)
    f=(u[3:]+D[:,None]*u[:3])/(1-D[:,None]**2)
    b=(u[:3]+D[:,None]*u[3:])/(1-D[:,None]**2)
    M=f-np.roll(b,1,axis=0)
    W=-cycle(pts,t)
    O=M[1]/norm(M[1])
    E=M[0]-M[2]
    E/=norm(E)
    basis=qr(np.array([W,O]).T,mode="economic")[0]
    assert norm(B@E)<1e-10 and norm(B@basis)<1e-10
    assert norm(basis.conj().T@E)<1e-11
    even=norm(X@E)**2
    odd=np.linalg.svd(X@basis,compute_uv=False)[-1]**2
    return np.array([even,odd])/t**6

def run():
    print('limiting transition',root,leading(root))
    grid=sky(14)
    vals=[]
    for t in [.1,.03,.01,.003,.001]:
        c=brentq(lambda r:np.diff(branches(t,r,grid))[0],.065,.15,xtol=5.e-13)
        print("t, crossing",t,c)
        for r in [.01,.04,.05,.08,.10,root,.12,.20,.5,1.,2.]:
            e,o=branches(t,r,grid)
            ee,oo=leading(r)
            opt,_,_,_=optimum(tri(t,r),t,grid)
            discrepancy=abs(opt/t**6/min(e,o)-1.)
            assert discrepancy<1e-6
            vals.append(dict(t=t,r=r,even=e,odd=o,even_limit=ee,odd_limit=oo,svd_min=opt/t**6,
                        independent_relative_check=discrepancy,crossing=c))
    save("transition.csv",vals)
    print("max branch vs direct relative",max(v['independent_relative_check'] for v in vals))
    assert abs(c-root)<1.e-6
    rows=[]
    for r in np.geomspace(.02,.4,90):
        e,o=leading(r)
        ev,od=branches(.01,r,grid)
        rows.append(dict(r=r,even=e,odd=o,unconstrained_parity_min=min(ev,od)))
    save("transition_plot.csv",rows)
if __name__=='__main__':run()
