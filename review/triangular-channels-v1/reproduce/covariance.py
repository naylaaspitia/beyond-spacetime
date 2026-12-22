"""Test finite positive link-noise metrics. They are illustrative covariances."""
from geometry import *
from transition import tri, leading
from scipy.linalg import solve_triangular,eigvalsh
# Limiting raw directions, up to individual phases. Order AB,BC,CA,BA,CB,AC.
E=np.array([1.,1.,-1.,1.,1.,-1.])/np.sqrt(6.)
W=np.array([-1.,-1.,-1.,1.,1.,1.])/np.sqrt(6.)
basis=np.column_stack((E,W))
def general_power(R,B,N,t):
    A=np.vstack([B[:2],B.sum(axis=0)/t])
    V=np.linalg.svd(A,full_matrices=True)[2][3:].conj().T
    # columns U satisfy U^H N U = I
    L=np.linalg.cholesky(V.conj().T@N@V)
    U=V@solve_triangular(L.conj().T,np.eye(3),lower=False)
    assert norm(U.conj().T@N@U-np.eye(3))<1e-12
    return np.linalg.svd(R@U,compute_uv=False)[-1]**2
def run():
    rows=[]
    matrices={'unit':np.eye(6),'even_quiet':np.eye(6)-.75*np.outer(E,E),
              'even_loud':np.eye(6)+np.outer(E,E),
              'mix':np.eye(6)+.35*(np.outer(E,W)+np.outer(W,E)),
              'diagonal':np.diag([.4,1.,1.2,2.,.8,1.])}
    for name,N in matrices.items():
        assert np.min(eigvalsh(N))>0
        Nd=basis.T@N@basis
        for r in [.02,.08,.10480232465913673,.14,.5]:
            value=eigvalsh(np.diag(leading(r)),Nd)[0]
            for t in [.01,.003,.001]:
                R,B=response(tri(t,r),edges3(),t,sky(14))
                estimate=general_power(R,B,N,t)/t**6
                rows.append(dict(metric=name,t=t,r=r,even_cost=Nd[0,0],odd_cost=Nd[1,1],
                    cross=Nd[0,1],measured=estimate,limit=value,relative=abs(estimate/value-1.)))
    last=max(row['relative'] for row in rows if row['t']==.001)
    print('Noise metric checks, maximum relative deviation at t=.001:',last)
    assert last<.001
    save('noise_metric.csv',rows)
if __name__=='__main__':run()
