"""Static, reciprocal one-way links. Positive-time Fourier convention.
Results use a uniform sky measure, both tensor polarizations, and unit link norm.
"""
import numpy as np
from numpy import pi
from numpy.linalg import norm
from pathlib import Path
import csv

out=Path(__file__).resolve().parent/'results'
out.mkdir(exist_ok=True)
def save(name,rows):
    with (out/name).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def sky(m=14):
    z,w=np.polynomial.legendre.leggauss(m)
    z=np.repeat(z,2*m)
    phi=np.tile(pi*np.arange(2*m)/m,m)
    xy=np.sqrt(1-z*z)
    n=np.column_stack((xy*np.cos(phi),xy*np.sin(phi),z))
    p=np.column_stack((z*np.cos(phi),z*np.sin(phi),-xy))
    q=np.cross(n,p)
    sw=np.sqrt(np.repeat(w/(4*m),2*m))
    return n,p,q,sw

def response(r,links,k,grid):
    """Rows are direction/polarization samples, columns are links.
    R@w and B@w use the same coefficient column w (no conjugation).
    """
    a,b=np.array(links).T
    e=r[b]-r[a]
    L=norm(e,axis=1)
    d=e/L[:,None]
    n,p,q,sw=grid
    x=k*L
    mu=n@d.T
    amp=0.5j*x*np.exp(-.5j*(x+k*(n@(r[b]+r[a]).T)))*np.sinc(x*(1-mu)/(2*pi))
    u=p@d.T
    v=q@d.T
    R=np.vstack(((u*u-v*v)*amp*sw[:,None],2*u*v*amp*sw[:,None]))
    B=np.eye(len(r),dtype=complex)[:,a]*np.exp(-1j*x)-np.eye(len(r))[:,b]
    return R,B

def edges3():
    return [(0,1),(1,2),(2,0),(1,0),(2,1),(0,2)]

def verts(lens,normalize=True):
    a,b,c=map(float,lens)
    assert min(a+b-c,b+c-a,c+a-b)>0
    x=(c*c+a*a-b*b)/(2*a)
    y=np.sqrt((a+b+c)*(-a+b+c)*(a-b+c)*(a+b-c))/(2*a)
    r=np.array([[0,0,0],[a,0,0],[x,y,0]])
    r-=r.mean(axis=0)
    return r/(a*b*c)**(1/3) if normalize else r

def analytic(r):
    e=np.roll(r,-1,axis=0)-r
    L=norm(e,axis=1)
    u=(L**2)@e
    ratio=1+norm(u)**2/(15*np.prod(L)**2)
    d=e/L[:,None]
    cosines=-np.einsum('ij,ij->i',d,np.roll(d,1,axis=0))
    alt=16/15-(8/15)*np.prod(cosines)
    assert abs(ratio-alt)<1e-11
    return ratio,np.prod(L)**(1/3)

def cycle(r,k):
    L=norm(np.roll(r,-1,axis=0)-r,axis=1)
    D=np.exp(-1j*k*L)
    coeff=1/(1+D)
    return np.r_[coeff,-coeff]/(np.sqrt(2)*norm(coeff))

def optimum(r,k,grid):
    R,B=response(r,edges3(),k,grid)
    # Scale the row sum to avoid a vanishing constraint near k=0.
    A=np.vstack([B[:2],B.sum(axis=0)/k])
    U,s,Vh=np.linalg.svd(A,full_matrices=True)
    assert s[-1]>1e-11
    K=Vh[3:].conj().T
    coeff=cycle(r,k)
    assert norm(B@K)<1e-12 and norm(B@coeff)<1e-12
    # Do not form a Gram matrix before computing the smallest singular value.
    opt=np.linalg.svd(R@K,compute_uv=False)[-1]**2
    cyc=norm(R@coeff)**2
    assert opt<=cyc+1e-13*cyc+1e-21
    return opt,cyc,norm(B@coeff),norm(B@K)

def tables():
    sweep=[]
    plot=[]
    cases={'equal':[1,1,1],'near_equal':[.99,1.,1.01],'right345':[3,4,5],
           'right5_12_13':[5,12,13],'acute':[4,5,6],'obtuse':[2,3,4],
           'slender':[1,1,1.99],'flat_limit':[1,1,1.999999]}
    grid=sky(14)
    for name,ls in cases.items():
        r=verts(ls)
        C,g=analytic(r)
        for x in [1.,.5,.3,.2,.1,.05,.03,.02,.01,.005,.001]:
            opt,cyc,bres,kres=optimum(r,x/g,grid)
            factor=2016/x**6
            sweep.append(dict(shape=name,x=x,C=C,Pmin=opt,Pcycle=cyc,min_scaled=opt*factor,
                cycle_scaled=cyc*factor,relmin=opt*factor/C-1,relcycle=cyc*factor/C-1,
                laser_cycle=bres,laser_kernel=kres))
            if name!='flat_limit' and x==.01:assert abs(opt*factor/C-1)<.001
        print(name,round(C,9),*[round(sweep[i]['min_scaled'],9) for i in (-3,-2,-1)])
        if name in ['equal','right345','obtuse','slender','flat_limit']:
            for x in np.geomspace(.003,1.5,65):
                opt,cyc,_,_=optimum(r,x/g,grid)
                plot.append(dict(shape=name,x=x,C=C,min_scaled=2016*opt/x**6,cycle_scaled=2016*cyc/x**6))
    save('sweep.csv',sweep)
    save('curve.csv',plot)
    rng=np.random.default_rng(165)
    draws=[]
    for i in range(160):
        r=np.column_stack([rng.normal(size=(3,2)),np.zeros(3)])
        r-=r.mean(axis=0)
        C,g=analytic(r)
        r/=g
        L=norm(np.roll(r,-1,axis=0)-r,axis=1)
        assert 1<=C<=1.6+1e-12
        opt,cyc,_,_=optimum(r,.01,sky(12))
        val=opt*2016/.01**6
        draws.append(dict(i=i,l1=L[0],l2=L[1],l3=L[2],C=C,min_scaled=val,
            abs_relative=abs(val/C-1),cycle_scaled=cyc*2016/.01**6))
    save('random_triangles.csv',draws)
    print('160 random max rel discrepancy x=.01',max(d['abs_relative'] for d in draws))
if __name__=='__main__':tables()
