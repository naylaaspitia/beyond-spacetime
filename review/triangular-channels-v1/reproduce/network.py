"""Check line incidence rank and optical integration for small networks."""
from geometry import *
from math import gcd
def line_rank(pts,links):
    # The vertices have integer coordinates. Exact primitive directions and line moments.
    lines={}
    for i,j in links:
        diff=pts[j]-pts[i]
        d=diff//gcd(*map(int,diff))
        key=tuple(d)+tuple(np.cross(pts[i],d))
        lines.setdefault(key,[]).append((i,j))
    rank=0
    for group in lines.values():
        components=[]
        for i,j in group:
            s={i,j}
            for c in list(components):
                if s & c:
                    s|=c
                    components.remove(c)
            components.append(s)
        rank+=sum(len(c)-1 for c in components)
    return rank

def run():
    rows=[]
    rng=np.random.default_rng(166)
    examples={
        'straight3':[[0,0,0],[1,0,0],[3,0,0]],
        'bent3':[[0,0,0],[1,1,0],[3,0,0]],
        'straight4':[[0,0,0],[1,0,0],[3,0,0],[6,0,0]],
        'square':[[0,0,0],[1,0,0],[1,1,0],[0,1,0]],
        'tetrahedron':[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],
        'crossing':[[0,0,0],[1,0,0],[2,0,0],[1,-1,0],[1,1,0]]}
    for i in range(32):
        pool=rng.choice(27,5,replace=False)
        examples['lattice_%02d'%i]=np.column_stack([pool%3,pool//3%3,pool//9])
    for name,pts in examples.items():
        pts=np.array(pts)
        links=[(i,j) for i in range(len(pts)) for j in range(len(pts)) if i!=j]
        pred=line_rank(pts,links)
        for k in [.7,pi,2*pi,7.3]:
            R,B=response(pts,links,k,sky(18))
            _,s,vh=np.linalg.svd(R,full_matrices=False)
            rank=int(np.sum(s>1e-10*s[0]))
            assert pred==rank
            kernel=vh[rank:].conj().T
            err=norm(B@kernel)
            assert err<1e-8
            rows.append(dict(example=name,k=k,links=len(links),predicted=pred,
                rank=rank,sigma_relative_min=s[rank-1]/s[0],laser_residual=err))
    save('network.csv',rows)
    print(len(rows),'ranks. Smallest retained relative singular value and largest laser residual',
          min(x['sigma_relative_min'] for x in rows),max(x['laser_residual'] for x in rows))
    # Separate integration in physical arclength parameter s (Gauss nodes on [0,1]).
    q,weights=np.polynomial.legendre.leggauss(32)
    q=(q+1)/2
    p=verts([2,3,4])
    grid=sky(9)
    n,a,b,w=grid
    worst=0.
    for k in [.01,1.,3.,10.]:
        R,_=response(p,edges3(),k,grid)
        for aidx,(i,j) in enumerate(edges3()):
            L=norm(p[j]-p[i])
            d=(p[j]-p[i])/L
            paths=p[i]+q[:,None]*(p[j]-p[i])
            phase=np.exp(-1j*k*((1-q)*L+n@paths.T))
            amp=.5j*k*L*(phase@(weights/2))*w
            z=np.r_[amp*((a@d)**2-(b@d)**2),2*amp*(a@d)*(b@d)]
            worst=max(worst,max(abs(z-R[:,aidx])))
    print('Gauss path integration max discrepancy in weighted response',worst)
    assert worst<1e-13
    # Compare discrete angular measures and rotate a triangle out of the xy plane.
    checks=[]
    for lens in [[1,1,1],[3,4,5],[2,3,4],[1,1,1.99]]:
        p=verts(lens)
        rot=np.linalg.qr(rng.normal(size=(3,3)))[0]
        for x in [.01,.1,1.]:
            p1=optimum(p,x,sky(14))[0]
            p2=optimum(p@rot,x,sky(23))[0]
            checks.append(abs(p1/p2-1))
    print('grid and rotation max relative discrepancy',max(checks))
    assert max(checks)<1e-7
if __name__=='__main__':run()
