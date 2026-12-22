"""Separate implementation of the three-power test, using endpoint differences."""
import mpmath as m
from precise import dot, sub, grid, I
from geometry import save
m.mp.dps=60
def compute(s,x,G):
    a=1/(2*s*s)
    h=m.sqrt(s*s-a*a)
    P=[(-a,0),(0,h),(a,0)]
    edges=[(0,1),(1,2),(2,0),(1,0),(2,1),(0,2)]
    v=[sub(P[j],P[i]) for i,j in edges]
    l=[m.sqrt(dot(w,w)) for w in v]
    d=[tuple(z/L for z in v0) for v0,L in zip(v,l)]
    D=[m.exp(-I*x*L) for L in l]
    C=[(-1 if index<3 else 1)/(1+delay) for index,delay in enumerate(D)]
    link2=sum(abs(z)**2 for z in C)
    out=[m.mpf(0)]*3
    for n,p,q,weight in G:
        E=[m.exp(-I*x*dot(n,point)) for point in P]
        ss=[m.mpc(0)]*4
        for j,(u,w) in enumerate(edges):
            mu=dot(n,d[j])
            amplitude=C[j]*(E[w]-D[j]*E[u])/(2*(1-mu))
            c,b=dot(d[j],p),dot(d[j],q)
            polar=[c*c-b*b,2*c*b,c*c+b*b,mu**2]
            for a0 in range(4):
                ss[a0]+=amplitude*polar[a0]
        out[0]+=weight*(abs(ss[0])**2+abs(ss[1])**2)
        out[1]+=weight*abs(ss[2])**2
        out[2]+=weight*abs(ss[3])**2
    return [u*6720/link2/x**6 for u in out]

def run():
    arr=[]
    coef=7*m.root(2,3)*(5105*m.root(9,3)-5577)/6298560
    for size in (8,12):
        mesh=list(grid(size))
        for t in ('.01','1e-4','1e-6'):
            x=m.mpf(t)
            result=m.matrix([compute(l,x,mesh) for l in (m.mpf(1),m.root(2,6),m.root(m.mpf(2)/3,6))])
            value=m.det(result)/x**2
            rel=value/coef-1
            print('60-digit three-power check',size,t,m.nstr(value,22),m.nstr(rel,8))
            assert abs(rel)<x*x
            for index in range(3):
                first=result[index,0]+8*result[index,2]/3
                second=6*result[index,1]
                relative_ppm=10**6*(first/second-1)
                halfwidth=10**6*abs(first-second)/(first+second)
                if t=='.01':
                    assert halfwidth<2
                    assert abs(relative_ppm-[3.385,.896,1.706][index])<.0005
                arr.append(dict(case_gap_ppm=m.nstr(relative_ppm,15),overlap_halfwidth_ppm=m.nstr(halfwidth,15),m=size,x=t,shape=index+1,tensor=m.nstr(result[index,0],30),
                          breathing=m.nstr(result[index,1],30),longitudinal=m.nstr(result[index,2],30),
                          det_over_x2=m.nstr(value,24),det_limit=m.nstr(coef,24),relative_error=m.nstr(rel,13)))
    save('mixture_precision.csv',arr)
if __name__=='__main__':run()
