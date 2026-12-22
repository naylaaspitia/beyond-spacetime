"""Independent endpoint-difference implementation with 60 decimal digits.
Uses high precision on finite angular grids, not an exact sky integral.
"""
import mpmath as m
from pathlib import Path
import csv
m.mp.dps=60
I=m.j
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def grid(N):
    Z,W=m.gauss_quadrature(N,'legendre')
    for z,weight in zip(Z,W):
        s=m.sqrt(1-z*z)
        for j in range(2*N):
            x=m.cospi((m.mpf(j)+m.mpf('.137'))/N)
            y=m.sinpi((m.mpf(j)+m.mpf('.137'))/N)
            yield (s*x,s*y),(z*x,z*y),(-y,x),weight/(4*N)
def power(t,V,G):
    edges=[(0,1),(1,2),(2,0),(1,0),(2,1),(0,2)]
    off=[sub(V[b],V[a]) for a,b in edges]
    lens=[m.sqrt(dot(e,e)) for e in off]
    dirs=[tuple(q/l for q in d) for l,d in zip(lens,off)]
    D=[m.exp(-I*t*l) for l in lens]
    # The arm-calibrated vertex differences span the three laser-free channels here.
    M=m.matrix(6,3)
    for i in range(3):
        j=(i+2)%3
        M[i,i]=D[i]/(1-D[i]**2)
        M[i+3,i]=1/(1-D[i]**2)
        M[j,i]=-1/(1-D[j]**2)
        M[j+3,i]=-D[j]/(1-D[j]**2)
    L=m.cholesky(M.H*M)
    U=M*(L.H**-1)
    K=m.matrix(3,3)
    for n,p,q,w in G:
        a=[m.exp(-I*t*dot(n,v)) for v in V]
        R=m.matrix(2,6)
        for l,(u,v) in enumerate(edges):
            d=dirs[l]
            val=(a[v]-D[l]*a[u])/(2*(1-dot(n,d)))
            f,g=dot(p,d),dot(q,d)
            R[0,l]=val*(f*f-g*g)
            R[1,l]=val*2*f*g
        Y=R*U
        K+=w*Y.H*Y
    return m.eighe(K,eigvals_only=True)[0]/t**6

def cases():
    base=Path(__file__).resolve().parent/'results'
    rows=[]
    ref={}
    with (base/'transition.csv').open() as f:
        for r in csv.DictReader(f): ref[float(r['t']),float(r['r'])]=float(r['svd_min'])
    for N in (8,12):
        G=list(grid(N))
        for ts,rs in [('.01','.05'),('.001','.05'),('.001','.2'),('1e-6','.05'),('1e-6','.2')]:
            t=m.mpf(ts)
            r=m.mpf(rs)
            value=power(t,[(-1,0),(0,r*t),(1,0)],G)
            theory=min(8*r**2/63+16*r**4/15,4*r**2/(15*(1+84*r**2)))
            diff=(value/theory-1)
            assert abs(diff)<t*t
            if float(t)>=.001:
                assert abs(ref[float(t),float(r)]/value-1)<1e-6
            rows.append([N,ts,rs,m.nstr(value,30),m.nstr(theory,27),m.nstr(diff,9)])
        t=m.mpf('1e-5')
        value=power(t,[(0,0),(3,0),(3,4)],G)
        theory=m.mpf(60)**2/2016*16/15
        assert abs(value/theory-1)<1e-8
        rows.append([N,'1e-5','3-4-5',m.nstr(value,30),m.nstr(theory,27),m.nstr(value/theory-1,9)])
    with (base/'precise.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['m','t','case_r','power_over_t6','limit','relative_difference'])
        w.writerows(rows)
    print('60-digit endpoint cross-check. Last six',rows[-6:])
if __name__=='__main__':cases()
