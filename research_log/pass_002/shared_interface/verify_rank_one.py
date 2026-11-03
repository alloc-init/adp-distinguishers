"""Finite-field audits of the explicit rank-one commutator witness.
These audits check the construction; the theorem is proved in the text note.
Python standard library only. Output goes beside this script.
"""
import argparse,json,random,time
from pathlib import Path

def rank(a,p):
    a=[list(row) for row in a]; nr=len(a); nc=len(a[0]) if nr else 0; r=0
    for c in range(nc):
        pivot=next((i for i in range(r,nr) if a[i][c]%p),None)
        if pivot is None:continue
        a[r],a[pivot]=a[pivot],a[r]; iv=pow(a[r][c]%p,-1,p)
        a[r]=[(x*iv)%p for x in a[r]]
        for i in range(r+1,nr):
            q=a[i][c]%p
            if q:a[i]=[(x-q*y)%p for x,y in zip(a[i],a[r])]
        r+=1
        if r==nr:break
    return r

def inv(a,p):
    n=len(a); b=[[(x%p) for x in row]+[int(i==j) for j in range(n)] for i,row in enumerate(a)]
    for c in range(n):
        pivot=next((i for i in range(c,n) if b[i][c]),None)
        if pivot is None:raise ValueError('singular sample')
        b[c],b[pivot]=b[pivot],b[c]; z=pow(b[c][c],-1,p);b[c]=[(x*z)%p for x in b[c]]
        for i in range(n):
            if i!=c:
                z=b[i][c];b[i]=[(x-z*y)%p for x,y in zip(b[i],b[c])]
    return [r[n:] for r in b]

def mm(a,b,p):
    bt=list(zip(*b));return [[sum(x*y for x,y in zip(r,c))%p for c in bt] for r in a]

def trans(a):return [list(r) for r in zip(*a)]
def add(a,b,p):return [[(x+y)%p for x,y in zip(r,s)] for r,s in zip(a,b)]
def outer(u,v,p):return [[x*y%p for y in v] for x in u]
def ev(poly,t,p,derivative=False):
    if derivative:return [sum(k*c*pow(t,k-1,p) for k,c in enumerate(row) if k)%p for row in poly]
    return [sum(c*pow(t,k,p) for k,c in enumerate(row))%p for row in poly]

def audit(n,p,seed,kind):
    rng=random.Random(seed);d=n+2
    if kind=='rational_normal':
        u=[[int(i==k) for k in range(n)] for i in range(n)]
        v=[[int(i==k) for k in range(n)] for i in range(n)]
    else:
        u=[[rng.randrange(p) for k in range(d+1)] for i in range(n)]
        v=[[rng.randrange(p) for k in range(d+1)] for i in range(n)]
    for attempt in range(30):
        pts=rng.sample(range(1,p),n)
        try:
            U=trans([ev(u,t,p) for t in pts]);V=trans([ev(v,t,p) for t in pts])
            Ui=inv(U,p);Vi=inv(V,p);break
        except ValueError:pass
    else:raise RuntimeError('failed to choose ordinary interpolation points')
    k=n//2; l=n-k
    F=[[mm(Ui,[[x] for x in ev(u,t,p,True)],p)[i][0] for t in pts[k:]] for i in range(k)]
    G=[[mm(Vi,[[x] for x in ev(v,t,p,True)],p)[i][0] for t in pts[k:]] for i in range(k)]
    C=[[0]*n for _ in range(n)]
    for j in range(k,n):
        f=mm(Ui,[[x] for x in ev(u,pts[j],p,True)],p)
        g=mm(Vi,[[x] for x in ev(v,pts[j],p,True)],p)
        for i in range(n):C[i][j]=(C[i][j]+f[i][0])%p;C[j][i]=(C[j][i]+g[i][0])%p
    comm=[[(int(i<k)-int(j<k))*C[i][j]%p for j in range(n)] for i in range(n)]
    rf,rg,rc=rank(F,p),rank(G,p),rank(comm,p)
    assert (rf,rg,rc)==(k,k,2*k),(n,p,seed,kind,rf,rg,rc)
    return dict(n=n,prime=p,seed=seed,kind=kind,rank_F=rf,rank_G=rg,commutator_rank=rc)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--max-n',type=int,default=12);args=ap.parse_args()
    start=time.perf_counter();out=[]
    for p in (65521,65537):
        for n in range(2,args.max_n+1):
            for kind in ('rational_normal','random_polynomial'):
                out.append(audit(n,p,1000+n,kind))
    data=dict(elapsed_seconds=time.perf_counter()-start,cases=out)
    Path(__file__).with_name('rank_one_verification.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps(dict(cases=len(out),elapsed_seconds=data['elapsed_seconds'],max_n=args.max_n)))
