from itertools import combinations
from math import comb
import numpy as np

MOD=65521

def wedge(n,p):
    ins=list(combinations(range(n),p)); outs=list(combinations(range(n),p+1))
    oi={a:j for j,a in enumerate(outs)}
    ans=[]
    for i in range(n):
        a=np.zeros((len(outs),len(ins)),dtype=np.int64)
        for j,I in enumerate(ins):
            if i not in I:
                a[oi[tuple(sorted((i,)+I))],j]=(-1)**sum(x<i for x in I)
        ans.append(a)
    return ans,ins,outs

def rank(a):
    a=np.array(a,dtype=np.int64,copy=True)%MOD
    m,n=a.shape; k=0
    for j in range(n):
        ix=np.flatnonzero(a[k:,j])
        if not len(ix):continue
        q=k+int(ix[0]); a[[k,q]]=a[[q,k]]
        a[k,j:]=(a[k,j:]*pow(int(a[k,j]),-1,MOD))%MOD
        if k+1<m:
            active=np.flatnonzero(a[k+1:,j])+k+1
            a[active,j:]=(a[active,j:]-a[active,j,None]*a[k,j:][None,:])%MOD
        k+=1
        if k==m:break
    return k

def base(p):
    n=2*p+1
    W,ins,outs=wedge(n,p)
    ci=[i for i,I in enumerate(ins) if 0 not in I]+[i for i,I in enumerate(ins) if 0 in I]
    ri=[i for i,I in enumerate(outs) if 0 in I]+[i for i,I in enumerate(outs) if 0 not in I]
    W=[a[np.ix_(ri,ci)] for a in W]
    rho=comb(2*p,p); b=comb(n,p); d=b-rho
    assert np.array_equal(W[0],np.diag([1]*rho+[0]*d))
    return W,rho,d

def bridge(p):
    W,r0,d=base(p); b=r0+d; rr=2*r0+d
    ts=[]
    for side in range(2):
        for w in W:
            t=np.zeros((2*b,2*b),dtype=np.int64)
            t[side*b:(side+1)*b,side*b:(side+1)*b]=w
            ts.append(t)
    h=np.zeros((2*b,2*b),dtype=np.int64)
    h[r0:b,b+r0:2*b]=np.eye(d,dtype=np.int64)
    ts.append(h)
    ri=list(range(r0))+list(range(b,b+r0))+list(range(r0,b))+list(range(b+r0,2*b))
    ci=list(range(r0))+list(range(b,b+r0))+list(range(b+r0,2*b))+list(range(r0,b))
    ts=[t[np.ix_(ri,ci)] for t in ts]
    m=ts[0]+ts[len(W)]+ts[-1]
    assert np.array_equal(m,np.diag([1]*rr+[0]*d))
    for t in ts:
        assert not t[rr:,rr:].any()
        for z in ts:
            assert not (t[rr:,:rr]@z[:rr,rr:]).any()
    return ts,rr,d,b

def probe(p,seed=20261031):
    ts,rr,d,b0=bridge(p)
    rng=np.random.default_rng(seed)
    ys=[sum((int(c)*t for c,t in zip(rng.integers(0,101,len(ts)),ts)),np.zeros_like(ts[0]))%MOD for _ in range(4)]
    aa=[y[:rr,:rr] for y in ys];bb=[y[:rr,rr:] for y in ys];cc=[y[rr:,:rr] for y in ys]
    w1,_,_=wedge(4,1);w2,_,_=wedge(4,2)
    ext=lambda ww,xx:sum((np.kron(w,x) for w,x in zip(ww,xx)))%MOD
    a1,a2=ext(w1,aa),ext(w2,aa)
    b1,b2=ext(w1,bb),ext(w2,bb)
    c1,c2=ext(w1,cc),ext(w2,cc)
    aa2=(a2@a1)%MOD;ab=(a2@b1)%MOD;ca=(c2@a1)%MOD
    assert not ((c2@b1)%MOD).any()
    F=np.vstack((c1,ca));G=np.hstack((b2,ab))
    residual=np.block([[aa2,G],[F,np.zeros((len(F),G.shape[1]),dtype=np.int64)]])
    rb,rc,rf,rg,rs=map(rank,(b2,c1,F,G,residual))
    vals=dict(p=p,b0=b0,b=2*b0,rho=rr,Delta=d,child_B=rb,child_C=rc,e_AB=rg-rb,e_CA=rf-rc,e_AA=rs-rf-rg,eps=rs-rb-rc,tau=6*rr+rs)
    vals['eps_over_Delta']=vals['eps']/d
    vals['tau_surplus']=vals['tau']-6*vals['b']
    print(vals,flush=True)
    return vals

if __name__=='__main__':
    import sys,json
    ps=list(map(int,sys.argv[1:])) or [1,2,3]
    out=[probe(p) for p in ps]
    with open('research/coupled_rank_bounds/bridge_results.json','w') as f: json.dump(out,f,indent=2)
