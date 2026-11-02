"""Small exact modular probes for stacked quadratic multiplication.
Sampled ranks are lower bounds; separate algebra supplies ψ and scalar upper bounds.
"""
from itertools import combinations_with_replacement,combinations
from math import comb
import numpy as np
import argparse,time,json

def rank(A,p):
    a=A.copy()%p;r=0;nr,nc=a.shape
    for j in range(nc):
        hit=np.flatnonzero(a[r:,j])
        if not len(hit):continue
        i=r+int(hit[0]);a[[r,i],j:]=a[[i,r],j:]
        a[r,j:]=a[r,j:]*pow(int(a[r,j]),-1,p)%p
        active=np.flatnonzero(a[r+1:,j])+r+1
        if len(active):
            fac=a[active,j].copy()
            a[active,j:]=(a[active,j:]-fac[:,None]*a[r,j:])%p
        r+=1
        if r==nr:break
    return r

def setup(n):
    U=list(combinations_with_replacement(range(n),2));B=list(combinations_with_replacement(range(n),4));pos={x:i for i,x in enumerate(B)}
    table=np.array([[pos[tuple(sorted(a+b))] for b in U] for a in U])
    return U,B,table

def mult(q,table,b):
    s,m=q.shape;T=np.zeros((b,s*m),dtype=np.int64)
    for j in range(s):
        for a in range(m):T[table[a],j*m+a]=q[j]
    return T

def wedge():
    a=list(combinations(range(5),2));b=list(combinations(range(5),3));pos={v:i for i,v in enumerate(b)};out=[]
    for e in range(5):
        W=np.zeros((10,10),dtype=np.int64)
        for i,I in enumerate(a):
            if e not in I:W[pos[tuple(sorted((e,)+I))],i]=(-1)**sum(j<e for j in I)
        out.append(W)
    return out

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--n',type=int,default=6);ap.add_argument('--s',type=int);ap.add_argument('--prime',type=int,default=65521);ap.add_argument('--seed',type=int,default=2701);args=ap.parse_args()
    st=time.perf_counter();U,V,table=setup(args.n);m,b=len(U),len(V)
    s=args.s or b//m
    if args.s is None:assert b%m==0
    rng=np.random.default_rng(args.seed);q=rng.integers(0,args.prime,size=(6,s,m),dtype=np.int64)
    T=[mult(x,table,b) for x in q]
    rho=rank(T[0],args.prime)
    quotient=[i for i,mon in enumerate(V) if mon.count(0)<2]
    g=2*m+rank(T[0][quotient,m:],args.prime)
    t=time.perf_counter();K=sum((np.kron(W,X) for W,X in zip(wedge(),T[1:])),start=np.zeros((10*b,10*s*m),dtype=np.int64))%args.prime
    tau=rank(K,args.prime);kt=time.perf_counter()-t
    psi=min(b,s*m);num=4*(psi-g);den=tau-6*psi
    out=dict(n=args.n,s=s,m=m,rows=b,columns=s*m,prime=args.prime,seed=args.seed,rho=rho,curve_rank=m,gate=g,tau=tau,psi=psi,
             scalar_koszul_upper=s*m-comb(s,2),tau_over_psi=tau/psi,gate_over_psi=g/psi,required_ratio=(num/den if den else None),
             matrix_shape=list(K.shape),rank_seconds=kt,total_seconds=time.perf_counter()-st,
             scope='Modular sample lower bounds; generic equality not inferred without algebraic upper bounds.')
    with open(f'research_log/second_pass/quadratic_stacks/n{args.n}_s{s}_p{args.prime}.json','w') as f:json.dump(out,f,indent=2)
    print(json.dumps(out,indent=2),flush=True)
