"""Quadratic hook-Pieri stacks Q,u -> sum Qij ei tensor(ej wedge u)."""
from itertools import combinations,combinations_with_replacement
from math import comb
import numpy as np
import argparse,time,json
from probe import rank,wedge

def setup(n,p):
    U=list(combinations(range(n),p));J=list(combinations(range(n),p+1));Jpos={a:i for i,a in enumerate(J)}
    raw=[(i,j) for i in range(n) for j in J]
    removed={(min(K),tuple(x for x in K if x!=min(K))) for K in combinations(range(n),p+2)}
    rows=[a for a in raw if a not in removed];rpos={x:i for i,x in enumerate(rows)}
    entries=[]
    for col,I in enumerate(U):
        for j in range(n):
            if j in I:continue
            jj=tuple(sorted((j,)+I));sign=(-1)**sum(x<j for x in I)
            for i in range(n):
                if (i,jj) in rpos:entries.append((rpos[i,jj],col,i,j,sign))
    return U,rows,entries

def mult(q,entries,b,m):
    s,n,_=q.shape;T=np.zeros((b,s*m),dtype=np.int64)
    for w in range(s):
        for row,col,i,j,sign in entries:T[row,w*m+col]+=sign*q[w,i,j]
    return T

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--n',type=int,default=6);ap.add_argument('--p',type=int,default=2);ap.add_argument('--prime',type=int,default=65521);ap.add_argument('--seed',type=int,default=2701);args=ap.parse_args()
    st=time.perf_counter();n,p=args.n,args.p;U,R,entries=setup(n,p);m,b=len(U),len(R);assert b%m==0;s=b//m
    rng=np.random.default_rng(args.seed);q=rng.integers(0,args.prime,size=(6,s,n,n),dtype=np.int64)
    for a in range(6):
        for i in range(n):
            for j in range(i):q[a,:,i,j]=q[a,:,j,i]
    T=[mult(x,entries,b,m) for x in q]
    rho=rank(T[0],args.prime)
    maskq=np.zeros((s,n,n),dtype=np.int64);maskq[0,0,0]=1;X=mult(maskq,entries,b,m)
    r=rank(X,args.prime)
    gate=rank(np.block([[X,T[0]],[np.zeros_like(X),X]]),args.prime)
    t=time.perf_counter();K=sum((np.kron(W,Xi) for W,Xi in zip(wedge(),T[1:])),start=np.zeros((10*b,10*b),dtype=np.int64))%args.prime
    tau=rank(K,args.prime)
    out=dict(n=n,p=p,s=s,psi=b,source_component=m,curve_rank=r,curve_rank_formula=comb(n-1,p),rho=rho,gate=gate,tau=tau,
             gate_over_psi=gate/b,tau_over_psi=tau/b,required_ratio=4*(b-gate)/(tau-6*b) if tau!=6*b else None,
             rank_seconds=time.perf_counter()-t,total_seconds=time.perf_counter()-st,prime=args.prime,seed=args.seed,
             scope='Sampled modular ranks are lower bounds; ψ=B by irreducible balance.')
    with open(f'research_log/second_pass/quadratic_stacks/hook_n{n}_p{p}_prime{args.prime}.json','w') as f:json.dump(out,f,indent=2)
    print(json.dumps(out,indent=2),flush=True)
