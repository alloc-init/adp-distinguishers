"""Exact fixed-five rank through residual projective-space BWB, p>=2.
All arithmetic exact. The proof is in plateau_joint_regimes.md.
"""
from fractions import Fraction as Q
from math import prod,factorial,comb
from itertools import combinations_with_replacement
from functools import lru_cache
from higher_plateau_check import dim,euler_ratio,gl7_correction
import time,json,argparse,sys
sys.set_int_max_str_digits(0)

@lru_cache(None)
def beta_data(p,kcategory=5):
    h=2*p+2;rows=[];total=0;singular=0
    for asc in combinations_with_replacement(range(h+1),min(5,kcategory)):
        beta=tuple(reversed(asc))+(0,)*max(0,5-kcategory)
        if kcategory==3 and beta[:2]!=(h,h):continue
        if kcategory==4 and beta[0]!=h:continue
        total+=1
        d=[beta[j]-(p+j-1) for j in range(5)]
        if 0 in d:singular+=1;continue
        ell=sum(x<0 for x in d)
        if ell>2:continue
        rows.append((beta,ell,dim(beta),prod(abs(x) for x in d)))
    return rows,total,singular

@lru_cache(None)
def rectangle_dim(k,p):
    return hook_dim((2*p+2,)*k,2*k-5)

def alpha_dim_slow(k,p,beta):
    h=2*p+2;r=2*k-5
    if k<5:
        alpha=tuple(h-beta[k-1-i] for i in range(k))
        alpha=tuple(x for x in alpha if x)
        assert len(alpha)<=r
        return dim(alpha,r)
    # Compare with h^k in rank r; only the final five rows change.
    numerator=denominator=1
    for i in range(k-5):
        for j in range(k-5,k):
            numerator*=j-i+beta[k-1-j];denominator*=j-i
    for i in range(k-5,k):
        for j in range(i+1,k):
            numerator*=j-i+beta[k-1-j]-beta[k-1-i];denominator*=j-i
        for j in range(k,r):
            numerator*=h-beta[k-1-i]+j-i;denominator*=h+j-i
    a=rectangle_dim(k,p)*numerator
    assert a%denominator==0
    return a//denominator

def hook_dim(lam,n):
    num=den=1
    heights=[sum(a>j for a in lam) for j in range(max(lam))]
    for i,a in enumerate(lam):
        for j in range(a):
            num*=n+j-i;den*=a-j+heights[j]-i-1
    assert num%den==0
    return num//den

def alpha_dim(k,p,beta):
    if k<5:return alpha_dim_slow(k,p,beta)
    h=2*p+2;num=rectangle_dim(k,p)*dim(beta);den=1
    for ell,b in enumerate(beta):
        num*=prod(range(k-ell,k-ell+b))*prod(range(h-b+ell+1,h+ell+1))
        den*=prod(range(5-ell,5-ell+b))*prod(range(h-b+k-4+ell,h+k-4+ell))
    assert num%den==0
    return num//den

def bwb_dimension(k,p,beta,ad):
    h=2*p+2;d=2*k-4;t=p+3-k
    if k>=5:
        factors=prod(range(p+4,p+k-1))**2
        factors*=prod(abs(beta[j]-(p+j-1)) for j in range(5))
    else:
        alpha=tuple(h-beta[k-1-i] for i in range(k))
        alpha=alpha[:d-1]
        factors=prod(abs(t-alpha[i]+i+1) for i in range(d-1))
    a=ad*factors;b=factorial(d-1)
    assert a%b==0
    return a//b

def scalar_epsilon(k,p):
    return Q(k*comb(2*k,k),2**k)*Q(prod(range(p+2,p+k+1)),prod(2*p+2*j+1 for j in range(1,k+1)))

def one(k,p):
    assert k>=3 and p>=2
    B=hook_dim((2*p+1,)*k+(p,),2*k+1)
    R=lambda a:prod((1-Q(a,(p+j)*(p+j+1)) for j in range(1,k+1)),start=Q(1))
    eu=(10-5*R(2)+R(6))*B;assert eu.denominator==1
    rows,total,singular=beta_data(p,min(k,5));hs=[0,0,0]
    for beta,ell,bd,pr in rows:
        ad=alpha_dim(k,p,beta)
        hs[ell]+=bd*bwb_dimension(k,p,beta,ad)
    tau=int(eu)-hs[0]+hs[1]-hs[2]
    if k==3:assert hs==[0,0,gl7_correction(p)]
    eps=scalar_epsilon(k,p);surp=Q(tau,B)-6
    return dict(k=k,p=p,psi=B,tau=tau,homology=hs,beta_count=total,nonsingular_relevant=len(rows),
                epsilon=str(eps),epsilon_float=float(eps),surplus=str(surp),surplus_float=float(surp),
                quadratic_ratio=str(surp/eps**2),quadratic_ratio_float=float(surp/eps**2),
                euler_surplus=float(eu/B-6),homology_correction_ratio=float(Q(-hs[0]+hs[1]-hs[2],B)))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--p',type=int,default=2);ap.add_argument('--k',type=int,nargs='+',default=[3,4,5,6,8,10]);args=ap.parse_args()
    st=time.perf_counter();rows=[]
    for k in args.k:
        t=time.perf_counter();row=one(k,args.p);row['seconds']=time.perf_counter()-t;rows.append(row)
        print(json.dumps({a:row[a] for a in ['k','p','beta_count','nonsingular_relevant','epsilon_float','surplus_float','quadratic_ratio_float','homology_correction_ratio','seconds']}),flush=True)
    out=dict(p=args.p,seconds=time.perf_counter()-st,rows=rows)
    dest='research_log/second_pass/young_and_stacked/plateau_joint_p'+str(args.p)+'_k'+str(max(args.k))+'.json'
    with open(dest,'w') as f:json.dump(out,f,indent=2)
