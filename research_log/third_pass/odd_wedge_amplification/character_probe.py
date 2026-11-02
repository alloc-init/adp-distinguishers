"""Graded Kostant formula; identification proved in amplification_derivation.md."""
import sys
sys.path.insert(0,'research_log/second_pass/young_and_stacked')
from higher_plateau_check import dim
from plateau_exact_joint import hook_dim
from plateau_reverse_limit import one as plateau_limit
from itertools import combinations_with_replacement
from fractions import Fraction as Q
from math import comb
import time,json

def one(p):
 m=2*p+1;B=comb(m,p);den=B*2**(5*m);hs=[];weighted_hs=[];count=0;s=5*m
 for j in range(3):
  v=p+j-2;H=0;WH=0
  if v<0:hs.append(0);weighted_hs.append(0);continue
  for hi in combinations_with_replacement(range(v,m+1),j):
   hi=tuple(reversed(hi))
   for lo in combinations_with_replacement(range(v+1),5-j):
    lo=tuple(reversed(lo));lam=hi+(v,)+lo
    mu=tuple(a+1 for a in hi)+lo
    lt=tuple(sum(a>col for a in lam) for col in range(m))
    term=dim(mu,5)*hook_dim(lt,m) if any(lt) else dim(mu,5)
    H+=term
    J=5*m+2-sum(mu)
    f=(s*s-1)//2+2*(J-(s-1)//2)**2
    WH+=term*f
    count+=1
  hs.append(H);weighted_hs.append(WH)
 corr=Q(-hs[0]+hs[1]-hs[2],den)
 old=Q(plateau_limit(p)['correction']) if p>=2 else None
 eu=10-5*Q(comb(m,p-1),B)+Q(comb(m,p-2),B) if p>=2 else 10-5*Q(comb(m,p-1),B)
 eps=Q(B,2**m);tau=eu+corr
 ew=5*Q(p,p+2)*(Q(s*(s+1),2)+4)-Q(p*(p-1),(p+2)*(p+3))*(Q(s*(s+1),2)+12)
 weighted_kernel=ew+Q(weighted_hs[0]-weighted_hs[1]+weighted_hs[2],den)
 return dict(p=p,m=m,count=count,homology=hs,weighted_homology=weighted_hs,weighted_kernel=str(weighted_kernel),den=den,correction=str(corr),old_correction=str(old),equal=(old==corr),rho_ratio=str(1-eps),tau_ratio=str(tau),required_c=str(4*eps/(tau-6)),required_c_float=float(4*eps/(tau-6)))

if __name__=='__main__':
 st=time.perf_counter();rows=[]
 for p in range(1,7):
  r=one(p);rows.append(r);print(r,flush=True)
 out=dict(seconds=time.perf_counter()-st,scope='Exact graded character calculation using the audited actual cohomology-map identification.',rows=rows)
 with open('research_log/third_pass/odd_wedge_amplification/character_probe.json','w') as f:json.dump(out,f,indent=2)
