"""Independent coin-first enumeration of the complete overlap-skew cap grid."""
from pathlib import Path
from math import comb
from fractions import Fraction as F
import json
ROOT=Path(__file__).resolve().parents[2]
HLP=ROOT/'seventh_pass/lie_orbit_families/overlap_audit'
SIX=ROOT/'sixth_pass/derivative_hankel'
OUT=ROOT/'seventh_pass/overlap_skew_curves'
C=lambda n,k:comb(n,k) if n>=0 and 0<=k<=n else 0
core=json.loads((SIX/'odd_local_profile.json').read_text())['lower_profile']
small={r['p']:r['padding_lower'] for r in json.loads((SIX/'small_outer.json').read_text())['results']}
local={N:json.loads((HLP/f'scalar_N{N}.json').read_text())['profile'] for N in (5,7,9,11)}
count=0;worst=None;by_p=[]
p=1
while 3*C(2*p+1,p)<=2**64 and 3*(2*p+1)<=30000:
 m=2*p+1;d=C(m,p);alpha=C(2*p,p)
 tp=24 if p==1 else F(5*(p+1)*(11*p*p-20*p+6)*d,m*(2*p-1)*(2*p-3))
 assert tp.denominator==1 if isinstance(tp,F) else True
 tp=int(tp)
 q=(54 if p==1 else small[p] if p<=6 else sum(x*C(m-15,p-j) for j,x in enumerate(core)))
 nmax=0
 while (2*nmax+3)*m<=30000 and (2*nmax+3)*d<=2**64:nmax+=1
 costs={}
 for s in range(1,6):
  t=2*s-1
  if t<=m:
   costs[s]=sum(min(s*C(t,j),s*C(t,j+1))*C(m-t,p-j) for j in range(t+1))
 best=[-10**100]*(nmax+1);parts=[None]*(nmax+1);best[0]=0;parts[0]=[]
 # Independent coin-first unbounded knapsack, not the incoming DP in runner.
 for s,v in costs.items():
  for n in range(s,nmax+1):
   candidate=best[n-s]+v
   if candidate>best[n]:best[n]=candidate;parts[n]=parts[n-s]+[s]
 pc=0
 for n in range(1,nmax+1):
  N=2*n+1;b=N*d
  rc=(9 if p==1 else 3*C(m-3,p)+9*C(m-3,p-1)+3*C(m-3,p-2))+(N-3)*alpha
  choices={'Hankel_partition':2*best[n],'Alt3_and_pairs':rc}
  if N in local and N<=m:choices['local_overlap']=sum(v*C(m-N,p-j) for j,v in enumerate(local[N]))
  rho=max(choices.values());Q=q+(N-3)*tp
  c=F(0) if p==1 and N==3 else F(4*(b-rho),Q-6*b)
  assert c<=F(124437,100000)
  count+=1;pc+=1
  if worst is None or c>F(worst['ratio']):
   worst=dict(p=p,n=n,N=N,size=b,coefficient_slots=m*N,scalar_lower=rho,padding_lower=Q,
              ratio=str(c),decimal=float(c),hankel_partition=parts[n],scalar_choices=choices)
 by_p.append(dict(p=p,count=pc,nmax=nmax));p+=1
saved=json.loads((OUT/'exclusion_scan.json').read_text())
assert count==saved['checked']==25159
assert worst['ratio']==saved['worst']['sufficient_c']=='2536269292270/2077290232701'
assert worst['p']==31 and worst['n']==6
assert [r['count'] for r in by_p]==[r['count'] for r in saved['by_outer_parameter']]
path=OUT/'independent_checks.json';out=json.loads(path.read_text());out['independent_knapsack_screen']=dict(checked=count,worst=worst,by_p=by_p);path.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(dict(checked=count,worst=worst),indent=2))
