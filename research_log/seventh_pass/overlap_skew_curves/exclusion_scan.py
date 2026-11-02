"""Finite overlap-skew screen from exact local ranks and Hankel block bounds."""
from math import comb
from fractions import Fraction as F
from pathlib import Path
import json
HERE=Path(__file__).resolve().parent
HELPER=HERE.parent/'lie_orbit_families/overlap_audit'
SIXTH=HERE.parents[1]/'sixth_pass'
CAP=2**64;BAR=F(124437,100000)
def C(n,k):return comb(n,k)if 0<=k<=n else 0

def main():
 H={1:[1,0],2:[2,6,2,0]}
 for s in(3,4,5):
  cert=json.loads((HELPER/f'hankel_s{s}.json').read_text())
  assert all(r['pivot_stats'].get('max_numerator',1)==1 for r in cert['rows'])
  vals=[r['rank']for r in cert['rows']]
  assert cert['profile']==vals+vals[-2::-1]+[0]
  H[s]=cert['profile']
 R={}
 for N in(5,7,9,11):
  path=HELPER/f'scalar_N{N}.json'
  if path.exists():
   cert=json.loads(path.read_text())
   assert all(r['pivot_stats'].get('max_numerator',1)<=5 for r in cert['rows'])
   vals=[r['rank']for r in cert['rows']]
   assert cert['profile']==vals+vals[-2::-1]+[0]
   R[N]=cert['profile']
 alt=json.loads((SIXTH/'derivative_hankel/odd_local_profile.json').read_text())['lower_profile']
 small=json.loads((SIXTH/'derivative_hankel/small_outer.json').read_text())['results']
 rows=[];remaining=[]
 for p in range(1,33):
  m=2*p+1;d=C(m,p);alpha=C(2*p,p)
  tp=24 if p==1 else int(F(5*(p+1)*(11*p*p-20*p+6),m*(2*p-1)*(2*p-3))*d)
  q=54 if p==1 else next(r['padding_lower']for r in small if r['p']==p)if p<=6 else sum(v*C(m-15,p-j)for j,v in enumerate(alt))
  rho3=3*d if p==1 else sum(v*C(m-3,p-j)for j,v in enumerate((3,9,3,0)))
  maxn=min((30000//m-1)//2,(CAP//d-1)//2)
  active={s:sum(v*C(m-(2*s-1),p-j)for j,v in enumerate(prof))for s,prof in H.items()if 2*s-1<=m}
  dp=[0]*(maxn+1)
  for n in range(1,maxn+1):dp[n]=max(dp[n-s]+v for s,v in active.items()if s<=n)
  for n in range(1,maxn+1):
   N=2*n+1;b=N*d
   rho=max(2*dp[n],rho3+(N-3)*alpha)
   if N in R and N<=m:rho=max(rho,sum(v*C(m-N,p-j)for j,v in enumerate(R[N])))
   assert rho<=b
   Q=q+(N-3)*tp
   if p==1 and N==3:score=F(0)
   else:
    assert Q>6*b,(p,n,Q,b)
    score=F(4*(b-rho),Q-6*b)
   row=dict(p=p,n=n,N=N,size=b,coefficient_slots=m*N,rho_lower=rho,padding_lower=Q,sufficient_c=str(score),sufficient_c_float=float(score))
   rows.append(row)
   if score>BAR:remaining.append(row)
 result=dict(scope='All p>=1,n>=1 with (2p+1)(2n+1)<=30000 and (2n+1)*binom(2p+1,p)<=2^64; every actual spanning curve.', target=str(BAR), characteristic='prime greater than2^250', checked=len(rows),remaining=len(remaining),worst=max(rows,key=lambda r:F(r['sufficient_c'])), by_outer_parameter=[dict(p=p,count=sum(r['p']==p for r in rows),worst=max((r for r in rows if r['p']==p),key=lambda r:F(r['sufficient_c'])))for p in sorted({r['p']for r in rows})],remaining_rows=remaining)
 (HERE/'exclusion_scan.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({k:v for k,v in result.items()if k not in ('remaining_rows','by_outer_parameter')},indent=2))
 print('remaining',[(r['p'],r['n'],r['sufficient_c_float'])for r in remaining])
if __name__=='__main__':main()
