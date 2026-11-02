"""Finite overlap-skew screen from exact local ranks and Hankel block bounds."""
from math import comb
from fractions import Fraction as F
from pathlib import Path
import json
HERE=Path(__file__).resolve().parent;SIXTH=HERE.parents[2]/'sixth_pass'
CAP=2**64;BAR=F(124437,100000)
def C(n,k):return comb(n,k)if 0<=k<=n else 0

def main():
 H={1:[1,0],2:[2,6,2,0]}
 for s in(3,4,5):H[s]=json.loads((HERE/f'hankel_s{s}.json').read_text())['profile']
 R={}
 for N in(5,7,9,11):
  path=HERE/f'scalar_N{N}.json'
  if path.exists():R[N]=json.loads(path.read_text())['profile']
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
 result=dict(checked=len(rows),remaining=len(remaining),worst=max(rows,key=lambda r:F(r['sufficient_c'])),remaining_rows=remaining)
 (HERE/'finite_screen.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({k:v for k,v in result.items()if k!='remaining_rows'},indent=2))
 print('remaining',[(r['p'],r['n'],r['sufficient_c_float'])for r in remaining])
if __name__=='__main__':main()
