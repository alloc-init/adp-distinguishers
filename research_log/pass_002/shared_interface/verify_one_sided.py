"""Audit one-sided theorem where C is scalar-singular but full nc rank.
C(t) is a direct sum of 3-by-3 alternating spaces evaluated at (1,t,t^2).
B(t) is rank-one Hankel. All tools are Python standard library.
"""
import json,random,time
from pathlib import Path
from verify_rank_one import rank,mm,trans,outer,add

def ccurve(n,t,p):
 C=[[0]*n for _ in range(n)]
 for k in range(0,n,3):
  C[k][k+1]=1;C[k+1][k]=-1%p
  C[k][k+2]=t;C[k+2][k]=-t%p
  C[k+1][k+2]=t*t%p;C[k+2][k+1]=-t*t%p
 return C

def weighted_curve(n,pts,weights,p,which):
 A=[[0]*n for _ in range(n)]
 for t,z in zip(pts,weights):
  v=[pow(t,j,p) for j in range(n)]
  B=outer(v,v,p) if which=='B' else ccurve(n,t,p)
  A=add(A,[[z*x%p for x in row] for row in B],p)
 return A

def audit(n,p):
 rng=random.Random(7000+n);l=n//2;k=n-l
 for attempt in range(20):
  pts=rng.sample(range(1,p),n);ws=[rng.randrange(1,p) for _ in pts]
  CZ=weighted_curve(n,pts[k:],ws[k:],p,'C')
  beta=[[pow(t,j,p) for j in range(n)] for t in pts[:k]]
  projected=rank(mm(beta,CZ,p),p)
  if projected<l:continue
  BY=weighted_curve(n,pts[:k],ws[:k],p,'B');BZ=weighted_curve(n,pts[k:],ws[k:],p,'B')
  CY=weighted_curve(n,pts[:k],ws[:k],p,'C')
  A=mm(BY,CZ,p);B=mm(BZ,CY,p)
  R=[[(x-y)%p for x,y in zip(row,col)] for row,col in zip(A,B)]
  rr=rank(R,p);assert rr>=projected>=l
  return dict(delta=n,prime=p,C_actual_rank=2*n//3,C_nc_rank=n,projected_rank=projected,interface_rank=rr,bound=l)
 raise RuntimeError('no generic sample')

if __name__=='__main__':
 st=time.perf_counter();out=[audit(n,p) for p in (65521,65537) for n in (3,6,9,12,15,18)]
 data=dict(seconds=time.perf_counter()-st,cases=out)
 Path(__file__).with_name('one_sided_verification.json').write_text(json.dumps(data,indent=2)+'\n')
 print(json.dumps(dict(cases=len(out),seconds=data['seconds'])))
