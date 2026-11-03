"""Calibrated finite-field checks of the proposed graded cokernel formula.
All matrices are canonical integer matrices. Agreement is evidence for equality;
representation-theoretic lower bounds for cokernel are independent of this check.
"""
import itertools,time,json
from symmetric_scan import H

def monomials(n,d):
 return list(itertools.combinations_with_replacement(range(n),d))

def rank(columns,p):
 basis={}
 for column in columns:
  a={i:v%p for i,v in column.items() if v%p}
  while a:
   k=min(a)
   if k not in basis:
    inv=pow(a[k],-1,p);basis[k]={i:v*inv%p for i,v in a.items()};break
   fac=a[k]
   for i,v in basis[k].items():
    new=(a.get(i,0)-fac*v)%p
    if new:a[i]=new
    elif i in a:del a[i]
 return len(basis)

def matrix(s,j):
 n=5*s; src=monomials(n,j-1);dst=monomials(n,j)
 aa=list(itertools.combinations(range(5),2));bb=list(itertools.combinations(range(5),3))
 di={x:i for i,x in enumerate(dst)};bi={x:i for i,x in enumerate(bb)}
 a=[{} for _ in range(10*s*len(src))]
 for w in range(s):
  for i,t in enumerate(src):
   for ai,I in enumerate(aa):
    col=(w*len(src)+i)*10+ai
    for e in range(5):
     if e in I:continue
     J=tuple(sorted(I+(e,)));mon=tuple(sorted(t+(5*w+e,)))
     a[col][10*di[mon]+bi[J]]=(-1)**sum(x<e for x in I)
 return a,(10*len(dst),len(a))
if __name__=='__main__':
 out=[]
 for s,j in [(1,1),(1,2),(1,3),(2,1),(2,2),(3,1),(3,2),(3,3),(3,4),(4,3),(5,3)]:
  a,shape=matrix(s,j)
  for p in [65521,65519]:
   start=time.perf_counter();r=rank(a,p);elapsed=time.perf_counter()-start
   row=dict(s=s,degree=j,prime=p,shape=shape,rank=r,cokernel=shape[0]-r,predicted=H(s,j),seconds=elapsed)
   assert row['cokernel']==row['predicted'];out.append(row);print(row,flush=True)
 with open('research_log/pass_001/koszul_families/symmetric_verification.json','w') as f:json.dump(out,f,indent=2)
