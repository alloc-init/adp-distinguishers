"""Exact integer polynomial certificates in Weyl chamber gap variables."""
from itertools import combinations, permutations
from collections import defaultdict
from math import prod
import json,time
ZERO=(0,0,0,0)
def add(p,q,k=1):
 z=p.copy()
 for a,b in q.items():z[a]=z.get(a,0)+k*b
 return {a:b for a,b in z.items() if b}
def mul_linear(p,form):
 z=defaultdict(int)
 for a,c in p.items():
  z[a]+=c*form[0]
  for i,b in enumerate(form[1:]):
   if b:
    aa=list(a);aa[i]+=1;z[tuple(aa)]+=c*b
 return {a:b for a,b in z.items() if b}
def dim_poly(lam):
 p={ZERO:1}
 for i in range(5):
  for j in range(i+1,5):
   f=[lam[i][k]-lam[j][k] for k in range(5)];f[0]+=j-i
   p=mul_linear(p,f)
 return p

def calculate(row,order):
 # gaps >=0, with gap above selected row >=1.
 gap=[[int(i==row-1)]+[0]*4 for i in range(4)]
 for rank,i in enumerate(order):
  for j in range(rank+1):gap[i][j+1]=1
 lam=[[sum(gap[i][j] for i in range(k,4)) for j in range(5)] for k in range(5)]
 nu=[v.copy() for v in lam];nu[row][0]+=1
 m=dim_poly(lam);n=dim_poly(nu);tau={}
 for pair in combinations([i for i in range(5) if i!=row],2):
  target=[v.copy() for v in nu]
  for i in pair:target[i][0]+=1
  tau=add(tau,dim_poly(target))
 f=add(tau,m,-6);g=add(tau,n,-6)
 return f,g
if __name__=='__main__':
 t=time.perf_counter();out=[]
 for row in [1,2,3]:
  for order in permutations(range(4)):
   f,g=calculate(row,order)
   signs=[all(v>=0 for v in x.values()) for x in [f,g]]
   out.append(dict(row=row+1,order=order,source_positive=signs[0],target_positive=signs[1],source_negative=sum(v<0 for v in f.values()),target_negative=sum(v<0 for v in g.values())))
 print(json.dumps(dict(seconds=time.perf_counter()-t,certified=sum(x['source_positive'] or x['target_positive'] for x in out),cases=len(out),unresolved=[x for x in out if not(x['source_positive'] or x['target_positive'])]),indent=2))
 with open('research_log/second_pass/young_and_stacked/gl5_positive_probe.json','w') as f:json.dump(out,f,indent=2)
