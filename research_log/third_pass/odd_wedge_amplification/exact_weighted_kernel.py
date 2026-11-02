"""Exact f(J)-weighted canonical K25 kernel from a 5x5 moment determinant.
The tilt derivatives require binomial moments through degree eleven.
"""
import sys
sys.path.insert(0,'research_log/second_pass/young_and_stacked')
from selfdual_shape_check import det
from plateau_reverse_limit import one as old_response
from itertools import permutations
from math import comb
from fractions import Fraction as Q
import json,time
PERMS=[(pi,(-1)**sum(pi[i]>pi[j] for i in range(5) for j in range(i+1,5))) for pi in permutations(range(5))]

def weighted(p):
 m=2*p+1;s=5*m;N=2*p+6;center=p+3
 A=[0]*12;bc=comb(N,center)
 for y in range(center+1,N+1):
  bc=bc*(N-y+1)//y;x=y-center;xx=1
  for r in range(12):A[r]+=bc*xx;xx*=x
 mat=[[(2**N if a+b==0 else 2*A[a+b]) if (a+b)%2==0 else 0 for b in range(5)] for a in range(5)]
 normalizer=det(mat)
 # For each z coefficient, store (value, first derivative, second derivative)
 # in the common exponential tilt exp(u*x).
 polynomial=[[0]*3 for _ in range(6)]
 for pi,sgn in PERMS:
  co=[[sgn,0,0]]
  for i in range(5):
   r=i+pi[i]+1
   fac=[[A[r+d] for d in range(3)],[(-1)**(r+d)*A[r+d] for d in range(3)]]
   nxt=[[0]*3 for _ in range(len(co)+1)]
   for z,v in enumerate(co):
    for e,w in enumerate(fac):
     nxt[z+e][0]+=v[0]*w[0]
     nxt[z+e][1]+=v[1]*w[0]+v[0]*w[1]
     nxt[z+e][2]+=v[2]*w[0]+2*v[1]*w[1]+v[0]*w[2]
   co=nxt
  for z,v in enumerate(co):
   for d in range(3):polynomial[z][d]+=v[d]
 E0=Q(sum(v[0] for v in polynomial[:3]),normalizer)
 E2=Q(sum(v[2] for v in polynomial[:3]),normalizer)
 pref=Q(32*(p+1),((p+1)*(p+2)*(p+3))**2)
 corr=-pref*E0
 theta=10-5*Q(p,p+2)+Q(p*(p-1),(p+2)*(p+3))+corr
 euler=5*Q(p,p+2)*(Q(s*(s+1),2)+4)-Q(p*(p-1),(p+2)*(p+3))*(Q(s*(s+1),2)+12)
 hom=pref*(Q(s*s-1,2)*E0+2*E2)
 W=euler+hom
 simple=Q(s*s-1,2)*(10-theta)+5*(s+1)
 delta=Q(comb(m,p),2**m)
 scalar=delta*Q((m+1)**2,2)
 assert 0<=W<=simple
 return dict(p=p,m=m,s=s,delta=str(delta),theta=str(theta),weighted_padding=str(W),weighted_padding_float=float(W),
             simple_weighted_padding=str(simple),simple_weighted_padding_float=float(simple),
             weighted_scalar=str(scalar),weighted_scalar_float=float(scalar),
             signed_product_moment=str(E0),signed_product_sum_square_moment=str(E2),correction=str(corr))

if __name__=='__main__':
 from character_probe import one as character
 st=time.perf_counter();rows=[]
 for p in [1,2,3,4,5,6,20,50,100,200,300,326]:
  row=weighted(p)
  if p<=6:assert Q(character(p)['weighted_kernel'])==Q(row['weighted_padding'])
  if p>=2:assert Q(old_response(p)['surplus'])+6==Q(row['theta'])
  rows.append(row)
  print(json.dumps({k:row[k] for k in ['p','weighted_padding_float','simple_weighted_padding_float','weighted_scalar_float']}),flush=True)
 with open('research_log/third_pass/odd_wedge_amplification/exact_weighted_kernel.json','w') as f:json.dump(dict(seconds=time.perf_counter()-st,character_checks=6,rows=rows),f,indent=2)
