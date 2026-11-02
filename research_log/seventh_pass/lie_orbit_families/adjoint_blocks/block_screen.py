"""Finite lower-response screen for amplified full adjoint sl_n spaces."""
from fractions import Fraction as F
from math import comb,isqrt
from pathlib import Path
import json,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from finite_screen import gate
SIXTH=HERE.parents[2]/'sixth_pass'
CAP=2**64;SLOTS=30000;BAR=F(124437,100000)

def C(n,k):return comb(n,k)if n>=0 and 0<=k<=n else 0

def main():
 prof=json.loads(HERE.joinpath('skew4_gate.json').read_text())['profile']
 alt=json.loads((SIXTH/'derivative_hankel/odd_local_profile.json').read_text())['lower_profile']
 small=json.loads((SIXTH/'derivative_hankel/small_outer.json').read_text())['results']
 g4small=json.loads(HERE.joinpath('skew4_small.json').read_text())
 g8profile=json.loads(HERE.joinpath('sl3_gate.json').read_text())['profile']
 q2profile=json.loads(HERE.joinpath('sl2_five_color.json').read_text())['lower_profile']
 assert 3*C(67,33)>CAP
 rows=[];remaining=[]
 for p in range(2,33):
  m=2*p+1;d=C(m,p);tp=F(5*(p+1)*(11*p*p-20*p+6),m*(2*p-1)*(2*p-3))*d;assert tp.denominator==1;tp=int(tp)
  s3=sum(v*C(m-3,p-j)for j,v in enumerate([3,9,3,0]));s2=s3*2//3
  s4=g4small['scalar_lower'] if p==2 else 4*sum(v*C(m-6,p-j)for j,v in enumerate([1,6,15,15,6,1,0]))
  g2=gate(p,2);g3=gate(p,3);g4=g4small['gate_lower'] if p==2 else sum(v*C(m-7,p-j)for j,v in enumerate(prof))
  g8=sum(v*C(m-9,p-j)for j,v in enumerate(g8profile)) if p>=4 else g3+2*g2
  q2=max(2*tp,sum(v*C(m-15,p-j)for j,v in enumerate(q2profile)))if p>=7 else 2*tp
  q3=next(r['padding_lower']for r in small if r['p']==p)if p<=6 else sum(v*C(m-15,p-j)for j,v in enumerate(alt))
  q4=2*q2
  for n in range(2,isqrt(SLOTS//m+1)+1):
   b=n*n-1;N=b*d
   assert m*b<=SLOTS
   if N>CAP:continue
   k,e=divmod(n,2)
   scalar=k*s3+k*(k-1)*s4+e*2*k*s2
   G=g3+(k-1)*s3+2*(k-1)*g4+(k-1)*(k-2)*s4+e*(2*g2+2*(k-1)*s2)
   if e:G=max(G,G+g8-g3-2*g2)
   Q=k*q3+k*(k-1)*q4+e*2*k*q2
   universal=6*N-(7*(N-scalar))//36
   Q=max(Q,universal)
   assert 0<=scalar<=N and 0<=G<=2*N and Q<=10*N
   margin=4*(G-N)+BAR*(Q-6*N)
   score=F(4*(N-G),Q-6*N)if Q>6*N else None
   row=dict(p=p,n=n,k=k,extra=e,size=N,slots=m*b,curve_degree=m*b-1,
            scalar_lower=scalar,gate_lower=G,padding_lower=Q,
            sufficient_c=str(score)if score is not None else None,
            sufficient_c_float=float(score)if score is not None else None,
            pass_at_target=margin>=0)
   rows.append(row)
   if margin<0:remaining.append(row)
 result=dict(scope='p>=2; full adjoint sl_n coefficient spaces; every spanning curve after minimal-orbit degeneration.',target=str(BAR),count=len(rows),remaining_count=len(remaining),
             worst_finite=max((r for r in rows if r['sufficient_c']is not None),key=lambda r:F(r['sufficient_c'])),remaining=remaining,rows=rows)
 HERE.joinpath('block_screen.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({k:v for k,v in result.items()if k not in('rows','remaining')},indent=2))
if __name__=='__main__':main()
