"""Explore the alternating rank profile of a five-direction Koszul map."""
from itertools import combinations
import random,json,time,argparse
from pathlib import Path
from verify_rank_one import rank

def koszul(ts,k,p):
 n=len(ts);a=len(ts[0]);b=len(ts[0][0]);src=list(combinations(range(n),k));dst=list(combinations(range(n),k+1));idx={x:i for i,x in enumerate(dst)}
 out=[[0]*(b*len(src)) for _ in range(a*len(dst))]
 for c,I in enumerate(src):
  for j,T in enumerate(ts):
   if j in I:continue
   J=tuple(sorted(I+(j,)));sgn=(-1)**sum(i<j for i in I);r=idx[J]
   for u in range(a):
    for v in range(b):out[r*a+u][c*b+v]=sgn*T[u][v]%p
 return out

def run():
 p=65521;rng=random.Random(20261102);out=[];st=time.perf_counter()
 for b in range(2,8):
  for kind in ('dense','skew','compression','triangular','rank2'):
   for trial in range(3):
    ts=[]
    for z in range(5):
     A=[[rng.randrange(p) for _ in range(b)] for _ in range(b)]
     if kind=='skew':A=[[(A[i][j]-A[j][i])%p for j in range(b)] for i in range(b)]
     if kind=='compression':A=[[A[i][j] if i<b//3+1 or j<1 else 0 for j in range(b)] for i in range(b)]
     if kind=='triangular':A=[[A[i][j] if i<j else 0 for j in range(b)] for i in range(b)]
     if kind=='rank2':
      u=[rng.randrange(p) for _ in range(b)];v=[rng.randrange(p) for _ in range(b)];w=[rng.randrange(p) for _ in range(b)];x=[rng.randrange(p) for _ in range(b)]
      A=[[(u[i]*v[j]+w[i]*x[j])%p for j in range(b)] for i in range(b)]
     ts.append(A)
    rr=[rank(koszul(ts,k,p),p) for k in range(5)];chi=sum((-1)**k*r for k,r in enumerate(rr))
    out.append(dict(b=b,kind=kind,trial=trial,ranks=rr,chi=chi))
 data=dict(seconds=time.perf_counter()-st,cases=out)
 Path(__file__).with_name('koszul_euler_probe.json').write_text(json.dumps(data,indent=2)+'\n')
 print(json.dumps(dict(seconds=data['seconds'],cases=len(out),negative=[r for r in out if r['chi']<0])))
if __name__=='__main__':run()
