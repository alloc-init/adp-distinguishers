"""Exact higher-grading formulas and small canonical-map rank audits."""
from fractions import Fraction as F
from math import comb,prod,factorial,exp
from itertools import combinations,product
from pathlib import Path
import json,sys,time,argparse
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'pass_001/audit_extensions'))
from verify_chain import rank

def dim(lam):
 n=len(lam)
 return prod(lam[i]-lam[j]+j-i for i in range(n) for j in range(i+1,n))//prod(j-i for i in range(n) for j in range(i+1,n))
def H(m):
 return sum((comb(m,j)-(comb(m,j-1) if j else 0))*dim([m-j+1,j+1,0,0,0]) for j in range(m//2+1))
def balanced(d):
 corank=sum(comb(d,m)*H(m)*(d-5)**(d-m) for m in range(d+1))
 tau=10-F(corank,d**d);delta=F((d-1)**d,d**d)
 return dict(d=d,tau_over_B=str(tau),tau_float=float(tau),delta_float=float(delta),asymptotic_padding=float(4*delta/(tau-6)))
def profile(shares):
 # Weight of each active subset includes 1/5^m, canceled at source.
 weights=[F(1)]
 for x in shares:
  new=[F(0)]*(len(weights)+1)
  for m,w in enumerate(weights):new[m]+=w*(1-5*x);new[m+1]+=w*x
  weights=new
 corank=sum(w*H(m) for m,w in enumerate(weights));tau=10-corank;delta=prod(1-x for x in shares)
 return 4*delta/(tau-6)
def wt(ext,word):
 w=[0]*5
 for x in ext:w[x]+=1
 for x in word:w[x]-=1
 return tuple(w)
def canonical(m,prime=65521):
 started=time.perf_counter();target={};source={}
 for ext in combinations(range(5),3):
  for word in product(range(5),repeat=m):target.setdefault(wt(ext,word),[]).append((ext,word))
 for slot in range(m):
  for ext in combinations(range(5),2):
   for word in product(range(5),repeat=m-1):source.setdefault(wt(ext,word),[]).append((slot,ext,word))
 total=0;largest=(0,0);blocks=0
 for weight,src in source.items():
  tar=target.get(weight,[]);lookup={v:i for i,v in enumerate(tar)};A=np.zeros((len(tar),len(src)),dtype=np.int64)
  for col,(slot,ext,word) in enumerate(src):
   for a in range(5):
    if a in ext:continue
    dest=(tuple(sorted((a,)+ext)),word[:slot]+(a,)+word[slot:]);A[lookup[dest],col]=(-1)**sum(x<a for x in ext)
  total+=rank(A,prime);blocks+=1
  if len(tar)*len(src)>largest[0]*largest[1]:largest=A.shape
 expected=10*5**m-H(m);assert total==expected,(m,total,expected)
 return dict(m=m,prime=prime,rank=total,expected=expected,blocks=blocks,largest=largest,seconds=round(time.perf_counter()-started,5))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--calibrate',action='store_true');args=ap.parse_args()
 if args.calibrate:print(json.dumps(canonical(3)));raise SystemExit
 audits=[canonical(m) for m in range(1,6)]
 for a in audits:print(json.dumps(a),flush=True)
 rows=[balanced(d) for d in [5,6,7,8,10,15,20,30,50,100]]
 series=sum(F(H(m),factorial(m)) for m in range(100));limit_tau=10-exp(-5)*float(series)
 # Rational profiles with every share<=1/5 and sum1.
 rng=np.random.default_rng(20261103);profiles=[]
 for count in [6,8,10,15,20]:
  for _ in range(30):
   weights=rng.integers(1,20,count);total=int(sum(weights));shares=[F(int(x),total) for x in weights]
   if max(shares)>F(1,5):continue
   value=profile(shares);profiles.append(dict(shares=list(map(str,shares)),padding=float(value)))
 result=dict(audits=audits,balanced=rows,limit_tau=limit_tau,limit_padding=4/exp(1)/(limit_tau-6),profiles_tested=len(profiles),best_profile=max(profiles,key=lambda x:x['padding']))
 Path(__file__).with_name('multisegre_results.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({k:v for k,v in result.items() if k!='audits'},indent=2))
