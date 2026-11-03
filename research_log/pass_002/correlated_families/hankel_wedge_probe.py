"""Correlated coupled-wedge probes. Samples certify rank lower bounds only."""
import sys,json,time,argparse
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'pass_001/audit_extensions'))
from verify_chain import wedge,rank

def coefficients(s,k,twist=0):
 n=2*s+1;b=s*n;ws=wedge(n,1)
 out=[np.zeros((b,b),dtype=np.int64) for _ in range(k*(s-1)+n)]
 for i in range(s):
  for j in range(n):
   out[k*i+j][:,i*n:(i+1)*n]+=((-1)**(i*j) if twist else 1)*ws[j]
 return out

def linear(T,weights,p):
 out=np.zeros_like(T[0])
 for a,c in zip(T,weights):out=(out+int(c)*a)%p
 return out

def probe(s,k,p=65521,seed=20261103,do_tau=True):
 start=time.perf_counter();rng=np.random.default_rng(seed);T=coefficients(s,k);b=len(T[0]);n=2*s+1
 Y=[linear(T,rng.integers(0,p,len(T)),p) for _ in range(5)]
 rho=rank(Y[0],p);d=s*(s+1)//2
 assert rho==b-d
 mark=int(rng.integers(1,p));P=linear(T,[pow(mark,j,p) for j in range(len(T))],p)
 r=rank(P,p);assert r==2*s
 zero=np.zeros_like(P);gamma=rank(np.block([[P,Y[0]],[zero,P]]),p)
 blow=[]
 for size in [2,3]:
  value=np.zeros((b*size,b*size),dtype=np.int64)
  for a in T:value=(value+np.kron(a,rng.integers(0,p,(size,size))))%p
  rr=rank(value,p);blow.append([size,rr])
  if rr==b*size:break
 tau=None
 if do_tau:
  value=sum(np.kron(w,a) for w,a in zip(wedge(5,2),Y))%p
  tau=rank(value,p)
 return dict(s=s,k=k,prime=p,seed=seed,b=b,coefficients=len(T),curve_rank=r,rho=rho,gamma_sample=gamma,gamma_upper=rho+r,blowup_ranks=blow,tau_sample=tau,surplus_sample=tau-6*b if tau else None,required_c_sample=4*(b-gamma)/(tau-6*b) if tau and tau>6*b else None,seconds=round(time.perf_counter()-start,5))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--calibrate',action='store_true');args=ap.parse_args()
 cases=[(2,1)] if args.calibrate else [(s,k) for s in [3,4,5,6] for k in [1,2,3]]
 rows=[]
 for s,k in cases:
  result=probe(s,k);rows.append(result);print(json.dumps(result),flush=True)
 if not args.calibrate:Path(__file__).with_name('hankel_wedge_results.json').write_text(json.dumps(rows,indent=2)+'\n')
