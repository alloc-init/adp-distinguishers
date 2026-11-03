"""Candidate family T(A,B)=XA+BY^T, balanced n=m=2s.
Sampled ranks are lower certificates, not generic upper bounds.
"""
from pathlib import Path
import sys,argparse,json,time
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'pass_001/audit_extensions'))
from verify_chain import rank,wedge

def tester(x,y):
 # Row-major vectorization: vec(XA)=(X tensor I)vec(A),
 # vec(BY^T)=(I tensor Y)vec(B).
 n,s=x.shape;m,t=y.shape
 return np.concatenate((np.kron(x,np.eye(m,dtype=np.int64)),np.kron(np.eye(n,dtype=np.int64),y)),axis=1)

def probe(s,prime,seed):
 start=time.perf_counter();rng=np.random.default_rng(seed);n=2*s;b=n*n
 mats=[tester(rng.integers(0,prime,(n,s),dtype=np.int64),rng.integers(0,prime,(n,s),dtype=np.int64)) for _ in range(5)]
 x=np.zeros((n,s),dtype=np.int64);x[0,0]=1;p=tester(x,x)
 curve=rank(p,prime);scalar=rank(mats[0],prime)
 gate=rank(np.block([[p,mats[0]],[np.zeros_like(p),p]]),prime)
 paired=sum(np.kron(w,t) for w,t in zip(wedge(5,2),mats))%prime
 tau=rank(paired,prime)
 assert curve==4*s-1 and scalar==3*s*s and gate==3*s*s+4*s-1
 return dict(s=s,prime=prime,seed=seed,b=b,curve_rank=curve,scalar_rank=scalar,gate=gate,sampled_tau=tau,gate_deficit=b-gate,padding_surplus=tau-6*b,ratio_if_tau_exact=4*(b-gate)/(tau-6*b) if tau!=6*b else None,seconds=time.perf_counter()-start)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--s',type=int,nargs='+',default=[1,2]);ap.add_argument('--prime',type=int,default=65521);ap.add_argument('--seed',type=int,default=723);ap.add_argument('--out',default='calibration.json');a=ap.parse_args()
 out=[]
 for s in a.s:
  z=probe(s,a.prime,a.seed);out.append(z);print(json.dumps(z),flush=True)
 (Path(__file__).parent/a.out).write_text(json.dumps(out,indent=2)+'\n')
