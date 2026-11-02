"""Higher exterior degree version of the correlated Hankel input probe."""
from hankel_wedge_probe import *
from math import comb

def coefficients_hp(s,p,k):
 n=(s+1)*p+s;ws=wedge(n,p);a=comb(n,p);b=s*a
 assert ws[0].shape==(b,a)
 out=[np.zeros((b,b),dtype=np.int64) for _ in range(k*(s-1)+n)]
 for i in range(s):
  for j in range(n):out[k*i+j][:,i*a:(i+1)*a]+=ws[j]
 return out

def probe_hp(s,p,k,prime=65521,seed=20261103):
 start=time.perf_counter();rng=np.random.default_rng(seed);T=coefficients_hp(s,p,k);b=len(T[0]);n=(s+1)*p+s
 Y=[linear(T,rng.integers(0,prime,len(T)),prime) for _ in range(5)]
 rho=rank(Y[0],prime);delta=comb(n-s,p+1);assert rho==b-delta
 mark=int(rng.integers(1,prime));P=linear(T,[pow(mark,j,prime) for j in range(len(T))],prime)
 r=rank(P,prime);assert r==comb(n-1,p)
 zero=np.zeros_like(P);gamma=rank(np.block([[P,Y[0]],[zero,P]]),prime)
 blow=[]
 for size in [2,3]:
  value=np.zeros((b*size,b*size),dtype=np.int64)
  for a in T:value=(value+np.kron(a,rng.integers(0,prime,(size,size))))%prime
  rr=rank(value,prime);blow.append([size,rr])
  if rr==b*size:break
 value=sum(np.kron(w,a) for w,a in zip(wedge(5,2),Y))%prime
 tau=rank(value,prime)
 return dict(s=s,p=p,k=k,prime=prime,seed=seed,b=b,coefficients=len(T),curve_rank=r,rho=rho,gamma_sample=gamma,gamma_upper=rho+r,blowup_ranks=blow,tau_sample=tau,surplus_sample=tau-6*b,required_c_sample=4*(b-gamma)/(tau-6*b) if tau>6*b else None,seconds=round(time.perf_counter()-start,5))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--calibrate',action='store_true');args=ap.parse_args()
 cases=[(2,2,1)] if args.calibrate else [(2,2,k) for k in [1,2,3]]+[(3,2,1)]
 rows=[]
 for case in cases:
  result=probe_hp(*case);rows.append(result);print(json.dumps(result),flush=True)
 if not args.calibrate:Path(__file__).with_name('hankel_wedge_higher_results.json').write_text(json.dumps(rows,indent=2)+'\n')
