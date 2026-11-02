"""Certify 5*dim Sym²W universal quadratic-multiplication K25 syzygies.
Together with the retained n6 sampled rank, this certifies the generic rank.
"""
from probe import *
from pathlib import Path
n=6;s=6;prime=65521;seed=2701
st=time.perf_counter();U,V,table=setup(n);m,b=len(U),len(V)
rng=np.random.default_rng(seed);allq=rng.integers(0,prime,size=(6,s,m),dtype=np.int64);q=allq[1:]
T=[mult(x,table,b) for x in q]
K=sum((np.kron(W,X) for W,X in zip(wedge(),T)),start=np.zeros((10*b,10*s*m),dtype=np.int64))%prime
I2=list(combinations(range(5),2));pos={x:i for i,x in enumerate(I2)}
cols=[]
for eta in combinations(range(5),4):
 for i in range(s):
  for j in range(i,s):
   col=np.zeros(10*s*m,dtype=np.int64)
   for r,a in enumerate(eta):
    I3=tuple(x for x in eta if x!=a);II=tuple(x for x in range(5) if x not in I3)
    seq=II+I3;sgn=(-1)**(r+sum(seq[x]>seq[y] for x in range(5) for y in range(x+1,5)))
    base=pos[II]*s*m
    col[base+i*m:base+(i+1)*m]+=sgn*q[a,j]
    col[base+j*m:base+(j+1)*m]+=sgn*q[a,i]
   cols.append(col%prime)
S=np.stack(cols,axis=1)
assert not np.any((K@S)%prime)
rk=rank(S,prime);assert rk==5*comb(s+1,2)
out=dict(n=n,s=s,prime=prime,seed=seed,kernel_columns=len(cols),kernel_rank=rk,generic_tau_upper=10*b-rk,
         retained_sample_tau=json.loads(Path('research_log/second_pass/quadratic_stacks/n6_s6_p65521.json').read_text())['tau'],
         seconds=time.perf_counter()-st,scope='Polynomial commutativity syzygies; modular full column rank certifies generic independence over Q.')
assert out['generic_tau_upper']==out['retained_sample_tau']
Path('research_log/second_pass/quadratic_stacks/commutativity_certificate.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
