"""Short decomposable curves containing nc-full cyclic monomial spaces.

No scalar rank is inferred from a support matching. The matching certifies
noncommutative rank using the torus/canonical-shrunk-subspace theorem.
"""
from itertools import combinations
from math import comb
from pathlib import Path
from time import perf_counter
from fractions import Fraction as F
import sys,json,argparse
from coherent_matching_search import matching
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'fifth_pass/nonfree_syzygies'))
from finite_bounds import pooled_one

def triples(n):
    return sorted(set(tuple(sorted((i+j)%n for j in I))
                      for i in range(n) for I in combinations(range(4),3)))

def one(n):
    start=perf_counter();a=(n-3)//2;H=triples(n);m=len(H)
    result=matching(n,H,certificate=True)
    assert result['deficiency']==0
    D=3*(m-1);r=comb(n-3,a);N=comb(n,a)
    result.update(n=n,a=a,monomial_directions=m,
                  polynomial_degree_upper=D,coefficient_dimension_upper=D+1,
                  actual_generic_curve_rank=r)
    if a>=3:
        old=pooled_one(3,a)
        G=int(old['gate_upper']);Q=int(old['tau_upper'])
        result.update(gate_upper=G,padding_upper=Q,
                      certified_necessary_c=str(F(4*(N-G),Q-6*N)),
                      certified_necessary_c_float=float(F(4*(N-G),Q-6*N)))
    amplified=[]
    p=1
    while True:
        d=comb(2*p+1,p);size=d*N;degree=(2*p+1)*(D+1)-1
        if size>2**64:break
        if degree<30000:
            amplified.append(dict(p=p,size=size,degree_upper=degree,
                                  coefficient_dimension_upper=degree+1,
                                  curve_rank=comb(2*p,p)*r))
        p+=1
    result['admissible_amplifiers']=amplified
    result['seconds']=perf_counter()-start
    return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--max-n',type=int,default=23)
    args=ap.parse_args();rows=[]
    for n in range(5,args.max_n+1,2):
        r=one(n);rows.append(r)
        print(json.dumps({k:v for k,v in r.items() if k!='admissible_amplifiers'}),flush=True)
    HERE.joinpath('cyclic_family.json').write_text(json.dumps(dict(
        scope='Finite proved nc-full short-curve families; no claim beyond the checked n range.',
        matrix_cap=2**64,slot_cap=30000,rows=rows),indent=2)+'\n')
