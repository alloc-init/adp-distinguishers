"""Field-uniform lower ranks from homogeneous cubic osculating masks."""
from itertools import combinations
from collections import defaultdict
from math import comb,prod,gcd
from pathlib import Path
from time import perf_counter
import sys,json,argparse
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'fifth_pass/new_quiver_families'))
from stacked_cubic_relations import column_span_rank,nullspace_integer

def one(n,rational=False):
    start=perf_counter();a=(n-3)//2;c=3*a+3;F={0,1,2}
    sums = [9] if n==5 else [12,18] if n==9 else [c]
    modulus=0 if len(sums)==1 else gcd(*(abs(x-sums[0]) for x in sums[1:]))
    triples=[I for I in combinations(range(n),3) if sum(I) in sums]
    scalar=defaultdict(list);residual=defaultdict(list)
    for I in combinations(range(n),a):
        occ=set(I);col={}
        for H in triples:
            if occ.isdisjoint(H):
                value=prod(H[j]-H[i] for i in range(3) for j in range(i+1,3))//2
                col[tuple(sorted(I+H))]=value*((-1)**sum(i>j for i in H for j in I))
        weight=sum(I) if not modulus else sum(I)%modulus
        scalar[weight].append(col)
        if F.intersection(I):residual[weight].append({J:v for J,v in col.items() if not F.issubset(J)})
    result={}
    for name,blocks in [('scalar',scalar),('residual',residual)]:
        ranks=safe=0;maxbound=1;pivots={};maxdim=0
        for weight,cols in blocks.items():
            stats={};rank,_=column_span_rank(cols,proof_stats=stats)
            ranks+=rank;safe+=stats.get('safe_rank',0);maxbound=max(maxbound,stats.get('safe_squared_hadamard_bound',1))
            rs=sorted({r for col in cols for r in col});maxdim=max(maxdim,len(rs),len(cols))
            if rational:
                mat=[[col.get(r,0) for col in cols] for r in rs]
                exact=len(cols)-len(nullspace_integer(mat,len(cols),pivots))
                assert exact==rank
        assert maxbound<2**500
        if rational:assert pivots.get('max_numerator',1)<2**250
        result[name]=dict(modular_rank=ranks,safe_rank=safe,certified_rank=ranks if rational else safe,
                          largest_block_dimension=maxdim,max_squared_hadamard_bound=str(maxbound),pivots=pivots)
    N=comb(n,a);r=comb(n-3,a);rho=result['scalar']['certified_rank'];G=2*r+result['residual']['certified_rank']
    lower=(216*N-7*(N-rho)+35)//36
    result.update(n=n,a=a,size=N,coefficient_index_sums=sums,weight_modulus=modulus,mark_rank=r,gamma_lower=G,
                  sufficient_at_target=400000*(G-N)+124437*(lower-6*N)>=0,seconds=perf_counter()-start)
    return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--max-n',type=int,default=13);ap.add_argument('--modular-only',action='store_true');args=ap.parse_args()
    out=[]
    for n in range(5,args.max_n+1,2):
        r=one(n,not args.modular_only);out.append(r);print(json.dumps(r),flush=True)
    HERE.joinpath('osculating_weight_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
