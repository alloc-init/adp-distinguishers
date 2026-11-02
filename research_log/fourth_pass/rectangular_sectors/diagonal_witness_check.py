"""Independent sparse exterior-algebra check of diagonal witness ranks.
No Schur-character rank formula is used to build the tested operators.
"""
from collections import defaultdict
from itertools import product
from pathlib import Path
import json,time
from finite_diagonal_bounds import middle_characters,diagonal_product_rank


def cubic_or_power_basis(n,q):
    out={}
    # Expand wedge_j(sum_i x_i(e_i tensor w_j)) directly.
    for rows in product(range(n),repeat=q):
        counts=tuple(rows.count(i) for i in range(n))
        positions=[r*q+j for j,r in enumerate(rows)]
        inversions=sum(positions[i]>positions[j] for i in range(q) for j in range(i+1,q))
        mask=sum(1<<i for i in positions)
        coeff=-1 if inversions%2 else 1
        out.setdefault(counts,{})[mask]=coeff
    return list(out.values())


def multiply_diagonal(form,n,q,index,prime):
    out=defaultdict(int)
    for mask,val in form.items():
        for r in range(n):
            rowmask=((1<<q)-1)<<(r*q)
            if mask & rowmask:
                continue
            # Left multiplication theta_r wedge the existing exterior form.
            inversions=q*(mask & ((1<<(r*q))-1)).bit_count()
            coefficient=pow(r+1,index,prime)
            if inversions%2:coefficient=-coefficient
            out[mask|rowmask]=(out[mask|rowmask]+coefficient*val)%prime
    return {k:v for k,v in out.items() if v}


def sparse_rank(columns,prime):
    pivots={}
    for col in columns:
        v={k:c%prime for k,c in col.items() if c%prime}
        while v:
            i=min(v)
            if i not in pivots:
                inv=pow(v[i],-1,prime)
                pivots[i]={k:c*inv%prime for k,c in v.items()}
                break
            factor=v[i]
            for k,c in pivots[i].items():
                z=(v.get(k,0)-factor*c)%prime
                if z:v[k]=z
                else:v.pop(k,None)
    return len(pivots)


def main():
    start=time.perf_counter();out=[]
    for q,n in [(1,3),(3,2),(3,3),(3,4),(3,5),(5,2),(5,3)]:
        source=cubic_or_power_basis(n,q)
        chars=middle_characters(n,q)
        for s in range(1,n):
            target=source
            for i in range(s):
                target=[multiply_diagonal(v,n,q,i,65521) for v in target]
            expected=diagonal_product_rank(n,1,q,s,chars)
            observed=sparse_rank(target,65521)
            assert observed==expected,(n,q,s,expected,observed)
            out.append(dict(n=n,q=q,s=s,prime=65521,source_columns=len(source),expected=expected,observed=observed))
    result=dict(seconds=time.perf_counter()-start,cases=len(out),checks=out)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
