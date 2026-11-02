"""Independent bit-mask quotient matrices and branching checks for even pairs."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,product
from math import comb
from pathlib import Path
import json
import time

HERE=Path(__file__).resolve().parent

def C(n,k):return comb(n,k) if 0<=k<=n else 0

def masks(n,k):return [sum(1<<i for i in I)for I in combinations(range(n),k)]

def mul(x,y):
    if x&y:return 0,0
    parity=sum((y&((1<<i)-1)).bit_count()for i in range(x.bit_length())if x>>i&1)
    return x|y,(-1)**parity

def reduce(v,pivots):
    v={r:F(a)for r,a in v.items()if a}
    for key in sorted(pivots,reverse=True):
        c=v.get(key,0)
        if not c:continue
        for r,a in pivots[key].items():
            z=v.get(r,0)-c*a
            if z:v[r]=z
            elif r in v:del v[r]
    return v

def span(columns):
    pivots={};maxnum=maxden=1
    for col in columns:
        v=reduce(col,pivots)
        if not v:continue
        key=max(v);c=v[key]
        maxnum=max(maxnum,abs(c.numerator));maxden=max(maxden,c.denominator)
        pivots[key]={r:a/c for r,a in v.items()}
    return pivots,dict(max_pivot_numerator=maxnum,max_pivot_denominator=maxden)

def quotient(k):
    cols=[]
    for I in masks(6,k-2):
        col={}
        for pair in (3,12,48):
            J,s=mul(pair,I)
            if s:col[J]=s
        cols.append(col)
    pivots,stats=span(cols)
    return [I for I in sorted(masks(6,k),reverse=True)if I not in pivots],pivots

def primitive_matrices():
    src,_=quotient(2);tgt,rel=quotient(3)
    assert len(src)==len(tgt)==14
    mats=[]
    for i in range(6):
        cols=[]
        for I in src:
            J,s=mul(I,1<<i)
            v=reduce({J:s}if s else{},rel)
            assert all(r in tgt and a.denominator==1 for r,a in v.items())
            cols.append({r:int(a)for r,a in v.items()})
        mats.append(cols)
    return mats

def pair_rank(weights):
    start=time.perf_counter();mats=primitive_matrices();cols=[]
    for u,v in product(range(14),repeat=2):
        col=Counter()
        for i,w in enumerate(weights):
            for x,a in mats[i][u].items():
                for y,b in mats[i][v].items():col[x,y]+=w*a*b
        cols.append(dict(col))
    pivots,stats=span(cols)
    return dict(weights=weights,rank=len(pivots),pivot_stats=stats,seconds=time.perf_counter()-start)

def tensor_character(A,B):
    out=Counter()
    for x,m in A.items():
        for y,n in B.items():
            choices=[(0,2)if u==v==1 else(u+v,)for u,v in zip(x,y)]
            for z in product(*choices):out[z]+=m*n
    return out

def d2_character():
    a={(0,0,0):2,(1,1,0):1,(1,0,1):1,(0,1,1):1}
    b={(1,0,0):1,(0,1,0):1,(0,0,1):1,(1,1,1):1}
    source=tensor_character(a,a);target=tensor_character(b,b)
    dim=lambda z:(z[0]+1)*(z[1]+1)*(z[2]+1)
    assert sum(v*dim(k)for k,v in source.items())==196
    assert sum(v*dim(k)for k,v in target.items())==196
    upper=sum(min(source[k],target[k])*dim(k)for k in source.keys()|target.keys())
    assert upper==169
    return dict(source={str(k):v for k,v in sorted(source.items())},
                target={str(k):v for k,v in sorted(target.items())},upper=upper)

def branching_dp(d):
    N=d*d+2*d-2;a=(d*d+d-2)//2;r=N//2
    def even(j,s):
        if j<s or (j-s)%2:return 0
        z=(j-s)//2
        return max(0,C(r-s,z)-C(r-s,z-1))
    def mu(j,s):return even(j,s)+(even(j-1,s)if N%2 else 0)
    total=[0,0,0]
    for k in range(r+1):
        for ell in range(r-k+1):
            # Build (xy)^k (x+y)^ell (1+xy)^(r-k-ell) by site DP.
            poly={(k,k):1}
            for step in range(ell):
                new=Counter()
                for (u,v),c in poly.items():new[u+1,v]+=c;new[u,v+1]+=c
                poly=dict(new)
            for step in range(r-k-ell):
                new=Counter(poly)
                for (u,v),c in poly.items():new[u+1,v+1]+=c
                poly=dict(new)
            s=sum(c*mu(a,u)*mu(a,v)for(u,v),c in poly.items())
            t=sum(c*mu(a+1,u)*mu(a+1,v)for(u,v),c in poly.items())
            weight=C(r,k)*C(r-k,ell)*3**k*2**ell
            total[0]+=weight*s;total[1]+=weight*t;total[2]+=weight*min(s,t)
    B=C(N,a)-C(N,a-2)
    assert total[0]==total[1]==B*B
    return dict(d=d,size=B*B,scalar_upper=total[2],cokernel_lower=B*B-total[2],
                simple_cokernel_lower=C(r,a+1)*3**(a+1))

def main():
    start=time.perf_counter()
    # This first local quotient test calibrates the exact 196-dimensional audit.
    identity=pair_rank([1]*6)
    assert identity['rank']==112
    weighted=pair_rank([1,1,2,2,3,3])
    assert weighted['rank']==169
    chars=d2_character()
    saved=json.loads(HERE.joinpath('even_pair_branching.json').read_text())['rows']
    rows=[branching_dp(d)for d in range(2,8)]
    for row,old in zip(rows,saved):
        assert row['d']==old['d'] and row['scalar_upper']==old['scalar_rank_upper']
        assert row['size']==old['pair_size'] and row['cokernel_lower']==old['cokernel_lower']
    result=dict(identity=identity,weighted_pair=weighted,d2_character=chars,
                branching=rows,seconds=time.perf_counter()-start)
    HERE.joinpath('even_pair_independent_checks.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items()if k!='d2_character'},indent=2))

if __name__=='__main__':main()
