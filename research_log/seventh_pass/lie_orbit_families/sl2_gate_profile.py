"""Exact small-weight gate profiles for K_p tensor Sym^ell(sl2 standard)."""
from collections import defaultdict
from itertools import combinations
from fractions import Fraction
from math import comb
from pathlib import Path
import json,sys,time

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'fifth_pass/new_quiver_families'))
from stacked_cubic_relations import column_span_rank,nullspace_integer

def C(n,k):return comb(n,k) if 0<=k<=n else 0

def action(ell,kind,v):
    if kind==0:return [(v-1,v)] if v else [] # E
    if kind==1:return [(v,ell-2*v)] if ell!=2*v else [] # H
    return [(v+1,ell-v)] if v<ell else [] # F

def local_gate(ell,j):
    # outer indices 0 (mark), 1 (mask E), 2 (mask H), 3 (mask F)
    weights=(-2,-2,0,2)
    blocks=defaultdict(list)
    for I in combinations(range(4),j):
        for v in range(ell+1):
            for side in range(2):
                col={}
                if 0 not in I:
                    for w,c in action(ell,0,v):
                        row=(side,tuple(sorted(I+(0,))),w)
                        col[row]=c
                if side==1:
                    for idx in (1,2,3):
                        if idx in I:continue
                        sign=(-1)**sum(x<idx for x in I)
                        for w,c in action(ell,idx-1,v):
                            row=(0,tuple(sorted(I+(idx,))),w)
                            col[row]=col.get(row,0)+sign*c
                blocks[sum(weights[i] for i in I)+ell-2*v].append(col)
    rank=0;stats={};maxshape=0
    for cols in blocks.values():
        rows=sorted({r for col in cols for r in col})
        mat=[[col.get(r,0) for col in cols]for r in rows]
        rr=len(cols)-len(nullspace_integer(mat,len(cols),stats))
        mod,_=column_span_rank(cols)
        assert rr==mod
        rank+=rr;maxshape=max(maxshape,len(cols),len(rows))
    return rank,stats,maxshape

def main():
    started=time.perf_counter();out=[]
    for ell in range(1,21):
        profile=[];stats={};shape=0
        for j in range(4):
            r,st,sh=local_gate(ell,j);profile.append(r)
            for k,v in st.items():stats[k]=max(stats.get(k,0),v)
            shape=max(shape,sh)
        profile.append(0)
        minimum=None
        for p in range(2,33):
            d=C(2*p+1,p);g=sum(r*C(2*p-3,p-j)for j,r in enumerate(profile))
            ratio=Fraction(g,(ell+1)*d)
            if minimum is None or ratio<minimum[0]:minimum=(ratio,p)
        row=dict(ell=ell,profile=profile,min_gate_ratio=str(minimum[0]),at_p=minimum[1],pivot_stats=stats,max_weight_block=shape)
        print(row,flush=True);out.append(row)
    (HERE/'sl2_gate_profile.json').write_text(json.dumps(dict(rows=out,seconds=time.perf_counter()-started),indent=2)+'\n')
if __name__=='__main__':main()
