"""Exact E7 gate profile for full skew4 coefficients and a rank-two mark."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from time import perf_counter
import json,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]/'fifth_pass/new_quiver_families'))
from stacked_cubic_relations import column_span_rank,nullspace_integer
PAIRS=list(combinations(range(4),2))
OUTER=[(0,1)]+PAIRS

def weight(I,v,source=True):
    out=[0]*4
    for idx in I:
        for z in OUTER[idx]:out[z]-=1
    out[v]+= -1 if source else 1
    return tuple(out)

def profile_grade(j):
    blocks=defaultdict(list)
    for I in combinations(range(7),j):
        for v in range(4):
            w=weight(I,v)
            for side in (0,1):
                col={}
                for idx in ([0] if side==0 else range(7)):
                    if idx in I:continue
                    a,b=OUTER[idx]
                    if v not in (a,b):continue
                    target=a if v==b else b
                    z=(1 if v==b else -1)*(-1)**sum(k<idx for k in I)
                    J=tuple(sorted(I+(idx,)))
                    assert weight(J,target,False)==w
                    row=(side if idx==0 else 0,J,target)
                    col[row]=z
                blocks[w].append(col)
    ranks=0;stats={};max_shape=0;block_count=0
    for w,columns in blocks.items():
        rows=sorted({r for c in columns for r in c})
        matrix=[[c.get(r,0)for c in columns]for r in rows]
        r=len(columns)-len(nullspace_integer(matrix,len(columns),stats))
        mod,_=column_span_rank(columns);assert r==mod
        ranks+=r;max_shape=max(max_shape,len(columns),len(rows));block_count+=1
    assert stats.get('max_numerator',1)<2**250
    return dict(j=j,rank=ranks,pivot_stats=stats,largest_weight_block=max_shape,weight_blocks=block_count)

def main():
    start=perf_counter();rows=[]
    for j in range(7):
        row=profile_grade(j);rows.append(row);print(row,flush=True)
    prof=[r['rank']for r in rows]+[0]
    assert prof[:7]==prof[6::-1]
    result=dict(scope='Generic pure rank-two gate for m>=7; exact over every sufficiently large prime.',profile=prof,rows=rows,seconds=perf_counter()-start)
    HERE.joinpath('skew4_gate.json').write_text(json.dumps(result,indent=2)+'\n')
    print(prof)
if __name__=='__main__':main()
