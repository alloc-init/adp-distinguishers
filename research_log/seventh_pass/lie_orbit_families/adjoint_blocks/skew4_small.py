"""Small p=2 pure-mark gate certificate with signed masks."""
from itertools import combinations
from random import Random
from pathlib import Path
import json,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]/'fifth_pass/new_quiver_families'))
from stacked_cubic_relations import column_span_rank,nullspace_integer

def main():
 rng=Random(20261102);pairs=list(combinations(range(4),2));weights=[[rng.choice((-1,1))for _ in pairs]for _ in range(5)]
 S=list(combinations(range(5),2));columns=[];scalar_columns=[]
 for I in S:
  for v in range(4):
   for side in(0,1):
    col={}
    if 0 not in I and v in(0,1):
     J=tuple(sorted(I+(0,)));col[(side,J,1-v)]=1 if v==1 else-1
    if side==1:
     for h in range(5):
      if h in I:continue
      J=tuple(sorted(I+(h,)));sign=(-1)**sum(z<h for z in I)
      for t,(a,b)in enumerate(pairs):
       if v not in(a,b):continue
       row=(0,J,a if v==b else b);col[row]=col.get(row,0)+sign*weights[h][t]*(1 if v==b else-1)
    columns.append({r:v for r,v in col.items()if v})
    if side==1:scalar_columns.append({(J,t):z for (which,J,t),z in col.items()if which==0 and z})
 proof={};rank,_=column_span_rank(columns,proof_stats=proof)
 rows=sorted({r for c in columns for r in c});stats={};mat=[[c.get(r,0)for c in columns]for r in rows]
 exact=len(columns)-len(nullspace_integer(mat,len(columns),stats));assert exact==rank
 assert proof['safe_rank']==rank and proof['safe_squared_hadamard_bound']<2**500
 scalar_proof={};scalar_rank,_=column_span_rank(scalar_columns,proof_stats=scalar_proof)
 assert scalar_proof['safe_rank']==scalar_rank
 out=dict(scalar_lower=scalar_rank,scalar_minor_certificate=scalar_proof,p=2,factor_dimension=4,mark_rank=12,gate_lower=rank,weights=weights,pivot_stats=stats,minor_certificate=proof)
 HERE.joinpath('skew4_small.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':main()
