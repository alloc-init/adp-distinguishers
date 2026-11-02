"""Exact canonical scalar profiles for small symmetric Hankel factors."""
from pathlib import Path
from itertools import combinations
from collections import defaultdict
import json,sys,time,argparse
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]/'fifth_pass/new_quiver_families'))
from stacked_cubic_relations import nullspace_integer,column_span_rank

def local(s,j):
    m=2*s-1;blocks=defaultdict(list)
    for I in combinations(range(m),j):
        for v in range(s):
            col={}
            for k in range(m):
                u=k-v
                if k in I or not 0<=u<s:continue
                J=tuple(sorted(I+(k,)));sign=(-1)**sum(i<k for i in I)
                col[J,u]=sign
            blocks[sum(I)+v].append(col)
    rank=0;stats={};maxdim=0
    for cols in blocks.values():
        rows=sorted({r for c in cols for r in c});mat=[[c.get(r,0)for c in cols]for r in rows]
        rr=len(cols)-len(nullspace_integer(mat,len(cols),stats));mod,_=column_span_rank(cols);assert rr==mod
        rank+=rr;maxdim=max(maxdim,len(rows),len(cols))
    return dict(s=s,j=j,rank=rank,pivot_stats=stats,max_weight_block=maxdim)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--s',type=int,default=4);args=ap.parse_args();rows=[]
    for j in range(args.s):
        st=time.perf_counter();r=local(args.s,j);r['seconds']=time.perf_counter()-st;rows.append(r);print(r,flush=True)
    vals=[r['rank']for r in rows];profile=vals+vals[-2::-1]+[0]
    result=dict(rows=rows,profile=profile)
    (HERE/f'hankel_s{args.s}.json').write_text(json.dumps(result,indent=2)+'\n');print('PROFILE',profile)
if __name__=='__main__':main()
