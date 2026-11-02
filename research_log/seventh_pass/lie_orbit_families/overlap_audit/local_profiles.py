"""Independent exact scalar/gate profiles for the overlap-skew family."""
from pathlib import Path
from itertools import combinations
from collections import defaultdict
import json,sys,time,argparse
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]/'fifth_pass/new_quiver_families'))
from stacked_cubic_relations import nullspace_integer,column_span_rank

def coeff(n):
    N=2*n+1;out=[{}for _ in range(N)]
    for i in range(n+1):
        for j in range(n+1):
            u=n+i;v=j
            if u==v:continue
            out[i+j][u,v]=1;out[i+j][v,u]=-1
    return out

def scalar(n,j):
    N=2*n+1;R=coeff(n);blocks=defaultdict(list)
    for I in combinations(range(N),j):
        for v in range(N):
            col={}
            for k,A in enumerate(R):
                if k in I:continue
                J=tuple(sorted(I+(k,)));sgn=(-1)**sum(i<k for i in I)
                for (u,w),a in A.items():
                    if w==v:col[J,u]=sgn*a
            # Each edge has u+v=n+k, so sum(J)-u+n=sum(I)+v.
            blocks[sum(I)+v].append(col)
    rank=0;stats={};maxdim=0
    for cols in blocks.values():
        rows=sorted({r for c in cols for r in c});mat=[[c.get(r,0)for c in cols]for r in rows]
        rr=len(cols)-len(nullspace_integer(mat,len(cols),stats))
        mod,_=column_span_rank(cols);assert rr==mod
        rank+=rr;maxdim=max(maxdim,len(rows),len(cols))
    return dict(kind='scalar',n=n,N=N,j=j,rank=rank,pivot_stats=stats,max_weight_block=maxdim)

def gate(n,j):
    N=2*n+1;R=coeff(n);A={}
    for X in R:
        for uv,a in X.items():A[uv]=A.get(uv,0)+a
    columns=[]
    for I in combinations(range(N+1),j):
        for v in range(N):
            for side in range(2):
                col={}
                if 0 not in I:
                    J=tuple(sorted(I+(0,)))
                    for (u,w),a in A.items():
                        if w==v and a:col[side,J,u]=a
                if side==1:
                    for k,X in enumerate(R):
                        h=k+1
                        if h in I:continue
                        J=tuple(sorted(I+(h,)));sgn=(-1)**sum(i<h for i in I)
                        for (u,w),a in X.items():
                            if w==v:col[0,J,u]=sgn*a
                columns.append(col)
    rows=sorted({r for c in columns for r in c});mat=[[c.get(r,0)for c in columns]for r in rows];stats={}
    rr=len(columns)-len(nullspace_integer(mat,len(columns),stats));mod,_=column_span_rank(columns);assert rr==mod
    return dict(kind='gate_point1',n=n,N=N,j=j,rank=rr,pivot_stats=stats,shape=[len(rows),len(columns)])

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--n',type=int,default=2);ap.add_argument('--gate',action='store_true');args=ap.parse_args()
    N=2*args.n+1;rows=[]
    for j in range((N+1)//2 if not args.gate else (N+1)//2):
        start=time.perf_counter();r=gate(args.n,j)if args.gate else scalar(args.n,j);r['seconds']=time.perf_counter()-start;rows.append(r);print(r,flush=True)
    if args.gate:
        vals=[r['rank']for r in rows];profile=vals+vals[::-1]+[0]
    else:
        vals=[r['rank']for r in rows];profile=vals+vals[-2::-1]+[0]
    result=dict(rows=rows,profile=profile)
    (HERE/f"{'gate'if args.gate else 'scalar'}_N{N}.json").write_text(json.dumps(result,indent=2)+'\n');print('PROFILE',profile)
if __name__=='__main__':main()
