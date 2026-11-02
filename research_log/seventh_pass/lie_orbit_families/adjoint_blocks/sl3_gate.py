"""Exact generic pure-minimal-orbit gate on K_p tensor ad(sl3), m>=9."""
from itertools import combinations
from collections import defaultdict
from pathlib import Path
from time import perf_counter
import json,argparse,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]/'fifth_pass/new_quiver_families'))
from stacked_cubic_relations import column_span_rank,nullspace_integer
ROOTS=[(i,j)for i in range(3)for j in range(3)if i!=j]
EPS=[(1,0),(0,1),(-1,-1)]
WEIGHTS=[tuple(EPS[i][t]-EPS[j][t]for t in range(2))for i,j in ROOTS]+[(0,0),(0,0)]
OUTER=[tuple(-v for v in WEIGHTS[0])]+[tuple(-v for v in w)for w in WEIGHTS]
BASIS=[]
for i,j in ROOTS:
 M=[[0]*3 for _ in range(3)];M[i][j]=1;BASIS.append(M)
BASIS.extend([[[1,0,0],[0,-1,0],[0,0,0]],[[0,0,0],[0,1,0],[0,0,-1]]])
ACTION=[]
for X in BASIS:
 act=[]
 for Y in BASIS:
  Z=[[sum(X[i][k]*Y[k][j]-Y[i][k]*X[k][j]for k in range(3))for j in range(3)]for i in range(3)]
  coeff=[Z[i][j]for i,j in ROOTS]+[Z[0][0],-Z[2][2]]
  assert all(Z[i][j]==sum(c*BASIS[b][i][j]for b,c in enumerate(coeff))for i in range(3)for j in range(3))
  act.append([(b,c)for b,c in enumerate(coeff)if c])
 ACTION.append(act)

def weight(I,v):return tuple(sum(OUTER[i][t]for i in I)+WEIGHTS[v][t]for t in range(2))

def local(j,rational=True):
 st=perf_counter();blocks=defaultdict(list)
 for I in combinations(range(9),j):
  for v in range(8):
   w=weight(I,v)
   for side in(0,1):
    col={}
    for idx in ([0]if side==0 else range(9)):
     if idx in I:continue
     J=tuple(sorted(I+(idx,)));sgn=(-1)**sum(t<idx for t in I)
     for b,c in ACTION[0 if idx==0 else idx-1][v]:
      assert weight(J,b)==w
      row=(side if idx==0 else 0,J,b);col[row]=col.get(row,0)+sgn*c
    blocks[w].append(col)
 rank=safe=0;stats={};shape=0;bound=1
 for w,cols in blocks.items():
  proof={};r,_=column_span_rank(cols,proof_stats=proof)
  rows=sorted({x for c in cols for x in c})
  if rational:
   mat=[[c.get(x,0)for c in cols]for x in rows]
   rr=len(cols)-len(nullspace_integer(mat,len(cols),stats));assert rr==r
  rank+=r;safe+=proof.get('safe_rank',0);shape=max(shape,len(cols),len(rows));bound=max(bound,proof.get('safe_squared_hadamard_bound',1))
 assert bound<2**500
 if rational:assert stats.get('max_numerator',1)<2**250
 return dict(j=j,modular_rank=rank,safe_rank=safe,certified_rank=rank if rational else safe,pivot_stats=stats,max_weight_block=shape,weight_blocks=len(blocks),max_squared_hadamard_bound=str(bound),seconds=perf_counter()-st)

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--grade',type=int);ap.add_argument('--modular-only',action='store_true');args=ap.parse_args()
 path=HERE/'sl3_gate.json';data=json.loads(path.read_text())if path.exists()else dict(rows=[])
 for j in [args.grade]if args.grade is not None else range(5):
  row=local(j,not args.modular_only);data['rows']=[r for r in data['rows']if r['j']!=j]+[row];data['rows'].sort(key=lambda r:r['j']);path.write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(row),flush=True)
 if len(data['rows'])==5:
  half=[r['certified_rank']for r in data['rows']];data['profile']=half+half[-2::-1]+[0];path.write_text(json.dumps(data,indent=2)+'\n');print(data['profile'])
