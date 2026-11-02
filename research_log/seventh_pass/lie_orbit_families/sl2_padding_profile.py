"""Certified three-color local padding on nontrivial sl2 modules."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import argparse,json,sys,time
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'fifth_pass/new_quiver_families'))
from stacked_cubic_relations import column_span_rank,nullspace_integer
from sl2_gate_profile import action

def local(ell,j,padding_degree,rational=False):
    colors=3;blocks=defaultdict(list)
    for P in combinations(range(colors),padding_degree):
        for J in combinations(range(9),j):
            colorcounts=[sum(x%3==c for x in J)for c in range(3)]
            hweight=sum((-2,0,2)[x//3]for x in J)
            for v in range(ell+1):
                key=(tuple((c in P)-colorcounts[c]for c in range(3)),hweight+ell-2*v)
                col={}
                for i in range(3):
                    for w,c0 in action(ell,i,v):
                        for c in range(3):
                            h=3*i+c
                            if c in P or h in J:continue
                            sign=(-1)**(sum(x<c for x in P)+sum(x<h for x in J))
                            row=(tuple(sorted(P+(c,))),tuple(sorted(J+(h,))),w)
                            col[row]=sign*c0
                blocks[key].append(col)
    rank=safe=0;cache={};stats={};bound=1;maxshape=0
    for (k,h),columns in blocks.items():
        orbit=(tuple(sorted(k)),abs(h))
        if orbit not in cache:
            proof={};rr,_=column_span_rank(columns,proof_stats=proof)
            rows=sorted({row for col in columns for row in col})
            if rational:
                mat=[[col.get(row,0)for col in columns]for row in rows]
                qq=len(columns)-len(nullspace_integer(mat,len(columns),stats))
                assert qq==rr
            cache[orbit]=(rr,proof.get('safe_rank',0),proof.get('safe_squared_hadamard_bound',1),len(rows),len(columns))
        rr,ss,bb,nr,nc=cache[orbit]
        assert nc==len(columns)
        rank+=rr;safe+=ss;bound=max(bound,bb);maxshape=max(maxshape,nr,nc)
    assert bound<2**500
    assert stats.get('max_numerator',1)<2**250
    return dict(ell=ell,j=j,padding_degree=padding_degree,modular_rank=rank,safe_rank=safe,certified_rank=rank if rational else safe,max_squared_hadamard_bound=str(bound),pivot_stats=stats,orbits=len(cache),max_weight_block=maxshape)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--ell',type=int,default=4);ap.add_argument('--grade',type=int);ap.add_argument('--rational',action='store_true');args=ap.parse_args()
    path=HERE/f'sl2_padding_ell{args.ell}.json';data=json.loads(path.read_text())if path.exists()else dict(rows=[])
    for j in [args.grade] if args.grade is not None else range(9):
        for degree in (0,1,2):
            st=time.perf_counter();r=local(args.ell,j,degree,args.rational);r['seconds']=time.perf_counter()-st
            data['rows']=[x for x in data['rows']if(x['j'],x['padding_degree'])!=(j,degree)]+[r]
            data['rows'].sort(key=lambda x:(x['j'],x['padding_degree']));path.write_text(json.dumps(data,indent=2)+'\n');print(r,flush=True)
    if len(data['rows'])==27:
        data['lower_profile']=[sum(next(x['certified_rank']for x in data['rows']if x['j']==j and x['padding_degree']==degree)*mult for degree,mult in((0,1),(1,2),(2,1)))for j in range(9)]+[0]
        path.write_text(json.dumps(data,indent=2)+'\n');print('PROFILE',data['lower_profile'])
if __name__=='__main__':main()
