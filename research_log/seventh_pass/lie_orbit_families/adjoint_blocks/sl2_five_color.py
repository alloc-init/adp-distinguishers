"""Certified five-color local padding on the two-dimensional sl2 module.

Default: exact rational grades 0..6 and a bounded-minor grade-7 lower bound.
That mixed certificate suffices for the entire capped adjoint-family screen.
Use --rational to request the more expensive exact middle-grade elimination.
"""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import argparse,json,sys,time
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]/'fifth_pass/new_quiver_families'))
from stacked_cubic_relations import column_span_rank,nullspace_integer
sys.path.insert(0,str(HERE.parent))
from sl2_gate_profile import action

def local(ell,j,padding_degree,rational=False):
    colors=5;blocks=defaultdict(list)
    for P in combinations(range(colors),padding_degree):
        for J in combinations(range(15),j):
            colorcounts=[sum(x%colors==c for x in J)for c in range(colors)]
            hweight=sum((-2,0,2)[x//colors]for x in J)
            for v in range(ell+1):
                key=(tuple((c in P)-colorcounts[c]for c in range(colors)),hweight+ell-2*v)
                col={}
                for i in range(3):
                    for w,c0 in action(ell,i,v):
                        for c in range(colors):
                            h=colors*i+c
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
    ap=argparse.ArgumentParser();ap.add_argument('--grade',type=int);ap.add_argument('--rational',action='store_true');ap.add_argument('--verify',action='store_true');args=ap.parse_args()
    path=HERE/'sl2_five_color.json';data=json.loads(path.read_text())if path.exists()else dict(rows=[])
    if args.grade is not None:assert 0<=args.grade<=7
    for j in [args.grade] if args.grade is not None else range(8):
        if args.grade is None and not args.verify and any(x['j']==j for x in data['rows']):continue
        previous=next((x for x in data['rows']if x['j']==j),{})
        rational=args.rational or j<7 or bool(previous.get('pivot_stats'))
        st=time.perf_counter();r=local(1,j,2,rational);r['seconds']=time.perf_counter()-st
        data['rows']=[x for x in data['rows']if x['j']!=j]+[r]
        data['rows'].sort(key=lambda x:x['j']);path.write_text(json.dumps(data,indent=2)+'\n');print(r,flush=True)
    if len(data['rows'])==8:
        half=[r['certified_rank']for r in data['rows']]
        data['lower_profile']=half+half[-2::-1]+[0]
        data['scope']='Five-color K_(2;5) padding of the standard two-dimensional sl2 module; active outer dimension 15.'
        data['field_certificate']='Exact rational pivots below 2^250 on grades 0..6; independent-column integer minor bound below 2^250 on grade 7; duality for grades 8..14.'
        assert all(r['pivot_stats'].get('max_numerator',1)<2**250 for r in data['rows'])
        assert all(int(r['max_squared_hadamard_bound'])<2**500 for r in data['rows'])
        path.write_text(json.dumps(data,indent=2)+'\n');print('PROFILE',data['lower_profile'])
if __name__=='__main__':main()
