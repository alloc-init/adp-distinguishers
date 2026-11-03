"""Three independent outer directions per occupied paired site.

The local coefficient is sum_c padding_e_c wedge outer_e_(i,c) wedge eta_i.
eta_i is an even commuting site replacement. Weight blocks make the full
k=1,3 computation small. Ranks are certified by integral bounded minors.
"""
from itertools import combinations
from collections import defaultdict
from pathlib import Path
from math import comb
from fractions import Fraction as F
import json,time
from stacked_cubic_relations import column_span_rank,nullspace_integer


def C(n,k):return comb(n,k) if n>=0 and 0<=k<=n else 0


def compare_windows(profiles):
    windows=Path(__file__).resolve().parent.parent/'new_graded_families/noncentral_pair_screen.json'
    data=json.loads(windows.read_text());rows=[]
    for window in data['surviving_windows']:
        if window['a']!=1:continue
        p=window['p'];m=2*p+1;d=C(m,p)
        x=F(5*(p+1)*(11*p*p-20*p+6),m*(2*p-1)*(2*p-3));tp=x*d
        assert tp.denominator==1
        ranks={k:sum(v*C(m-3*k,p-j) for j,v in enumerate(profile)) for k,profile in profiles.items()}
        ratios=[]
        for lo,hi in window['n_ranges']:
            for n in [lo,hi]:
                tau=C(n,3)*ranks[3]+n*(n-1)*ranks[1]
                old=tp*n*C(n,2);ratios.append((F(tau,old),n))
        best,n=max(ratios);assert best<1
        rows.append(dict(p=p,n_for_max=n,ratio_to_existing=str(best),ratio_float=float(best),active_convolutions=ranks))
    out=dict(scope='Exact endpoint comparison; ratio is affine in1/n, so endpoints control each survivor interval.',
             max_ratio=max(row['ratio_float'] for row in rows),rows=rows)
    Path(__file__).with_name('paired_rank3_window_comparison.json').write_text(json.dumps(out,indent=2)+'\n')


def local(k,j,a,check_rational=True,colors=3):
    v=(k-1)//2;blocks=defaultdict(list)
    for P in combinations(range(colors),a):
        for J in combinations(range(colors*k),j):
            sitecounts=[sum(x//colors==i for x in J) for i in range(k)]
            colorcounts=[sum(x%colors==c for x in J) for c in range(colors)]
            for V in combinations(range(k),v):
                weight=tuple(sitecounts[i]-(i in V) for i in range(k))+tuple((c in P)-colorcounts[c] for c in range(colors))
                col={}
                for i in range(k):
                    if i in V:continue
                    for c in range(colors):
                        h=colors*i+c
                        if c in P or h in J:continue
                        row=(tuple(sorted(P+(c,))),tuple(sorted(J+(h,))),tuple(sorted(V+(i,))))
                        col[row]=(-1)**(sum(x<c for x in P)+sum(x<h for x in J))
                blocks[weight].append(col)
    rank=0;safe_rank=0;bound=0.;maxshape=[0,0];nrblocks=0;orbit_cache={};pivot_stats={};safe_squared_bound=1
    for w,cols in blocks.items():
        # Independent site and color permutations give signed row/column
        # equivalences. Their orbit is determined by the two weight multisets.
        orbit=(tuple(sorted(w[:k])),tuple(sorted(w[k:])))
        if orbit not in orbit_cache:
            proof={};r,bd=column_span_rank(cols,proof_stats=proof)
            rows=sorted({x for col in cols for x in col})
            if check_rational:
                matrix=[[col.get(row,0) for col in cols] for row in rows]
                rational_rank=len(cols)-len(nullspace_integer(matrix,len(cols),pivot_stats))
                assert rational_rank==r,(k,j,a,r,rational_rank)
            orbit_cache[orbit]=(r,bd,[len(rows),len(cols)],proof.get('safe_rank',0),proof.get('safe_squared_hadamard_bound',1))
        r,bd,shape,safe,sq=orbit_cache[orbit]
        assert shape[1]==len(cols)
        rank+=r;safe_rank+=safe;bound=max(bound,bd);maxshape=max(maxshape,shape);nrblocks+=1
        safe_squared_bound=max(safe_squared_bound,sq)
    return dict(k=k,j=j,padding_active_degree=a,colors=colors,rank=rank,
                max_hadamard_log2=bound,largest_weight_block=maxshape,weight_blocks=nrblocks,
                weight_orbits=len(orbit_cache),rational_pivot_stats=pivot_stats,
                rank_lower_from_250_bit_minors=safe_rank,
                safe_squared_hadamard_bound=str(safe_squared_bound),
                safe_squared_hadamard_bits=safe_squared_bound.bit_length())


if __name__=='__main__':
    start=time.perf_counter();rows=[];profiles={};maxbound=0.
    for k in [1,3]:
        profile=[]
        for j in range(3*k+1):
            stages=[local(k,j,a) for a in range(3)]
            rows.extend(stages);profile.append(stages[0]['rank']+2*stages[1]['rank']+stages[2]['rank'])
            maxbound=max(maxbound,*(z['max_hadamard_log2'] for z in stages))
        profiles[k]=profile
        print(json.dumps(dict(k=k,profile=profile,elapsed=time.perf_counter()-start)),flush=True)
    out=dict(scope='Exact rational ranks of the fixed rank-three site mask, and modular lower certificates with integer minor bounds.',
             prime=1009,max_hadamard_log2=maxbound,profiles=profiles,
             seconds=time.perf_counter()-start,rows=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    compare_windows(profiles)
    print(json.dumps({k:v for k,v in out.items() if k!='rows'}))
