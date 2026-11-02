"""Small explicit quotient matrices for the d2 primitive-factor pair."""
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from random import Random
import argparse
import json
import sys
import time

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'fifth_pass/new_quiver_families'))
from stacked_cubic_relations import column_span_rank,nullspace_integer


def wedge(I,J):
    if set(I)&set(J):return None,0
    return tuple(sorted(I+J)),(-1)**sum(i>j for i in I for j in J)


def quotient(n,k):
    basis=list(combinations(range(n),k));relations={}
    for I in combinations(range(n),k-2):
        col={}
        for j in range(0,n,2):
            J,s=wedge((j,j+1),I)
            if s:col[J]=Fraction(s)
        while col:
            key=min(col);c=col[key]
            if key not in relations:
                relations[key]={r:a/c for r,a in col.items()};break
            for row,a in relations[key].items():
                z=col.get(row,0)-c*a
                if z:col[row]=z
                elif row in col:del col[row]
    return [I for I in basis if I not in relations],relations


def primitive_matrices():
    source,_=quotient(6,2);target,relations=quotient(6,3);index={I:i for i,I in enumerate(target)}
    matrices=[]
    for h in range(6):
        cols=[]
        for I in source:
            J,sgn=wedge((h,),I);v={J:Fraction(sgn)}if sgn else{}
            for key in sorted(relations):
                if key not in v:continue
                c=v[key]
                for row,a in relations[key].items():
                    z=v.get(row,0)-c*a
                    if z:v[row]=z
                    elif row in v:del v[row]
            assert all(x.denominator==1 for x in v.values())
            cols.append({index[J]:int(x)for J,x in v.items()})
        matrices.append(cols)
    assert len(source)==len(target)==14
    return matrices


def pair_columns(coefficients):
    mats=primitive_matrices();cols=[]
    for u in range(14):
        for v in range(14):
            col={}
            for i in range(6):
                for j in range(6):
                    c=coefficients[i][j]
                    if not c:continue
                    for x,a in mats[i][u].items():
                        for y,b in mats[j][v].items():
                            row=(x,y);col[row]=col.get(row,0)+c*a*b
            cols.append({r:a for r,a in col.items()if a})
    return cols


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--rational',action='store_true');args=parser.parse_args()
    rng=Random(20261102)
    choices={
        'identity':[[int(i==j)for j in range(6)]for i in range(6)],
        'paired_weights':[[([1,1,2,2,3,3][i]if i==j else 0)for j in range(6)]for i in range(6)],
        'generic_diagonal':[[i+1 if i==j else 0 for j in range(6)]for i in range(6)],
        'dense_signed':[[rng.choice((-1,1))for j in range(6)]for i in range(6)],
    }
    result=[]
    for name,coef in choices.items():
        start=time.perf_counter();cols=pair_columns(coef);proof={};rank,_=column_span_rank(cols,proof_stats=proof)
        stats={};exact=None
        if args.rational:
            rows=sorted({r for col in cols for r in col});mat=[[col.get(r,0)for col in cols]for r in rows]
            exact=len(cols)-len(nullspace_integer(mat,len(cols),stats));assert exact==rank
        row=dict(name=name,coefficients=coef,modular_rank=rank,exact_rank=exact,pivot_stats=stats,minor_certificate=proof,seconds=time.perf_counter()-start)
        result.append(row);print(json.dumps(row),flush=True)
    HERE.joinpath('even_pair_probe.json').write_text(json.dumps(dict(size=196,rows=result),indent=2)+'\n')


if __name__=='__main__':main()
