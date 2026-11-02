"""Exact small active-block ranks for primitive vector padding.

The cokernel of the induced quotient map is the cokernel of [D, relations].
Exact rational column elimination records every pivot numerator/denominator;
when their prime factors stay below the characteristic it is the same
elimination over that characteristic. No generic-rank upper bound is
inferred from a random specialization.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import factorial
from pathlib import Path
import argparse
import hashlib
import json
import time

HERE=Path(__file__).resolve().parent

def wedge(I,J):
    if set(I)&set(J):return None,0
    return tuple(sorted(I+J)),(-1)**sum(i>j for i in I for j in J)


def exact_rank(columns):
    pivots={};maxnum=maxden=1
    for original in columns:
        v={r:Fraction(a) for r,a in original.items() if a}
        while v:
            key=min(v);coefficient=v[key]
            if key not in pivots:
                maxnum=max(maxnum,abs(coefficient.numerator))
                maxden=max(maxden,coefficient.denominator)
                pivots[key]={r:a/coefficient for r,a in v.items()}
                break
            for r,a in pivots[key].items():
                value=v.get(r,0)-coefficient*a
                if value:v[r]=value
                elif r in v:del v[r]
    return len(pivots),dict(max_pivot_numerator=maxnum,max_pivot_denominator=maxden)


def columns(q,s,k):
    """q=6: five active vectors exclude e5; q=5: all five active."""
    assert q in (5,6) and s>=1
    # For q=5, omega=e0e1+e2e3 and e4 is radical. For q=6 add e4e5.
    pairs=[(2*i,2*i+1) for i in range(q//2)]
    omega=[]
    for chosen in combinations(pairs,s):
        term=tuple(x for pair in chosen for x in pair)
        omega.append((term,factorial(s)))
    D=[]
    for I in combinations(range(5),2):
        for J in combinations(range(q),k):
            col={}
            for i in range(5):
                K,sign1=wedge((i,),I);L,sign2=wedge((i,),J)
                if sign1 and sign2:col[K,L]=sign1*sign2
            D.append(col)
    rel=[]
    lower=k+1-2*s
    if lower>=0:
        for I in combinations(range(5),3):
            for J in combinations(range(q),lower):
                col={}
                for W,value in omega:
                    K,sign=wedge(W,J)
                    if sign:col[I,K]=value*sign
                rel.append(col)
    return D,rel

@lru_cache(None)
def local(q,s,k):
    if k<0 or k>=q:return dict(q=q,power=s,degree=k,rank=0)
    start=time.perf_counter();D,rel=columns(q,s,k)
    relation_rank,relstats=exact_rank(rel)
    joint_rank,stats=exact_rank(rel+D)
    encoded=json.dumps([[[(str(r)),v]for r,v in sorted(c.items())]for c in rel+D],separators=(',',':')).encode()
    return dict(q=q,power=s,degree=k,rank=joint_rank-relation_rank,
                relation_rank=relation_rank,augmented_rank=joint_rank,
                source_columns=len(D),relation_columns=len(rel),
                pivot_stats=stats,relation_pivot_stats=relstats,
                matrix_sha256=hashlib.sha256(encoded).hexdigest(),
                seconds=time.perf_counter()-start)


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--calibrate',action='store_true');args=ap.parse_args()
    if args.calibrate:
        print(json.dumps(local(6,1,2),indent=2));return
    start=time.perf_counter();rows=[]
    for q in (5,6):
        for s in range(1,q//2+2):
            for k in range(q):rows.append(local(q,s,k))
    profiles={f'{q}:{s}':[local(q,s,k)['rank']for k in range(q)]+[0]
              for q in (5,6) for s in range(1,q//2+2)}
    result=dict(scope='Exact K_(2;5) padding of multiplication by the first five vectors on Lambda(F^q)/(omega^s), omega standard maximal rank.',
                profiles=profiles,seconds=time.perf_counter()-start,
                max_pivot_numerator=max(r['pivot_stats']['max_pivot_numerator']for r in rows),
                max_pivot_denominator=max(r['pivot_stats']['max_pivot_denominator']for r in rows),rows=rows)
    HERE.joinpath('local_padding.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items()if k!='rows'},indent=2))

if __name__=='__main__':main()
