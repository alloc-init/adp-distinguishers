"""Certified sparse seven-direction three-site padding witness.

The primitive quotient is handled separately by its spectator decomposition;
this computes the ordinary exterior factor on seven active directions.
"""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from random import Random
import argparse
import json
import sys
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'fifth_pass/new_quiver_families'))
from stacked_cubic_relations import column_span_rank, nullspace_integer


def weight(P, Q, J):
    return sum(c-2 for c in P)+sum(i-1 for i in Q)+sum(0 if x == 7 else 3-x for x in J)


def local(j, coefficients, rational=False, quotient_eight=False):
    start = time.perf_counter()
    q = 8 if quotient_eight else 7
    assert not quotient_eight or j == 1
    blocks = defaultdict(list)
    for P in combinations(range(5), 2):
        for i0 in range(3):
            Q = (i0,)
            for J in combinations(range(q), j):
                col = {}
                for i in range(3):
                    if i in Q:
                        continue
                    for c in range(5):
                        x = i+c
                        if c in P or x in J:
                            continue
                        sgn = (-1)**(sum(z<c for z in P)+sum(z<x for z in J))
                        row = (tuple(sorted(P+(c,))), tuple(sorted(Q+(i,))), tuple(sorted(J+(x,))))
                        col[row] = sgn*coefficients[i][c]
                # The unused eighth vector has weight zero.
                w = weight(P, Q, J)
                assert all(weight(*row) == w for row in col)
                blocks[w].append(col)
    relations = defaultdict(list)
    if quotient_eight:
        for P in combinations(range(5), 3):
            for Q in combinations(range(3), 2):
                col = {(P,Q,pair): 1 for pair in ((0,6),(1,5),(2,4),(3,7))}
                assert all(weight(*row) == weight(P,Q,()) for row in col)
                relations[weight(P,Q,())].append(col)
    total = 0
    stats = {}
    maxshape = 0
    maxbound = 1
    detail = []
    for w in sorted(set(blocks)|set(relations)):
        cols = blocks[w]
        rels = relations[w]
        proof = {}
        rank, _ = column_span_rank(rels+cols, proof_stats=proof)
        relrank, _ = column_span_rank(rels)
        # Distinct relations have disjoint (padding, Boolean) supports,
        # with a coefficient one, so this is their exact rank in any field.
        assert relrank == len(rels)
        rows = sorted({row for col in rels+cols for row in col})
        if rational:
            mat = [[col.get(row,0) for col in rels+cols] for row in rows]
            exact = len(rels+cols)-len(nullspace_integer(mat,len(rels+cols),stats))
            assert exact == rank
            lower = rank-relrank
        else:
            lower = max(0,proof.get('safe_rank',0)-relrank)
        total += lower
        maxshape = max(maxshape,len(rows),len(rels+cols))
        maxbound = max(maxbound,proof.get('safe_squared_hadamard_bound',1))
        detail.append(dict(weight=w,rank=rank-relrank,lower=lower,rows=len(rows),columns=len(cols),relations=len(rels)))
    assert maxbound < 2**500
    assert stats.get('max_numerator',1) < 2**250
    return dict(j=j,active_dimension=q,quotient=quotient_eight,lower_rank=total,
                modular_rank=sum(r['rank'] for r in detail),max_weight_block=maxshape,
                max_squared_hadamard_bound=str(maxbound),pivot_stats=stats,
                rows=detail,seconds=time.perf_counter()-start)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--grade',type=int)
    parser.add_argument('--rational',action='store_true')
    parser.add_argument('--seed',type=int,default=0)
    parser.add_argument('--quotient-eight',action='store_true')
    args = parser.parse_args()
    rng = Random(args.seed)
    coefficients = [[1 if args.seed == 0 else rng.choice((-1,1)) for c in range(5)] for i in range(3)]
    rows = [local(j,coefficients,args.rational,args.quotient_eight)
            for j in ([args.grade] if args.grade is not None else range(7))]
    data = dict(coefficients=coefficients,seed=args.seed,rows=rows)
    if args.grade is None:
        data['lower_profile']=[r['lower_rank'] for r in rows]+[0]
    path = HERE/f'three_site_seven_seed{args.seed}'
    if args.quotient_eight:
        path = path.with_name(path.name+'_quotient')
    elif args.grade is not None:
        path = path.with_name(path.name+f'_grade{args.grade}')
    path.with_suffix('.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps(dict(coefficients=coefficients,rows=[{k:v for k,v in r.items() if k!='rows'}for r in rows]),indent=2))


if __name__ == '__main__':
    main()
