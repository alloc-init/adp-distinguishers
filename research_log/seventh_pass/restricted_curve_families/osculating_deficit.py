"""Upper responses plus exact degeneration nc-lower bounds; no full-nc claim."""
from pathlib import Path
from fractions import Fraction as F
from math import comb
import json,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'fifth_pass/nonfree_syzygies'))
from finite_bounds import pooled_one
rows=[]
for local in json.loads(HERE.joinpath('local_triple_matching.json').read_text()):
    n,a=local['n'],local['a']
    if a<3:continue
    old=pooled_one(3,a);b=local['rank_by_matching'];N=local['size']
    G=int(old['gate_upper']);Q=int(old['tau_upper'])
    assert Q>6*b
    row=dict(n=n,a=a,matrix_size=N,coefficient_dimension=3*n-8,curve_degree=3*n-9,
             curve_rank=comb(n-3,a),nc_rank_lower=b,nc_rank_upper=N,
             gate_upper=G,padding_upper=Q,certified_gate_deficit=b-G,
             certified_necessary_c=str(F(4*(b-G),Q-6*b)),
             certified_necessary_c_float=float(F(4*(b-G),Q-6*b)))
    rows.append(row)
result=dict(scope='Actual osculating curve; nc rank bounded from below by a coherent degeneration. No full nc rank is assumed.',rows=rows)
HERE.joinpath('osculating_deficit.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(rows[-1],indent=2))
