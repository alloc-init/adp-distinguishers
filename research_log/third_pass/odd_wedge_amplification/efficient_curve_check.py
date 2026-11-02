"""Finite combinatorial calibration of the leading-minor curve proof."""
from math import comb
from itertools import combinations,permutations
import json,time

def degree(n,q):
 c=2*q-2
 return comb(n+c,q)-1-sum(comb(c,j) for j in range(1,q+1))

if __name__=='__main__':
 st=time.perf_counter();cases=0;minors=0;terms=0
 for n in range(1,11):
  for q in range(1,min(n,5)+1):
   c=2*q-2;seen=set()
   for I in combinations(range(n),q):
    ex=[sum(comb(I[pi[j]]+c,j+1)-comb(c,j+1) for j in range(q)) for pi in permutations(range(q))]
    diagonal=sum(comb(I[j]+c,j+1)-comb(c,j+1) for j in range(q))
    assert max(ex)==diagonal and ex.count(diagonal)==1 and diagonal not in seen
    seen.add(diagonal);minors+=1;terms+=len(ex)
   assert max(seen)==degree(n,q);cases+=1
 rows=[]
 data=json.load(open('research_log/third_pass/odd_wedge_amplification/finite_amplifier_bounds.json'))
 for r in data['rows']:
  d=r['m']*(degree(r['n'],r['q'])+1)-1
  rows.append(dict(c=r['c'],p=r['p'],q=r['q'],a=r['a'],old_bits=r['curve_degree_bits'],new_degree=str(d),new_bits=d.bit_length(),below_2_240=d<2**240))
 out=dict(seconds=time.perf_counter()-st,cases=cases,minors=minors,permutation_terms=terms,finite_certificates=rows)
 with open('research_log/third_pass/odd_wedge_amplification/efficient_curve_check.json','w') as f:json.dump(out,f,indent=2)
 print(json.dumps(out,indent=2))
