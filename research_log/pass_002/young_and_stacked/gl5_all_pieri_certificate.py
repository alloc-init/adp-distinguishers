"""Exact positive-polynomial proof for all GL5 single-cell Pieri pairs.
Run from the repository root. No numerical rank sampling or external packages.
"""
from fractions import Fraction
from itertools import permutations
from hashlib import sha256
from pathlib import Path
import json,time
from gl5_positive_probe import calculate,add,mul_linear,ZERO
from pieri_scan import response
DIR=Path(__file__).resolve().parent

def evaluate(p,point):
 return sum(c*__import__('math').prod(x**a for x,a in zip(point,mon)) for mon,c in p.items())

def candidates(f,g):
 one={ZERO:1};two={ZERO:2};linear={ZERO:1,(0,1,0,0):2}
 return [
  ('source',f,one),('target',g,one),('equal',add(f,g),two),
  ('source_weighted',add(mul_linear(f,[1,0,1,0,0]),mul_linear(g,[0,0,1,0,0])),linear),
  ('target_weighted',add(mul_linear(f,[0,0,1,0,0]),mul_linear(g,[1,0,1,0,0])),linear)]

def main():
 start=time.perf_counter();cert=[];checks=0
 for row in [1,2,3]:
  for order in permutations(range(4)):
   f,g=calculate(row,order)
   for point in [(0,0,0,0),(1,2,3,4),(4,0,2,1),(0,7,0,9)]:
    gaps=[0]*4
    for rank,i in enumerate(order):gaps[i]=sum(point[:rank+1])+int(i==row-1)
    lam=[sum(gaps[i:]) for i in range(5)]
    m,n,t=response(lam,row)
    assert evaluate(f,point)==288*(t-6*m)
    assert evaluate(g,point)==288*(t-6*n)
    checks+=1
   for name,h,w in candidates(f,g):
    residual=add(h,w,-5*288)
    if all(c>=0 for c in residual.values()):
     serial=json.dumps(sorted((list(k),v) for k,v in residual.items()),separators=(',',':'))
     cert.append(dict(row=row+1,order=order,weight_choice=name,monomials=len(residual),degree=max(map(sum,residual)),minimum_nonzero_coefficient=min(residual.values()),residual_sha256=sha256(serial.encode()).hexdigest()))
     break
   else:raise AssertionError(('uncertified chamber',row,order))
 assert len(cert)==72
 output=dict(theorem='tau >= 6 min(source_dimension,target_dimension) + 5 for all inner-cell GL5 Pieri pairs',characteristic='zero',normalizing_denominator=288,certified_chambers=72,independent_dimension_checks=checks,seconds=time.perf_counter()-start,code_sha256={p:sha256((DIR/p).read_bytes()).hexdigest() for p in ['gl5_all_pieri_certificate.py','gl5_positive_probe.py','pieri_scan.py']},chambers=cert)
 (DIR/'gl5_all_pieri_certificate.json').write_text(json.dumps(output,indent=2)+'\n')
 print(json.dumps({k:v for k,v in output.items() if k not in ['chambers','code_sha256']},indent=2))
if __name__=='__main__':main()
