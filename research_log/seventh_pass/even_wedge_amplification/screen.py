"""Exact finite lower-response screen for K_p tensor wedge by two-forms."""
from math import comb
from fractions import Fraction as F
from pathlib import Path
import json,time
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
C=lambda n,k:comb(n,k)if 0<=k<=n else 0
BAR=F(124437,100000)

def main():
    start=time.perf_counter()
    cert=json.loads((ROOT/'research_log/fifth_pass/new_quiver_families/paired_rank5_capped_certificate.json').read_text())
    r3=cert['profiles']['3']
    rows=[]
    for p in range(1,33):
        m=2*p+1;d=C(m,p);alpha=F(p+1,m)
        tp=F(24)if p==1 else F(5*(p+1)*(11*p*p-20*p+6),m*(2*p-1)*(2*p-3))*d
        assert tp.denominator==1
        for a in range(1,100):
            n=2*a+2;L=C(n,a);N=d*L;slots=m*C(n,2)
            if N>2**64 or slots>30000:break
            beta=F(C(2*a,a),L)
            gate=alpha*(1+beta)*N
            padding=tp*L
            gain=0
            if m>=20:
                x3=sum(v*C(m-15,p-j)for j,v in enumerate(r3))
                delta=x3-3*tp
                w=sum(C(a+1,k)*2**(a+1-k)*C(k-3,(k-3)//2)//((k-1)//2)
                      for k in range(3,a+2,2))
                # The division is exact termwise: Cat_((k-3)/2).
                identity=sum(C(a+1,k)*2**(a+1-k)*C(k,(k-1)//2)
                             for k in range(1,a+2,2))
                assert identity==L
                gain=max(0,w*delta)
                padding+=gain
            assert padding>6*N
            score=max(F(0),F(4*(N-gate),padding-6*N))
            rows.append(dict(p=p,a=a,ambient=n,size=N,coefficient_dimension=slots,
                             available_curve_degree_bound=m*(2*(C(n,2)-1)+1)-1,
                             gate_lower=str(gate),padding_lower=int(padding),
                             catalan_gain=int(gain),sufficient_c=str(score),decimal=float(score)))
    remaining=[r for r in rows if F(r['sufficient_c'])>BAR]
    result=dict(scope='Full two-form coefficient spaces; dimension<=30000 and square size<=2^64; all actual curves by pure-mark degeneration.',checked=len(rows),remaining=len(remaining),
                target=str(BAR),worst=max(rows,key=lambda r:F(r['sufficient_c'])),
                known_curve_below_30000=sum(r['available_curve_degree_bound']<30000 for r in rows),
                rows=rows,seconds=time.perf_counter()-start)
    HERE.joinpath('screen.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items()if k!='rows'},indent=2))
    print('remaining triples',[(r['p'],r['a'],r['decimal'])for r in remaining])
if __name__=='__main__':main()
