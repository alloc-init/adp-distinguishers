"""Apply retained universal linear/cubic relation profiles to finite stacks."""
from pathlib import Path
from fractions import Fraction as F
import json,time
from stacked_s1_pooled import pooled_rank_polynomial
from stacked_odd_forms_bounds import one,C,coefficient,kernels


if __name__=='__main__':
    cert=json.loads(Path(__file__).with_name('stacked_cubic_relation_tables.json').read_text())
    table={int(k):v for k,v in cert['best'].items()}
    assert table[10]==list(kernels(2,True))
    assert cert['max_hadamard_log2']<42 and cert['differential_hadamard_log2']<23
    start=time.perf_counter();rows=[]
    for q in [3,5]:
        for n in range(2*q+1,101):
            pp=pooled_rank_polynomial(n,q,table)
            sp=pooled_rank_polynomial(n,q,table,True)
            for a in range(q,n-q+1):
                A=2*C(n,a);B=C(n,a+q)
                if max(A,B)>2**64 or max(A,B)>2*min(A,B):continue
                old=one(n,a,q,2);b=old['b'];r=old['curve_rank_upper']
                rho=min(old['scalar_upper'],A-coefficient(sp,a),b)
                kernel=coefficient(pp,a)
                tau=min(old['tau_upper'],10*A-kernel,10*b)
                gamma=min(2*b,rho+r)
                score=F(4*(b-gamma),tau-6*b) if tau>6*b else None
                rows.append(dict(n=n,a=a,q=q,s=2,b=b,source=A,target=B,curve_rank=r,
                    scalar_upper=rho,gate_upper=gamma,tau_upper=tau,
                    gate_ratio=float(F(gamma,b)),tau_ratio=float(F(tau,b)),
                    kernel_lower=kernel,score=str(score) if score else None,
                    score_float=float(score) if score else None))
    best=max((r for r in rows if r['score'] is not None),key=lambda r:F(r['score']))
    out=dict(scope='Universal linear+cubic relations, pooled coordinate active profiles; s2 near-balanced 439-case grid.',
             cases=len(rows),seconds=time.perf_counter()-start,best=best,rows=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k!='rows'},indent=2))
