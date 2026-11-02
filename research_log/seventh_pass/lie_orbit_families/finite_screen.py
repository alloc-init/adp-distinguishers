"""Exact finite bounds for central Koszul amplification of all sl2 irreps."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json
HERE=Path(__file__).resolve().parent
SIXTH=HERE.parents[1]/'sixth_pass'
CAP=2**64

def C(n,k):return comb(n,k)if 0<=k<=n else 0

def gate(p,b):
    d=C(2*p+1,p)
    out=F(b*d*(2*p+2),2*p+1)-F((p*p-1)*d,4*p*p-1)
    assert out.denominator==1
    prof=(2*b-1,6*b-1,6*b-1,2*b-1)
    assert out==sum(r*C(2*p-3,p-j)for j,r in enumerate(prof))
    return int(out)

def main():
    profiles={}
    for b in(5,7):
        data=json.loads((HERE/f'sl2_padding_ell{b-1}.json').read_text())
        assert len(data['rows'])==27
        assert all(r['pivot_stats']['max_numerator']<2**250 for r in data['rows'])
        assert all(r['certified_rank']==r['modular_rank']for r in data['rows'])
        profiles[b]=data['lower_profile']
    alt=json.loads((SIXTH/'derivative_hankel/odd_local_profile.json').read_text())['lower_profile']
    small=json.loads((SIXTH/'derivative_hankel/small_outer.json').read_text())['results']
    rows=[]
    for p in range(2,33):
        m=2*p+1;d=C(m,p)
        xp=F(5*(p+1)*(11*p*p-20*p+6),m*(2*p-1)*(2*p-3))
        tp=xp*d;assert tp.denominator==1
        # Gate is already >=N for b>=17, whereas scalar padding >=6N
        # for every b>=9. Only b2..16 can matter; do not list huge b.
        assert F(p*p-1,2*p-1)<17
        assert 8*xp>9*6
        for b in range(2,17):
            N=b*d
            if N>CAP:continue
            G=gate(p,b)
            if b%2==0:
                Q=b*tp;method='invertible scalar factor'
            elif b==3:
                Q=next(r['padding_lower']for r in small if r['p']==p)if p<=6 else sum(v*C(m-15,p-j)for j,v in enumerate(alt))
                method='certified Alt3 profile'
            elif b in(5,7) and p>=4:
                Q=sum(v*C(m-9,p-j)for j,v in enumerate(profiles[b]))
                method='three-color local profile'
            else:
                Q=(b-1)*tp;method='rank b-1 scalar factor'
            assert Q>6*N,(p,b,Q,N)
            score=F(4*(N-G),Q-6*N)
            assert score<F(124437,100000)
            rows.append(dict(p=p,ell=b-1,b=b,size=N,coefficient_slots=3*m,curve_degree=3*m-1,
                             exact_pure_gate=G,padding_lower=int(Q),method=method,
                             sufficient_c=str(score),sufficient_c_float=float(score)))
    worst=max(rows,key=lambda r:F(r['sufficient_c']))
    bygroup={}
    for name,pred in [('even b',lambda b:b%2==0),('b=3',lambda b:b==3),('b=5',lambda b:b==5),('b=7',lambda b:b==7),('odd b>=9',lambda b:b>=9 and b%2)]:
        group=[r for r in rows if pred(r['b'])]
        bygroup[name]=max(group,key=lambda r:F(r['sufficient_c']))
    # Curve construction cap for full adjoint sl_n.
    admissible=[n for n in range(2,175)if n*n-1<=30000]
    result=dict(scope='All nontrivial irreducible sl2 factors, all p>=1 with b*binom(2p+1,p)<=2^64. The p1 family is scalar-full; b>=17 handled by gate and scalar padding inequalities.',
                characteristic='prime greater than2^250',worst=worst,groups=bygroup,checked_finite_pairs=len(rows),
                largest_adjoint_sl_n_under_slot_cap=max(admissible),rows=rows)
    (HERE/'finite_screen.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items()if k!='rows'},indent=2))
if __name__=='__main__':main()
