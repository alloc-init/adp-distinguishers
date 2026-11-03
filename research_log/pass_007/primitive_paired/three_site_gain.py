"""Certified three-site primitive padding gain and its finite consequences."""
from fractions import Fraction
from math import comb
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent


def C(n, k):
    return comb(n, k) if n >= 0 and 0 <= k <= n else 0


def P(n, k):
    return max(0, C(n, k)-C(n, k-2))


def d6_certificate():
    ordinary = json.loads((HERE/'three_site_seven_seed0.json').read_text())
    quotient = json.loads((HERE/'three_site_seven_seed0_quotient.json').read_text())
    assert ordinary['coefficients'] == quotient['coefficients'] == [[1]*5 for _ in range(3)]
    profile = ordinary['lower_profile']
    assert profile == [30,210,630,1028,630,210,30,0]
    assert all(r['lower_rank'] == r['modular_rank'] for r in ordinary['rows'])
    assert all(int(r['max_squared_hadamard_bound']) < 2**202 for r in ordinary['rows'])
    qrow = quotient['rows'][0]
    assert qrow['j'] == 1 and qrow['active_dimension'] == 8 and qrow['quotient']
    assert qrow['lower_rank'] == 240
    assert qrow['pivot_stats']['max_numerator'] <= 2
    eight = [(profile[k] if k < 8 else 0)+(profile[k-1] if k else 0) for k in range(9)]
    eight[1] = qrow['lower_rank']
    B = P(46,20)
    Q = sum(v*P(40,20-k) for k,v in enumerate([10,60,150,150,60,10,0]))
    X = sum(v*P(38,20-k) for k,v in enumerate(eight) if 0 <= 20-k <= 19)
    six_upper = sum(v*P(40,20-k) for k,v in enumerate([30,180,450,450,180,30,0]))
    assert Q == 20313575060660 and X == 64253400657180
    assert six_upper == 3*Q
    return dict(primitive_size=B,primitive_padding=Q,three_site_lower=X,
                gain=X-3*Q,active_eight_profile=eight,
                six_direction_upper=six_upper,
                characteristic='Every prime greater than 2^250')


def paired_multiplicity(n, a):
    total = 0
    for ell in range(a):
        k = 2*a+1-2*ell
        h = a-ell-1
        catalan = C(2*h,h)-C(2*h,h-1)
        total += C(n,k)*C(n-k,ell)*catalan
    return total


def main():
    cert = d6_certificate()
    data = json.loads((HERE/'scan.json').read_text())
    rows = []
    for old in data['rows']:
        Q = old['padding_lower']
        W = 0
        if old['d'] == 6:
            W = paired_multiplicity(old['n'],old['a'])
            Q = max(Q,cert['primitive_padding']*old['paired_size']+W*cert['gain'])
        N,G = old['size'],old['gate_lower']
        assert Q > 6*N
        ratio = max(Fraction(0),Fraction(4*(N-G),Q-6*N))
        rows.append(dict(d=old['d'],n=old['n'],a=old['a'],size=N,
                         paired_primitive_multiplicity=W,gate_lower=G,
                         padding_lower=Q,sufficient_ratio=str(ratio),decimal=float(ratio)))
    worst = max(rows,key=lambda r:Fraction(r['sufficient_ratio']))
    worst_d6 = max((r for r in rows if r['d']==6),key=lambda r:Fraction(r['sufficient_ratio']))
    remaining = [r for r in rows if Fraction(r['sufficient_ratio']) > Fraction(124437,100000)]
    result = dict(scope='Supplement to the existing mixed-family gate screen; the new padding bound is curve-independent. Preserve the gate scope stated in the main family proof.',
                  certificate=cert,count=len(rows),remaining=len(remaining),worst=worst,worst_d6=worst_d6,rows=rows)
    (HERE/'three_site_gain.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2))


if __name__ == '__main__':
    main()
