"""Product-gate/padding consequences of a scalar rank169 primitive pair."""
from fractions import Fraction as F
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent

def main():
    baseline=json.loads(HERE.joinpath('balanced_products.json').read_text())
    primitive=json.loads((HERE.parent/'primitive_paired/scan.json').read_text())['outer_padding']
    rows=[]
    for old in baseline['rows']:
        ds=old['factor_parameters']
        if len(ds)!=3 or ds[:2]!=[2,2]:continue
        d=ds[-1];f=old['factors'][-1];B=old['size']
        q=primitive[str(d)]['exact']
        product_gate=f['r']*(169+81)
        product_padding=q*169
        G=max(old['gate_lower'],product_gate)
        Q=max(old['padding_lower'],product_padding)
        assert G<=old['gate_upper'] and Q<=old['padding_upper']
        ratio=F(4*max(0,B-G),Q-6*B) if Q>6*B else None
        rows.append(dict(parameters=ds,size=B,curve_degree=old['curve_degree'],
                         mark=old['mark'],pair_scalar_rank=169,pair_mark=81,
                         outer_exact_padding=q,product_gate_lower=product_gate,
                         gate_lower=G,product_padding_lower=product_padding,
                         padding_lower=Q,sufficient_ratio=str(ratio)if ratio is not None else None,
                         sufficient_decimal=float(ratio)if ratio is not None else None,
                         excluded=ratio is not None and ratio<=F(124437,100000),
                         baseline_gate_deficit=bool(old['gate_deficit_lower'])))
    excluded=[r for r in rows if r['excluded']]
    assert [r['parameters']for r in excluded]==[[2,2,2],[2,2,3]]
    assert [r['sufficient_ratio']for r in excluded]==['988/2415','8184/8869']
    assert not any(r['baseline_gate_deficit']for r in excluded)
    result=dict(scope='Later product-gate and padding lower bounds for the six triples with two d2 factors; all full coefficient-spanning curves are covered.',
                historical_new_constructions=baseline['new_product_cases'],
                additional_excluded=len(excluded),remaining_unresolved=baseline['new_product_cases']-len(excluded),
                remaining_proved_gate_deficits=baseline['certified_gate_deficit_cases'],rows=rows)
    HERE.joinpath('even_pair_consequences.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
