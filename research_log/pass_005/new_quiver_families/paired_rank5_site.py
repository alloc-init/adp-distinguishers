"""Calibrated rank-five-site lower profile for the paired a=1 family.

Only small weight-orbit representative blocks are eliminated. Rational
pivot numerators give a characteristic certificate independent of the
coarser determinant Hadamard bounds.
"""
from pathlib import Path
import json,time,argparse
from paired_rank3_site import local,C


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--grade',type=int)
    ap.add_argument('--verify',action='store_true',help='Recompute all noncentral rational certificates and the central capped-minor witness.')
    args=ap.parse_args()
    path=Path(__file__).with_suffix('.json')
    data=json.loads(path.read_text()) if path.exists() else dict(rows=[])
    seen=set() if args.verify else {row['j'] for row in data['rows']}
    grades=[args.grade] if args.grade is not None else list(range(7))
    for j in grades:
        if j in seen:continue
        t=time.perf_counter();row=local(3,j,2,colors=5);row['seconds']=time.perf_counter()-t
        row['pivot_numerator_bits']=row['rational_pivot_stats']['max_numerator'].bit_length()
        data['rows']=[z for z in data['rows'] if z['j']!=j]+[row]
        data['rows'].sort(key=lambda z:z['j'])
        data['scope']='Exact rational rank of the fixed rank-five-site mask; nonzero pivot numerator bound certifies intended characteristic.'
        path.write_text(json.dumps(data,indent=2)+'\n')
        print(json.dumps(row),flush=True)
    if set(range(7))<={row['j'] for row in data['rows']}:
        half={row['j']:row['rank'] for row in data['rows']}
        central_path=path.with_name('paired_rank5_central_modular.json')
        if args.verify or not central_path.exists():
            t=time.perf_counter();central=local(3,7,2,check_rational=False,colors=5)
            central['seconds']=time.perf_counter()-t
            central_path.write_text(json.dumps(central,indent=2)+'\n')
        else:central=json.loads(central_path.read_text())
        assert int(central['safe_squared_hadamard_bound'])<2**500
        half[7]=central['rank_lower_from_250_bit_minors']
        maxbits=max(row['pivot_numerator_bits'] for row in data['rows'] if row['j']<7)
        assert maxbits<250
        certificate=dict(scope='Exact rational-pivot ranks at j0..6; central j7 uses only integer-norm-certified minors below2^250; duality fills other grades.',
            profiles={1:[10,50,100,50,10,0],3:[half[min(j,14-j)] for j in range(15)]+[0]},
            max_pivot_numerator_bits=maxbits,characteristic_sufficient='greater than2^250',
            central_safe_squared_hadamard_bound=central['safe_squared_hadamard_bound'])
        path.with_name('paired_rank5_capped_certificate.json').write_text(json.dumps(certificate,indent=2)+'\n')
        print(json.dumps(certificate),flush=True)
