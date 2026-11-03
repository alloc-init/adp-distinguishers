"""Apply rank-five site certificates to the complete retained a=1 windows."""
from pathlib import Path
from fractions import Fraction as F
import sys,json,time,argparse
from math import comb

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'new_graded_families'))
from noncentral_pair_screen import params


def C(n,k):return comb(n,k) if n>=0 and 0<=k<=n else 0


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--capped',action='store_true');args=ap.parse_args()
    start=time.perf_counter()
    cert=json.loads(HERE.joinpath('paired_rank5_capped_certificate.json').read_text())
    assert cert['max_pivot_numerator_bits']<256
    profiles={int(k):v for k,v in cert['profiles'].items()}
    data=json.loads((HERE.parent/'new_graded_families/noncentral_pair_screen.json').read_text())
    rows=[];count=0;survivors=0;overall=None
    for window in data['surviving_windows']:
        if window['a']!=1:continue
        p=window['p'];m=2*p+1
        assert m>=15
        X={k:sum(r*C(m-5*k,p-j) for j,r in enumerate(profile)) for k,profile in profiles.items()}
        worst=None
        for lo,hi in window['n_ranges']:
            for n in range(lo,hi+1):
                old=params(p,1,n);N=old['size'];gamma=F(old['gate_lower'])
                tau_new=C(n,3)*X[3]+n*(n-1)*X[1]
                tau=max(old['padding_lower'],tau_new)
                assert tau>6*N
                score=F(4*(N-gamma),tau-6*N)
                result=dict(p=p,n=n,size=N,gate_lower=str(gamma),padding_lower=tau,
                            rank5_padding_lower=tau_new,previous_padding_lower=old['padding_lower'],
                            sufficient_c=str(score),sufficient_c_float=float(score))
                count+=1;survivors+=int(score>F(124437,100000))
                if worst is None or score>F(worst['sufficient_c']):worst=result
                if overall is None or score>F(overall['sufficient_c']):overall=result
        rows.append(dict(p=p,local_convolutions=X,worst=worst))
    out=dict(scope='Every retained a=1 survivor from the prior paired-family screen; finite integer enumeration using rigorous padding lower certificates.',
             cases=count,remaining_above_old_threshold=survivors,worst=overall,
             seconds=time.perf_counter()-start,rows=rows)
    HERE.joinpath('paired_rank5_capped_window_scan.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k!='rows'},indent=2))
