"""Exact finite scan of all self-dual SL_5 and SL_7 sectors within 2^64.

For any odd q, self-complementary mu has central height a+b when n=2a+2b+1.
Its dimension is at least C(n,a+b): its highest GL_n weight contains that
fundamental weight, and every Weyl dimension factor is monotone in the
nonnegative Dynkin coordinates. Hence n<=67 and a+b<=33 are necessary.
Only a>=3 can support the degree-three syzygy used in this certificate.
"""
from itertools import combinations_with_replacement
from pathlib import Path
from fractions import Fraction as F
import json,time
from isotypic_sector_scan import sector,sector_bounds


def main():
    start=time.perf_counter()
    calibration=sector_bounds(3,(4,3,2,1,0))
    print('Calibration seconds',time.perf_counter()-start,flush=True)
    rows=[];screened=0
    for q in (5,7):
        for a in range(3,34):
            for b in range(34-a):
                n=2*a+2*b+1
                for cs in combinations_with_replacement(range(b+1),(q-3)//2):
                    mu=(2*b,)+tuple(b+c for c in reversed(cs))+(b,)+tuple(b-c for c in cs)+(0,)
                    screened+=1
                    if sector(n,a,mu)>2**64:continue
                    rows.append(sector_bounds(a,mu))
        print('Completed q',q,'elapsed',time.perf_counter()-start,'accepted',len(rows),flush=True)
    eligible=[z for z in rows if z['cubic_ratio']]
    new=[z for z in eligible if z['b']]
    out=dict(scope='All q=5,7 self-complementary isotypic sectors with a>=3 and size<=2^64; exact sufficient scalar/padding bounds, not actual-rank exclusions.',
             screened=screened,cases=len(rows),seconds=time.perf_counter()-start,
             best=max(eligible,key=lambda z:F(z['cubic_ratio'])),
             best_nonrectangular=max(new,key=lambda z:F(z['cubic_ratio'])),rows=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k!='rows'},indent=2))


if __name__=='__main__':main()
