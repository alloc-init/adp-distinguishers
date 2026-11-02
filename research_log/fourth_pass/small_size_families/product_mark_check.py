"""Independent finite-matrix verification of the two-active-vector gate formula."""
from itertools import combinations
from math import comb
from pathlib import Path
from fractions import Fraction as F
import json,time
from full_scalar_factor import rank_mod

def wedge(n,p,i):
    src=list(combinations(range(n),p));dst=list(combinations(range(n),p+1));idx={v:k for k,v in enumerate(dst)}
    out=[[0]*len(src) for _ in dst]
    for j,I in enumerate(src):
        if i not in I:out[idx[tuple(sorted(I+(i,))) ]][j]=(-1)**sum(x<i for x in I)
    return out

def kron_diag(M,diagonal):
    N=len(diagonal)
    return [[M[i//N][j//N]*diagonal[i%N] if i%N==j%N else 0 for j in range(len(M[0])*N)] for i in range(len(M)*N)]

def main():
    start=time.perf_counter();rows=[]
    for p,N in [(1,2),(1,3),(2,2),(2,3)]:
        for r in range(1,N+1):
            P=kron_diag(wedge(2*p+1,p,0),[1]*r+[0]*(N-r));Y=kron_diag(wedge(2*p+1,p,1),[1]*N)
            size=len(P);gate=[P[i]+Y[i] for i in range(size)]+[[0]*size+P[i] for i in range(size)]
            expected=comb(2*p,p)*(N+r)
            for prime in (2,65521):
                observed=rank_mod(gate,prime);assert observed==expected
                rows.append(dict(p=p,N=N,r=r,prime=prime,rank=observed,formula=expected))
    for p in range(2,100):
        D=F(2*(p-1)*(2*p-1)*(2*p-3),7*p**3+27*p*p-58*p+12)
        assert D<F(8,7)
    out=dict(scope='Checks of the explicit specialized gate; the note proves the generic lower bound and all-parameter inequality.',seconds=time.perf_counter()-start,cases=len(rows),checks=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(dict(seconds=out['seconds'],cases=len(rows))))
if __name__=='__main__':main()
