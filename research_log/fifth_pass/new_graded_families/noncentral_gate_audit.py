"""Small explicit matrix checks of the exact diagonal rank/gate formulas.

This is a consistency audit; the characteristic-independent local-complex
argument supplies the rank formulas, not these modular samples.
"""
from itertools import combinations
from pathlib import Path
import sys,json,time
import numpy as np

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'research_log/audit_extensions'))
from verify_chain import rank
from noncentral_pair_screen import C,diagonal_rank,marked_gate_lower

PRIME=65521


def insert(i,s):
    if i in s:return None,0
    return tuple(sorted(s+(i,))),(-1)**sum(j<i for j in s)


def remove(i,s):
    if i not in s:return None,0
    return tuple(j for j in s if j!=i),(-1)**sum(j<i for j in s)


def matrix(m,n,u,a,b,terms):
    src=[(f,x,y) for f in combinations(range(m),u)
         for x in combinations(range(n),a) for y in combinations(range(n),b)]
    dst=[(f,x,y) for f in combinations(range(m),u+1)
         for x in combinations(range(n),a+1) for y in combinations(range(n),b-1)]
    pos={s:i for i,s in enumerate(dst)}
    out=np.zeros((len(dst),len(src)),dtype=np.int64)
    for col,(f,x,y) in enumerate(src):
        for h,i,c in terms:
            ff,sf=insert(h,f);xx,sx=insert(i,x);yy,sy=remove(i,y)
            if sf and sx and sy:out[pos[ff,xx,yy],col]=(out[pos[ff,xx,yy],col]+c*sf*sx*sy)%PRIME
    return out


def main():
    start=time.perf_counter();rows=[]
    for p,a,n in [(1,1,3),(2,1,3),(2,1,4),(3,1,3)]:
        m=2*p+1
        mark=matrix(m,n,p,a,a+1,[(0,0,1)])
        terms=[(h,i,pow(i,h-1,PRIME)) for h in range(1,m) for i in range(1,n)]
        mask=matrix(m,n,p,a,a+1,terms)
        zero=np.zeros_like(mark)
        gate=np.block([[mark,mask],[zero,mark]])
        observed=rank(gate,PRIME);expected=marked_gate_lower(n,a,p)
        assert observed==expected,(p,a,n,observed,expected)
        fullterms=[(h,i,pow(i+1,h,PRIME)) for h in range(m) for i in range(n)]
        central=matrix(m,n,p,a,a+1,fullterms)
        central_observed=rank(central,PRIME)
        central_expected=diagonal_rank(n,m,p,a,2*a+1)
        assert central_observed==central_expected
        preceding=matrix(m,n,p-1,a-1,a+2,fullterms)
        previous_observed=rank(preceding,PRIME)
        previous_expected=diagonal_rank(n,m,p-1,a-1,2*a+1)
        assert previous_observed==previous_expected
        rows.append(dict(p=p,a=a,n=n,tester_size=mark.shape[0],
            gate_rank=observed,gate_formula=expected,
            central_rank=central_observed,central_formula=central_expected,
            previous_rank=previous_observed,previous_formula=previous_expected))
        print(rows[-1],flush=True)
    out=dict(scope='Explicit modular consistency checks; exact rank and characteristic scope follow from the written local-complex proof.',
             prime=PRIME,seconds=time.perf_counter()-start,rows=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':main()
