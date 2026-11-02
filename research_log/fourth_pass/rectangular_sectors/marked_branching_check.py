"""Check exact row-occupancy dimensions against Weyl's product formula."""
from fractions import Fraction as F
from math import comb,prod
from pathlib import Path
import json,time
from finite_diagonal_bounds import rectangle

def weyl(shape,n):
    shape=tuple(shape)+(0,)*(n-len(shape))
    out=prod((F(shape[i]-shape[j]+j-i,j-i) for i in range(n) for j in range(i+1,n)),start=F(1))
    assert out.denominator==1
    return int(out)

def rising(a,k):return prod(range(a,a+k))

def main():
    st=time.perf_counter();cases=0
    for a in range(1,9):
        for Q in range(1,10):
            B=rectangle(2*a+1,a,Q);source=[];target=[]
            for j in range(Q+1):
                S=weyl((Q,)*(a-1)+(Q-j,),2*a)
                T=weyl((Q,)*a+(Q-j,),2*a)
                expected=F(comb(Q,j)*rising(a,j)*rising(a+1,Q-j),rising(2*a+1,Q))
                assert F(S,B)==expected
                source.append(S);target.append(T);cases+=1
            assert sum(source)==B and sum(target)==B
            assert target==list(reversed(source))
    out=dict(scope='Finite independent dimension checks supporting the proved Weyl cancellation; not a generic-rank experiment.',checks=cases,seconds=time.perf_counter()-st)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out))
if __name__=='__main__':main()
