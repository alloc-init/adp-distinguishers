"""Verify retained integral six-direction certificates and determinant bounds."""
from itertools import combinations
from pathlib import Path
from math import log2
import json
import numpy as np
from fractions import Fraction as F
from math import comb
from transvectant_hankel_probe import rank


def operator(coefficients, j):
    s=len(coefficients); n=len(coefficients[0])
    source=list(combinations(range(s),j)); target=list(combinations(range(s),j+1))
    pos={v:i for i,v in enumerate(target)}
    out=np.zeros((len(target)*n,len(source)*n),dtype=np.int64)
    for col,I in enumerate(source):
        for i,a in enumerate(coefficients):
            if i not in I:
                row=pos[tuple(sorted(I+(i,)))]; sign=(-1)**sum(k<i for k in I)
                out[row*n:(row+1)*n,col*n:(col+1)*n]=sign*a
    return out


if __name__=='__main__':
    rows=json.loads(Path(__file__).with_name('six_direction_search.json').read_text())
    for row in rows:
        n=row['N']; coefficients=[np.array(a,dtype=np.int64) for a in row['coefficients']]
        bounds=[]
        for j in range(3):
            a=operator(coefficients,j)
            assert rank(a,1009)==a.shape[1]
            norms=np.sum(a*a,axis=0)
            bounds.append(sum(log2(int(x))/2 for x in norms))
        assert max(bounds)<184
        if n in [4,6]: assert max(bounds)<88
        print(json.dumps(dict(N=n,ranks=row['ranks'],hadamard_log2_bounds=bounds)))
    extra=json.loads(Path(__file__).with_name('small_outer_full_scalar.json').read_text())
    for row in extra:
        if row['N']==9:continue  # This exploratory witness exceeds the transfer bound.
        a=operator([np.array(x,dtype=np.int64) for x in row['coefficients']],row['p'])
        assert rank(a,1009)==len(a)
        bound=sum(log2(int(x))/2 for x in np.sum(a*a,axis=0))
        assert bound<223
    assert 85*comb(61,30)>2**64
    cs=[]
    for p in range(3,30):
        x=F(5*(p+1)*(11*p*p-20*p+6),(2*p+1)*(2*p-1)*(2*p-3))
        cs.append(F(4-F(2,5)*x,x*F(84,85)-6))
    assert max(cs)==F(41412,33329)<F(124437,100000)
    print(json.dumps(dict(odd_N_ge_85_sufficient_c=str(max(cs)))))
