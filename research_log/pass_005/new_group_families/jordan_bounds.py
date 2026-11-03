"""Verify the bounded-minor Jordan fixtures and finite sufficient ratios."""
from pathlib import Path
from fractions import Fraction
from math import comb
import json
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from jordan_probe import jordan,operator,rank


def C(n,k):return comb(n,k) if 0<=k<=n else 0


def sufficient(p,N,y,z):
    m=2*p+1;d=C(m,p)
    x=Fraction(5*(p+1)*(11*p*p-20*p+6),m*(2*p-1)*(2*p-3))
    U=C(m-6,p-1)+C(m-6,p-4)
    V=C(m-6,p-2)+C(m-6,p-3)
    loss=y*U+z*V
    return (4-Fraction(2,5)*x+Fraction(4*loss,N*d))/(x-6)


def run():
    checks=[]
    for n in [2,3,5]:
        data=json.loads(HERE.joinpath(f'jordan_n{n}_certificate.json').read_text())
        coeff=[jordan(np.array(a,dtype=np.int64)) for a in data['coefficients']]
        result=[]
        for j,cert in enumerate(data['certificates']):
            mat=operator(coeff,j)
            minor=mat[np.ix_(cert['rows'],cert['cols'])]
            observed=rank(minor,data['prime'])
            assert observed==cert['rank']
            bound=1
            for col in range(minor.shape[1]):
                bound*=int(np.sum(minor[:,col]**2))
            assert str(bound)==cert['squared_hadamard_bound']
            assert bound.bit_length()<=420
            result.append(dict(j=j,rank=observed,squared_hadamard_bits=bound.bit_length()))
        checks.append(dict(n=n,checks=result))
    n5=[dict(p=p,sufficient=str(sufficient(p,15,1,8))) for p in range(3,32)]
    block=[]
    for n in [6,7,8]:
        k,r=divmod(n,3);N=n*(n+1)//2
        y=k+int(r>0);z=6*k+(5 if r==1 else 9 if r==2 else 0)
        for p in range(3,31):
            block.append(dict(n=n,p=p,sufficient=str(sufficient(p,N,y,z))))
    max5=max(Fraction(v['sufficient']) for v in n5)
    maxblock=max(Fraction(v['sufficient']) for v in block)
    assert max5==Fraction(2155678,1745235)
    assert maxblock==Fraction(29185,23508)
    assert maxblock<Fraction(124437,100000)
    small_product=Fraction(9009,4651)*(1-Fraction(34,33)*Fraction(2,5))
    assert small_product<maxblock
    assert C(63,31)*15<=2**64<C(65,32)*15
    assert C(61,30)*21<=2**64<C(63,31)*21
    result=dict(checks=checks,n5=n5,block_cases=block,
        n5_max=str(max5),block_max=str(maxblock),
        small_product_sufficient=str(small_product),
        characteristic_sufficient='greater than 2^210')
    HERE.joinpath('jordan_bounds.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ['n5','block_cases']}))


if __name__=='__main__':run()
