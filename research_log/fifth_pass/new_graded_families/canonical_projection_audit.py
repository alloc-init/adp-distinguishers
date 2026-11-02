"""Independent rational audit of cubic canonical padding-kernel projections."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import json

BAD_PRIMES=set()


def record_factors(value):
    for num in (abs(value.numerator),value.denominator):
        d=2
        while d*d<=num:
            if num%d==0:
                BAD_PRIMES.add(d)
                while num%d==0:num//=d
            d+=1
        if num>1:BAD_PRIMES.add(num)


def subsets(n,k):
    return list(combinations(range(n),k))


def left_wedge(i,a):
    if i in a:
        return None,0
    return tuple(sorted((i,)+a)),(-1)**sum(x<i for x in a)


def rref(matrix):
    a=[[F(x) for x in row] for row in matrix]
    nr,nc=len(a),len(a[0]) if a else 0
    piv=[];r=0
    for c in range(nc):
        pivot=next((i for i in range(r,nr) if a[i][c]),None)
        if pivot is None:continue
        a[r],a[pivot]=a[pivot],a[r]
        z=a[r][c];record_factors(z);a[r]=[x/z for x in a[r]]
        for i in range(nr):
            if i!=r and a[i][c]:
                z=a[i][c];a[i]=[x-z*y for x,y in zip(a[i],a[r])]
        piv.append(c);r+=1
        if r==nr:break
    return a,piv


def canonical(k,j):
    source=[(a,b) for a in subsets(5,2) for b in subsets(k,j)]
    target=[(a,b) for a in subsets(5,3) for b in subsets(k,j+1)]
    lookup={x:i for i,x in enumerate(target)}
    matrix=[[0]*len(source) for _ in target]
    for c,(a,b) in enumerate(source):
        for i in range(k):
            aa,sa=left_wedge(i,a);bb,sb=left_wedge(i,b)
            if sa and sb:matrix[lookup[aa,bb]][c]+=sa*sb
    return source,matrix


def main():
    source,matrix=canonical(5,3)
    rr,piv=rref(matrix)
    free=[i for i in range(len(source)) if i not in piv]
    basis=[]
    for f in free:
        v=[F(0)]*len(source);v[f]=1
        for r,p in enumerate(piv):v[p]=-rr[r][f]
        basis.append(v)
    assert len(basis)==50
    rows=[]
    for k in range(1,6):
        for j in range(3,k+1):
            out=[(a,b) for a in subsets(5,2) for b in subsets(k,j)]
            lookup={x:i for i,x in enumerate(out)}
            vectors=[]
            for v in basis:
                for extra in subsets(k,j-3):
                    col=[F(0)]*len(out)
                    for coeff,(a,b) in zip(v,source):
                        if not coeff or any(i>=k for i in b):continue
                        bb=b;sign=1
                        for i in reversed(extra):
                            bb,s=left_wedge(i,bb);sign*=s
                            if not s:break
                        if sign:col[lookup[a,bb]]+=sign*coeff
                    vectors.append(col)
            image_rank=len(rref(list(map(list,zip(*vectors))))[1]) if vectors else 0
            _,d=canonical(k,j)
            d_rank=len(rref(d)[1]) if d else 0
            kernel=len(out)-d_rank
            assert image_rank==kernel,(k,j,image_rank,kernel)
            rows.append(dict(active_variables=k,exterior_degree=j,
                             generated_image_rank=image_rank,canonical_kernel=kernel))
    result=dict(field='Q and all characteristics outside recorded pivot primes; all input matrices are integral or obtained from recorded pivots',
                excluded_pivot_primes=sorted(BAD_PRIMES),
                cubic_kernel_dimension=50,rows=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
