"""Exact rational universal cubic syzygies and their truncated projections.

All matrices have at most 100 rows. No generic-rank upper inference from
modular experiments is used: elimination is over Fraction throughout.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path
import json, time

def subsets(n,k):
    return [sum(1<<i for i in I) for I in combinations(range(n),k)] if 0<=k<=n else []

def wedge(a,b):
    if a&b:return 0,0
    sign=(-1)**sum((b&((1<<i)-1)).bit_count() for i in range(5) if a>>i&1)
    return a|b,sign

def rref(rows,ncols=None):
    a=[[F(x) for x in row] for row in rows]; piv=[]; r=0
    if ncols is None:ncols=len(a[0]) if a else 0
    for j in range(ncols):
        i=next((i for i in range(r,len(a)) if a[i][j]),None)
        if i is None:continue
        a[r],a[i]=a[i],a[r];v=a[r][j];a[r]=[x/v for x in a[r]]
        for i in range(len(a)):
            if i!=r and a[i][j]:
                v=a[i][j];a[i]=[x-v*y for x,y in zip(a[i],a[r])]
        piv.append(j);r+=1
        if r==len(a):break
    return a,piv

def kernel_basis():
    src=[(a,b) for a in subsets(5,2) for b in subsets(5,3)]
    dst=[(a,b) for a in subsets(5,3) for b in subsets(5,4)]; index={x:i for i,x in enumerate(dst)}
    A=[[0]*len(src) for _ in dst]
    for j,(a,b) in enumerate(src):
        for i in range(5):
            c,s=wedge(1<<i,a);d,t=wedge(1<<i,b)
            if s*t:A[index[c,d]][j]+=s*t
    R,piv=rref(A);free=[i for i in range(len(src)) if i not in piv];basis=[]
    for j in free:
        v=[F(0)]*len(src);v[j]=1
        for i,k in enumerate(piv):v[k]=-R[i][j]
        assert all(sum(x*y for x,y in zip(row,v))==0 for row in A)
        basis.append(v)
    return src,basis

def projected_rank(k,j,src,basis):
    rows=[(a,b) for a in subsets(5,2) for b in subsets(k,j)];ri={x:i for i,x in enumerate(rows)}
    columns=[]
    for extra in subsets(k,j-3):
        for v in basis:
            out=[F(0)]*len(rows)
            for (a,b),x in zip(src,v):
                if not x or b>>k:continue
                c,s=wedge(b,extra)
                if s:out[ri[a,c]]+=x*s
            columns.append(out)
    if not columns:return 0
    return len(rref(list(map(list,zip(*columns))))[1])

def main():
    start=time.perf_counter();src,basis=kernel_basis()
    ranks={k:[projected_rank(k,j,src,basis) for j in range(k+1)] for k in range(6)}
    expected={0:[0],1:[0,0],2:[0,0,0],3:[0,0,0,10],4:[0,0,0,30,10],5:[0,0,0,50,40,10]}
    assert ranks==expected,(ranks,expected)
    result=dict(scope='Exact rational elimination of universal cubic syzygies; projections set the last 5-k variables to zero.',
                cubic_kernel_dimension=len(basis),denominators=sorted({x.denominator for v in basis for x in v}),
                projected_image_ranks=ranks,seconds=time.perf_counter()-start,
                source_coordinates=src,basis=[[str(x) for x in v] for v in basis])
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('source_coordinates','basis')},indent=2))
if __name__=='__main__':main()
