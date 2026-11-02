"""Independent signed audit of the paired-family rank-one site padding mask.

Only small k=1,3 matrices are built. The rank formula is binomial and
valid for all k; this is a specialization lower bound for generic tau.
"""
from itertools import combinations
from math import comb
from pathlib import Path
import json
import numpy as np
from transvectant_hankel_probe import rank


def C(n,k):return comb(n,k) if n>=0 and 0<=k<=n else 0


def pairing_rank(h,u):
    r=min(5,h);out=0
    for a in range(6-r):
        for b in range(h-r+1):
            i=2-a;j=u-b
            out+=C(5-r,a)*C(h-r,b)*min(C(r,i)*C(r,j),C(r,i+1)*C(r,j+1))
    return out


def local_rank(k,j,v):
    out=0
    for u in range(k+1):
        b=j-u;c=v-u;h=k-b-c
        if b<0 or c<0 or h<0:continue
        multiplicity=C(k,b)*C(k-b,c)
        out+=multiplicity*pairing_rank(h,u)
    return out


def explicit(k,j,v):
    es=list(combinations(range(5),2));et=list(combinations(range(5),3))
    fs=list(combinations(range(k),j));ft=list(combinations(range(k),j+1))
    vs=list(combinations(range(k),v));vt=list(combinations(range(k),v+1))
    er={x:i for i,x in enumerate(et)};fr={x:i for i,x in enumerate(ft)};vr={x:i for i,x in enumerate(vt)}
    out=np.zeros((len(et)*len(ft)*len(vt),len(es)*len(fs)*len(vs)),dtype=np.int64)
    for ei,E in enumerate(es):
        for fi,F in enumerate(fs):
            for vi,V in enumerate(vs):
                col=(ei*len(fs)+fi)*len(vs)+vi
                for h in range(k):
                    if h in F or h in V:continue
                    Fn=tuple(sorted(F+(h,)));Vn=tuple(sorted(V+(h,)))
                    for a in range(5):
                        if a in E:continue
                        En=tuple(sorted(E+(a,)));row=(er[En]*len(ft)+fr[Fn])*len(vt)+vr[Vn]
                        sign=(-1)**(sum(x<a for x in E)+sum(x<h for x in F))
                        out[row,col]+=sign*(h+1)**a
    return out


if __name__=='__main__':
    rows=[]
    for k in [1,3]:
        v=(k-1)//2
        for j in range(k+1):
            a=explicit(k,j,v);observed=rank(a,1009);expected=local_rank(k,j,v)
            assert observed==expected
            rows.append(dict(k=k,j=j,v=v,shape=list(a.shape),observed=observed,formula=expected))
    profiles={k:[local_rank(k,j,(k-1)//2) for j in range(k+1)] for k in [1,3,5,7]}
    out=dict(scope='Exact local rank formula, independently checked on small signed matrices; generic padding lower witness only.',
             prime=1009,checks=rows,profiles=profiles)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out))
