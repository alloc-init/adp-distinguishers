"""Calibrated six-direction lower witnesses for Jordan multiplication.

This exploratory script only gives rank lower bounds over Q and the
displayed prime. It does not assert generic upper ranks or automatic
transfer to every large characteristic.
"""
from pathlib import Path
from time import perf_counter
import json
import random
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from six_direction_witness import operator, rank


def jordan(a):
    n=len(a)
    pairs=[(i,j) for i in range(n) for j in range(i,n)]
    out=np.zeros((len(pairs),len(pairs)),dtype=np.int64)
    for col,(i,j) in enumerate(pairs):
        b=np.zeros((n,n),dtype=np.int64)
        b[i,j]=1
        b[j,i]=1
        c=a@b+b@a
        for row,(u,v) in enumerate(pairs):
            out[row,col]=c[u,v]
    return out


def run():
    rng=random.Random(202611021)
    results=[]
    for n in range(3,9):
        aa=[]
        for _ in range(6):
            a=np.zeros((n,n),dtype=np.int64)
            for i in range(n):
                for j in range(i,n):
                    a[i,j]=a[j,i]=rng.choice([-1,0,1])
            aa.append(a)
        cc=[jordan(a) for a in aa]
        stages=[]
        start=perf_counter()
        for j in range(3):
            mat=operator(cc,j)
            stages.append(dict(j=j,rows=mat.shape[0],cols=mat.shape[1],rank=rank(mat,65521)))
        result=dict(n=n,L=n*(n+1)//2,coefficients=[a.tolist() for a in aa],stages=stages,
                    elapsed_seconds=perf_counter()-start)
        results.append(result)
        print(json.dumps({k:v for k,v in result.items() if k!="coefficients"}),flush=True)
    HERE.joinpath("jordan_probe.json").write_text(json.dumps(dict(prime=65521,results=results),indent=2)+"\n")


if __name__=="__main__":run()
