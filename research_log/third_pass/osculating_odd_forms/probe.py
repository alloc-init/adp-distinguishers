"""Low-degree SL2 Cartan restriction of odd exterior-form multiplication."""
from itertools import combinations
from math import comb, factorial, prod
from pathlib import Path
from time import perf_counter
import argparse
import json
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"research_log/audit_extensions"))
from verify_chain import rank


def entries(n,q,k):
    source=list(combinations(range(n),k))
    target=list(combinations(range(n),k+q))
    target_index={s:i for i,s in enumerate(target)}
    qforms=list(combinations(range(n),q))
    vandermonde_divisor=prod(factorial(j) for j in range(q))
    formdata=[]
    for item in qforms:
        value=prod(item[j]-item[i] for i in range(q) for j in range(i+1,q))//vandermonde_divisor
        formdata.append((item,sum(item)-q*(q-1)//2,value))
    rows=[];cols=[];degrees=[];values=[]
    for col,item in enumerate(source):
        occupied=set(item)
        for form,degree,value in formdata:
            if occupied.isdisjoint(form):
                rows.append(target_index[tuple(sorted(item+form))])
                cols.append(col);degrees.append(degree)
                values.append(value*((-1)**sum(i>j for i in form for j in item)))
    return tuple(np.array(x,dtype=np.int64) for x in [rows,cols,degrees,values]),(len(target),len(source))


def one(n,q,k,prime,seed,sizes):
    start=perf_counter()
    data,shape=entries(n,q,k)
    rows,cols,degrees,values=data
    dimension=q*(n-q)+1
    rng=np.random.default_rng(seed)
    def evaluate(weights):
        out=np.zeros(shape,dtype=np.int64)
        out[rows,cols]=values*weights[degrees]%prime
        return out
    scalarweights=rng.integers(0,prime,dimension,dtype=np.int64)
    y=evaluate(scalarweights)
    curve=evaluate(np.array([pow(7,j,prime) for j in range(dimension)],dtype=np.int64))
    result=dict(n=n,q=q,k=k,rows=shape[0],cols=shape[1],
        coefficient_dimension=dimension,curve_degree=dimension-1,
        prime=prime,seed=seed,scalar_rank=rank(y,prime),
        curve_rank=rank(curve,prime),expected_curve_rank=comb(n-q,k),
        scalar_weights=scalarweights.tolist(),blowups=[])
    print(json.dumps({k:v for k,v in result.items() if "weights" not in k}),flush=True)
    for size in sizes:
        before=perf_counter()
        substitutions=rng.integers(0,prime,(dimension,size,size),dtype=np.int64)
        matrix=np.zeros((shape[0]*size,shape[1]*size),dtype=np.int64)
        for i in range(size):
            for j in range(size):
                matrix[rows*size+i,cols*size+j]=values*substitutions[degrees,i,j]%prime
        observed=rank(matrix,prime)
        item=dict(size=size,rank=observed,full_possible_rank=min(shape)*size,
            elapsed_seconds=round(perf_counter()-before,4),
            substitutions=substitutions.tolist())
        result["blowups"].append(item)
        print(json.dumps({k:v for k,v in item.items() if k!="substitutions"}),flush=True)
        if observed==min(shape)*size:break
    result["elapsed_seconds"]=round(perf_counter()-start,4)
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--n",type=int,default=9)
    parser.add_argument("--q",type=int,default=3)
    parser.add_argument("--k",type=int)
    parser.add_argument("--sizes",type=int,nargs="+",default=[2,3])
    parser.add_argument("--prime",type=int,default=65521)
    parser.add_argument("--seed",type=int,default=20261102)
    parser.add_argument("--output",default="calibration.json")
    args=parser.parse_args()
    k=(args.n-args.q)//2 if args.k is None else args.k
    result=one(args.n,args.q,k,args.prime,args.seed,args.sizes)
    print(json.dumps({"elapsed_seconds":result["elapsed_seconds"]}),flush=True)
    Path(__file__).with_name(args.output).write_text(json.dumps(result,indent=2)+"\n")
