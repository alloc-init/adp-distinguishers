"""Search sparse fixed Jordan fixtures with bounded nonzero minors."""
from pathlib import Path
import json
import random
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from jordan_probe import jordan, operator, rank
from verify_chain import rref


def certificate(matrix, prime=65521):
    _,_,cols=rref(matrix,prime)
    _,_,rows=rref(matrix[:,cols].T,prime)
    minor=matrix[np.ix_(rows,cols)]
    bound=1
    for col in range(len(cols)):
        bound*=int(np.sum(minor[:,col]**2))
    return dict(rank=len(cols),rows=rows,cols=cols,
                squared_hadamard_bound=str(bound),squared_hadamard_bits=bound.bit_length())


def run():
    n=5
    rng=random.Random(202611023)
    basis=[]
    for i in range(n):
        for j in range(i,n):
            a=np.zeros((n,n),dtype=np.int64)
            a[i,j]=a[j,i]=1
            basis.append(a)
    best=0
    for trial in range(400):
        if trial<200:
            aa=rng.sample(basis,6)
        else:
            aa=[sum(rng.sample(basis,2)) for _ in range(6)]
        cc=[jordan(a) for a in aa]
        mat=operator(cc,2)
        rr=rank(mat,65521)
        if rr>best:
            best=rr
            print(json.dumps(dict(trial=trial,best_rank=rr)),flush=True)
        if rr<216:continue
        certs=[certificate(operator(cc,j)) for j in range(3)]
        print(json.dumps(dict(trial=trial,ranks=[x['rank'] for x in certs],bits=[x['squared_hadamard_bits'] for x in certs])),flush=True)
        if certs[1]['rank']>=89 and max(x['squared_hadamard_bits'] for x in certs)<510:
            result=dict(prime=65521,n=5,trial=trial,coefficients=[a.tolist() for a in aa],certificates=certs)
            HERE.joinpath('jordan_n5_certificate.json').write_text(json.dumps(result,indent=2)+'\n')
            return
    raise RuntimeError('No bounded fixture found')


if __name__=='__main__':run()
