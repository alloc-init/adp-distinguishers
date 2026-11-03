"""Exact matching lower certificates from coherent monomial degenerations."""
from itertools import combinations
from collections import deque
from random import Random
from pathlib import Path
from time import perf_counter
import json,argparse

def matching(n, triples, certificate=False, artifact_path=None):
    a=(n-3)//2;vs=[sum(1<<i for i in I) for I in combinations(range(n),a)]
    ix={v:i for i,v in enumerate(vs)};full=(1<<n)-1;es=[sum(1<<i for i in I) for I in triples]
    adj=[[ix[full^v^e] for e in es if not v&e] for v in vs]
    N=len(vs);pu=[-1]*N;pv=[-1]*N;ds=[0]*N;nr=0
    while True:
        qu=deque()
        for u in range(N):
            ds[u]=0 if pu[u]<0 else -1
            if pu[u]<0:qu.append(u)
        found=False
        while qu:
            u=qu.popleft()
            for v in adj[u]:
                w=pv[v]
                if w<0:found=True
                elif ds[w]<0:ds[w]=ds[u]+1;qu.append(w)
        if not found:break
        def dfs(u):
            for v in adj[u]:
                w=pv[v]
                if w<0 or ds[w]==ds[u]+1 and dfs(w):pu[u]=v;pv[v]=u;return True
            ds[u]=-1;return False
        nr+=sum(dfs(u) for u in range(N) if pu[u]<0)
    # Independently verify the retained injection, without relying on the
    # augmenting-path algorithm's rank counter.
    assert sum(v>=0 for v in pu)==nr
    selected=[v for v in pu if v>=0]
    assert len(set(selected))==nr
    for u,v in enumerate(pu):
        if v>=0:
            assert pv[v]==u and v in adj[u]
    artifact=None
    if artifact_path is not None:
        from matching_certificates import write_certificate
        artifact=write_certificate(artifact_path,n,triples,pu)
    if certificate:
        import hashlib
        digest=hashlib.sha256(b''.join((v+1).to_bytes(4,'little') for v in pu)).hexdigest()
        return dict(rank=nr,size=N,deficiency=N-nr,matching_sha256=digest,
                    independently_verified_injection=True,
                    **({'portable_certificate':artifact} if artifact is not None else {}))
    return nr,N

def leading(n,w):
    chosen={}
    for I in combinations(range(n),3):
        s=sum(I);v=sum(w[i] for i in I)
        if s not in chosen or v<chosen[s][0]:chosen[s]=(v,I,1)
        elif v==chosen[s][0]:chosen[s]=(v,I,chosen[s][2]+1)
    if any(x[2]>1 for x in chosen.values()):return None
    return [chosen[k][1] for k in sorted(chosen)]

def one(n,trials):
    start=perf_counter();rng=Random(20261102+n);best=None
    patterns=[]
    for period in range(2,9):
        patterns.append([10**12*(i%period)+i*i for i in range(n)])
        patterns.append([-10**12*(i%period)+i*i for i in range(n)])
    for t in range(trials):
        w=patterns[t] if t<len(patterns) else [rng.randrange(-10**12,10**12) for i in range(n)]
        hs=leading(n,w)
        if hs is None:continue
        rank,size=matching(n,hs)
        if best is None or rank>best['rank']:
            best=dict(n=n,a=(n-3)//2,rank=rank,size=size,deficiency=size-rank,trial=t,weights=w,triples=hs)
            print(json.dumps({k:v for k,v in best.items() if k not in ('weights','triples')}),flush=True)
        if rank==size:break
    best['seconds']=perf_counter()-start;return best

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--max-n',type=int,default=15);ap.add_argument('--trials',type=int,default=100);args=ap.parse_args()
    rs=[one(n,args.trials) for n in range(5,args.max_n+1,2)]
    Path(__file__).with_suffix('.json').write_text(json.dumps(rs,indent=2)+'\n')
