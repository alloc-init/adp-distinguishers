"""Exact Hall test for the convex degeneration of cubic osculating forms."""
from collections import deque
from itertools import combinations
from math import comb
from pathlib import Path
from time import perf_counter
import argparse,json

def local_triples(n):
    return sorted({(i,i+1,i+2) for i in range(n-2)}|{(i,i+1,i+3) for i in range(n-3)}|{(i,i+2,i+3) for i in range(n-3)},key=sum)

def one(n,certificate_path=None):
    start=perf_counter();a=(n-3)//2
    vertices=[sum(1<<i for i in I) for I in combinations(range(n),a)]
    index={mask:i for i,mask in enumerate(vertices)};full=(1<<n)-1
    edges=[sum(1<<i for i in I) for I in local_triples(n)]
    adjacency=[[index[full^mask^e] for e in edges if not mask&e] for mask in vertices]
    N=len(vertices);pu=[-1]*N;pv=[-1]*N;dist=[0]*N;matched=0;phases=[]
    while True:
        q=deque()
        for u in range(N):
            dist[u]=0 if pu[u]<0 else -1
            if pu[u]<0:q.append(u)
        found=False
        while q:
            u=q.popleft()
            for v in adjacency[u]:
                w=pv[v]
                if w<0:found=True
                elif dist[w]<0:dist[w]=dist[u]+1;q.append(w)
        if not found:break
        def dfs(u):
            for v in adjacency[u]:
                w=pv[v]
                if w<0 or (dist[w]==dist[u]+1 and dfs(w)):
                    pu[u]=v;pv[v]=u;return True
            dist[u]=-1;return False
        step=sum(dfs(u) for u in range(N) if pu[u]<0)
        if not step:break
        matched+=step;phases.append(step)
    assert sum(v>=0 for v in pu)==matched
    assert len({v for v in pu if v>=0})==matched
    assert all(v<0 or (v in adjacency[u] and pv[v]==u) for u,v in enumerate(pu))
    result=dict(n=n,a=a,size=N,coefficient_dimension=len(edges),rank_by_matching=matched,
        deficiency=N-matched,min_degree=min(map(len,adjacency)),max_degree=max(map(len,adjacency)),
        phases=phases,seconds=perf_counter()-start)
    hall_left=None
    if matched<N:
        # Alternating reachable Hall witness from unmatched left vertices.
        left={u for u in range(N) if pu[u]<0};right=set();q=deque(left)
        while q:
            u=q.popleft()
            for v in adjacency[u]:
                if v in right:continue
                right.add(v)
                w=pv[v]
                if w>=0 and w not in left:left.add(w);q.append(w)
        assert len(right)<len(left)
        assert len(left)-len(right)==N-matched
        hall_left=left
        result['hall_witness']={'source_dimension':len(left),'image_dimension':len(right),
            'source_masks':[vertices[u] for u in sorted(left)] if N<10000 else None}
    if certificate_path is not None:
        from matching_certificates import write_certificate
        result['portable_certificate']=write_certificate(certificate_path,n,local_triples(n),pu,hall_left)
    return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--max-n',type=int,default=17);args=ap.parse_args()
    results=[]
    for n in range(5,args.max_n+1,2):
        row=one(n);results.append(row);print(json.dumps({k:v for k,v in row.items() if k!='hall_witness'}),flush=True)
    Path(__file__).with_suffix('.json').write_text(json.dumps(results,indent=2)+'\n')
