"""Independent active-matrix, Lefschetz-dimension, and finite-screen checks.

Uses bit masks to construct matrices and a separate row elimination. It
does not infer generic upper ranks from any sampled matrix.
"""
from fractions import Fraction as F
from collections import defaultdict
from itertools import combinations
from math import comb, factorial
from pathlib import Path
import json
import time
import scan

HERE=Path(__file__).resolve().parent

def C(n,k):return comb(n,k) if 0<=k<=n else 0
def P(n,k):return max(0,C(n,k)-C(n,k-2))
def masks(n,k):return [sum(1<<i for i in I) for I in combinations(range(n),k)] if 0<=k<=n else []

def mul(a,b):
    if a&b:return 0,0
    parity=sum((b&((1<<i)-1)).bit_count() for i in range(a.bit_length()) if a>>i&1)
    return a|b,(-1)**parity

def row_rank(columns):
    rows=sorted({r for col in columns for r in col},reverse=True)
    matrix=[[F(col.get(r,0)) for col in columns] for r in rows]
    rank=0
    for c in range(len(columns)):
        pivot=next((r for r in range(rank,len(rows)) if matrix[r][c]),None)
        if pivot is None:continue
        matrix[rank],matrix[pivot]=matrix[pivot],matrix[rank]
        value=matrix[rank][c]
        matrix[rank]=[v/value for v in matrix[rank]]
        for r in range(rank+1,len(rows)):
            if matrix[r][c]:
                value=matrix[r][c]
                matrix[r]=[u-value*v for u,v in zip(matrix[r],matrix[rank])]
        rank+=1
        if rank==len(rows):break
    return rank

def local_rank(q,power,k):
    differential=[]
    for I in masks(5,2):
        for J in masks(q,k):
            col={}
            for i in range(5):
                x,s=mul(1<<i,I);y,t=mul(1<<i,J)
                if s*t:col[x,y]=s*t
            differential.append(col)
    relations=[]
    symplectic_pairs=[(1<<(2*i))|(1<<(2*i+1)) for i in range(q//2)]
    power_terms=[sum(T) for T in combinations(symplectic_pairs,power)]
    for I in masks(5,3):
        for J in masks(q,k+1-2*power):
            col={}
            for W in power_terms:
                K,s=mul(W,J)
                if s:col[I,K]=s*factorial(power)
            relations.append(col)
    return row_rank(differential+relations)-row_rank(relations)

def quotient_dimension(q,power,k):
    if q%2:
        return quotient_dimension(q-1,power,k)+quotient_dimension(q-1,power,k-1)
    return C(q,k)-min(C(q,k-2*power),C(q,k))

def three_site_rank(q,k,quotient=False):
    blocks=defaultdict(list);relations=defaultdict(list)
    def weight(I,Q,J):
        return (sum(i-2 for i in range(5) if I>>i&1)
                +sum(i-1 for i in range(3) if Q>>i&1)
                +sum(3-i for i in range(7) if J>>i&1))
    for I in masks(5,2):
        for Q in masks(3,1):
            for J in masks(q,k):
                w=weight(I,Q,J);col={}
                for i in range(3):
                    if Q>>i&1:continue
                    for c in range(5):
                        R,s=mul(1<<c,I);S,t=mul(1<<(i+c),J)
                        if s*t:
                            assert weight(R,Q|1<<i,S)==w
                            col[R,Q|1<<i,S]=s*t
                blocks[w].append(col)
    if quotient:
        assert q==8 and k==1
        for I in masks(5,3):
            for Q in masks(3,2):
                col={(I,Q,(1<<i)|(1<<j)):1 for i,j in ((0,6),(1,5),(2,4),(3,7))}
                relations[weight(I,Q,0)].append(col)
    return sum(row_rank(blocks[w]+relations[w])-row_rank(relations[w]) for w in set(blocks)|set(relations))

def endpoint_profile():
    out=[]
    for k in range(4):
        cols=[]
        for J in masks(4,k):
            for c in range(2):
                col={}
                for r in range(2):
                    K,s=mul(1<<(2*r+c),J)
                    if s:col[r,K]=s
                cols.append(col)
        rank=row_rank(cols);out.append(rank)
        if k==1:
            relations=[{(r,3):1,(r,12):1} for r in range(2)]
            assert row_rank(cols+relations)-row_rank(relations)==rank
    assert out==[2,8,8,2]
    return out

def main():
    started=time.perf_counter()
    saved=json.loads(HERE.joinpath('local_padding.json').read_text())['profiles']
    profiles={}
    for q in (5,6):
        for power in range(1,q//2+2):
            profile=[local_rank(q,power,k) for k in range(q)]+[0]
            assert profile==saved[f'{q}:{power}']
            profiles[f'{q}:{power}']=profile
    factors=[]
    for d in range(2,8):
        f=scan.factor(d);N,a,B=f['N'],f['a'],f['B'];q=5 if N%2 else 6;M=N-q
        sizes=[sum(P(M,j)*quotient_dimension(q,M//2-j+1,k-j) for j in range(M//2+1)) for k in (a,a+1)]
        assert sizes==[B,B]
        padding=sum(P(M,j)*profiles[f'{q}:{min(M//2-j+1,q//2+1)}'][a-j]
                    for j in range(M//2+1) if 0<=a-j<=q)
        assert padding==scan.outer_padding(d)['exact']
        eps=(N-2)%2;support=N-2-eps
        H=lambda k:P(support,k)+eps*P(support,k-1)
        assert H(a)+H(a-1)==f['r']
        factors.append(dict(d=d,size=B,source_target_dimensions=sizes,exact_padding=padding))
    seven=[three_site_rank(7,k) for k in range(7)]+[0]
    assert seven==[30,210,630,1028,630,210,30,0]
    assert three_site_rank(8,1,True)==240
    eight=[(seven[k] if k<8 else 0)+(seven[k-1] if k else 0) for k in range(9)]
    X3=sum(P(38,j)*eight[20-j] for j in range(20) if 0<=20-j<=8)
    assert X3==64253400657180 and X3-3*factors[4]['exact_padding']==3312675475200
    # Independent exhaustive enumeration of the explicitly stated a>=1 domain.
    independent=set()
    for d in range(2,8):
        f=scan.factor(d)
        for n in range(3,71):
            for a in range(1,n-1):
                b=n-a-1
                if a>b:continue
                if f['N']*n*n<=30000 and f['B']*C(n,a)*C(n,a+1)<=2**64:
                    independent.add((d,n,a))
    assert independent==set(scan.parameters()) and len(independent)==1337
    assert scan.factor(8)['B']>2**64
    recorded=json.loads(HERE.joinpath('scan.json').read_text())
    rows=[scan.one(*p) for p in sorted(independent)]
    indexed={(r['d'],r['n'],r['a']):r for r in recorded['rows']}
    for row in rows:assert row==indexed[row['d'],row['n'],row['a']]
    frontier=[r for r in rows if not r['base_excluded']]
    assert len(frontier)==22
    assert all(r['excluded'] for r in rows)
    assert all(r['cubic_source_capacity']==0 and r['cubic_kernel_lower']==0 for r in frontier)
    ceiling=max(F(4*max(0,r['size']-r['gate_lower']),4*r['size']-r['cubic_source_capacity']) for r in rows)
    frontier_ceiling=max(F(r['size']-r['gate_lower'],r['size']) for r in frontier)
    endpoint=endpoint_profile();endpoint_data=json.loads(HERE.joinpath('matrix_endpoint.json').read_text())
    endpoint_rows=[]
    for d in range(2,8):
        f=scan.factor(d);N,a,B,r=f['N'],f['a'],f['B'],f['r'];epsmax=N%2;M=N-4-epsmax
        direct=sum(P(M,j)*endpoint[a-j-eps] for eps in range(epsmax+1)
                   for j in range(M//2+1) if 0<=a-j-eps<=3)
        compact=sum(P(N-4,a-k)*v for k,v in enumerate(endpoint))
        assert direct==compact
        for n in range(1,71):
            if N*n*n>30000 or n*B>2**64:continue
            scalar=(n//2)*compact+(n%2)*r
            gate=max(scalar,2*r+((n-1)//2)*compact+((n-1)%2)*r)
            padding=n*scan.outer_padding(d)['exact']
            ratio=max(F(0),F(4*(n*B-gate),padding-6*n*B))
            assert ratio<scan.BAR
            endpoint_rows.append((d,n,ratio))
    assert len(endpoint_rows)==endpoint_data['checked']==231
    endpoint_worst=max(endpoint_rows,key=lambda row:row[2])
    assert endpoint_worst==(7,22,F(24149054,21041647))
    for d,n,ratio in endpoint_rows:
        saved=next(r for r in endpoint_data['rows'] if r['d']==d and r['n']==n)
        assert F(saved['sufficient_ratio'])==ratio
    result=dict(active_profiles=profiles,factors=factors,count=len(rows),
                independent_three_site_profile=seven,independent_three_site_quotient_rank=240,
                independent_X3=X3,
                excluded_count=len(rows),frontier_count=0,
                base_excluded_count=len(rows)-len(frontier),base_frontier_count=len(frontier),
                gate_deficit_count=sum(bool(r['gate_deficit_lower']) for r in rows),
                frontier=[[r['d'],r['n'],r['a']] for r in frontier],
                cubic_source_zero_on_entire_frontier=True,
                cubic_only_ceiling_with_proved_gate_lower=str(ceiling),
                frontier_cubic_only_ceiling=str(frontier_ceiling),
                endpoint_profile=endpoint,endpoint_count=len(endpoint_rows),
                endpoint_worst=[endpoint_worst[0],endpoint_worst[1],str(endpoint_worst[2])],
                seconds=time.perf_counter()-started)
    HERE.joinpath('independent_checks.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('active_profiles','frontier')},indent=2))

if __name__=='__main__':main()
