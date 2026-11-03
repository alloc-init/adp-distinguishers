"""Audit the direct original-space commutator witness; standard library only."""
import argparse,json,random,time
from pathlib import Path
from verify_rank_one import rank,mm,trans,ev,outer,add

def audit(n,p,seed,kind):
    rng=random.Random(seed);d=n+2;k=n//2
    if kind=='rational_normal':
        u=[[int(i==j) for j in range(n)] for i in range(n)]
        v=[[int(i==j) for j in range(n)] for i in range(n)]
    else:
        u=[[rng.randrange(p) for j in range(d+1)] for i in range(n)]
        v=[[rng.randrange(p) for j in range(d+1)] for i in range(n)]
    for attempt in range(30):
        pts=rng.sample(range(1,p),n)
        us=[ev(u,t,p) for t in pts];vs=[ev(v,t,p) for t in pts]
        U=trans(us);V=trans(vs)
        if rank(U,p)<n or rank(V,p)<n:continue
        K=mm(trans(V),U,p)
        a=rank([r[k:] for r in K[:k]],p);b=rank([r[:k] for r in K[k:]],p)
        if a<k or b<k:continue
        X=[[0]*n for _ in range(n)];Y=[[0]*n for _ in range(n)]
        for j in range(n):
            if j<k:X=add(X,outer(us[j],vs[j],p),p)
            else:Y=add(Y,outer(us[j],vs[j],p),p)
        XY=mm(X,Y,p);YX=mm(Y,X,p)
        C=[[(x-y)%p for x,y in zip(r,s)] for r,s in zip(XY,YX)]
        rc=rank(C,p);assert rc==2*k
        return dict(n=n,prime=p,seed=seed,kind=kind,commutator_rank=rc,attempts=attempt+1)
    raise RuntimeError('no full witness after 30 trials')

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--max-n',type=int,default=12);args=ap.parse_args()
    start=time.perf_counter();out=[]
    for p in (65521,65537):
        for n in range(2,args.max_n+1):
            for kind in ('rational_normal','random_polynomial'):out.append(audit(n,p,2000+n,kind))
    data=dict(elapsed_seconds=time.perf_counter()-start,cases=out)
    Path(__file__).with_name('rank_one_direct_verification.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps(dict(cases=len(out),elapsed_seconds=data['elapsed_seconds'],max_n=args.max_n)))
