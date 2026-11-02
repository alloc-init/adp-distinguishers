import numpy as np
from itertools import combinations

P=65521
rng=np.random.default_rng(771)

def rank(a):
    a=np.array(a,dtype=np.int64,copy=True)%P
    m,n=a.shape;r=0
    for j in range(n):
        ix=np.flatnonzero(a[r:,j])
        if not len(ix): continue
        k=r+ix[0]
        if k!=r:a[[r,k]]=a[[k,r]]
        a[r,j:]=a[r,j:]*pow(int(a[r,j]),-1,P)%P
        inds=np.flatnonzero(a[:,j]);inds=inds[inds!=r]
        if len(inds): a[inds,j:]=(a[inds,j:]-a[inds,j,None]*a[r,None,j:])%P
        r+=1
        if r==m:break
    return r

def inv(a):
    n=len(a); a=np.concatenate([a.copy()%P,np.eye(n,dtype=np.int64)],axis=1)
    for j in range(n):
        ix=np.flatnonzero(a[j:,j]); assert len(ix)
        k=j+ix[0]
        if k!=j:a[[j,k]]=a[[k,j]]
        a[j]=a[j]*pow(int(a[j,j]),-1,P)%P
        inds=np.flatnonzero(a[:,j]);inds=inds[inds!=j]
        a[inds]=(a[inds]-a[inds,j,None]*a[j,None])%P
    return a[:,n:]

def coords(a):
    # Flanders coordinates via invertible row and column operations.
    a=a.copy()%P;m,n=a.shape
    l=np.eye(m,dtype=np.int64);rr=np.eye(n,dtype=np.int64);r=0
    for j in range(n):
        ix=np.flatnonzero(a[r:,j])
        if not len(ix):continue
        k=r+ix[0]
        if k!=r:a[[r,k]]=a[[k,r]];l[[r,k]]=l[[k,r]]
        if j!=r:a[:,[r,j]]=a[:,[j,r]];rr[:,[r,j]]=rr[:,[j,r]]
        fac=pow(int(a[r,r]),-1,P)
        a[r]=a[r]*fac%P;l[r]=l[r]*fac%P
        inds=np.flatnonzero(a[:,r]);inds=inds[inds!=r]
        factors=a[inds,r].copy()
        a[inds]=(a[inds]-factors[:,None]*a[r,None])%P
        l[inds]=(l[inds]-factors[:,None]*l[r,None])%P
        factors=a[r].copy();factors[r]=0
        a=(a-a[:,r,None]*factors[None,:])%P
        rr=(rr-rr[:,r,None]*factors[None,:])%P
        r+=1
        if r==m:break
    return r,l,rr

def wedge(n,p):
    src=list(combinations(range(n),p)); dst=list(combinations(range(n),p+1));di={x:i for i,x in enumerate(dst)}
    ret=[]
    for k in range(n):
        a=np.zeros((len(dst),len(src)),dtype=np.int64)
        for j,s in enumerate(src):
            if k in s:continue
            d=tuple(sorted(s+(k,)));a[di[d],j]=(-1)**sum(x<k for x in s)
        ret.append(a)
    return ret

def lin(T,c):return sum(int(x)*a for x,a in zip(c,T))%P

def delayed():
    T=[np.zeros((6,6),dtype=np.int64) for _ in range(5)]
    for i in range(5):T[0][i,i]=1
    for j,i,k,v in [(1,0,5,1),(1,2,1,1),(2,1,5,1),(2,2,0,-1),(3,3,2,-1),(3,5,4,-1),(4,4,2,-1),(4,5,3,1)]:T[j][i,k]=v
    return T

def hankel_curve(T,h,weights=None):
    weights=range(len(T)) if weights is None else weights
    ret=[np.zeros((T[0].shape[0]*h,T[0].shape[1]*h),dtype=np.int64) for _ in range(max(weights)+2*h-1)]
    for i in range(h):
        for j in range(h):
            for w,a in zip(weights,T):
                ret[w+i+j][i*a.shape[0]:(i+1)*a.shape[0],j*a.shape[1]:(j+1)*a.shape[1]]+=a
    return ret

def probe(T,tag,checktau=True):
    n=T[0].shape[0];d=len(T)
    mark=lin(T,[pow(7,j,P) for j in range(d)])
    mask=lin(T,rng.integers(1,P,d))
    rho,l,rr=coords(mask); Ts=[l@a@rr%P for a in T]
    assert all(not np.any(a[rho:,rho:]) for a in Ts), 'mask not generic or bug'
    B=[a[:rho,rho:] for a in Ts];C=[a[rho:,:rho] for a in Ts]
    q0=all(not np.any(c@b%P) for c in C for b in B)
    qr=max([rank(lin(C,rng.integers(1,P,d))@lin(B,rng.integers(1,P,d))%P) for _ in range(2)]) if rho<n else 0
    gamma=rank(np.block([[mark,mask],[np.zeros_like(mark),mark]]))
    blow=rank(sum(np.kron(a,rng.integers(1,P,(2,2))) for a in T)%P)
    tau=None
    if checktau:
        YY=[lin(T,rng.integers(1,P,d)) for _ in range(5)]
        tau=rank(sum(np.kron(w,a) for w,a in zip(wedge(5,2),YY))%P)
    out=dict(tag=tag,n=n,d=d,r=rank(mark),rho=rho,blow2=blow,q0=q0,q=qr,gamma=gamma,tau=tau)
    print(out,flush=True)
    return out

if __name__=='__main__':
    for h in range(1,7):probe(hankel_curve(delayed(),h),f'delayed_h{h}')
