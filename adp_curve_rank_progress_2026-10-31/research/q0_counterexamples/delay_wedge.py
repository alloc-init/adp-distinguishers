from probe import *

def coupled(s):
    m=2*s+1; W=wedge(m,1); n=s*m
    T=[]
    for i in range(s):
        for j in range(m):
            a=np.zeros((n,n),dtype=np.int64);a[:,i*m:(i+1)*m]=W[j];T.append(a)
    mask=sum(T[i*m+i] for i in range(s))%P
    rho,l,rr=coords(mask)
    return [l@a@rr%P for a in T],rho

def build(s):
    orig,rho=coupled(s);b=len(orig[0]);d=b-rho;n=b+d
    out=[]
    for a in orig:
        z=np.zeros((n,n),dtype=np.int64)
        z[:rho,:rho]=a[:rho,:rho]
        z[:rho,rho:b]=a[:rho,rho:]
        z[b:,:rho]=a[rho:,:rho]
        out.append(z)
    for blk in [0,1]:
        for i in range(2*d-1):
            z=np.zeros((n,n),dtype=np.int64)
            for j in range(d):
                k=i-j
                if 0<=k<d:z[rho+j,rho+k+blk*d]=1
            out.append(z)
    print('parameters',s,b,rho,d,n)
    probe(out,f'delay_wedge_s{s}',checktau=False)
    # Special maximum mask, Z=0, has q=0.
    mask=np.zeros((n,n),dtype=np.int64)
    mask[:rho,:rho]=np.eye(rho,dtype=np.int64)
    mask[rho:b,rho:b]=np.fliplr(np.eye(d,dtype=np.int64))
    r,l,rr=coords(mask);Tr=[l@a@rr%P for a in out]
    B=[a[:r,r:] for a in Tr];C=[a[r:,:r] for a in Tr]
    print('special',r,'q0',all(not np.any(c@a%P) for c in C for a in B))

if __name__=='__main__':
    for s in range(2,7):build(s)
