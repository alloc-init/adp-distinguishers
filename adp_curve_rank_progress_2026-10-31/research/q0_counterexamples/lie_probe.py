from probe import *

def lie3():
    T=[np.zeros((7,7),dtype=np.int64) for _ in range(4)]
    T[0][:6,:6]=np.eye(6,dtype=np.int64)
    for i in range(3):
        T[i+1][i,6]=1
        T[i+1][6,3+i]=1
    words=[((0,1,2),1),((0,2,1),-1),((1,2,0),-1),((2,1,0),1)]
    for (k,j,i),sgn in words:T[j+1][3+k,i]+=sgn
    return T

def balance(T,steps=3000):
    TT=np.array(T,dtype=float);n=TT.shape[1]
    l=np.eye(n);r=np.eye(n)
    for it in range(steps):
        a=np.einsum('kij,klj->il',TT,TT)
        vals,vec=np.linalg.eigh(a)
        f=(vec/np.sqrt(vals))@vec.T
        TT=np.einsum('ij,kjl->kil',f,TT);l=f@l
        a=np.einsum('kji,kjl->il',TT,TT)
        vals,vec=np.linalg.eigh(a)
        f=(vec/np.sqrt(vals))@vec.T
        TT=np.einsum('kij,jl->kil',TT,f);r=r@f
        if it in [0,9,99,999,2999]:
            a=np.einsum('kij,klj->il',TT,TT)
            print('balance',it,np.linalg.norm(a-np.eye(n)),np.linalg.cond(l),np.linalg.cond(r),flush=True)

if __name__=='__main__':
    probe(lie3(),'triple_commutator')
    balance(lie3())
