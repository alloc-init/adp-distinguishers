"""Exact k→infinity plateau response from a five-particle Krawtchouk determinant.
The finite-p formula is proved in plateau_joint_regimes.md.
"""
from fractions import Fraction as Q
from itertools import permutations
from math import comb,prod
from selfdual_shape_check import det
import time,json,sys
sys.set_int_max_str_digits(0)
PERMS=[(q,(-1)**sum(q[i]>q[j] for i in range(5) for j in range(i+1,5))) for q in permutations(range(5))]

def one(p):
    N=2*p+6;center=p+3
    A=[0]*10;bc=comb(N,center)
    for y in range(center+1,N+1):
        bc=bc*(N-y+1)//y;x=y-center;xx=1
        for r in range(10):A[r]+=bc*xx;xx*=x
    M=[[(2**N if i+j==0 else 2*A[i+j]) if (i+j)%2==0 else 0 for j in range(5)] for i in range(5)]
    normalizer=det(M);pol=[0]*6
    for q,sgn in PERMS:
        co=[sgn]
        for i in range(5):
            r=i+q[i]+1;a=A[r];b=(-1)**r*a;nxt=[0]*(len(co)+1)
            for j,c in enumerate(co):nxt[j]+=c*a;nxt[j+1]+=c*b
            co=nxt
        for j,c in enumerate(co):pol[j]+=c
    E=Q(sum(pol[:3]),normalizer)
    pref=Q(32*(2*p+1),((p+1)*(p+2)*(p+3))**2)
    correction=-pref*E
    # Infinite products telescope exactly.
    R2=Q(p,p+2);R6=Q(p*(p-1),(p+2)*(p+3))
    euler=10-5*R2+R6-6
    # Γ(p+3/2)/(sqrt(pi) Γ(p+2)).
    eps=Q(comb(2*p+2,p+1),4**(p+1))
    surplus=euler+correction
    return dict(p=p,epsilon=str(eps),epsilon_float=float(eps),euler_surplus=str(euler),
                correction=str(correction),correction_float=float(correction),surplus=str(surplus),surplus_float=float(surplus),
                quadratic_ratio=str(surplus/eps**2),quadratic_ratio_float=float(surplus/eps**2),
                scaled_correction_p25=float(correction)*p**2.5)

if __name__=='__main__':
    st=time.perf_counter();rows=[]
    for p in [2,3,5,10,20,50,100,200,500,1000]:
        t=time.perf_counter();row=one(p);row['seconds']=time.perf_counter()-t;rows.append(row)
        print(json.dumps({a:row[a] for a in ['p','epsilon_float','euler_surplus','correction_float','quadratic_ratio_float','scaled_correction_p25','seconds']}),flush=True)
    out=dict(seconds=time.perf_counter()-st,rows=rows)
    with open('research_log/second_pass/young_and_stacked/plateau_reverse_limit.json','w') as f:json.dump(out,f,indent=2)
