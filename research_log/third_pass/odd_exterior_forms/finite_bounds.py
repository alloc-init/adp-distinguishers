"""Exact finite certificates for odd exterior-form tester families.
Only integer binomial coefficients are used; no ambient matrices are built.
The rank inequalities themselves are proved in theorem.md in this directory.
"""
from math import comb
from fractions import Fraction as Q
import json,time,sys,argparse
sys.set_int_max_str_digits(0)

def decimal_bound(value,places=10,up=False):
    scale=10**places
    v=value.numerator*scale
    z=(v+value.denominator-1)//value.denominator if up else v//value.denominator
    return str(z//scale)+'.'+str(z%scale).zfill(places)

def bound(q,a,keep_big=False):
    assert q>=1 and q%2 and a>=5*q
    n=2*a+q;B=comb(n,a);r=comb(2*a,a)
    C={j:comb(n,a-j*q) for j in [1,3,4,5]}
    R={3:max(0,C[3]+C[1]-B),4:C[4],5:C[5]}
    h={j:(R[j]+31)//32 for j in R}
    deficit=C[1]//2+1
    G=B-deficit+r
    tau=10*B-50*h[3]-40*h[4]-10*h[5]
    rat=Q(4*(B-G),tau-6*B) if tau!=6*B else None
    out=dict(q=q,a=a,n=n,psi_formula=f'binom({n},{a})',psi_bits=B.bit_length(),
             curve_ratio=str(Q(r,B)),curve_ratio_float=float(Q(r,B)),
             scalar_ratio_upper=str(Q(B-deficit,B)),gate_ratio_upper=str(Q(G,B)),gate_ratio_upper_float=float(Q(G,B)),gate_ratio_upper_decimal=decimal_bound(Q(G,B),up=True),
             tau_ratio_upper=str(Q(tau,B)),tau_ratio_upper_float=float(Q(tau,B)),tau_ratio_upper_decimal=decimal_bound(Q(tau,B),up=True),
             necessary_c_lower=str(rat),necessary_c_lower_float=float(rat) if rat is not None else None,necessary_c_lower_decimal=decimal_bound(rat) if rat is not None else None,
             limiting_necessary_c=str(Q(16,7)-Q(2**max(5-q,0),7*2**max(q-5,0))),
             disproves_c_5_over_4=4*G*4+5*tau<(16+30)*B,
             disproves_c_2=4*G+2*tau<16*B,
             rank_bounds=dict(product_ranks={str(j):str(h[j]) for j in h}),
             margin_at_c_5_over_4=str(Q(4*G,Q(B))+Q(5,4)*Q(tau,B)-Q(23,2)))
    if keep_big:out.update(psi=str(B),curve_rank=str(r),scalar_rank_upper=str(B-deficit),gate_upper=str(G),tau_upper=str(tau),sylvester_terms={str(j):str(R[j]) for j in R})
    return out

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--full',action='store_true');args=ap.parse_args()
    st=time.perf_counter();rows=[]
    cases=[(3,1000),(3,1500),(3,1600),(3,2000),(3,5000),(5,2000),(5,5000),(5,10000),(5,30000),(7,10000),(7,30000),(9,50000)]
    for q,a in cases:
        t=time.perf_counter();row=bound(q,a,args.full);row['seconds']=time.perf_counter()-t;rows.append(row)
        print(json.dumps({key:row[key] for key in ['q','a','n','psi_bits','gate_ratio_upper_float','tau_ratio_upper_float','necessary_c_lower_float','disproves_c_5_over_4','disproves_c_2','seconds']}),flush=True)
    out=dict(seconds=time.perf_counter()-st,scope='Exact integer rank-bound certificates, not sampled ranks.',rows=rows)
    with open('research_log/third_pass/odd_exterior_forms/finite_bounds.json','w') as f:json.dump(out,f,indent=2)
