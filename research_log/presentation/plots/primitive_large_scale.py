#!/usr/bin/env python3
"""Primitive large-scale curves; exact small formulas, no rank experiments.

Odd-product records use the explicitly proved flat-degeneration gate lemma
in primitive_large_scale.md and uniform spectator estimates. Rational rank
bounds are rounded only when exporting short decimal certificates.
"""
from pathlib import Path
from fractions import Fraction as F
from math import comb, log2, factorial
from decimal import Decimal, localcontext
from functools import lru_cache
import json
import sys

sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
SOURCES=['research_log/presentation/plots/primitive_large_scale.md']
records=[]

def C(n,k): return comb(n,k) if n>=0 and 0<=k<=n else 0
def P(n,k): return max(0,C(n,k)-C(n,k-2)) if k>=0 else 0

def factor(d):
    n=d*d+2*d-2; a=(d*d+d-2)//2
    b=P(n,a); r=P(n-1,a)
    assert b==P(n,a+1)
    return n,a,b,r

@lru_cache(None)
def kappa(s,h):
    out=[0]*(h+1)
    for a in range(min(s,h)+1):
        for b in range(min(a,h-a)+1):
            e=(a-b+1)*(a+3)*(a+4)*(a+5)*(b+2)*(b+3)*(b+4)//144
            out[a+b]+=e*(C(s,a)*C(s,b)-C(s,a+1)*C(s,b-1))
    return out

LOCAL=json.loads((ROOT/'research_log/pass_007/primitive_paired/local_padding.json').read_text())['profiles']
def primitive_padding(d):
    n,a,b,r=factor(d); q=5 if n%2 else 6; m=n-q
    result=0
    for k in range(q+1):
        j=a-k
        if not 0<=j<=m//2: continue
        ell=m//2-j+1
        result+=P(m,j)*LOCAL[f'{q}:{min(ell,q//2+1)}'][k]
    return result

def threshold(gate,padding,b=F(1)):
    if gate>=b:return F(0)
    return 4*(b-gate)/(padding-6*b) if padding>6*b else None

def add(family,series,params,size,degree,lower=None,upper=None,exact=False,**kw):
    lower=max(F(0),lower) if lower is not None else None
    upper=max(F(0),upper) if upper is not None else None
    if lower is not None and upper is not None:assert lower<=upper
    rec=dict(family=family,series=series,id=series+'__'+'_'.join(f'{k}{v}' for k,v in params.items()),
             parameters=params,matrix_dimension=str(size) if size is not None else None,
             log2_dimension=log2(size) if size else kw.pop('log2_dimension'),
             curve_degree=str(degree),log2_degree=log2(degree),degree_kind='exact',
             c_lower=float(lower) if lower is not None else None,
             c_upper=float(upper) if upper is not None else None,c_conjecture=None,
             c_lower_exact=str(lower) if lower is not None and len(str(lower))<300 else None,
             c_upper_exact=str(upper) if upper is not None and len(str(upper))<300 else None,
             exact_threshold=exact,field_scope='Characteristic zero, or characteristic sufficiently large relative to the displayed scale.',
             sources=SOURCES+kw.pop('sources',[]))
    rec.update(kw); records.append(rec)

# Fixed-a exact row-stack ray; no screen caps are applied.
for s in [2,4,8,16,32,64,128,256,512,1024,2048,4096,8192,16384,32768,65536,131072,262144,524288,1048576]:
    a=8;n=9*s+8; source=s*P(n,a); target=P(n,a+1);b=min(source,target)
    rho=target-P(n-s,a+1);r=P(n-1,a);gamma=rho+r
    tau=10*target-sum(v*P(n-5*s,a+1-i) for i,v in enumerate(kappa(s,a+1)))
    assert 2*a<=n-5*s
    c=threshold(F(gamma),F(tau),F(b))
    add('primitive_rows','primitive_rows_a8',dict(N=n,a=a,s=s),max(source,target),s*n-1,c,c,True,
        sources=['research_log/pass_005/new_group_families/primitive_vector_result.md','research_log/pass_006/model_audit/primitive_vector_padding_audit.md'],
        gate_over_nc=float(F(gamma,b)),padding_over_nc=float(F(tau,b)),
        notes='Exact pure-curve threshold in the spectator-Lefschetz range; matrix side is max(source,target), not nc rank.')

D_VALUES=[2,4,6,8,10,12,16,20,24,32,40,48,56,64]
for d in D_VALUES:
    n0,a0,b0,r0=factor(d);q0=primitive_padding(d)
    r2=sum(v*P(n0-4,a0-k) for k,v in enumerate((2,8,8,2)))
    for n in (2,4):
        b=n*b0
        scalar=(n//2)*r2+(n%2)*r0
        corner=2*r0+((n-1)//2)*r2+((n-1)%2)*r0
        gate=max(scalar,corner);pad=n*q0
        enough=threshold(F(gate),F(pad),F(b))
        add('primitive_matrix',f'primitive_matrix_n{n}',dict(d=d,n=n),b,n0*n*n-1,upper=enough,
            sources=['research_log/pass_007/primitive_paired/matrix_endpoint.md'],
            gate_lower_over_nc=float(F(gate,b)),padding_lower_over_nc=float(F(pad,b)),
            notes='Upper threshold from two-by-two scalar blowup and marked-corner gate; not an exact profile.')
    n=d+1;a=1; paired=C(n,a)*C(n,a+1);b=b0*paired;rp=C(n-1,a)**2;r=r0*rp
    previous=P(n0,a0-1)*C(n,a-1)*C(n,n-a-2)
    previous_lower=previous//2+1 if previous else 0
    gu=b-previous_lower+r
    gl=max(b//2+1,r0*(paired+rp))
    pu=10*b;pl=q0*paired
    need=threshold(F(gu),F(pu),F(b));enough=threshold(F(gl),F(pl),F(b))
    add('primitive_pair','primitive_pair_a1_n_dplus1',dict(d=d,n=n,a=a),b,n0*n*n-1,
        need,enough,sources=['research_log/pass_007/primitive_paired/README.md'],
        gate_lower_over_nc=float(F(gl,b)),gate_upper_over_nc=float(F(gu,b)),
        padding_lower_over_nc=float(F(pl,b)),padding_upper_over_nc=10.,
        notes='Only elementary product and preceding-differential bounds are used, uniformly beyond the old finite screen. The cubic source vanishes at a=1. Stronger certificates can improve this bracket.')


def p_ratio(n,a,f,ell):
    """P(n-f,a-ell)/P(n,a), using O(f+ell) rational products."""
    assert n-f>=a and ell>=0
    pref=F(1)
    for i in range(f):pref*=F(n-a-i,n-i)
    vals=[pref]
    for j in range(ell+2):vals.append(vals[-1]*F(a-j,n-f-a+j+1))
    primitive=1-F(a*(a-1),(n-a+1)*(n-a+2))
    return max(F(0),vals[ell]-vals[ell+2])/primitive


def weighted_profiles(f,q):
    part=2**q-2
    scalar=padding=kernel=0
    pad=(0,6,18,44,100,220)
    ker=(0,0,0,10,40,100)
    for k in range(f+1):
        coeff=C(f,k)*part**(f-k)
        scalar+=coeff*(2**(k-1) if k else 0)
        padding+=coeff*(pad[k] if k<=5 else 220*2**(k-5))
        kernel+=coeff*(ker[k] if k<=5 else 100*2**(k-5))
    return scalar,padding,kernel


def rounded_bound(x,direction,digits=12):
    scale=10**digits
    num=x.numerator*scale
    value=num//x.denominator if direction=='lower' else -((-num)//x.denominator)
    return F(value,scale)


def log2_primitive(n,a):
    with localcontext() as ctx:
        ctx.prec=70
        ln2=Decimal(2).ln()
        pi=Decimal('3.141592653589793238462643383279502884197169399375105820974944592307816')
        c=(2*pi).ln()/2
        def fac(j):
            j=Decimal(j)
            return (j+Decimal('.5'))*j.ln()-j+c+1/(12*j)
        val=(fac(n)-fac(a)-fac(n-a))/ln2
        err=sum(Decimal(1)/(360*Decimal(j)**3) for j in (n,a,n-a))/ln2+Decimal('1e-55')
        primitive=1-F(a*(a-1),(n-a+1)*(n-a+2))
        val+=(Decimal(primitive.numerator)/Decimal(primitive.denominator)).ln()/ln2
        return val,err

# Uniform spectator minima make f=64 inexpensive even at d=10000.
# Three identical factors, d even, f even. No huge binomial integer is built.
q=3;f=64;scalar_sum,pad_sum,kernel_sum=weighted_profiles(f,q)
for d in [64,80,100,128,160,256,512,1024,2048,4096,10000]:
    n=d*d+2*d-2;a=(d*d+d-2)//2
    least=min(p_ratio(n,a,f,ell) for ell in range(f+1))
    prev=p_ratio(n,a,0,1)**q
    mark=p_ratio(n,a,1,0)**q
    scalar_lower=max(F(1,2),least**q*scalar_sum)
    # The new gate lemma is stronger than just gamma>=rho+1.
    gate_lower=max(scalar_lower,least**q*scalar_sum+mark)
    gate_upper=1-prev/2+mark
    pad_lower=least**q*pad_sum
    pad_upper=10-least**q*kernel_sum
    assert 0<=gate_lower<=gate_upper and pad_lower<=pad_upper
    assert least**q*2**(q*f)<=1
    low=threshold(gate_upper,pad_upper)
    high=threshold(gate_lower,pad_lower)
    ld,err=log2_primitive(n,a)
    with localcontext() as ctx:
        ctx.prec=70
        total_ld=q*ld
        total_err=q*err+Decimal('1e-50')
    degree=n**q-1
    add('primitive_odd_product','primitive_triple_uniform_f64',dict(d=d,q=q,f=f),None,degree,
        lower=rounded_bound(low,'lower') if low is not None else None,
        upper=rounded_bound(high,'upper') if high is not None else None,
        log2_dimension=float(total_ld),log2_dimension_decimal=str(total_ld),
        log2_dimension_decimal_absolute_error_bound=str(total_err),
        matrix_dimension_formula=f'(binom({n},{a})-binom({n},{a-2}))^{q}',
        sources=['research_log/pass_007/quotient_exterior_families/README.md','research_log/pass_007/primitive_paired/README.md'],
        gate_lower_over_nc=float(gate_lower),gate_upper_over_nc=float(gate_upper),
        padding_lower_over_nc=float(pad_lower),padding_upper_over_nc=float(pad_upper),
        uniform_spectator_min=float(least),
        notes='New elementary corollary of the existing flat-degeneration blocks. Bounds exported outward to12decimalplaces. Exact rational products recompute them. Gate lower uses the proved first-site contractible-block identity.')

# Exact fixed-a limiting coefficient: primitive correction is lower degree.
a=8;h=a+1;lam=a+1
kappa_lead=[F(0)]*(h+1)
for i in range(h+1):
    for j in range(min(i,h-i)+1):
        e=F((i-j+1)*(i+3)*(i+4)*(i+5)*(j+2)*(j+3)*(j+4),144)
        ds=F(1,factorial(i)*factorial(j))-(F(1,factorial(i+1)*factorial(j-1)) if j else 0)
        kappa_lead[i+j]+=e*ds
cok_lead=sum(v*F((lam-5)**(h-i),factorial(h-i)) for i,v in enumerate(kappa_lead))
b_lead=F(lam**h,factorial(h))
gate_deficit=F((lam-1)**h,factorial(h))/b_lead
row_limit=4*gate_deficit/(4-cok_lead/b_lead)

limit_rows=[]
for f0 in [4,8,12,16,20,24,32,40,48,64,80,100,128]:
    ss,zz,jj=weighted_profiles(f0,3);den=F(8**f0)
    S,Z,J=F(ss,den),F(zz,den),F(jj,den)
    gate_lo=max(F(1,2),S+F(1,8));gate_hi=F(5,8)
    lower=F(3,2)/(4-J)
    upper=4*(1-gate_lo)/(Z-6) if Z>6 else None
    limit_rows.append(dict(f=f0,scalar_lower=float(S),padding_lower=float(Z),kernel_lower=float(J),
                           gate_lower=float(gate_lo),gate_upper=float(gate_hi),c_lower=float(lower),
                           c_upper=float(upper) if upper else None,
                           c_lower_exact=str(lower),c_upper_exact=str(upper) if upper else None))

out=dict(description='Primitive-family large-scale curves with growing characteristic.',
         records=records,
         exact_row_limit=dict(a=8,N='9s+8',value=str(row_limit),decimal=float(row_limit)),
         asymptotic_bounds=dict(matrix_n2_sufficient='8/7',matrix_n4_sufficient='10/7',
                               mixed_a1_n_dplus1_necessary='1/6',mixed_a1_n_dplus1_sufficient='16/7'),
         primitive_triple_iterated_bound_curves=limit_rows,
         primitive_odd_product_exact_limit=dict(q='odd q>=3 fixed',profile=['1/2','1/2+2^(-q)','55/8'],
             threshold='16/7-2^(5-q)/7',limit_order='Actual family limit d→infinity at fixed q, with d even. For each fixed auxiliary free-site count f take d→infinity in the bounds, then let f grow to squeeze the actual single limit.',
             status='New corollary of retained flat-degeneration certificates and the first-site gate lemma; proof in primitive_large_scale.md'))
for r in records:
    for p in r['sources']:assert (ROOT/p).exists(),p
(HERE/'primitive_large_scale.json').write_text(json.dumps(out,indent=2)+'\n')
print('Primitive records:',len(records),'exact a8 row limit:',float(row_limit))
for r in records:
    if r['series']=='primitive_triple_uniform_f64':print(r['parameters']['d'],r['c_lower'],r['c_upper'],r['log2_dimension'])
