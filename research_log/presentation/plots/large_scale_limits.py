#!/usr/bin/env python3
"""Large-scale bounds from retained exact formulas; no matrix rank experiments."""
from pathlib import Path
from fractions import Fraction as F
from math import comb, log2, sqrt, pi, prod
from decimal import Decimal, localcontext
import json, sys, time
sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
sys.path.insert(0,str(ROOT/'research_log/pass_002/young_and_stacked'))
from plateau_reverse_limit import one as canonical_amplifier

records=[]
limits=[]

def C(n,k): return comb(n,k) if n>=0 and 0<=k<=n else 0

def fraction_string(x):
    s=str(x)
    return s if len(s)<500 else None

def logbinom(n,k):
    """100-digit Stirling with 1/(12n), plus explicit error for decimal value."""
    with localcontext() as ctx:
        ctx.prec=100
        ln2=Decimal(2).ln()
        dpi=Decimal('3.141592653589793238462643383279502884197169399375105820974944592307816')
        c=(2*dpi).ln()/2
        def lf(j):
            j=Decimal(j)
            return (j+Decimal('.5'))*j.ln()-j+c+1/(12*j)
        value=(lf(n)-lf(k)-lf(n-k))/ln2
        error=sum(Decimal(1)/(360*Decimal(j)**3) for j in (n,k,n-k))/ln2+Decimal('1e-50')
        return value,error

def add(family,series_id,params,degree,lo,hi=None, *, size=None, logdim=None, error=None, size_formula=None, sources, exact=False, **extra):
    record=dict(id=series_id+'__'+'_'.join(f'{k}{v}' for k,v in params.items()),
        family=family,series_id=series_id,parameters=params,
        matrix_dimension=str(size) if size is not None else None,
        matrix_dimension_formula=size_formula,
        log2_dimension=log2(size) if size is not None else float(logdim),
        log2_dimension_decimal=str(logdim) if logdim is not None else None,
        log2_dimension_decimal_absolute_error_bound=str(error) if error is not None else None,
        curve_degree=str(degree),log2_degree=log2(degree),degree_kind='exact',
        c_lower=float(lo) if lo is not None else None,c_upper=float(hi) if hi is not None else None,c_conjecture=None,
        c_lower_exact=fraction_string(lo) if lo is not None else None,
        c_upper_exact=fraction_string(hi) if hi is not None else None,
        exact_threshold=exact,field_scope='Characteristic zero, or characteristic chosen sufficiently large as scale grows.',
        sources=sources)
    record.update(extra)
    assert lo is None or hi is None or lo<=hi
    records.append(record)

# Canonical exterior row-stack cokernel coefficients, reusable along fixed-s rays.
def exterior_kappa(s):
    kap=[0]*(2*s+1)
    cs=[C(s,j) for j in range(s+2)]
    for a in range(s+1):
        for b in range(a+1):
            numerator=(a-b+1)*(a+3)*(a+4)*(a+5)*(b+2)*(b+3)*(b+4)
            assert numerator%144==0
            d5=numerator//144
            ds=cs[a]*cs[b]-cs[a+1]*(cs[b-1] if b else 0)
            kap[a+b]+=d5*ds
    return kap

def symmetric_numerator(s):
    return [F(10),F(20*(s-3)),F(5*(s-3)*(7*s-20),2),
        F(2*(s-3)*(s-4)*(11*s-25),3),F((s-2)*(s-3)*(s-4)*(19*s-75),12),
        F((s-2)*(s-3)**2*(s-4)*(s-5),6),F((s-2)*(s-3)**2*(s-4)**2*(s-5),144)]

STEPS=[6,8,10,12,16,20,28,40,56,80,112,160,224,320,448,640,896,1280]
for s in [8,32,128]:
    kap=exterior_kappa(s)
    ext_cok=F(s,s+1)**(5*s)*sum(F(v,s**j) for j,v in enumerate(kap))
    ext_limit=4*(F(s,s+1)**s-F(1,s+1))/(4-ext_cok)
    sym_num=symmetric_numerator(s)
    sym_cok=F(s-1,s)**(3*s-6)*sum(v/F(s**j) for j,v in enumerate(sym_num))
    sym_limit=4*(F(s-1,s)**s-F(1,s))/(4-sym_cok)
    limits += [dict(family='concatenated_koszul',series_id=f'exterior_s{s}',fixed_parameter=dict(s=s),varying_parameter='p',
                    exact_limit=True,c_limit=float(ext_limit),c_limit_exact=fraction_string(ext_limit)),
               dict(family='symmetric_stacks',series_id=f'symmetric_s{s}',fixed_parameter=dict(s=s),varying_parameter='d',
                    exact_limit=False,certificate_limit=True,c_limit=float(sym_limit),c_limit_exact=fraction_string(sym_limit))]
    for p in STEPS:
        n=s*(p+1)+p;B=C(n,p+1)
        cok=sum(kap[h]*C(n-5*s,p+1-h) for h in range(min(2*s,p+1)+1))
        rho=B-C(n-s,p+1);r=C(n-1,p);G=rho+r;tau=10*B-cok
        val=F(4*(B-G),tau-6*B)
        add('concatenated_koszul',f'exterior_s{s}',dict(s=s,p=p,n=n),s*n-1,val,val,size=B,
            exact=True,sources=['research_log/pass_005/new_group_families/row_casimir_exact.md',
                'adp_curve_rank_progress_2026-10-31/source_context/prior_adp_conversation.txt'],
            degree_proof='Collinear-vector Segre curve with sn distinct coefficient exponents.',
            limit_value=float(ext_limit),limit_status='Exact threshold limit as p grows at fixed s; then s growing gives c0.')
    for d in STEPS:
        m=(s-1)*d+s;B=C(m+d,d+1);R=C(m+d-1,d)
        G=B+R-C(m-s+d,d+1)
        exp=m-3*s+6
        cok=sum(sym_num[i]*C(exp+d-i,d+1-i) for i in range(7))
        assert cok.denominator==1
        tau_upper=10*B-int(cok)
        val=F(4*(B-G),tau_upper-6*B)
        add('symmetric_stacks',f'symmetric_s{s}',dict(s=s,d=d,m=m),s*m-1,val,size=B,
            sources=['research_log/pass_001/koszul_families/symmetric_family.md'],
            degree_proof='Collinear-vector Segre curve with sm independent coefficient positions.',
            limit_value=float(sym_limit),limit_status='Limit of the certified lower threshold as d grows at fixed s; not an exact actual threshold.')

# Odd forms: finite TWO-SIDED threshold bounds derived from retained sandwiches.
# Everything below is a rational product with at most 5q factors.
A_MULTIPLIERS=[1000,2000,5000,10000,20000,50000,100000,200000,500000,10**6,2*10**6,5*10**6,10**7,10**8,10**9,10**10,10**11,10**12]
for q in [3,5,9]:
    cq=F(16,7)-F(2**max(5-q,0),7*2**max(q-5,0))
    limits.append(dict(family='odd_forms',series_id=f'odd_q{q}',fixed_parameter=dict(q=q),varying_parameter='a',exact_limit=True,c_limit=float(cq),c_limit_exact=str(cq)))
    for multiplier in A_MULTIPLIERS:
        a=q*q*multiplier;n=2*a+q
        R=prod((F(a+j,2*a+j) for j in range(1,q+1)),start=F(1))
        C1=prod((F(a-i,a+q+i+1) for i in range(q)),start=F(1))
        gate_upper=1-C1/2+R
        gate_lower=2*R+sum(F(comb(q,t),2)*R*prod((F(a-i,a+i+1) for i in range(max(t,q-t))),start=F(1)) for t in range(1,q))
        eta=F(60*q*q,a)
        padding_lower=(1-eta)*F(55,8)
        padding_upper=F(55,8)+F(25,8)*eta
        assert padding_lower>6 and gate_upper<1 and gate_lower<=gate_upper
        lower=4*(1-gate_upper)/(padding_upper-6)
        upper=4*(1-gate_lower)/(padding_lower-6)
        logdim,error=logbinom(n,a)
        add('odd_forms',f'odd_q{q}',dict(q=q,a=a,n=n),n**q-1,lower,upper,
            logdim=logdim,error=error,size_formula=f'binom({n},{a})',
            sources=['research_log/pass_003/odd_exterior_forms/theorem.md','research_log/pass_004/rectangular_sectors/exact_limit.md'],
            degree_kind='explicit_upper',degree_proof='Decomposable q-form curve from disjoint base-n exponent supports.',
            gate_lower=float(gate_lower),gate_upper=float(gate_upper),padding_lower=float(padding_lower),padding_upper=float(padding_upper),
            limit_value=float(cq),limit_status='Proved exact threshold limit at fixed q; both finite bounds tend to this value.',
            derivation='Finite upper threshold from gate diagonal-subset lower bound and free-module padding lower bound; see large_scale_limits.md.')

# Finite amplified path; each entry has both endpoints, and the whole path
# has c_*/sqrt(p/pi)->1. This avoids needing fixed-(p,q) gate equality.
P_STEPS=[4,6,8,12,16,24,32,48,64,96,128,192,256,384,512,768,1024,1536,2048,4096,8192,16384]
for p in P_STEPS:
    m=2*p+1
    q=max(3,(p-1).bit_length())
    if q%2==0:q+=1
    a=10000*m**4*q*q;n=2*a+q
    canonical=canonical_amplifier(p)
    delta=F(canonical['epsilon']);theta=6+F(canonical['surplus'])
    eta_scalar=F(2*m*(m+1)*q*q,a)
    eta_padding=F(2*(5*m)*(5*m+1)*q*q,a)
    R=F(p+1,m)*prod((F(a+j,2*a+j) for j in range(1,q+1)),start=F(1))
    gate_upper=1-(1-eta_scalar)*delta+R
    # Y is literally a submatrix of the triangular gate, hence gamma>=rho.
    gate_lower=(1-eta_scalar)*(1-delta)
    padding_upper=theta+(10-theta)*eta_padding
    padding_lower=(1-eta_padding)*theta
    assert padding_lower>6 and gate_upper<1
    lower=4*(1-gate_upper)/(padding_upper-6)
    upper=4*(1-gate_lower)/(padding_lower-6)
    logdim,error=logbinom(n,a)
    with localcontext() as ctx:
        ctx.prec=100
        logdim += Decimal(comb(m,p)).ln()/Decimal(2).ln()
    add('odd_amplification','amplifier_joint_path',dict(p=p,q=q,a=a,m=m,n=n),m*n**q-1,lower,upper,
        logdim=logdim,error=error,size_formula=f'binom({m},{p})*binom({n},{a})',
        sources=['research_log/pass_003/odd_wedge_amplification/finite_amplifier_bounds.md','research_log/pass_004/rectangular_sectors/exact_limit.md','research_log/pass_003/odd_wedge_amplification/amplification_derivation.md'],
        degree_kind='explicit_upper',degree_proof='Product of the central vector curve and base-n decomposable odd-form curve.',
        gate_lower=float(gate_lower),gate_upper=float(gate_upper),padding_lower=float(padding_lower),padding_upper=float(padding_upper),
        scalar_free_error=float(eta_scalar),padding_free_error=float(eta_padding),canonical_padding=float(theta),delta=float(delta),
        asymptotic_guide=sqrt(p/pi),asymptotic_guide_is_bound=False,
        lower_div_guide=float(lower)/sqrt(p/pi),upper_div_guide=float(upper)/sqrt(p/pi),
        derivation='New direct consequence of retained finite rank sandwiches; see large_scale_limits.md. No fixed-(p,q) exact gate assertion.')

# Dimensionless limiting profiles: these have NO finite dimension coordinates.
limit_curves={
    'odd_q': [dict(q=q,c_exact=float(F(16,7)-F(2**max(5-q,0),7*2**max(q-5,0))),order='First a->infinity at fixed odd q.') for q in range(3,32,2)],
    'stack_s': [],
    'amplifier_p': [],
}
for s in [4,5,6,8,12,16,24,32,48,64,96,128,192,256]:
    kap=exterior_kappa(s)
    ext_cok=F(s,s+1)**(5*s)*sum(F(v,s**j) for j,v in enumerate(kap))
    ext=4*(F(s,s+1)**s-F(1,s+1))/(4-ext_cok)
    numerator=symmetric_numerator(s)
    sym_cok=F(s-1,s)**(3*s-6)*sum(v/F(s**j) for j,v in enumerate(numerator))
    sym=4*(F(s-1,s)**s-F(1,s))/(4-sym_cok)
    limit_curves['stack_s'].append(dict(s=s,exterior_exact=float(ext),symmetric_lower_certificate=float(sym),order='First p->infinity (exterior) or d->infinity (symmetric), with s fixed.'))
for p in P_STEPS:
    value=canonical_amplifier(p);delta=F(value['epsilon']);surplus=F(value['surplus'])
    limit_curves['amplifier_p'].append(dict(p=p,c_limit=float(4*delta/surplus),guide=sqrt(p/pi),order='First take a->infinity liminf/limsup envelopes at fixed p,q, then q->infinity at fixed p; both envelopes agree. No fixed-(p,q) gate limit asserted.'))

output=dict(scope='Characteristic zero; field size may grow without restriction. All finite points have explicit degree budgets. No matrix experiments.',
    records=records,fixed_ray_limits=limits,limit_curves=limit_curves,
    global_limits=dict(stack_benchmark=1.244374632461704,odd_q_limit=16/7,amplifier_growth='c_*/sqrt(p/pi)->1 along the explicit joint path q=least odd>=log2 p, a=10^4(2p+1)^4q^2.',
        asymptotic_cost='log2 N ~ 2a, log2 D = (4+o(1))(log2 p)^2; D is the stated construction budget, not a degree lower bound.'))
for r in records:
    for source in r['sources']: assert (ROOT/source).exists(),source
(HERE/'large_scale_limits.json').write_text(json.dumps(output,indent=2)+'\n')
print(f'Wrote {len(records)} finite large-scale entries and {len(limits)} fixed-ray limit profiles.')
