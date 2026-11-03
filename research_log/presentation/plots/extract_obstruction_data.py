#!/usr/bin/env python3
"""Extract plot-ready, parameter-matched certificates; no rank experiments.

Run from any directory. Exact source fractions remain authoritative. Plot
coordinates are floats; large log dimensions carry explicit approximation
metadata and exact binomial formulas. Only selected examples are output.
"""
from pathlib import Path
from math import comb, log2
from fractions import Fraction as F
from decimal import Decimal, localcontext
import json
import sys

sys.set_int_max_str_digits(0)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
records = []

def read(path):
    return json.loads((ROOT / path).read_text())

def C(n,k):
    return comb(n,k) if 0 <= k <= n else 0

def add(family, ident, params, size, degree, lower=None, upper=None,
        conjecture=None, *, panel='practical', sources, degree_kind='exact',
        field_scope='prime characteristic greater than 2^250', **kw):
    rec = dict(family=family, id=ident, parameters=params,
        matrix_dimension=str(size) if size is not None else None,
        log2_dimension=log2(size) if size is not None else kw.pop('log2_dimension'),
        curve_degree=str(degree), log2_degree=log2(degree),
        degree_kind=degree_kind,
        c_lower=float(lower) if lower is not None else None,
        c_upper=float(upper) if upper is not None else None,
        c_conjecture=float(conjecture) if conjecture is not None else None,
        c_lower_exact=str(lower) if isinstance(lower,F) and len(str(lower))<250 else None,
        c_upper_exact=str(upper) if isinstance(upper,F) and len(str(upper))<250 else None,
        c_conjecture_exact=str(conjecture) if isinstance(conjecture,F) else None,
        panel=panel, sources=sources, field_scope=field_scope,
        size_cap_satisfied=(size<=2**64 if size is not None else False),
        degree_cap_satisfied=degree<=29999)
    rec.update(kw)
    if rec['c_lower'] is not None and rec['c_upper'] is not None:
        assert rec['c_lower'] <= rec['c_upper'] + 1e-14
    records.append(rec)

# Finite square concatenated Koszuls; p>=4 ensures n>=5s.
# This is a selected set, not an optimization theorem over every parameter.
for s,p in [(2,4),(7,4),(24,4),(31,5),(37,6),(42,7),(46,8),(37,9)]:
    n=s*(p+1)+p; B=C(n,p+1)
    assert n>=5*s and s*C(n,p)==B
    cok=0
    for a in range(min(s,p+1)+1):
        for b in range(min(a,p+1-a)+1):
            num=(a-b+1)*(a+3)*(a+4)*(a+5)*(b+2)*(b+3)*(b+4)
            assert num%144==0
            d5=num//144
            ds=C(s,a)*C(s,b)-C(s,a+1)*C(s,b-1)
            cok+=d5*ds*C(n-5*s,p+1-a-b)
    rho=B-C(n-s,p+1); r=C(n-1,p); gamma=rho+r; tau=10*B-cok
    c=F(4*(B-gamma),tau-6*B)
    assert c>0
    add('concatenated_koszul',f'koszul_s{s}_p{p}',dict(s=s,p=p,n=n),
        B,s*n-1,c,c,sources=[
        'research_log/pass_005/new_group_families/row_casimir_exact.md',
        'adp_curve_rank_progress_2026-10-31/source_context/prior_adp_conversation.txt'],
        rho=str(rho),curve_rank=str(r),gate_exact=str(gamma),padding_exact=str(tau),
        exact_threshold=True,
        degree_proof='x_j(t)=t^(nj) sum_(i=0)^(n-1)t^i e_i, j=0,...,s-1; sn distinct coefficients.',
        field_scope=f'char 0 or prime ell>3s+12={3*s+12}; intended prime qualifies',
        sampling_note='Selected p>=4 entries; no assertion of optimality among all capped Koszul parameters.')

# Cubic isotypic sectors: same curve convention for rectangular and mu=(2,1,0).
for r in read('research_log/pass_005/new_graded_families/isotypic_sector_scan.json')['rows']:
    if r['b'] not in (0,1) or r['n'] not in (9,13,17,21,25) or not r['cubic_ratio']:
        continue
    m=comb(r['n']+2,3); degree=3*(m-1)
    add('cubic_rectangular' if r['b']==0 else 'cubic_isotypic',
        f'cubic_a{r["a"]}_b{r["b"]}',
        dict(a=r['a'],b=r['b'],mu=r['mu'],n=r['n'],q=3),
        r['size'],degree,F(r['cubic_ratio']),sources=[
        'research_log/pass_005/new_graded_families/isotypic_sector_scan.json',
        'research_log/pass_006/small_coefficient_families/README.md'],
        degree_kind='explicit_upper', coefficient_dimension=m,
        gate_upper=str(r['gate_upper']),padding_upper=str(r['cubic_padding_upper']),
        degree_proof='Interpolate m pure powers: vector degree <=m-1, cubic operator curve degree <=3(m-1).',
        exact_threshold=False)

# Full balanced primitive products: ten nontrivial certificates in the saved scan.
for r in read('research_log/pass_007/quotient_exterior_families/balanced_products.json')['rows']:
    if r['odd_factor_count']<=1 or not r['necessary_ratio']:
        continue
    add('primitive_odd_product','primitive_'+'_'.join(map(str,r['factor_parameters'])),
        dict(factor_parameters=r['factor_parameters']),r['size'],r['curve_degree'],
        F(r['necessary_ratio']),
        F(r['sufficient_ratio']) if r['sufficient_ratio'] else None,
        sources=['research_log/pass_007/quotient_exterior_families/balanced_products.json',
                 'research_log/pass_007/quotient_exterior_families/README.md'],
        gate_upper=str(r['gate_upper']),padding_upper=str(r['padding_upper']),
        degree_proof='Tensor product of vector curves with separated mixed-radix exponents; degree product_i(N_i)-1.')

# Positive short-curve certificates only; negative algebraic quotients are not plotted.
for r in read('research_log/pass_007/restricted_curve_families/cyclic_family.json')['rows']:
    val=r.get('certified_necessary_c_float')
    if val is None or val<=0:continue
    add('cyclic_cubic',f'cyclic_n{r["n"]}',dict(n=r['n'],a=r['a']),r['size'],
        r['polynomial_degree_upper'],F(r['certified_necessary_c']),
        sources=['research_log/pass_007/restricted_curve_families/cyclic_family.json',
                 'research_log/pass_007/restricted_curve_families/README.md'],
        degree_kind='explicit_upper',gate_upper=str(r['gate_upper']),
        padding_upper=str(r['padding_upper']),
        degree_proof='Interpolate the finite cyclic triple set H; cubic degree <=3(|H|-1).')
for r in read('research_log/pass_007/restricted_curve_families/osculating_deficit.json')['rows']:
    if r['certified_necessary_c_float']<=0:continue
    add('osculating_cubic',f'osculating_n{r["n"]}',dict(n=r['n'],a=r['a']),
        r['matrix_size'],r['curve_degree'],F(r['certified_necessary_c']),
        sources=['research_log/pass_007/restricted_curve_families/osculating_deficit.json',
                 'research_log/pass_007/restricted_curve_families/README.md'],
        nc_rank_lower=str(r['nc_rank_lower']), nc_rank_upper=str(r['nc_rank_upper']),
        gate_upper=str(r['gate_upper']),padding_upper=str(r['padding_upper']),
        degree_proof='v wedge v\' wedge v\'\' with v=(1,t,...,t^(n-1)); degree exactly 3n-9.',
        scope_note='Horizontal matrix dimension is presentation size, not the nc-rank lower bound.')

# Huge but finite unamplified odd-form certificates. Exact binomials are cheap here.
for r in read('research_log/pass_003/odd_exterior_forms/finite_bounds.json')['rows']:
    if (r['q'],r['a']) not in [(3,1000),(3,1600),(3,5000),(5,2000),(5,10000),(5,30000),(9,50000)]:
        continue
    n,q,a=r['n'],r['q'],r['a']; B=comb(n,a)
    # Keep exact huge dimensions in their formula, avoiding tens of thousands of digits.
    add('odd_forms',f'odd_q{q}_a{a}',dict(q=q,a=a,n=n),None,n**q-1,
        F(r['necessary_c_lower']),panel='theoretical',
        sources=['research_log/pass_003/odd_exterior_forms/finite_bounds.json',
                 'research_log/pass_003/odd_exterior_forms/theorem.md'],
        degree_kind='explicit_upper',log2_dimension=log2(B),
        matrix_dimension_formula=f'binom({n},{a})',
        log_dimension_note='math.log2 of the exact integer binomial; only plotted coordinate rounded.',
        degree_proof='Original base-n decomposable-form curve has degree <=n^q-1.',
        series=f'odd_forms_q{q}',
        field_scope='Algebraic generic ranks in every characteristic; degree << intended 256-bit characteristic.')

# High-precision logarithms; no huge ambient binomial is constructed.
# Stirling with 1/(12n) correction has error below 1/(360n^3).
def logbinom_decimal(n,k):
    with localcontext() as ctx:
        ctx.prec=70
        ln2=Decimal(2).ln()
        pi=Decimal('3.141592653589793238462643383279502884197169399375105820974944592307816')
        c=(2*pi).ln()/2
        def lf(j):
            j=Decimal(j)
            return (j+Decimal('0.5'))*j.ln()-j+c+1/(12*j)
        val=(lf(n)-lf(k)-lf(n-k))/ln2
        err=sum(Decimal(1)/(360*Decimal(j)**3) for j in (n,k,n-k))/ln2+Decimal('1e-50')
        return val,err

for r in read('research_log/pass_003/odd_wedge_amplification/finite_amplifier_bounds.json')['rows']:
    p,q,a,n=r['p'],r['q'],r['a'],r['n']
    with localcontext() as ctx:
        ctx.prec=70
        logdim,err=logbinom_decimal(n,a)
        logdim+=Decimal(comb(2*p+1,p)).ln()/Decimal(2).ln()
    add('odd_amplification',f'amplified_form_p{p}_q{q}_a{a}',dict(p=p,q=q,a=a,n=n),
        None,int(r['improved_curve_degree_bound']),F(r['necessary_c_lower']),panel='theoretical',
        sources=['research_log/pass_003/odd_wedge_amplification/finite_amplifier_bounds.json',
                 'research_log/pass_003/odd_wedge_amplification/efficient_curve.md'],
        degree_kind='explicit_upper',log2_dimension=float(logdim),
        log2_dimension_decimal=str(logdim),log2_dimension_decimal_absolute_error_bound=str(err),
        matrix_dimension_formula=f'binom({2*p+1},{p})*binom({n},{a})',
        series='amplified_odd_form',
        degree_proof='Audited combinadic leading-minor curve, multiplied with a central Koszul vector curve.',
        field_scope='Algebraic generic ranks at intended characteristic; no inexpensive finite-field realization is claimed.')

r=read('research_log/pass_003/odd_wedge_amplification/finite_weighted_optimization_240.json')['best']
p,q,a=r['p'],r['q'],r['a']
with localcontext() as ctx:
    ctx.prec=70
    logdim,err=logbinom_decimal(2*a+1,a)
    logdim=q*logdim+Decimal(comb(2*p+1,p)).ln()/Decimal(2).ln()
    err*=q
add('odd_amplification',f'amplified_vectors_p{p}_Q{q}_a{a}',dict(p=p,Q=q,a=a),
    None,int(r['degree']),F(r['score']),panel='theoretical',
    sources=['research_log/pass_003/odd_wedge_amplification/finite_weighted_optimization_240.json',
             'research_log/pass_003/odd_wedge_amplification/finite_optimization_summary.md'],
    degree_kind='exact',log2_dimension=float(logdim),log2_dimension_decimal=str(logdim),
    log2_dimension_decimal_absolute_error_bound=str(err),
    matrix_dimension_formula=f'binom({2*p+1},{p})*binom({2*a+1},{a})^{q}',
    series='amplified_odd_vectors',
    degree_proof='Tensor-vector mixed-radix curve degree (2p+1)(2a+1)^Q-1.',
    field_scope='Algebraic generic ranks at intended characteristic; D<2^240, while log2 dimension >3.8e14.')

# Requested simple ansatz examples: clearly separated characteristic-zero diagnostics.
# In both, exact gamma plus the trivial universal tau<=10N gives a lower c bound.
# A sampled padding rank is a LOWER rank witness, hence an UPPER c bound in
# that sampled prime and in characteristic zero (no transfer to all large primes).
for a in [5,6,8,12,20,50,100]:
    N=a*(2*a-1); G=(3*a*a+3*a-2)//2
    pred_tau=F(5*a*(7*a-5),2)
    low=F(N-G,N); conjecture=F(4*(N-G),pred_tau-6*N)
    add('symmetric_hankel',f'hankel_a{a}',dict(a=a),N,3*a-3,low,
        conjecture if a in (5,6) else None,conjecture,panel='conjectural',
        sources=['research_log/pass_003/symmetric_hankel/family.md',
                 'research_log/pass_003/symmetric_hankel/full_nc_recoupling.md'],
        field_scope='Characteristic zero; sampled upper-threshold witnesses also hold at their retained primes 65521/65519 only.',
        gate_exact=str(G),padding_conjecture=str(pred_tau),
        ansatz='tau=5a(7a-5)/2; exact-looking pattern at a=2,...,6, unproved beyond and as an equality.',
        degree_proof='Hankel coordinates z_i=t^i, i=0,...,3a-3; independent coefficient directions.',
        upper_certificate_kind='Retained modular nonzero minor lifts to characteristic zero.' if a in (5,6) else None,
        conjecture_matches_proved_upper=a in (5,6))
for s in [4,5,8,12,20,50,80]:
    N=4*s*s;G=3*s*s+4*s-1;pred_tau=35*s*s
    low=F(N-G,N);conjecture=F(4*(N-G),pred_tau-6*N)
    add('bigraded_sylvester',f'sylvester_s{s}',dict(s=s),N,N-1,low,
        conjecture if s in (4,5) else None,conjecture,panel='conjectural',
        sources=['research_log/pass_003/bigraded_sylvester/family.md'],
        field_scope='Characteristic zero; upper-threshold modular witness at s=4,5 also holds in its retained prime 65521 only.',
        gate_exact=str(G),padding_conjecture=str(pred_tau),
        ansatz='tau=35s^2 for s>=2; observed at s=2,...,5, unproved as a generic equality/all-s formula.',
        degree_proof='X_ij=t^(i+2s*j), Y_ij=t^(2s^2+i+2s*j); two rank-one blocks span disjoint 2s^2 coefficient slots.',
        upper_certificate_kind='Retained modular nonzero minor lifts to characteristic zero.' if s in (4,5) else None,
        conjecture_matches_proved_upper=s in (4,5))

# Existing-grid symmetric stacks: source theorem is explicitly characteristic zero.
# The points meet the numerical caps but are kept out of the intended-prime panel.
def schur_two_row(a,b,n):
    if n==1:
        return int(b==0)
    numerator=(a-b+1)*comb(n+a-1,a)*comb(n+b-2,b)
    assert numerator%(a+1)==0
    return numerator//(a+1)

def symmetric_cokernel_piece(s,j):
    return sum(schur_two_row(j-k+1,k+1,5)*schur_two_row(j-k,k,s)
               for k in range(j//2+1))

symmetric_selected={(5,5),(8,5),(10,6),(20,6),(50,6),(20,10)}
for r in read('research_log/pass_001/koszul_families/symmetric_finite_results.json'):
    s,d,m=r['s'],r['d'],r['m']
    if (s,d) not in symmetric_selected:
        continue
    B=comb(m+d,d+1); curve_rank=comb(m+d-1,d)
    assert B==s*curve_rank and m>=5*s
    delta=comb(m-s+d,d+1); G=B+curve_rank-delta
    M=m-5*s;D=d+1
    cokernel_lower=sum(symmetric_cokernel_piece(s,j)*
        (comb(M+D-j-1,D-j) if M else int(j==D)) for j in range(D+1))
    tau_upper=10*B-cokernel_lower
    c=F(4*(B-G),tau_upper-6*B)
    assert abs(float(c)-r['required_c_lower'])<1e-14
    assert B<=2**64 and s*m-1<=29999 and c>0
    add('symmetric_stacks',f'symmetric_s{s}_d{d}',dict(s=s,d=d,m=m),
        B,s*m-1,c,panel='char0_proved',
        sources=['research_log/pass_001/koszul_families/symmetric_finite_results.json',
                 'research_log/pass_001/koszul_families/symmetric_family.md'],
        field_scope='Characteristic zero only in the retained theorem; no uniform intended-prime claim is added.',
        gate_exact=str(G),padding_upper=str(tau_upper),curve_rank=str(curve_rank),
        degree_proof='x_i(t)=t^((i-1)m)(1,t,...,t^(m-1)), i=1,...,s; exact sm-1 with independent coefficient slots.',
        exact_threshold=False,
        scope_note='Numerical degree/size caps are satisfied, but field scope is characteristic zero. Upper threshold remains unknown.')

out=dict(schema_version=1,meaning='Threshold c=g/k for the stated tester and actual curve; bounds are parameter-matched.',
         horizontal_dimension='Maximum presentation row/column dimension (square in all these records).',
         unknown_bounds='null means unavailable, not zero; no asymptotic limit is assigned finite coordinates.',
         records=records)
(HERE/'obstruction_data.json').write_text(json.dumps(out,indent=2)+'\n')
print('Wrote',len(records),'records to',HERE/'obstruction_data.json')
for panel in ['practical','theoretical','conjectural','char0_proved']:
    rs=[r for r in records if r['panel']==panel]
    print(panel,len(rs),sorted(set(r['family'] for r in rs)))
