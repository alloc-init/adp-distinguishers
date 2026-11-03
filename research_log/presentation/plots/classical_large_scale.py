#!/usr/bin/env python3
"""Uncapped, explicit parameter rays from retained local rank certificates.

Only exact rational profile arithmetic and logarithmic dimension estimates are
performed. No rank experiments or family-wide optimization are run.
"""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal, localcontext
from math import comb, log2
import json

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PS = [8,12,16,24,32,48,64,96,128,256,512,1024,4096,16384,65536,262144,1048576]
records = []
series = []


def read(path):
    return json.loads((ROOT/path).read_text())


def falling(n,k):
    if k<0 or k>n:return 0
    result=1
    for i in range(k):result*=n-i
    return result


def weight(p,t,j):
    if p is None:return F(1,2**t)
    return F(falling(p,j)*falling(p+1,t-j),falling(2*p+1,t))


def conv(p,t,profile):
    return sum((F(v)*weight(p,t,j) for j,v in enumerate(profile)),F(0))


def xp(p):
    return F(55,8) if p is None else F(5*(p+1)*(11*p*p-20*p+6),(2*p+1)*(2*p-1)*(2*p-3))


def gate_sl2(p,L):
    return F(L)-F(1,4) if p is None else F(L*(2*p+2),2*p+1)-F(p*p-1,4*p*p-1)


ALT_PATH='research_log/pass_006/derivative_hankel/odd_local_profile.json'
Q2_PATH='research_log/pass_007/lie_orbit_families/adjoint_blocks/sl2_five_color.json'
G4_PATH='research_log/pass_007/lie_orbit_families/adjoint_blocks/skew4_gate.json'
G8_PATH='research_log/pass_007/lie_orbit_families/adjoint_blocks/sl3_gate.json'
def modular_profile(path):
    data=read(path)
    values=[row['modular_rank'] for row in sorted(data['rows'],key=lambda r:r['j'])]
    assert len(values)==8
    return values+values[-2::-1]+[0]

# At characteristic zero every retained exact modular nonzero minor lifts.
# Fixed-prime determinant-size truncations are intentionally not retained.
ALT=modular_profile(ALT_PATH)
Q2=modular_profile(Q2_PATH)
G4=read(G4_PATH)['profile']
G8=read(G8_PATH)['profile']
H={1:[1,0],2:[2,6,2,0],3:[3,15,30,15,3,0],4:[4,28,84,140,84,28,4,0],5:[5,45,180,420,630,420,180,45,5,0]}


def responses(p,family):
    """Return fixed factor size L and normalized ranks divided by central d_p."""
    x=xp(p)
    q3=conv(p,15,ALT)
    q2=max(2*x,conv(p,15,Q2))
    s3=conv(p,3,[3,9,3,0])
    if family=='sl2':
        L=2; G=gate_sl2(p,L); Q=q2
        # Exact gate, tau<=10Ld; fundamental five-color profile strengthens upper.
        return L,G,Q,F(1)-G/L
    if family=='adjoint':
        n=7;L=n*n-1;k,e=divmod(n,2)
        s2=F(2,3)*s3
        s4=4*conv(p,6,[1,6,15,15,6,1,0])
        g2=gate_sl2(p,2);g3=gate_sl2(p,3)
        g4=conv(p,7,G4);g8=conv(p,9,G8)
        G=g3+(k-1)*s3+2*(k-1)*g4+(k-1)*(k-2)*s4+e*(2*g2+2*(k-1)*s2)
        if e:G+=max(F(0),g8-g3-2*g2)
        Q=k*q3+k*(k-1)*2*q2+e*2*k*q2
        return L,G,Q,None
    if family=='derivative_hankel':
        L=5;G=L*x/10;Q=q3+(L-3)*x
        return L,G,Q,None
    if family=='clifford':
        L=4;G=L*x/10;Q=L*x
        return L,G,Q,None
    if family=='jordan':
        n=7;L=n*(n+1)//2;k,r=divmod(n,3)
        y=k+int(r>0);z=6*k+(5 if r==1 else 9 if r==2 else 0)
        U=weight(p,6,1)+weight(p,6,4)
        V=weight(p,6,2)+weight(p,6,3)
        G=L*x/10-y*U-z*V;Q=L*x
        return L,G,Q,None
    if family=='overlap_skew':
        n=6;L=2*n+1
        active={s:conv(p,2*s-1,profile) for s,profile in H.items()}
        dp=[F(0)]
        for i in range(1,n+1):
            dp.append(max(dp[i-s]+v for s,v in active.items() if s<=i))
        alpha=F(1,2) if p is None else F(p+1,2*p+1)
        G=max(2*dp[n],s3+(L-3)*alpha)
        Q=q3+(L-3)*x
        return L,G,Q,None
    raise ValueError(family)


def central_log(p,L):
    """Log dimension; displayed decimal approximation gets its own error bound."""
    with localcontext() as ctx:
        ctx.prec=65
        ln2=Decimal(2).ln()
        if p<=128:
            N=L*comb(2*p+1,p)
            value=Decimal(N).ln()/ln2
            return value,Decimal('1e-45'),str(N)
        pi=Decimal('3.141592653589793238462643383279502884197169399375105820974944592307816')
        c=(2*pi).ln()/2
        def lf(n):
            x=Decimal(n)
            return (x+Decimal('.5'))*x.ln()-x+c+1/(12*x)-1/(360*x**3)+1/(1260*x**5)
        n=2*p+1
        value=(lf(n)-lf(p)-lf(p+1)+Decimal(L).ln())/ln2
        error=sum(Decimal(1)/(1680*Decimal(j)**7) for j in (n,p,p+1))/ln2+Decimal('1e-45')
        return value,error,None


def upper(L,G,Q):
    assert Q>6*L
    return max(F(0),4*(L-G)/(Q-6*L))


INFO={
 'sl2':dict(label=r'Koszul × fundamental sl2',factor={'ell':1},degree=lambda m:3*m-1,degree_kind='exact',
   sources=['research_log/pass_007/lie_orbit_families/README.md',Q2_PATH,'research_log/pass_007/lie_orbit_families/adjoint_blocks/README.md'],
   degree_formula='3(2p+1)-1',method='Exact nilpotent-curve gate; full retained modular fundamental five-color lower witness (valid in characteristic zero). This refines the older invertible-factor-only bound.'),
 'adjoint':dict(label='Koszul × adjoint sl7',factor={'n':7},degree=lambda m:48*m-1,degree_kind='exact',
   sources=['research_log/pass_007/lie_orbit_families/adjoint_blocks/README.md',ALT_PATH,Q2_PATH,G4_PATH,G8_PATH],
   degree_formula='48(2p+1)-1',method='Minimal-orbit gate lower bound plus fundamental-block padding lower bound; no generic equality asserted.'),
 'derivative_hankel':dict(label='Koszul × derivative-Hankel5',factor={'N_factor':5},degree=lambda m:7*m-1,degree_kind='exact',
   sources=['research_log/pass_006/derivative_hankel/README.md',ALT_PATH],
   degree_formula='7(2p+1)-1',method='Five-direction scalar lower bound and alternating-core padding; gamma>=rho.'),
 'clifford':dict(label='Koszul × Clifford middle form (n=q=3)',factor={'n':3,'q':3},degree=lambda m:13*m-1,degree_kind='exact',
   sources=['research_log/pass_005/new_group_families/five_direction_exclusion.md','research_log/pass_005/new_group_families/clifford_forms.md','research_log/presentation/plots/finite_data_notes.md'],
   degree_formula='13(2p+1)-1',method='Five-direction scalar lower bound plus invertible-factor padding. Explicit Sym4 curve u*u^T, u=(1,t,t^4,t^6).'),
 'jordan':dict(label='Koszul × Jordan Sym7',factor={'n':7},degree=lambda m:3*(28*m-1),degree_kind='explicit_upper',
   sources=['research_log/pass_005/new_group_families/jordan_exclusion.md'],
   degree_formula='3(28(2p+1)-1)',method='Six-direction blocks with deficit coefficients y=3,z=17; gamma>=rho, invertible-factor padding.'),
 'overlap_skew':dict(label='Koszul × overlap-skew13',factor={'n':6,'N_factor':13},degree=lambda m:13*m-1,degree_kind='exact',
   sources=['research_log/pass_007/overlap_skew_curves/exclusion.md',ALT_PATH],
   degree_formula='13(2p+1)-1',method='Exact Hankel block profiles through size5, dynamic partition of n=6, alternating-core padding. Uses gamma>=rho.'),
}

for family,info in INFO.items():
    L,Gi,Qi,Li=responses(None,family)
    Ui=upper(L,Gi,Qi)
    sid=f'{family}_fixed_factor_p_growth'
    series.append(dict(series_id=sid,family=family,label=info['label'],
        path='p→∞ with fixed factor '+str(info['factor']),
        factor=info['factor'],matrix_dimension_formula=f'{L}*binom(2p+1,p)',
        degree_formula=info['degree_formula'],degree_kind=info['degree_kind'],
        c_lower_limit=float(Li) if Li is not None else None,
        c_lower_limit_exact=str(Li) if Li is not None else None,
        c_upper_limit=float(Ui),c_upper_limit_exact=str(Ui),
        c_conjecture_limit=None,gamma_lower_over_b_limit_exact=str(Gi/L),
        padding_lower_over_b_limit_exact=str(Qi/L),
        status='Limits of proved bounds; not an exact actual-threshold limit.',
        method=info['method'],sources=info['sources']))
    for p in PS:
        L,G,Q,lo=responses(p,family);hi=upper(L,G,Q)
        if lo is not None:lo=max(F(0),lo)
        logN,err,N=central_log(p,L)
        degree=info['degree'](2*p+1)
        records.append(dict(id=f'large_{family}_p{p}',family=family,series_id=sid,
            series_label=info['label'],parameters=dict(p=p,**info['factor']),
            matrix_dimension=N,matrix_dimension_formula=f'{L}*binom({2*p+1},{p})',
            log2_dimension=float(logN),log2_dimension_decimal=str(logN),
            log2_dimension_decimal_absolute_error_bound=str(err),
            curve_degree=str(degree),log2_degree=log2(degree),degree_kind=info['degree_kind'],
            c_lower=float(lo) if lo is not None else None,c_upper=float(hi),c_conjecture=None,
            c_lower_exact=str(lo) if lo is not None else None,c_upper_exact=str(hi),
            gamma_lower_over_b_exact=str(G/L),padding_lower_over_b_exact=str(Q/L),
            field_scope='Characteristic zero; retained modular minors lift. Also holds outside a finite set of primes, with no fixed-prime uniform claim. Practical caps intentionally removed.',
            sources=info['sources'],bound_method=info['method']))

# Existing simple ansatz only: no new extrapolation is promoted to a theorem.
for family,params in [('symmetric_hankel',[5,6,8,12,20,32,64,128,512,2048,8192,65536,10**6,10**9,10**12]),
                      ('bigraded_sylvester',[4,5,8,12,20,32,64,128,512,2048,8192,65536,10**6,10**9,10**12])]:
    sources=(['research_log/pass_003/symmetric_hankel/family.md','research_log/pass_003/symmetric_hankel/full_nc_recoupling.md'] if family=='symmetric_hankel' else ['research_log/pass_003/bigraded_sylvester/family.md'])
    sid=family+'_ansatz_growth'
    for a in params:
        if family=='symmetric_hankel':
            N=a*(2*a-1);G=F(3*a*a+3*a-2,2);T=F(5*a*(7*a-5),2);D=3*a-3;sampled=a in(5,6);par={'a':a}
        else:
            N=4*a*a;G=3*a*a+4*a-1;T=35*a*a;D=N-1;sampled=a in(4,5);par={'s':a}
        lo=max(F(0),F(N-G,N));pred=max(F(0),F(4*(N-G),T-6*N))
        records.append(dict(id=f'large_{family}_{a}',family=family,series_id=sid,
            series_label='Symmetric-source Hankel' if family=='symmetric_hankel' else 'Bigraded Sylvester',
            parameters=par,matrix_dimension=str(N),log2_dimension=log2(N),curve_degree=str(D),
            log2_degree=log2(D),degree_kind='exact',c_lower=float(lo),
            c_upper=float(pred) if sampled else None,c_conjecture=float(pred),
            c_lower_exact=str(lo),c_upper_exact=str(pred) if sampled else None,c_conjecture_exact=str(pred),
            field_scope='Characteristic zero; upper witnesses only at retained sampled parameters. No field-size cap is imposed.',
            sources=sources,exact_gate=str(G),padding_conjecture=str(T)))
    series.append(dict(series_id=sid,family=family,
        path=('a→∞' if family=='symmetric_hankel' else 's→∞'),
        c_lower_limit=.25,c_lower_limit_exact='1/4',c_upper_limit=None,
        c_conjecture_limit=float(F(4,11)),c_conjecture_limit_exact='4/11',
        status='Lower-limit certificate proved; 4/11 actual-threshold limit conjectural from unproved padding formula.',
        sources=sources))

# Compare exact normalized formulas with existing retained finite rows.
old=read('research_log/presentation/plots/finite_data.json')['records']
for family in ['adjoint','derivative_hankel','clifford','jordan']:
    for r in old:
        if r['family']!=family or r['parameters']['p']<8:continue
        p=r['parameters']['p']
        L,G,Q,lo=responses(p,family)
        assert upper(L,G,Q)<=F(r['c_upper_exact']),(family,p)
# The overlap fixed n=6,p=31 row is the complete capped-screen maximum.
r=read('research_log/pass_007/overlap_skew_curves/exclusion_scan.json')['worst']
L,G,Q,_=responses(r['p'],'overlap_skew')
assert upper(L,G,Q)<=F(r['sufficient_c'])
# The sl2 refinement is at least as strong as the earlier invertible-factor witness.
for p in PS:
    L,G,Q,lo=responses(p,'sl2')
    assert upper(L,G,Q)<=upper(L,G,2*xp(p))
assert next(s for s in series if s['family']=='clifford')['c_upper_limit_exact']=='10/7'
assert next(s for s in series if s['family']=='jordan')['c_upper_limit_exact']=='75/49'
for r in records:
    if r['c_lower'] is not None and r['c_upper'] is not None:assert r['c_lower']<=r['c_upper']+1e-14
    for path in r['sources']:assert(ROOT/path).exists(),path
out=dict(description='Explicit uncapped parameter rays; limits apply to the plotted bound formulas, never to unknown generic ranks.',
    characteristic='Assumed zero or sufficiently large at every scale, as requested. Raw modular lower witnesses are used without the earlier fixed-prime minor-size truncation.',
    normalized_convolution='binom(2p+1-t,p-j)/binom(2p+1,p) = (p)_j (p+1)_(t-j)/(2p+1)_t → 2^(-t).',
    notes='All dimension coordinates are max matrix side; all classical matrices are square. Degree coordinates retain exact versus explicit-upper status. No practical-family maximum is extrapolated.',
    series=series,records=records)
(HERE/'classical_large_scale.json').write_text(json.dumps(out,indent=2)+'\n')
print('Wrote',len(records),'points on',len(series),'parameter rays')
for s in series:
    print(s['family'],s.get('c_lower_limit_exact'),s.get('c_upper_limit_exact'),s.get('c_conjecture_limit_exact'))
