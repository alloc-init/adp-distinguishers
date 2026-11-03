#!/usr/bin/env python3
"""Extract small, parameter-matched plot samples; no rank experiment or large scan.

Run from any directory. All response bounds come from retained exact certificates.
The only additional lower bound is tau <= 10*b for a square full-nc tester,
combined with the exact sl2 pure-curve gate. Exact primitive rows use the
already-proved formula on a short fixed parameter sequence.
"""
from fractions import Fraction
from math import comb, log2
from pathlib import Path
import importlib.util
import json

HERE = Path(__file__).resolve().parent
LOG = HERE.parents[1]
records = []

def read(relative):
    return json.loads((LOG / relative).read_text())

def frac(value):
    return None if value is None else Fraction(value)

def add(family, label, parameters, size, degree, lower=None, upper=None,
        exact=None, degree_kind='exact', sources=(), scope='', ingredients=None,
        selection='fixed parameter sequence', notes=''):
    lower, upper, exact = map(frac, (lower, upper, exact))
    if lower is not None: lower = max(Fraction(0), lower)
    if upper is not None: upper = max(Fraction(0), upper)
    if exact is not None:
        assert lower == upper == exact
    if lower is not None and upper is not None:
        assert lower <= upper
    assert 0 <= degree < 30000 and 0 < size <= 2**64
    result = dict(family=family, family_label=label,
        id=family+'__'+'_'.join(f'{key}{value}' for key,value in parameters.items()),
        parameters=parameters, matrix_dimension=str(size), log2_dimension=log2(size),
        curve_degree=str(degree), degree_kind=degree_kind,
        c_lower=float(lower) if lower is not None else None,
        c_upper=float(upper) if upper is not None else None,
        c_conjecture=None, c_exact=float(exact) if exact is not None else None,
        c_lower_exact=str(lower) if lower is not None else None,
        c_upper_exact=str(upper) if upper is not None else None,
        sources=['research_log/'+s for s in sources], scope=scope,
        selection=selection, notes=notes,
        bound_ingredients={k:str(v) for k,v in (ingredients or {}).items()})
    records.append(result)

FIELD = 'Prime characteristic >2^250; displayed spanning curve; upper certificate also holds for every spanning curve of the full space.'

# A fixed two-dimensional sl2 representation, with varying central amplifier.
src='pass_007/lie_orbit_families/finite_screen.json'
for r in read(src)['rows']:
    if r['ell'] != 1 or r['p'] not in (2,4,8,12,16,20,24,28,32): continue
    B, G, Q = r['size'],r['exact_pure_gate'],r['padding_lower']
    upper=Fraction(4*(B-G),Q-6*B)
    assert upper==Fraction(r['sufficient_c'])
    lower=Fraction(max(0,B-G),B)  # exact G, universal tau<=10B
    add('sl2','Koszul × sl2',{'p':r['p'],'ell':1},B,r['curve_degree'],
        lower,upper,exact=0 if G>=B else None,sources=(src,'pass_007/lie_orbit_families/README.md'),scope=FIELD,
        ingredients={'b':B,'gamma_exact':G,'tau_lower':Q,'tau_upper':10*B},
        notes='Lower threshold uses the exact pure-curve gate and trivial dimension upper bound tau<=10b; it is not a sampled generic rank.')

# A fixed adjoint sl7 factor includes the strongest stored sufficient value.
src='pass_007/lie_orbit_families/adjoint_blocks/block_screen.json'
for r in read(src)['rows']:
    if r['n'] != 7 or r['p'] not in (2,4,8,12,16,20,24,28,30): continue
    add('adjoint','Koszul × adjoint sl7',{'p':r['p'],'n':r['n']},r['size'],r['curve_degree'],
        upper=r['sufficient_c'],sources=(src,'pass_007/lie_orbit_families/adjoint_sl_n.md'),scope=FIELD,
        ingredients={'b':r['size'],'gamma_lower':r['gate_lower'],'tau_lower':r['padding_lower']})

# Choose one actually curve-admissible two-form parameter per dimension bin.
# The family-uniform worst row has degree bound39234 and is deliberately omitted.
def max_bins(rows, score, size='size', width=8):
    bins={}
    for r in rows:
        b=min(7,int(log2(r[size])//width))
        if b not in bins or Fraction(r[score])>Fraction(bins[b][score]): bins[b]=r
    return [bins[k] for k in sorted(bins)]

src='pass_007/even_wedge_amplification/screen.json'
rows=[r for r in read(src)['rows'] if r['available_curve_degree_bound']<=29999]
for r in max_bins(rows,'sufficient_c'):
    add('two_form','Koszul × two-forms',{'p':r['p'],'a':r['a']},r['size'],r['available_curve_degree_bound'],
        upper=r['sufficient_c'],degree_kind='explicit_upper',sources=(src,'pass_007/even_wedge_amplification/README.md'),scope=FIELD,
        ingredients={'b':r['size'],'gamma_lower':r['gate_lower'],'tau_lower':r['padding_lower']},
        selection='Largest sufficient certificate in each occupied eight-bit dimension bin, among displayed curves of degree bound<=29999.',
        notes='Degree is an explicit interpolation upper bound, not proved minimal or exact. Global 1.0504599 certificate occurs at a degree-bound-inadmissible row, and is not assigned to a different size.')

src='pass_007/overlap_skew_curves/exclusion_scan.json'
for group in read(src)['by_outer_parameter']:
    r=group['worst']
    if r['p'] not in (2,4,8,12,16,20,24,28,31,32): continue
    add('overlap_skew','Koszul × overlap-skew',{'p':r['p'],'n':r['n']},r['size'],r['coefficient_slots']-1,
        upper=r['sufficient_c'],sources=(src,'pass_007/overlap_skew_curves/exclusion.md','pass_007/overlap_skew_curves/README.md'),scope=FIELD,
        ingredients={'b':r['size'],'gamma_lower':r['rho_lower'],'tau_lower':r['padding_lower']},
        selection='Per-p worst sufficient-certificate parameter from the complete retained screen; plotted as individual entries, not a connected one-parameter family.',
        notes='Uses gamma>=rho. Generic-curve gate may be strictly larger, as small-size observations show.')

src='pass_005/new_group_families/jordan_bounds.json'
for r in read(src)['block_cases']:
    if r['n'] != 7 or r['p'] not in (3,4,8,12,16,20,24,28,30): continue
    p,n=r['p'],r['n']; L=n*(n+1)//2; B=comb(2*p+1,p)*L; D=3*((2*p+1)*L-1)
    add('jordan','Koszul × Jordan Sym7',{'p':p,'n':n},B,D,upper=r['sufficient'],degree_kind='explicit_upper',
        sources=(src,'pass_005/new_group_families/jordan_exclusion.md'),scope=FIELD,
        notes='Rank-one symmetric interpolation gives degree <=3((2p+1)n(n+1)/2-1). Uses the explicit n=7 family, including its stored largest sufficient certificate.')

src='pass_007/primitive_paired/scan.json'
for r in max_bins(read(src)['rows'],'sufficient_ratio'):
    lower=r['necessary_ratio']
    add('primitive_pair','Primitive × Koszul pair',{'d':r['d'],'n':r['n'],'a':r['a']},r['size'],r['curve_degree'],
        lower=lower,upper=r['sufficient_ratio'],sources=(src,'pass_007/primitive_paired/README.md'),scope=FIELD,
        ingredients={'b':r['size'],'gamma_lower':r['gate_lower'],'gamma_upper':r['gate_upper'],'tau_lower':r['padding_lower'],'tau_upper':r['padding_upper']},
        selection='Largest sufficient certificate in each occupied eight-bit dimension bin.',
        notes='Lower and upper thresholds refer to the same displayed pure product curve. Lower bounds use universal kernels; upper bounds include the seven-direction Catalan improvement where applicable.')

src='pass_007/primitive_paired/matrix_endpoint.json'
for r in max_bins(read(src)['rows'],'sufficient_ratio'):
    add('primitive_matrix','Primitive × full matrix',{'d':r['d'],'n':r['n']},r['size'],r['curve_degree'],
        upper=r['sufficient_ratio'],sources=(src,'pass_007/primitive_paired/matrix_endpoint.md'),scope=FIELD,
        ingredients={'b':r['size'],'gamma_lower':r['gate_lower'],'tau_lower':r['padding_lower']},
        selection='Largest sufficient certificate in each occupied eight-bit dimension bin.')

src='pass_006/coefficient_cap_screen/screen.json'
rows=read(src)['retained_cases']
# Four spaced entries plus the extrema, all genuine full-space capped curves.
chosen=[rows[i] for i in (0,len(rows)//3,2*len(rows)//3,len(rows)-1)]
chosen.extend([max(rows,key=lambda r:Fraction(r['catalan_sufficient_c'])),
               max(rows,key=lambda r:Fraction(r['certified_adverse_ratio']))])
seen=set()
for r in chosen:
    key=(r['p'],r['a'],r['n'])
    if key in seen:continue
    seen.add(key)
    add('ordinary_pair','Koszul × Koszul pair',{'p':r['p'],'a':r['a'],'n':r['n']},r['size'],r['minimum_full_spanning_curve_degree'],
        lower=r['certified_adverse_ratio'],upper=r['catalan_sufficient_c'],
        sources=(src,'pass_006/boolean_padding/README.md','pass_005/new_graded_families/noncentral_paired_family.md'),scope=FIELD,
        ingredients={'b':r['size'],'gamma_lower':r['gate_lower'],'gamma_upper':r['gate_upper'],'tau_lower':r['catalan_padding_lower'],'tau_upper':r['padding_upper']},
        selection='Spaced rows and bound extrema among the 20 full-coefficient-space frontier members satisfying both caps.',
        notes='Full tensor pure curve has degree (2p+1)n^2-1. No Hankel-compressed coordinate is mixed with a full-space upper-response certificate.')

# Exact primitive row-stack profiles on fixed a=8, N=9s+8.
src='pass_005/new_group_families/primitive_vector_scan.py'
spec=importlib.util.spec_from_file_location('plot_primitive_vector',LOG/src)
pv=importlib.util.module_from_spec(spec);spec.loader.exec_module(pv)
for s in (2,4,8,16,32,48,56):
    a=8;N=9*s+8;r=pv.one(N,a,s)
    assert r and r['padding_exact'] and 2*a<=N-5*s
    value=r['necessary_c']
    add('primitive_rows','Primitive row stacks (exact)',{'N':N,'a':a,'s':s},max(r['source'],r['target']),s*N-1,
        lower=value,upper=value,exact=value,sources=(src,'pass_005/new_group_families/primitive_vector_result.md','pass_006/model_audit/primitive_vector_padding_audit.md'),
        scope='Exact threshold for the displayed pure rank-one coefficient-tensor curve, in prime characteristic >2^250. Other spanning curves can have larger gate rank.',
        ingredients={'source':r['source'],'target':r['target'],'b':r['b'],'gamma_exact':r['gamma'],'tau_exact':r['tau_upper']},
        notes='The horizontal dimension is max(source,target), not min(source,target)=nc rank. Degree sN-1 is exact; both threshold bounds coincide by the exact spectator-Lefschetz condition 2a<=N-5s.')

# Fixed derivative-Hankel factor N=5, avoiding the Alt3/Lie duplicate.
src='pass_006/derivative_hankel/closure_scan.json'
for r in read(src)['rows']:
    p=r['p']
    if p not in (4,8,16,24,28,32): continue
    N=5; m=2*p+1; d=r['d']; B=N*d
    tp=r['single_koszul_padding']; Q=r['core_padding_lower']+(N-3)*tp
    R=Fraction(N*tp,10)
    upper=Fraction(4*(B-R),Q-6*B)
    add('derivative_hankel','Koszul × derivative-Hankel5',{'p':p,'N':N},B,m*(2*N-3)-1,
        upper=upper,sources=(src,'pass_006/derivative_hankel/README.md','pass_005/new_quiver_families/README.md'),scope=FIELD,
        ingredients={'b':B,'gamma_lower':R,'tau_lower':Q},
        notes='Uses equation (7) for the specified odd factor N=5. Exact full spanning curve degree is (2p+1)(2N-3)-1; its generic rank is 2*binom(2p,p).')

# The middle Clifford space at n=q=3 identifies with Sym4.
# u=(1,t,t^4,t^6) has ten distinct unordered pair-sum exponents.
# Its rank-one symmetric curve spans Sym4 in exact degree12 over the base field.
src='pass_005/new_group_families/five_direction_bounds.json'
exponents=(0,1,4,6)
assert len({a+b for i,a in enumerate(exponents) for b in exponents[i:]})==10
for r in read(src):
    p=r['p']
    if p not in (4,8,16,24,28,32): continue
    m=2*p+1; L=4; d=r['d']; B=L*d
    xp=Fraction(r['tau_over_factor']); Q=L*d*xp; R=Q/10
    assert Q.denominator==R.denominator==1
    add('clifford','Koszul × Clifford (n=q=3)',{'p':p,'n':3,'q':3},B,13*m-1,
        upper=r['sufficient_c'],sources=(src,'pass_005/new_group_families/clifford_forms.md','pass_005/new_group_families/five_direction_exclusion.md','presentation/plots/finite_data_notes.md'),scope=FIELD,
        ingredients={'b':B,'gamma_lower':R,'tau_lower':Q},
        notes='The n=q=3 middle Clifford image is Sym4 after target duality. The explicit rank-one curve u*u^T with u=(1,t,t^4,t^6) spans this ten-dimensional space in degree12; outer exponents13i give exact amplified degree13(2p+1)-1. This avoids the general Cayley curve extension-field issue.')

# Recheck arithmetic for every entry with complete response ingredients.
for r in records:
    d={k:Fraction(v) for k,v in r['bound_ingredients'].items()}
    if 'gamma_lower' in d and 'tau_lower' in d:
        assert d['tau_lower']>6*d['b']
        q=max(Fraction(0),4*(d['b']-d['gamma_lower'])/(d['tau_lower']-6*d['b']))
        assert q==Fraction(r['c_upper_exact']),r['id']
    if 'gamma_upper' in d and 'tau_upper' in d and r['c_lower_exact'] is not None:
        q=max(Fraction(0),4*(d['b']-d['gamma_upper'])/(d['tau_upper']-6*d['b']))
        assert q==Fraction(r['c_lower_exact']),r['id']
    for source in r['sources']:
        assert (LOG.parent/source).exists(),source
out=dict(description='Parameter-matched finite samples for threshold-vs-scale plots.',
         threshold='c_* is the smallest nonnegative c satisfying 4 gamma+c tau >= (4+6c)b for the displayed actual curve.',
         dimension='max(matrix source dimension, matrix target dimension), before multiplying by the 10-by-10 padding.',
         missing_bounds='null means unknown/unplotted; a missing lower bound is not set to zero.',
         sampling='Representative fixed-parameter sequences and explicitly labeled bins; not an optimized frontier.',
         field='prime characteristic >2^250, degree below characteristic',
         records=records)
(HERE/'finite_data.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'records':len(records),'families':sorted({r['family'] for r in records}),
                  'exact_records':sum(r['c_exact'] is not None for r in records)},indent=2))
