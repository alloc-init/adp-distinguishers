#!/usr/bin/env python3
"""Render uncapped, parameterized theory curves with their proof status."""
import csv
import json
import math
import subprocess
from pathlib import Path
from fractions import Fraction
from build_plots import FAMILIES, BENCHMARK

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]
OUT=HERE/'generated'
BUILD=HERE.parent/'build'/'large_scale'
SOURCES=['large_scale_limits.json','classical_large_scale.json','primitive_large_scale.json']
STYLES=['solid','densely dashed','dashdotted']
# An item is (series id, short legend label, line style).
SPECS=[
 ('large_stacks',[(f'{kind}_s{s}',f'{label}, $s={s}$',STYLES[i]) for i,s in enumerate([8,32,128]) for kind,label in [('exterior','Exterior'),('symmetric','Symmetric')]],1.34,True),
 ('large_odd_profiles',[(f'odd_q{q}',f'Odd forms, $q={q}$',STYLES[i]) for i,q in enumerate([3,5,9])]+[('primitive_triple_uniform_f64','Primitive triple ($f=64$)','solid')],4.6,True),
 ('large_amplification',[('amplifier_joint_path','Odd-form amplification','solid')],80,False),
 ('large_classical',[(f'{f}_fixed_factor_p_growth',label,'solid') for f,label in [('sl2',r'$\mathfrak{sl}_2$, fundamental'),('adjoint',r'Adjoint $\mathfrak{sl}_7$'),('derivative_hankel','Derivative-Hankel, size 5'),('clifford',r'Clifford, $n=q=3$'),('jordan',r'Jordan on $\mathrm{Sym}_7$'),('overlap_skew','Overlap-skew, size 13')]],1.65,True),
 ('large_primitive',[('primitive_rows_a8',r'Row stacks: $a=8$, $n=9s+8$','solid'),('primitive_matrix_n2',r'$T_d\otimes\mathrm{Mat}_2$','solid'),('primitive_matrix_n4',r'$T_d\otimes\mathrm{Mat}_4$','densely dashed'),('primitive_pair_a1_n_dplus1',r'$T_d\otimes K_{1;d+1}\otimes K_{d-1;d+1}$','solid')],2.5,True),
 ('large_ansatz',[('symmetric_hankel_ansatz_growth','Symmetric-source Hankel','solid'),('bigraded_sylvester_ansatz_growth','Bigraded Sylvester','solid')],.405,False),
]

def load():
    records=[]
    for filename in SOURCES:
        records+=json.loads((HERE/filename).read_text())['records']
    ids=set()
    for r in records:
        r['series_id']=r.get('series_id',r.get('series'))
        assert r['id'] not in ids,r['id'];ids.add(r['id'])
        assert r['family'] in FAMILIES
        assert r['log2_dimension']>0 and r['log2_degree']>0
        for key in ['c_lower','c_upper','c_conjecture']:
            assert r.get(key) is None or (math.isfinite(r[key]) and r[key]>=0)
        if r.get('c_lower') is not None and r.get('c_upper') is not None:
            assert r['c_lower']<=r['c_upper']+1e-11,r['id']
        for source in r['sources']:
            assert (REPO/source).exists(),source
    return records

def coords(rows,key,axis):
    xkey='log2_dimension' if axis==0 else 'log2_degree'
    return ' '.join(f'({r[xkey]:.14g},{r[key]:.14g})' for r in rows if r.get(key) is not None)

def is_exact(r):
    return (r.get('exact_threshold',False) and r.get('c_lower')==r.get('c_upper'))

def series_tex(rows,axis,style):
    family=rows[0]['family']; out=[]
    exact=[r for r in rows if is_exact(r)];other=[r for r in rows if not is_exact(r)]
    if exact:
        out.append(r'\addplot[color='+family+','+style+',line width=.6pt,mark=*,mark size=1.7pt] coordinates {'+coords(exact,'c_lower',axis)+'};')
    for key,marker in [('c_lower','mark=triangle*,mark size=1.8pt'),('c_upper','mark=triangle*,mark size=1.8pt,mark options={rotate=180}'),('c_conjecture','mark=diamond,mark size=2.6pt,mark options={solid,line width=.6pt}')]:
        subset=other if key!='c_conjecture' else rows
        if any(r.get(key) is not None for r in subset):
            # Dotted conjectural line differs from the solid certified-bound curve.
            line='densely dotted' if key=='c_conjecture' else style
            out.append(r'\addplot[color='+family+','+line+',line width=.55pt,'+marker+'] coordinates {'+coords(subset,key,axis)+'};')
    return '\n'.join(out)

def build_tex(selected,entries,ymax,benchmark,name):
    families=list(dict.fromkeys(r['family'] for r in selected))
    out=r'''\documentclass[border=2pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{lmodern,amsmath,amssymb,pgfplots}
\usepgfplotslibrary{groupplots}
\pgfplotsset{compat=1.18}
\renewcommand{\familydefault}{\sfdefault}
\definecolor{ink}{HTML}{16324F}
'''
    out+='\n'.join(r'\definecolor{'+f+'}{HTML}{'+FAMILIES[f][0]+'}' for f in families)
    out+=r'''
\begin{document}
\begin{minipage}{180mm}\centering\color{ink}
\begin{tikzpicture}
\begin{groupplot}[group style={group size=2 by 1,horizontal sep=12mm},
width=83mm,height=55mm,tick label style={font=\footnotesize},
label style={font=\footnotesize},title style={font=\small},
grid=major,grid style={gray!18},axis line style={gray!60},tick style={gray!60},
scaled y ticks=false,yticklabel style={/pgf/number format/fixed},clip marker paths=false,
'''+f'ymin={-.04*ymax},ymax={ymax}'+'\n]\n'
    for axis in [0,1]:
        xs=[r['log2_dimension' if axis==0 else 'log2_degree'] for r in selected]
        xmin=min(xs)*.86 if axis==0 else 0
        xmax=max(xs)*1.15 if axis==0 else math.ceil(max(xs)/10)*10
        if axis==0 and name=='large_ansatz':
            xmin=0;xmax=90
            opts=r'title={Matrix scale},xlabel={$\log_2 N$},ylabel={Forced $g/k$},xtick={0,16,32,48,64,80}'
        elif axis==0:
            opts=r'title={Matrix scale},xlabel={$\log_2 N$ (logarithmic axis)},ylabel={Forced $g/k$},xmode=log'
        else:
            opts=r'title={Curve scale},xlabel={$\log_2 D$, certified degree budget}'
        out+=r'\nextgroupplot['+opts+f',xmin={xmin:.14g},xmax={xmax:.14g}'+']\n'
        if benchmark:
            out+=r'\addplot[gray,densely dashed] coordinates {'+f'({xmin:.14g},{BENCHMARK})({xmax:.14g},{BENCHMARK})'+'};\n'
        for series,label,style in entries:
            rows=sorted([r for r in selected if r['series_id']==series],key=lambda r:r['log2_dimension'])
            assert rows,series
            out+=series_tex(rows,axis,style)+'\n'
        if name=='large_amplification':
            guide=[dict(r,guide=math.sqrt(r['parameters']['p']/math.pi)) for r in selected]
            out+=r'\addplot[black,densely dashed,line width=.65pt] coordinates {'+coords(guide,'guide',axis)+'};\n'
        if name=='large_ansatz':
            out+=r'\addplot[gray,densely dashed] coordinates {'+f'({xmin:.14g},{4/11})({xmax:.14g},{4/11})'+'};\n'
    out+=r'''\end{groupplot}\end{tikzpicture}
\par\vspace{1mm}{\footnotesize
\begin{tabular}{@{}p{.47\linewidth}p{.47\linewidth}@{}}
'''
    cells=[]
    for series,label,style in entries:
        family=next(r['family'] for r in selected if r['series_id']==series)
        sample=r'\tikz[baseline=-.5ex]{\draw[color='+family+','+style+',line width=1pt] (0,0)--(.45,0);}'
        cells.append(sample+r'\; '+label)
    for i in range(0,len(cells),2):
        row=cells[i:i+2];out+=' & '.join(row+['']*(2-len(row)))+r'\\[.7mm]'+'\n'
    out+=r'''\end{tabular}}
\par\vspace{1mm}{\footnotesize
$\blacktriangle$ proved lower\quad $\blacktriangledown$ proved upper\quad
$\bullet$ exact\quad $\Diamond$ conjecture
'''
    if benchmark:out+=r'\quad\textcolor{gray}{-- --} $c_0\approx1.24437$'
    if name=='large_amplification':out+=r'\quad -- -- $\sqrt{p/\pi}$: asymptotic guide'
    if name=='large_ansatz':out+=r'\quad -- -- $4/11$: conjectured limit'
    out+='\n}\n'+r'\end{minipage}\end{document}'+'\n'
    return out

def main():
    records=load();OUT.mkdir(exist_ok=True);BUILD.mkdir(parents=True,exist_ok=True)
    manifest=[]
    for name,entries,ymax,benchmark in SPECS:
        keys={s for s,_,_ in entries}; selected=[r for r in records if r['series_id'] in keys]
        tex=OUT/(name+'.tex');tex.write_text(build_tex(selected,entries,ymax,benchmark,name))
        result=subprocess.run(['pdflatex','-no-shell-escape','-interaction=nonstopmode','-halt-on-error',f'-output-directory={BUILD}',str(tex)],cwd=HERE,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        (BUILD/(name+'.stdout')).write_text(result.stdout)
        if result.returncode:raise RuntimeError(result.stdout[-6000:])
        assert 'Overfull' not in (BUILD/(name+'.log')).read_text(),name
        (OUT/(name+'.pdf')).write_bytes((BUILD/(name+'.pdf')).read_bytes())
        manifest.append({'figure':name,'series':sorted(keys),'ids':[r['id'] for r in selected]})
        print(name,len(selected))
    assert {r['id'] for r in records}=={i for f in manifest for i in f['ids']}
    fields=['id','family','series_id','parameters','log2_dimension','log2_degree','curve_degree','degree_kind','c_lower','c_upper','c_conjecture','c_lower_exact','c_upper_exact','sources']
    with (HERE/'large_scale_points.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields,lineterminator='\n');writer.writeheader()
        for r in records:
            row={k:r.get(k) for k in fields};row['parameters']=json.dumps(r['parameters'],sort_keys=True);row['sources']='; '.join(r['sources']);writer.writerow(row)
    (HERE/'large_scale_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(f'Validated {len(records)} uncapped finite entries; generated {len(SPECS)} figures.')

if __name__=='__main__':main()
