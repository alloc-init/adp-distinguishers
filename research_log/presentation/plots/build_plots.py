#!/usr/bin/env python3
"""Build parameter-matched, vector PDF plots using Python's standard library + PGFPlots."""
from pathlib import Path
import csv
from fractions import Fraction
import json
import math
import subprocess

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
GENERATED = HERE / 'generated'
BUILD = HERE.parent / 'build' / 'plots'
BENCHMARK = 1.244374632461704

# Keep a family's color fixed in every figure. Bounds use shape, never color.
FAMILIES = {
    'sl2': ('0072B2', r'$K_p\otimes\mathfrak{sl}_2$ irreps'),
    'adjoint': ('56A6D9', 'Adjoint amplification'),
    'two_form': ('008443', 'Two-form amplification'),
    'overlap_skew': ('009E9B', 'Overlap-skew amplification'),
    'jordan': ('A66B00', 'Jordan amplification'),
    'derivative_hankel': ('4D676D', 'Derivative-Hankel'),
    'clifford': ('958300', r'Clifford middle form ($n=q=3$)'),
    'symmetric_stacks': ('007F70', 'Symmetric row stacks'),
    'primitive_pair': ('7C3DA8', r'Primitive $\otimes$ Koszul pair'),
    'primitive_matrix': ('BB4AA0', r'Primitive $\otimes\mathrm{Mat}_n$'),
    'ordinary_pair': ('D55E00', 'Ordinary Koszul pair'),
    'primitive_rows': ('8B2635', 'Primitive row stacks'),
    'concatenated_koszul': ('16324F', 'Concatenated Koszul'),
    'cubic_rectangular': ('DE6F9E', 'Rectangular cubic sector'),
    'cubic_isotypic': ('BE3E27', 'Other cubic Schur sector'),
    'primitive_odd_product': ('71612A', 'Odd primitive products'),
    'cyclic_cubic': ('0887BA', 'Short cyclic cubic'),
    'osculating_cubic': ('5C4FA3', 'Osculating cubic'),
    'odd_forms': ('157F5A', 'Odd exterior forms'),
    'odd_amplification': ('733D9A', 'Amplified odd forms'),
    'symmetric_hankel': ('DB6D00', 'Symmetric-source Hankel'),
    'bigraded_sylvester': ('4077A4', 'Bigraded Sylvester'),
}

SPECS = [
    ('classical_bounds', ['sl2', 'adjoint', 'two_form', 'overlap_skew', 'jordan', 'derivative_hankel', 'clifford'], 'practical', 1.34),
    ('quotient_bounds', ['concatenated_koszul', 'primitive_rows', 'ordinary_pair', 'primitive_pair', 'primitive_matrix'], 'practical', 1.34),
    ('candidate_bounds', ['cubic_rectangular', 'cubic_isotypic', 'primitive_odd_product', 'cyclic_cubic', 'osculating_cubic'], 'candidate', .54),
    ('theoretical_bounds', ['odd_forms', 'odd_amplification'], 'theoretical', 5.6),
    ('conjectural_profiles', ['symmetric_hankel', 'bigraded_sylvester'], 'conjectural', .40),
    ('stack_variants', ['concatenated_koszul', 'symmetric_stacks'], 'char0_proved', 1.34),
]


def load_records():
    records = []
    for name in ['finite_data.json', 'obstruction_data.json']:
        records += json.loads((HERE / name).read_text())['records']
    ids = set()
    for r in records:
        assert r['id'] not in ids, r['id']
        ids.add(r['id'])
        assert r['family'] in FAMILIES, r['family']
        assert math.isfinite(r['log2_dimension']) and r['log2_dimension'] > 0
        assert int(r['curve_degree']) > 0
        if r.get('matrix_dimension'):
            assert math.isclose(math.log2(int(r['matrix_dimension'])), r['log2_dimension'], rel_tol=2e-9)
        for source in r['sources']:
            assert (REPO / source).exists(), (r['id'], source)
        lo, hi, prediction = (r.get(k) for k in ['c_lower', 'c_upper', 'c_conjecture'])
        assert all(v is None or (math.isfinite(v) and v >= 0) for v in [lo, hi, prediction])
        assert lo is None or hi is None or lo <= hi + 1e-12, r['id']
        assert prediction is None or lo is None or lo <= prediction + 1e-12, r['id']
        assert prediction is None or hi is None or prediction <= hi + 1e-12, r['id']
    return records


def xvalue(record, axis, mode):
    if axis == 0:
        return record['log2_dimension']
    degree = int(record['curve_degree'])
    return math.log2(degree) if mode == 'theoretical' else degree


def coordinate(x, y):
    return f'({x:.14g},{y:.14g})'


def series(records, family, axis, mode):
    rlist = [r for r in records if r['family'] == family]
    points = {'lower': [], 'upper': [], 'exact': [], 'conjecture': []}
    lines = []
    for r in rlist:
        x = xvalue(r, axis, mode)
        lo, hi, prediction = (r.get(k) for k in ['c_lower', 'c_upper', 'c_conjecture'])
        exact = (lo is not None and hi is not None and lo == hi
                 and (r.get('c_exact') is not None or r.get('exact_threshold')
                      or (r.get('c_lower_exact') is not None and r.get('c_upper_exact') is not None
                          and Fraction(r['c_lower_exact']) == Fraction(r['c_upper_exact']))))
        if exact:
            points['exact'].append(coordinate(x, lo))
        else:
            if lo is not None:
                points['lower'].append(coordinate(x, lo))
            if hi is not None:
                points['upper'].append(coordinate(x, hi))
            if lo is not None and hi is not None:
                lines.append(r'\addplot[color=' + family + ',opacity=.32,line width=.55pt] coordinates {' + coordinate(x,lo) + coordinate(x,hi) + '};')
        if prediction is not None:
            points['conjecture'].append(coordinate(x, prediction))
    marker_options = {
        'lower': 'mark=triangle*,mark size=2.4pt',
        'upper': 'mark=triangle*,mark size=2.4pt,mark options={rotate=180}',
        'exact': 'mark=*,mark size=2.4pt',
        'conjecture': 'mark=diamond,mark size=4.3pt,mark options={line width=.8pt}',
    }
    if family == 'cubic_rectangular':
        marker_options['lower'] = 'mark=triangle*,mark size=3.7pt,mark options={fill=white,line width=.75pt}'
    for kind in ['lower', 'upper', 'exact', 'conjecture']:
        if points[kind]:
            lines.append(r'\addplot[only marks,color=' + family + ',' + marker_options[kind] + '] coordinates {' + ' '.join(points[kind]) + '};')
    return '\n'.join(lines)


def legend(families, mode):
    cells = [r'\textcolor{' + f + r'}{\rule{3mm}{1.2mm}}\; ' + FAMILIES[f][1] for f in families]
    rows = []
    for i in range(0,len(cells),3):
        row = cells[i:i+3]
        rows.append(' & '.join(row + ['']*(3-len(row))) + r'\\[1mm]')
    header = r'''\par\vspace{1mm}
{\footnotesize\begin{tabular}{@{}p{.31\linewidth}p{.31\linewidth}p{.31\linewidth}@{}}
'''
    footer = r'''\end{tabular}}
\par\vspace{1mm}{\footnotesize
$\blacktriangle$ lower bound\quad $\blacktriangledown$ upper bound\quad
$\bullet$ exact (both bounds)\quad $\Diamond$ conjecture
'''
    if mode in ['practical','theoretical','char0_proved']:
        footer += r'\quad\textcolor{gray}{-- --} $c_0\approx1.24437$'
    return header + '\n'.join(rows) + footer + '\n}\n'


def render_tex(records, families, mode, ymax):
    colors = '\n'.join(r'\definecolor{' + f + '}{HTML}{' + FAMILIES[f][0] + '}' for f in families)
    head = r'''\documentclass[border=2pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{lmodern,amsmath,amssymb,pgfplots}
\usepgfplotslibrary{groupplots}
\pgfplotsset{compat=1.18}
\renewcommand{\familydefault}{\sfdefault}
\definecolor{ink}{HTML}{16324F}
'''
    head += colors + '\n' + r'''\begin{document}
\begin{minipage}{180mm}
\color{ink}
\centering
\begin{tikzpicture}
\begin{groupplot}[
 group style={group size=2 by 1,horizontal sep=12mm},
 width=83mm,height=56mm,
 tick label style={font=\footnotesize},label style={font=\footnotesize},
 title style={font=\small},
 grid=major,grid style={gray!18},
 axis line style={gray!60},tick style={gray!60},
 scaled y ticks=false,yticklabel style={/pgf/number format/fixed},
 clip marker paths=false,
'''
    head += f'ymin={-.055*ymax:.8g},ymax={ymax}' + '\n]\n'
    for axis in [0,1]:
        opts = [r'title={' + ('Matrix scale' if axis == 0 else 'Curve scale') + '}']
        if axis == 0:
            opts += [r'ylabel={Forced $g/k$}']
            if mode == 'theoretical':
                opts += [r'xlabel={$\log_2 N$ (logarithmic axis)}', 'xmode=log', 'xmin=32', 'xmax=1e15', 'xtick={64,1e3,1e6,1e9,1e12,1e15}', r'xticklabels={$64$,$10^3$,$10^6$,$10^9$,$10^{12}$,$10^{15}$}']
            elif mode == 'conjectural':
                opts += [r'xlabel={$\log_2 N$, $N=\max(\text{matrix sides})$}', 'xmin=5', 'xmax=15.2', 'xtick={5,7,9,11,13,15}']
            else:
                opts += [r'xlabel={$\log_2 N$, $N=\max(\text{matrix sides})$}', 'xmin=0', 'xmax=66', 'xtick={0,16,32,48,64}']
        else:
            if mode == 'theoretical':
                opts += [r'xlabel={$\log_2 D$, certified curve degree budget}', 'xmin=0', 'xmax=242', 'xtick={0,50,100,150,200,240}']
            else:
                opts += [r'xlabel={Certified degree budget $D$ (log scale)}', 'xmode=log', 'xmin=8', 'xmax=45000', 'xtick={10,100,1000,10000,29999}', r'xticklabels={$10$,$10^2$,$10^3$,$10^4$,$29999$}', 'minor x tick num=0']
        if mode == 'candidate':
            opts += ['ytick={0,.1,.2,.3,.4,.5}']
        if mode == 'conjectural':
            opts += ['ytick={0,.1,.2,.3,.4}']
        head += r'\nextgroupplot[' + ','.join(opts) + ']\n'
        if mode in ['practical','theoretical','char0_proved']:
            xmin,xmax = ((32,1e15) if mode=='theoretical' and axis==0 else (0,242) if mode=='theoretical' else (0,66) if axis==0 else (8,45000))
            head += r'\addplot[gray,densely dashed,line width=.7pt] coordinates {' + coordinate(xmin,BENCHMARK) + coordinate(xmax,BENCHMARK) + '};\n'
        if mode != 'conjectural':
            cap = 64 if axis==0 else math.log2(29999) if mode=='theoretical' else 29999
            head += r'\addplot[gray!65,dotted,line width=.7pt] coordinates {' + coordinate(cap,0) + coordinate(cap,ymax) + '};\n'
        for family in families:
            head += series(records,family,axis,mode) + '\n'
        # Direct labels keep very small candidate certificates legible.
        if mode == 'candidate' and axis == 0:
            for family,label,shift in [('cyclic_cubic','cyclic: 0.0432','8pt'),('osculating_cubic','osculating: 0.0247','-6pt')]:
                r=max((r for r in records if r['family']==family),key=lambda r:r.get('c_lower') or 0)
                head += r'\node[anchor=west,font=\scriptsize,text=' + family + ',xshift=4pt,yshift=' + shift + '] at (axis cs:' + f"{r['log2_dimension']:.10g},{r['c_lower']:.10g}" + ') {' + label + '};\n'
    return head + r'''\end{groupplot}
\end{tikzpicture}
''' + legend(families,mode) + r'''\end{minipage}
\end{document}
'''


def main():
    records=load_records()
    GENERATED.mkdir(exist_ok=True)
    BUILD.mkdir(parents=True,exist_ok=True)
    fields=['id','family','parameters','matrix_dimension','log2_dimension','curve_degree','degree_kind','c_lower','c_upper','c_conjecture','c_lower_exact','c_upper_exact','c_conjecture_exact','field_scope','sources']
    with (HERE/'plot_points.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields,lineterminator='\n')
        writer.writeheader()
        for r in records:
            row={k:r.get(k) for k in fields}
            row['parameters']=json.dumps(r['parameters'],sort_keys=True)
            row['field_scope']=r.get('field_scope',r.get('scope',''))
            row['sources']='; '.join(r['sources'])
            writer.writerow(row)
    manifest=[]
    for name,families,mode,ymax in SPECS:
        selected=[r for r in records if r['family'] in families]
        assert selected
        if mode in ['practical','candidate','char0_proved']:
            assert all(r['matrix_dimension'] is not None and int(r['matrix_dimension'])<=2**64 and int(r['curve_degree'])<=29999 for r in selected)
        tex=GENERATED/(name+'.tex')
        tex.write_text(render_tex(selected,families,mode,ymax))
        result=subprocess.run(['pdflatex','-no-shell-escape','-interaction=nonstopmode','-halt-on-error',f'-output-directory={BUILD}',str(tex)],cwd=HERE,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        (BUILD/(name+'.stdout')).write_text(result.stdout)
        if result.returncode:
            raise RuntimeError(result.stdout[-5000:])
        log=(BUILD/(name+'.log')).read_text()
        assert 'Overfull' not in log, f'{name}: overfull TeX box; inspect {BUILD}'
        (GENERATED/(name+'.pdf')).write_bytes((BUILD/(name+'.pdf')).read_bytes())
        manifest.append({'figure':name,'families':families,'records':[r['id'] for r in selected],'mode':mode,'ymax':ymax})
        print(f'{name}: {len(selected)} entries')
    (HERE/'plot_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(f'Validated {len(records)} parameter-matched entries; built {len(SPECS)} vector PDFs.')


if __name__=='__main__':
    main()
