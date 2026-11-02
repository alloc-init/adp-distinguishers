"""Small consistency checks of the explicit degree-optimal sl_n curve."""
from pathlib import Path
import json,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'fifth_pass/new_quiver_families'))
from stacked_cubic_relations import column_span_rank

def rank(cols):return column_span_rank(cols)[0]
def ad_columns(A,n):
    out=[]
    for a in range(n):
        for b in range(n):
            col={}
            for i in range(n):
                if A.get((i,a),0):col[(i,b)]=col.get((i,b),0)+A[i,a]
            for j in range(n):
                if A.get((b,j),0):col[(a,j)]=col.get((a,j),0)-A[b,j]
            out.append({k:v for k,v in col.items()if v})
    return out

def main():
    rows=[]
    for n in range(2,9):
        coeff=[{}for _ in range(n*n-1)]
        for i in range(n):
            for j in range(1,n):
                coeff[n*(j-1)+i][i,j]=1
                degree=n*(j-1)+j+i
                coeff[degree][i,0]=coeff[degree].get((i,0),0)-1
        assert all(sum(A.get((i,i),0)for i in range(n))==0 for A in coeff)
        assert rank(coeff)==n*n-1
        mark={(0,1):1};regular={(i,i):2*i-n+1 for i in range(n)}
        r=rank(ad_columns(mark,n));rho=rank(ad_columns(regular,n))
        assert r==2*n-2 and rho==n*n-n
        rows.append(dict(n=n,degree=n*n-2,coefficient_dimension=n*n-1,mark_rank=r,regular_scalar_rank=rho))
    result=dict(scope='Small consistency checks; characteristic-uniform proofs in adjoint_sl_n.md',rows=rows)
    (HERE/'adjoint_curve_check.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
