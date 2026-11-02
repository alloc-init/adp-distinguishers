"""Two-row rectangular Pieri maps via Plucker standard monomials.
Target S_(a,a)V is the degree-a Grassmannian coordinate module.
Source S_(a,a-1)V uses a-1 two-columns and a final singleton.
"""
from itertools import combinations,combinations_with_replacement
from functools import lru_cache
from collections import defaultdict
import time,json,argparse

@lru_cache(None)
def straighten(columns):
 columns=tuple(sorted(columns));L=len(columns)
 for i in range(L):
  for j in range(i+1,L):
   a,b=columns[i];c,d=columns[j]
   if b<=d:continue
   assert a<c<d<b
   rest=columns[:i]+columns[i+1:j]+columns[j+1:]
   ans={}
   for extra,sign in [(((a,d),(c,b)),1),(((a,c),(d,b)),-1)]:
    for mon,coeff in straighten(tuple(sorted(rest+extra))).items():
     ans[mon]=ans.get(mon,0)+sign*coeff
   return {mon:c for mon,c in ans.items() if c}
 return {columns:1}

def target_basis(n,a=3):
 cols=list(combinations(range(n),2))
 for mon in combinations_with_replacement(cols,a):
  if all(mon[i][1]<=mon[i+1][1] for i in range(a-1)):yield mon

def source_basis(n,a=3):
 for mon in target_basis(n,a-1):
  for c in range(mon[-1][0],n):yield mon,c

def pieri(mon,singleton,x):
 if singleton==x:return {}
 col=tuple(sorted((singleton,x)));sgn=1 if singleton<x else -1
 return {mu:sgn*v for mu,v in straighten(tuple(sorted(mon+(col,)))).items()}

def rank_columns(columns,p=65521):
 basis={}
 for cc in columns:
  col={k:v%p for k,v in cc.items() if v%p}
  while col:
   pivot=min(col)
   if pivot not in basis:
    iv=pow(col[pivot],-1,p);basis[pivot]={k:v*iv%p for k,v in col.items()};break
   factor=col[pivot]
   for k,v in basis[pivot].items():
    w=(col.get(k,0)-factor*v)%p
    if w:col[k]=w
    elif k in col:del col[k]
 return len(basis)

def weights(mon,ext,s,singleton=None,column_label=None):
 eco=[0]*5;fco=[0]*s;hco=[0]*(max(0,6*s-1-5*s))
 for pair in mon:
  for x in pair:
   if x<5*s:eco[x//s]+=1;fco[x%s]+=1
   else:hco[x-5*s]+=1
 if singleton is not None:
  x=singleton
  if x<5*s:eco[x//s]+=1;fco[x%s]+=1
  else:hco[x-5*s]+=1
 for i in ext:eco[i]+=1
 if column_label is not None:fco[column_label]+=1
 return tuple(eco),tuple(fco),tuple(hco)

def paired(s,prime=65521):
 n=6*s-1;out_ext=list(combinations(range(5),2));in_ext=list(combinations(range(5),3))
 rows=defaultdict(dict)
 for mon in target_basis(n):
  for ext in out_ext:
   key=weights(mon,ext,s);rows[key][(mon,ext)]=len(rows[key])
 columns=defaultdict(list)
 for mon,c in source_basis(n):
  for ext in in_ext:
   for j in range(s):
    key=weights(mon,ext,s,c,j);col={}
    for pos,i in enumerate(ext):
     out=ext[:pos]+ext[pos+1:]
     for mu,coeff in pieri(mon,c,i*s+j).items():
      row=rows[key][(mu,out)];col[row]=col.get(row,0)+(-1)**pos*coeff
    columns[key].append(col)
 rank=0;blocks=[]
 for key,cc in columns.items():
  rr=rank_columns(cc,prime);rank+=rr
  blocks.append((len(rows.get(key,{})),len(cc),rr))
 return dict(s=s,n=n,prime=prime,rank=rank,rows=sum(map(len,rows.values())),columns=sum(map(len,columns.values())),blocks=len(blocks),max_rows=max(x[0] for x in blocks),max_columns=max(x[1] for x in blocks),straightening_cache=straighten.cache_info()._asdict())

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--s',type=int,default=1);ap.add_argument('--prime',type=int,default=65521);args=ap.parse_args()
 st=time.perf_counter();out=paired(args.s,args.prime);out['seconds']=time.perf_counter()-st
 print(json.dumps(out,indent=2),flush=True)
 with open(f'research_log/second_pass/young_and_stacked/two_row_s{args.s}_p{args.prime}.json','w') as f:json.dump(out,f,indent=2)
