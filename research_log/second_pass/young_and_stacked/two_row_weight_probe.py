"""Actual area-six Pieri maps on highest-weight-labelled torus blocks.
A modular rank equal to the representation upper bound certifies full rank
on all common isotypic multiplicity maps contributing to that weight.
"""
from functools import lru_cache
from itertools import combinations
from collections import Counter
from rectangular_characters import decomposition,partitions
from two_row_pieri import pieri,rank_columns
import time,json,argparse

@lru_cache(None)
def kostka(lam,weight):
 weight=tuple(x for x in weight if x)
 if sum(lam)!=sum(weight):return 0
 if not weight:return int(not lam)
 # Strip boxes filled by the largest symbol: a horizontal strip.
 k=weight[-1];total=0
 for mu in partitions(sum(lam)-k):
  pad=mu+(0,)*(len(lam)-len(mu))
  if len(mu)>len(lam):continue
  if all(lam[i]>=pad[i]>=(lam[i+1] if i+1<len(lam) else 0) for i in range(len(lam))):
   total+=kostka(mu,weight[:-1])
 return total

def allocations(total,caps):
 if not caps:
  if total==0:yield ()
  return
 for k in range(min(total,caps[0])+1):
  for tail in allocations(total-k,caps[1:]):yield (k,)+tail

@lru_cache(None)
def active_multisets(eco,fco):
 s=len(fco)
 if sum(eco)!=sum(fco):return ()
 if not eco:return ((),) if not any(fco) else ()
 out=[]
 for row in allocations(eco[0],fco):
  rest=tuple(v-a for v,a in zip(fco,row))
  front=tuple(j for j,m in enumerate(row) for _ in range(m))
  for tail in active_multisets(eco[1:],rest):out.append(front+tuple(x+s for x in tail))
 return tuple(out)

def tableaux(letters,target,a):
 # All semistandard tableaux of shape (3,3) or (3,2) with this content.
 seen=set();N=len(letters)
 for I in combinations(range(N),a):
  top=tuple(letters[i] for i in I)
  if top in seen:continue
  seen.add(top);II=set(I);bottom=tuple(letters[i] for i in range(N) if i not in II)
  if any(top[i]>=bottom[i] for i in range(len(bottom))):continue
  cols=tuple(zip(top,bottom))
  yield cols if target else (cols,top[-1])

def basis(eco,fco,hco,target,a):
 H=tuple(5*len(fco)+j for j,m in enumerate(hco) for _ in range(m))
 for active in active_multisets(eco,fco):
  yield from tableaux(active+H,target,a)

def weight_block(key,prime=65521,a=3):
 ee,ff,hh=key
 eco=ee+(0,)*(5-len(ee));fco=ff # use minimum dimension for this weight
 hco=hh;s=len(fco)
 rows={}
 for ext in combinations(range(5),2):
  rem=tuple(eco[i]-int(i in ext) for i in range(5))
  if min(rem)<0:continue
  for mon in basis(rem,fco,hco,True,a):rows[mon,ext]=len(rows)
 columns=[]
 for ext in combinations(range(5),3):
  rem=tuple(eco[i]-int(i in ext) for i in range(5))
  if min(rem)<0:continue
  for j in range(s):
   if fco[j]==0:continue
   frem=tuple(v-int(k==j) for k,v in enumerate(fco))
   for mon,c in basis(rem,frem,hco,False,a):
    col={}
    for pos,i in enumerate(ext):
     dest=ext[:pos]+ext[pos+1:]
     for mu,value in pieri(mon,c,i*s+j).items():
      r=rows[mu,dest];col[r]=col.get(r,0)+(-1)**pos*value
    columns.append(col)
 return len(rows),len(columns),rank_columns(columns,prime)

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--a',type=int,default=4);ap.add_argument('--max-length',type=int,default=2);ap.add_argument('--limit',type=int,default=0);ap.add_argument('--min-length',type=int,default=1);args=ap.parse_args()
 T=decomposition((args.a,args.a),2);S=decomposition((args.a,args.a-1),3,True)
 common={k:min(v,S.get(k,0)) for k,v in T.items() if k in S}
 keys=[k for k in common if args.min_length<=len(k[1])<=args.max_length]
 keys.sort(key=lambda k:(sum(k[2]),len(k[1]),k),reverse=True)
 if args.limit:keys=keys[:args.limit]
 out=[];start=time.perf_counter()
 for idx,key in enumerate(keys):
  st=time.perf_counter();rr,cc,r=weight_block(key,a=args.a)
  def expected(D):return sum(v*kostka(pi,key[0])*kostka(ff,key[1])*kostka(hh,key[2]) for (pi,ff,hh),v in D.items())
  upper=expected(common)
  assert rr==expected(T),(key,rr,expected(T))
  assert cc==expected(S),(key,cc,expected(S))
  row=dict(key=key,rows=rr,columns=cc,rank=r,upper=upper,full=r==upper,seconds=time.perf_counter()-st)
  out.append(row)
  with open(f'research_log/second_pass/young_and_stacked/area{2*args.a}_weight_length{args.max_length}.json','w') as f:json.dump(dict(completed=len(out),total=len(keys),seconds=time.perf_counter()-start,rows=out),f,indent=2)
  print(idx+1,'/',len(keys),key,'shape',(rr,cc),'rank',r,'upper',upper,'seconds',row['seconds'],flush=True)
