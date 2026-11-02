from fractions import Fraction as F
from math import comb
from symmetric_scan import H

def add(a,b):return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))]
def mul(a,b):
 r=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):r[i+j]+=x*y
 return r

def interpolation(vals):
 out=[]
 for x,y in vals:
  a=[F(y)]
  for xx,_ in vals:
   if x!=xx:a=mul(a,[F(-xx,x-xx),F(1,x-xx)])
  out=add(out,a)
 while out and not out[-1]:out.pop()
 return out

def roots(p):
 rr=[]
 for r in range(-10,15):
  while len(p)>1 and sum(x*r**i for i,x in enumerate(p))==0:
   q=[F(0)]*(len(p)-1);q[-1]=p[-1]
   for i in range(len(q)-2,-1,-1):q[i]=p[i+1]+r*q[i+1]
   rr.append(r);p=q
 return rr,p

if __name__=='__main__':
 total=F(0)
 for j in range(7):
  pp=interpolation([(s,sum((-1)**k*comb(2*s+6,k)*H(s,j-k) for k in range(j+1))) for s in range(3,12)])
  total+=pp[-1]
  print(j,[str(c) for c in pp],roots(pp))
 print('asymptotic numerator',total)
