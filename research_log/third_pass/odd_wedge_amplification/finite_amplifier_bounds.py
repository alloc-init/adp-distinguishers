"""Finite amplifier certificates with explicit curve-degree cap.
No ambient binomial coefficients of size a are computed. The free-module
error uses eta_s <= 2*s*(s+1)*q*q/a, proved in finite_amplifier_bounds.md.
"""
import sys
sys.path.insert(0,'research_log/second_pass/young_and_stacked')
from plateau_reverse_limit import one as universal
from fractions import Fraction as Q
from math import prod
from efficient_curve_check import degree as efficient_degree
import json,time
sys.set_int_max_str_digits(0)

def decimal_bound(v,places=12,up=False):
    scale=10**places
    num=v.numerator*scale
    z=(num+v.denominator-1)//v.denominator if up else num//v.denominator
    sign='-' if z<0 else '';z=abs(z)
    return sign+str(z//scale)+'.'+str(z%scale).zfill(places)

def parameters(p,q):
    r=universal(p);return Q(r['epsilon']),6+Q(r['surplus'])

def bounds(p,q,a,delta,theta):
    m=2*p+1;M=5*m
    em=Q(2*m*(m+1)*q*q,a);eM=Q(2*M*(M+1)*q*q,a)
    assert a>=M*q
    r=Q(p+1,m)*prod((Q(a+j,2*a+j) for j in range(1,q+1)),start=Q(1))
    gamma=1-(1-em)*delta+r
    tau=theta+(10-theta)*eM
    return gamma,tau,r,em,eM

def certificate(p,q,c,buffer=Q(11,10)):
    delta,theta=parameters(p,q);m=2*p+1;M=5*m
    limiting=4*(1-delta+Q(p+1,m)*Q(1,2**q))+c*theta-(4+6*c)
    assert limiting<0
    lo=M*q;hi=lo
    def margin(a):
        g,t,*_=bounds(p,q,a,delta,theta)
        return 4*g+c*t-(4+6*c)
    while margin(hi)>=0:hi*=2
    while hi-lo>1:
        mid=(lo+hi)//2
        if margin(mid)<0:hi=mid
        else:lo=mid
    amin=hi;a=(amin*buffer.numerator+buffer.denominator-1)//buffer.denominator
    g,t,r,em,eM=bounds(p,q,a,delta,theta);J=4*g+c*t-(4+6*c)
    degree=m*(2*a+q)**q-1
    improved_degree=m*(efficient_degree(2*a+q,q)+1)-1
    assert J<0
    return dict(p=p,q=q,c=str(c),a=a,smallest_a_for_this_bound=amin,n=2*a+q,m=m,
                delta=str(delta),theta=str(theta),free_error_scalar=str(em),free_error_padding=str(eM),
                curve_rank_ratio_upper=str(r),curve_rank_ratio_upper_decimal=decimal_bound(r,up=True),
                gamma_ratio_upper=str(g),gamma_ratio_upper_decimal=decimal_bound(g,up=True),
                tau_ratio_upper=str(t),tau_ratio_upper_decimal=decimal_bound(t,up=True),
                normalized_margin_upper=str(J),normalized_margin_upper_decimal=decimal_bound(J,up=True),
                necessary_c_lower=str(4*(1-g)/(t-6)),necessary_c_lower_decimal=decimal_bound(4*(1-g)/(t-6)),
                curve_degree_bound=str(degree),curve_degree_bits=degree.bit_length(),
                improved_curve_degree_bound=str(improved_degree),improved_curve_degree_bits=improved_degree.bit_length(),
                improved_degree_below_2_240=improved_degree<2**240,
                degree_below_2_240=degree<2**240,degree_below_2_256=degree<2**256,
                asymptotic_margin=str(limiting))

if __name__=='__main__':
    st=time.perf_counter();rows=[]
    for p,q,c in [(50,5,Q(3)),(100,5,Q(4)),(200,5,Q(4)),(300,5,Q(5))]:
        r=certificate(p,q,c);rows.append(r)
        print(json.dumps({k:r[k] for k in ['p','q','c','a','smallest_a_for_this_bound','curve_degree_bits','gamma_ratio_upper_decimal','tau_ratio_upper_decimal','normalized_margin_upper_decimal','necessary_c_lower_decimal','degree_below_2_240']}),flush=True)
    out=dict(seconds=time.perf_counter()-st,scope='Exact rational finite upper bounds with directed decimal rounding; no matrices or generic-rank extrapolation.',rows=rows)
    with open('research_log/third_pass/odd_wedge_amplification/finite_amplifier_bounds.json','w') as f:json.dump(out,f,indent=2)
