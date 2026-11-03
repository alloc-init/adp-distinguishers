"""Proved two-, three-, and four-color primitive padding lower bounds.

See restricted_color_padding.md for the independent Casimir derivation.
"""
from functools import lru_cache
from math import comb


def C(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def P(n, k):
    return C(n, k)-C(n, k-2)


@lru_cache(maxsize=None)
def active_kappa(colors, s, degree):
    one = [C(u+colors, colors-1)*C(s,u)
           for u in range(degree+1)]
    if colors == 2:
        one[0] += 1
        return tuple(3*v for v in one)
    two = [0]*(degree+1)
    for a in range(min(s, degree)+1):
        for b in range(min(a, degree-a)+1):
            if colors == 3:
                e = (a-b+1)*(a+3)*(b+2)//2
            elif colors == 4:
                e = (a-b+1)*(a+3)*(a+4)*(b+2)*(b+3)//12
            else:
                raise ValueError(colors)
            f = C(s,a)*C(s,b)-C(s,a+1)*C(s,b-1)
            two[a+b] += e*f
    if colors == 3:
        result = [two[i]+2*one[i] for i in range(degree+1)]
        result[0] += 1
    else:
        result = [two[i]+one[i] for i in range(degree+1)]
    return tuple(result)


@lru_cache(maxsize=None)
def lower(N, a, s, colors, exact=False):
    assert s >= 1 and N >= colors*s
    if exact:
        assert 2*a <= N-colors*s
    dimension = 9 if colors == 2 else 10
    polynomial = active_kappa(colors, s, a+1)
    spectator = P if exact else C
    cokernel = sum(value*spectator(N-colors*s,a+1-i)
                   for i,value in enumerate(polynomial))
    return max(0, dimension*P(N,a+1)-cokernel)


def all_lower_bounds(N, a, s):
    out = {}
    for colors in (2,3,4):
        u = min(s, N//colors)
        if u >= 1:
            out[f"{colors}_colors_quotient"] = lower(N,a,u,colors)
        t = min(s, (N-2*a)//colors)
        if t >= 1:
            out[f"{colors}_colors_exact_subrows"] = lower(N,a,t,colors,True)
    return out
