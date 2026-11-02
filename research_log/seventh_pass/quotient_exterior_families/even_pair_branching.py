"""Common-isotypic dimension upper bound for identical primitive pairs.

This is a representation-theoretic upper bound, not a generic-rank claim.
Only d=2 has a matching explicit lower certificate in even_pair_probe.json.
"""
from functools import lru_cache
from fractions import Fraction
from math import comb
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent


def C(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def one(d):
    ambient = d*d + 2*d - 2
    degree = (d*d + d - 2) // 2
    sites = ambient // 2
    size = C(ambient, degree) - C(ambient, degree-2)

    @lru_cache(None)
    def even_multiplicity(j, singles):
        difference = j - singles
        if difference < 0 or difference % 2 or singles > sites:
            return 0
        doubles = difference // 2
        return max(0, C(sites-singles, doubles) - C(sites-singles, doubles-1))

    @lru_cache(None)
    def multiplicity(j, singles):
        return (even_multiplicity(j, singles)
                + (even_multiplicity(j-1, singles) if ambient % 2 else 0))

    @lru_cache(None)
    def paired_multiplicity(j, twos, ones):
        # A zero-weight site has either two absent singles, or two singles
        # coupled to the trivial summand of V tensor V. At a weight-one
        # site choose which factor carries its single vector.
        return sum(C(sites-twos-ones, zeros_with_two_singles) * C(ones, left)
                   * multiplicity(j, twos+zeros_with_two_singles+left)
                   * multiplicity(j, twos+zeros_with_two_singles+ones-left)
                   for zeros_with_two_singles in range(sites-twos-ones+1)
                   for left in range(ones+1))

    source = target = upper = 0
    for twos in range(sites+1):
        for ones in range(sites-twos+1):
            weight = C(sites, twos) * C(sites-twos, ones) * 3**twos * 2**ones
            s = paired_multiplicity(degree, twos, ones)
            t = paired_multiplicity(degree+1, twos, ones)
            source += weight*s
            target += weight*t
            upper += weight*min(s, t)
    assert source == target == size*size
    return dict(d=d, ambient=ambient, degree=degree, factor_size=size,
                pair_size=size*size, source_dimension=source, target_dimension=target,
                scalar_rank_upper=upper, cokernel_lower=size*size-upper,
                scalar_rank_upper_ratio=float(Fraction(upper, size*size)),
                simple_missing_component=C(sites, degree+1)*3**(degree+1),
                pair_fits_size_cap=size*size <= 2**64)


def main():
    rows = [one(d) for d in range(2, 8)]
    assert rows[0]['scalar_rank_upper'] == 169
    result = dict(scope='Identical balanced primitive-factor pairs; structural generic scalar upper bounds.',
                  equality_claim='Only d=2: independent weighted-diagonal lower certificate has rank169.',
                  rows=rows)
    HERE.joinpath('even_pair_branching.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
