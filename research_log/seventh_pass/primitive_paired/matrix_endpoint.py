"""Exact small certificates and finite exclusion for primitive tensor Mat_n."""
from fractions import Fraction
from itertools import combinations
from math import isqrt
from pathlib import Path
import importlib.util
import json
import sys

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('mixed_scan', HERE / 'scan.py')
mixed = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mixed)
sys.path.insert(0, str(HERE.parents[1] / 'fifth_pass/new_quiver_families'))
from stacked_cubic_relations import nullspace_integer


def exact_rank(columns):
    rows = sorted({row for column in columns for row in column})
    matrix = [[column.get(row, 0) for column in columns] for row in rows]
    stats = {}
    rank = len(columns) - len(nullspace_integer(matrix, len(columns), stats))
    assert stats.get('max_numerator', 1) == 1
    assert stats.get('max_denominator', 1) == 1
    return rank, stats


def local_profile():
    answer = []
    for degree in range(4):
        columns = []
        for subset in combinations(range(4), degree):
            for column_index in range(2):
                column = {}
                for row_index in range(2):
                    h = 2 * row_index + column_index
                    if h not in subset:
                        target = (tuple(sorted(subset + (h,))), row_index)
                        column[target] = (-1) ** sum(i < h for i in subset)
                columns.append(column)
        rank, stats = exact_rank(columns)
        item = dict(degree=degree, rank=rank, pivot_stats=stats)
        if degree == 1:
            relations = [
                {((0, 1), i): 1, ((2, 3), i): 1}
                for i in range(2)
            ]
            quotient_rank, quotient_stats = exact_rank(columns + relations)
            item['rank_mod_symplectic_relation'] = quotient_rank - 2
            item['quotient_pivot_stats'] = quotient_stats
            assert quotient_rank - 2 == rank
        answer.append(item)
    assert [row['rank'] for row in answer] == [2, 8, 8, 2]
    return answer


def main():
    profile = local_profile()
    rows = []
    for d in range(2, 8):
        factor = mixed.factor(d)
        ambient, degree = factor['N'], factor['a']
        B, r = factor['B'], factor['r']
        q = mixed.outer_padding(d)['lower']
        r2 = sum(mixed.P(ambient - 4, degree - k) * entry['rank']
                 for k, entry in enumerate(profile))
        for n in range(1, isqrt(30000 // ambient) + 1):
            size = n * B
            if size > 2**64:
                continue
            scalar = (n // 2) * r2 + (n % 2) * r
            corner_gate = 2 * r + ((n - 1) // 2) * r2 + ((n - 1) % 2) * r
            gate = max(scalar, corner_gate)
            padding = n * q
            assert padding > 6 * size
            enough = max(Fraction(0), Fraction(4 * (size - gate), padding - 6 * size))
            assert enough < mixed.BAR
            rows.append(dict(d=d, n=n, primitive_ambient=ambient,
                             size=size, coefficient_slots=ambient * n * n,
                             curve_degree=ambient * n * n - 1,
                             two_blowup_scalar_lower=r2,
                             scalar_lower=scalar, corner_gate_lower=corner_gate,
                             gate_lower=gate, padding_lower=padding,
                             sufficient_ratio=str(enough), decimal=float(enough)))
    result = dict(scope='Full primitive coefficient space tensor Mat_n; every spanning curve.',
                  local_profile=profile, checked=len(rows),
                  worst=max(rows, key=lambda r: Fraction(r['sufficient_ratio'])),
                  characteristic='Every prime greater than 2^250; local pivots are units.',
                  rows=rows)
    HERE.joinpath('matrix_endpoint.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'rows'}, indent=2))


if __name__ == '__main__':
    main()
