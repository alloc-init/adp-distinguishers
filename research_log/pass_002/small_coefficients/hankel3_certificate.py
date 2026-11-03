"""Exact integral certificate for the matched K_{2;5} / H_3 pairing."""
from itertools import combinations
from pathlib import Path
from time import perf_counter
import json


def matrix():
    source = list(combinations(range(5), 2))
    target = list(combinations(range(5), 3))
    target_index = {item: i for i, item in enumerate(target)}
    result = [[0]*30 for _ in range(30)]
    for k in range(5):
        for j, item in enumerate(source):
            if k in item:
                continue
            i = target_index[tuple(sorted((k,)+item))]
            sign = (-1)**sum(v < k for v in item)
            for a in range(3):
                for b in range(3):
                    if a+b == k:
                        result[3*i+a][3*j+b] += sign
    return result


def determinant_bareiss(original):
    a = [row[:] for row in original]
    n = len(a)
    previous = 1
    sign = 1
    for k in range(n-1):
        if a[k][k] == 0:
            pivot_row = next((j for j in range(k+1,n) if a[j][k]),None)
            if pivot_row is None:
                return 0
            a[k], a[pivot_row] = a[pivot_row], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                numerator = a[i][j]*pivot-a[i][k]*a[k][j]
                assert numerator % previous == 0
                a[i][j] = numerator//previous
            a[i][k] = 0
        previous = pivot
    return sign*a[-1][-1]


if __name__ == "__main__":
    start = perf_counter()
    value = determinant_bareiss(matrix())
    assert value == 1
    report = dict(matrix_size=30, determinant=value,
                  arithmetic="exact Python integers; fraction-free elimination",
                  consequence="full rank in every characteristic",
                  elapsed_seconds=round(perf_counter()-start,6))
    print(json.dumps(report,indent=2))
    Path(__file__).with_name("hankel3_certificate.json").write_text(json.dumps(report,indent=2)+"\n")
