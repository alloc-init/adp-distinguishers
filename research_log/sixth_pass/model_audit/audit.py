"""Exact cap arithmetic and small consistency checks for Hankel compression.

The mathematical proof is hankel_pieri_compression.md. The finite-field
matrix checks below are consistency checks, not characteristic-uniform
substitutes for that proof. Uses only the Python standard library.
"""
from itertools import combinations
from math import comb
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent


def rank_mod(matrix, prime=65521):
    matrix = [row[:] for row in matrix]
    rank = 0
    for j in range(len(matrix[0]) if matrix else 0):
        pivot = next((i for i in range(rank, len(matrix))
                      if matrix[i][j] % prime), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        inv = pow(matrix[rank][j] % prime, -1, prime)
        matrix[rank] = [(x * inv) % prime for x in matrix[rank]]
        for i in range(rank + 1, len(matrix)):
            c = matrix[i][j] % prime
            if c:
                matrix[i] = [(x - c*y) % prime
                             for x, y in zip(matrix[i], matrix[rank])]
        rank += 1
        if rank == len(matrix):
            break
    return rank


def exterior_terms(n, degree, index):
    source = list(combinations(range(n), degree))
    target = list(combinations(range(n), degree + 1))
    row = {s: j for j, s in enumerate(target)}
    answer = []
    for col, s in enumerate(source):
        if index not in s:
            answer.append((row[tuple(sorted((*s, index)))], col,
                           (-1)**sum(x < index for x in s)))
    return answer


def paired_matrix(n, a, coefficients):
    b = n-a-1
    nsv, nsw = comb(n, a), comb(n, b)
    ntv, ntw = comb(n, a+1), comb(n, b+1)
    matrix = [[0]*(nsv*nsw) for _ in range(ntv*ntw)]
    for i, j, c in coefficients:
        for rv, cv, sv in exterior_terms(n, a, i):
            for rw, cw, sw in exterior_terms(n, b, j):
                matrix[rv*ntw+rw][cv*nsw+cw] += c*sv*sw
    return matrix


def main():
    old = json.loads((ROOT / "research_log/fifth_pass/new_graded_families/"
                     "noncentral_remaining_frontier.json").read_text())
    triples = [(w["p"], w["a"], n)
               for w in old["windows"] for lo, hi in w["n_ranges"]
               for n in range(lo, hi+1)]
    assert len(triples) == len(set(triples)) == old["survivor_count"]
    rows = []
    for p, a, n in triples:
        m = 2*p+1
        size = comb(m, p)*comb(n, a)*comb(n, a+1)
        full, compressed = m*n*n, m*(2*n-1)
        assert size <= 2**64
        assert compressed <= 30000
        rows.append(dict(p=p, a=a, n=n, size=size,
                         full_coefficients=full,
                         compressed_coefficients=compressed,
                         compressed_degree=compressed-1))
    tiny = []
    for n, a in [(3, 1), (4, 1), (5, 2), (6, 2)]:
        # C_{n-1} is the invertible antidiagonal coefficient in H_n.
        lef = rank_mod(paired_matrix(n, a,
                       [(i, n-1-i, 1) for i in range(n)]))
        mark = rank_mod(paired_matrix(n, a, [(0, 0, 1)]))
        assert lef == comb(n, a)*comb(n, a+1)
        assert mark == comb(n-1, a)**2
        tiny.append(dict(n=n, a=a, size=lef, pure_mark_rank=mark))
    result = {
        "scope": "Admissibility of explicitly compressed paired families, not a breach certificate.",
        "slot_cap": 30000,
        "frontier_count": len(rows),
        "full_space_admissible_count": sum(r["full_coefficients"] <= 30000
                                            for r in rows),
        "hankel_compressed_admissible_count": len(rows),
        "maximum_compressed_slots": max(rows, key=lambda r: r["compressed_coefficients"]),
        "small_modular_consistency_checks": tiny,
        "modular_check_prime": 65521,
        "characteristic_uniform_proof": "hankel_pieri_compression.md",
    }
    (HERE / "audit.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
