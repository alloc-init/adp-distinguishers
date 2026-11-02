"""Tiny cyclic-weight and three-color certificates for outer p=2,...,6."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path
import json
import random
import time
from odd_local_profile import local, column_span_rank

HERE = Path(__file__).resolve().parent


def C(n, k):
    return comb(n, k) if n >= 0 and 0 <= k <= n else 0


def cyclic(p, seed, m=None):
    m = 2*p+1 if m is None else m
    rng = random.Random(seed)
    coefficients = [[rng.choice((-1, 1)) for c in range(5)] for i in range(3)]
    blocks = defaultdict(list)
    for P in combinations(range(5), 2):
        for J in combinations(range(m), p):
            for V in combinations(range(3), 1):
                col = {}
                for i in range(3):
                    if i in V:
                        continue
                    for c in range(5):
                        h = (c+i) % m
                        if c in P or h in J:
                            continue
                        row = (tuple(sorted(P+(c,))), tuple(sorted(J+(h,))),
                               tuple(sorted(V+(i,))))
                        col[row] = coefficients[i][c]*(-1)**(sum(x<c for x in P)
                                         + sum(x<h for x in J) + sum(x<i for x in V))
                blocks[(sum(P)-sum(J)+sum(V)) % m].append(col)
    result = dict(p=p, m=m, seed=seed, coefficients=coefficients, blocks=[])
    for weight, columns in sorted(blocks.items()):
        proof = {}
        rank, _ = column_span_rank(columns, proof_stats=proof)
        assert proof.get("safe_rank", 0) == rank
        assert proof.get("safe_squared_hadamard_bound", 1) < 2**500
        result["blocks"].append(dict(weight=weight, rank=rank,
                           safe_squared_hadamard_bound=str(proof.get("safe_squared_hadamard_bound", 1))))
    result["padding_lower"] = sum(row["rank"] for row in result["blocks"])
    return result


def main():
    started = time.perf_counter()
    out = dict(cyclic=[], local_rows=[], results=[])
    for p in (2, 3):
        best = None
        for seed in range(5):
            row = cyclic(p, seed)
            if best is None or row["padding_lower"] > best["padding_lower"]:
                best = row
        out["cyclic"].append(best)
        print(json.dumps(best), flush=True)
    profile = []
    for j in range(10):
        rows = [local(j, colors=3, padding_degree=q) for q in range(3)]
        out["local_rows"].extend(rows)
        profile.append(rows[0]["safe_rank"]+2*rows[1]["safe_rank"]+rows[2]["safe_rank"])
    out["three_color_profile"] = profile
    out["seven_outer_rows"] = [cyclic(j, 2, m=7) for j in range(8)]
    profile7 = [row["padding_lower"] for row in out["seven_outer_rows"]]
    out["seven_outer_profile"] = profile7
    for p in range(2, 7):
        m = 2*p+1
        d = C(m, p)
        rho = sum(r*C(m-3, p-j) for j, r in enumerate((3,9,3,0)))
        tau = (next(r["padding_lower"] for r in out["cyclic"] if r["p"] == p)
               if p < 4 else max(sum(r*C(m-9,p-j) for j,r in enumerate(profile)),
                                sum(r*C(m-7,p-j) for j,r in enumerate(profile7))))
        tp = F(5*(p+1)*(11*p*p-20*p+6),m*(2*p-1)*(2*p-3))*d
        row = dict(p=p, d=d, scalar_rank=rho, padding_lower=tau,
                   three_times_tp=str(3*tp), restores_odd_padding=tau >= 3*tp)
        if tau > 18*d:
            score = F(4*(3*d-rho),tau-18*d)
            row.update(sufficient_c=str(score), sufficient_c_float=float(score))
        out["results"].append(row)
    out["seconds"] = time.perf_counter()-started
    HERE.joinpath("small_outer.json").write_text(json.dumps(out, indent=2)+"\n")
    print(json.dumps({k:v for k,v in out.items() if k not in ("local_rows", "cyclic", "seven_outer_rows")}, indent=2))


if __name__ == "__main__":
    main()
