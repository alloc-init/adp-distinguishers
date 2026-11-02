"""Five-color local padding certificate for K_p tensor Alt_3.

Unlike paired-site replacements, the third exterior factor contributes
its own insertion sign. Small weight blocks certify ranks by bounded
integer minors, reusing the fifth-pass elimination implementation.
"""

from collections import defaultdict
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"fifth_pass/new_quiver_families"))
from stacked_cubic_relations import column_span_rank, nullspace_integer


def local(j, rational=False, colors=5, padding_degree=2):
    blocks = defaultdict(list)
    for P in combinations(range(colors), padding_degree):
        for J in combinations(range(3*colors), j):
            sitecounts = [sum(x//colors == i for x in J) for i in range(3)]
            colorcounts = [sum(x%colors == c for x in J) for c in range(colors)]
            for V in combinations(range(3), 1):
                weight = (tuple(sitecounts[i]-(i in V) for i in range(3))
                          + tuple((c in P)-colorcounts[c] for c in range(colors)))
                col = {}
                for i in range(3):
                    if i in V:
                        continue
                    for c in range(colors):
                        h = colors*i+c
                        if c in P or h in J:
                            continue
                        row = (tuple(sorted(P+(c,))), tuple(sorted(J+(h,))),
                               tuple(sorted(V+(i,))))
                        col[row] = (-1)**(sum(x<c for x in P)
                                         + sum(x<h for x in J)
                                         + sum(x<i for x in V))
                blocks[weight].append(col)
    rank = safe_rank = 0
    cache = {}
    pivot_stats = {}
    max_safe_bound = 1
    maxshape = [0, 0]
    for weight, columns in blocks.items():
        orbit = (tuple(sorted(weight[:3])), tuple(sorted(weight[3:])))
        if orbit not in cache:
            proof = {}
            r, _ = column_span_rank(columns, proof_stats=proof)
            rows = sorted({row for col in columns for row in col})
            if rational:
                matrix = [[col.get(row, 0) for col in columns] for row in rows]
                rr = len(columns)-len(nullspace_integer(matrix, len(columns), pivot_stats))
                assert rr == r
            cache[orbit] = (r, proof.get("safe_rank", 0), proof.get("safe_squared_hadamard_bound", 1),
                            [len(rows), len(columns)])
        r, safe, bound, shape = cache[orbit]
        assert shape[1] == len(columns)
        rank += r
        safe_rank += safe
        max_safe_bound = max(max_safe_bound, bound)
        maxshape = max(maxshape, shape)
    assert max_safe_bound < 2**500
    if rational:
        assert pivot_stats.get("max_numerator", 1) < 2**250
    return dict(j=j, colors=colors, padding_degree=padding_degree,
                modular_rank=rank, safe_rank=safe_rank,
                certified_rank=rank if rational else safe_rank,
                max_safe_squared_hadamard_bound=str(max_safe_bound),
                largest_weight_block=maxshape, weight_orbits=len(cache),
                rational_pivot_stats=pivot_stats)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--grade", type=int)
    ap.add_argument("--rational", action="store_true")
    ap.add_argument("--verify", action="store_true", help="Regenerate every local certificate; grade six uses exact rational arithmetic.")
    args = ap.parse_args()
    path = HERE/"odd_local_profile.json"
    data = json.loads(path.read_text()) if path.exists() else {"rows": []}
    grades = [args.grade] if args.grade is not None else list(range(8))
    for j in grades:
        if args.grade is None and not args.verify and any(r["j"] == j for r in data["rows"]):
            continue
        started = time.perf_counter()
        row = local(j, args.rational or j == 6)
        row["seconds"] = time.perf_counter()-started
        data["rows"] = [r for r in data["rows"] if r["j"] != j]+[row]
        data["rows"].sort(key=lambda r:r["j"])
        path.write_text(json.dumps(data, indent=2)+"\n")
        print(json.dumps(row), flush=True)
    if set(range(8)) <= {row["j"] for row in data["rows"]}:
        half = {r["j"]:r.get("certified_rank", r["safe_rank"]) for r in data["rows"]}
        # Exterior perfect pairings identify j with 14-j by transposition.
        data["lower_profile"] = [half[min(j, 14-j)] for j in range(15)]+[0]
        data["field_sufficient"] = "prime characteristic greater than2^250"
        path.write_text(json.dumps(data, indent=2)+"\n")
        print(json.dumps({k:v for k,v in data.items() if k != "rows"}))


if __name__ == "__main__":
    main()
