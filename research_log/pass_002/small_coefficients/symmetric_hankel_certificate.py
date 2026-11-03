"""Exact size-two blowup certificate for the 6-by-6 symmetric Hankel example."""
from itertools import combinations_with_replacement
from pathlib import Path
from time import perf_counter
import json
from hankel3_certificate import determinant_bareiss


def coefficients():
    pairs = list(combinations_with_replacement(range(3), 2))
    result = []
    for k in range(4):
        matrix = [[0]*6 for _ in range(6)]
        for column, (i, j) in enumerate(pairs):
            for a in range(2):
                if a+i == k:
                    matrix[3*a+j][column] += 1
                if i != j and a+j == k:
                    matrix[3*a+i][column] += 1
        result.append(matrix)
    return result


def blowup():
    witnesses = [
        [[1, 0], [0, 1]],
        [[0, 1], [1, 0]],
        [[1, 0], [0, -1]],
        [[0, 1], [-1, 0]],
    ]
    matrix = [[0]*12 for _ in range(12)]
    for coefficient, witness in zip(coefficients(), witnesses):
        for i in range(6):
            for j in range(6):
                for a in range(2):
                    for b in range(2):
                        matrix[2*i+a][2*j+b] += coefficient[i][j]*witness[a][b]
    return matrix, witnesses


if __name__ == "__main__":
    start = perf_counter()
    matrix, witnesses = blowup()
    determinant = determinant_bareiss(matrix)
    assert determinant == -64
    result = dict(
        base_size=6, coefficient_dimension=4, blowup_size=2,
        substitutions=witnesses, determinant=determinant,
        conclusion="Full noncommutative rank six in every odd characteristic and characteristic zero.",
        elapsed_seconds=round(perf_counter()-start, 6),
    )
    print(json.dumps(result, indent=2))
    Path(__file__).with_name("symmetric_hankel_certificate.json").write_text(
        json.dumps(result, indent=2)+"\n")
