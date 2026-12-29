"""Computation 2.9 for 96a2 and 864c1 using the factors from local_blocks.gp.

Each local option contributes a vector in the quotient by the unit and
scalar columns. Join two partial tuples exactly when their vectors cancel.
"""
from collections import defaultdict
from itertools import chain, product
import json
from math import prod
import sys

LABELS = {1: "96a2", 4: "864c1"}
DEGREES = {1: [1, 1, 12], 4: [1, 1, 4, 4, 4]}
# Keys are (label, case). Hits are (target, h) in the order of Table 3.
EXPECTED = {
    (1, 1): (392, [(1, 1), (2, 4), (3, 2)]),
    (1, 2): (360, [(4, 4)]),
    (4, 1): (76832, [(1, 2)]),
    (4, 2): (22944, []),
}


def nullspace(rows):
    """Row reduction over F_7. Return a basis of the right kernel."""
    matrix = [list(row) for row in rows]
    width = len(matrix[0])
    pivots = []
    for j in range(width):
        i = len(pivots)
        k = next((k for k in range(i, len(matrix)) if matrix[k][j] % 7), None)
        if k is None:
            continue
        matrix[i], matrix[k] = matrix[k], matrix[i]
        inv = pow(matrix[i][j], -1, 7)
        matrix[i] = [x * inv % 7 for x in matrix[i]]
        for k, row in enumerate(matrix):
            if k != i:
                matrix[k] = [(x - row[j]*y) % 7 for x, y in zip(row, matrix[i], strict=True)]
        pivots.append(j)

    basis = []
    for j in range(width):
        if j in pivots:
            continue
        v = [0] * width
        v[j] = 1
        for i, p in enumerate(pivots):
            v[p] = -matrix[i][j] % 7
        basis.append(v)
    return basis


def partial_tuples(blocks):
    """Keep all choices, even when different tuples give the same vector."""
    for items in product(*blocks):
        residues, vectors = zip(*items)
        total = tuple(sum(xs) % 7 for xs in zip(*vectors, strict=True))
        yield total, residues


def matching_tuples(blocks):
    cut = len(blocks) // 2
    left = defaultdict(list)
    for vector, residues in partial_tuples(blocks[:cut]):
        left[tuple(-x % 7 for x in vector)].append(residues)
    for vector, residues in partial_tuples(blocks[cut:]):
        for first in left.get(vector, []):
            yield first + residues


def project(options, alpha_log, equations, offset):
    """Evaluate each equation on this factor's part of ell(t) - ell(alpha)."""
    end = offset + len(alpha_log)
    for residue, logs in options:
        diff = [x - y for x, y in zip(logs, alpha_log, strict=True)]
        vector = []
        for row in equations:
            terms = zip(diff, row[offset:end], strict=True)
            vector.append(sum(x*y for x, y in terms) % 7)
        yield residue, tuple(vector)


def check(label, fields, choices):
    places = sorted(fields)
    degrees = [fields[w][0] for w in places]
    if sorted(degrees) != DEGREES[label]:
        raise ValueError(f"{LABELS[label]}: unexpected residue degrees {degrees}")

    # Write the seven columns horizontally, followed by the one common scalar.
    rows = [list(chain.from_iterable(fields[w][1][i] for w in places)) for i in range(7)]
    rows.append(list(chain.from_iterable([1] + [0]*(d-1) for d in degrees)))
    equations = nullspace(rows)
    if len(equations) != 6:
        raise ValueError(f"{LABELS[label]}: expected unit and scalar rank 8")
    centers = list(zip(*(fields[w][3] for w in places), strict=True))

    for case in (1, 2):
        count = 0
        hits = []
        for h in range(7):
            blocks = []
            offset = 0
            for w in places:
                degree, _, alpha_log, _ = fields[w]
                options = choices[label, w, case, h]
                blocks.append(list(project(options, alpha_log, equations, offset)))
                offset += degree
            count += prod(map(len, blocks))
            for residues in matching_tuples(blocks):
                hits.append((centers.index(residues) + 1, h))

        actual = count, sorted(hits)
        print(LABELS[label], "simple" if case == 1 else "j=0", *actual)
        if actual != EXPECTED[label, case]:
            raise ValueError(f"{LABELS[label]}, case {case}: expected {EXPECTED[label, case]}")


def main():
    fields = defaultdict(dict)
    choices = defaultdict(list)
    for line in sys.stdin:
        label, w, case, h, *data = json.loads(line)
        if case == 0:
            # The header uses the fourth slot for the residue degree.
            units, alpha_log, targets = data
            if w in fields[label]:
                raise ValueError(f"Repeated header for {label}, place {w}")
            fields[label][w] = h, units, alpha_log, list(map(tuple, targets))
        else:
            residue, logs = data
            choices[label, w, case, h].append((tuple(residue), logs))

    for label in LABELS:
        check(label, fields[label], choices)


if __name__ == "__main__":
    main()
