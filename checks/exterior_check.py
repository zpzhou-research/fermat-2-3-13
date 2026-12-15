"""Combine all local choices over the same j. Read exterior_data.gp on stdin."""
from collections import defaultdict
from itertools import product
import json
import sys
from uniform import LABELS, check, rank, verify

basis = defaultdict(dict)
choices = defaultdict(list)
for line in sys.stdin:
    lab, w, kind, h, a, b = json.loads(line)
    if kind == 0:
        check(len(a) == 14 and all(len(col) == h for col in a), "bad CRT basis")
        basis[lab][w] = a
    else:
        check(kind in (1, 2) and 0 <= h < 7, "fiber")
        choices[lab, w, kind, h].append((a, b))


def reduce_column(columns):
    """Return a linear projection whose kernel is the span of columns."""
    pivots = []

    def project(v):
        v = list(v)
        for i, b in pivots:
            c = v[i]
            if c:
                v = [(x-c*y) % 7 for x, y in zip(v, b, strict=True)]
        return tuple(x % 7 for x in v)

    for col in columns:
        v = project(col)
        if any(v):
            i = next(i for i, x in enumerate(v) if x)
            pivots.append((i, [x*pow(v[i], -1, 7) % 7 for x in v]))
    check(len(pivots) == rank(columns), "rank")
    return project


def sieve(lab, units_and_scalar, log_alpha, targets):
    ids = sorted(basis[lab])
    degrees = [len(basis[lab][w][0]) for w in ids]
    expected = [[1, 1, 12], [14], [14], [1, 1, 4, 4, 4]][lab-1]
    check(sorted(degrees) == expected, "incomplete decomposition")
    columns = [[x for w in ids for x in basis[lab][w][i]] for i in range(14)]
    check(rank(columns) == 14, "CRT map")

    def crt(v):
        return tuple(sum(x*y for x, y in zip(v, row, strict=True)) % 7
                     for row in zip(*columns, strict=True))

    quotient = reduce_column([crt(v) for v in units_and_scalar])
    alpha = quotient(crt(log_alpha))
    centers = [crt(t) for t in targets]
    check(len(set(centers)) == len(centers), "indistinguishable targets")
    answers = []
    for kind in ([1, 2] if lab in (1, 4) else [1]):
        total = 0
        hits = []
        for h in range(7):
            # Linearity lets us project each local contribution just once.
            options = []
            left = 0
            for w, f in zip(ids, degrees, strict=True):
                local = choices[lab, w, kind, h]
                check(bool(local), "missing local roots")
                row = []
                for residue, log_t in local:
                    check(len(residue) == len(log_t) == f, "local coordinates")
                    projected = quotient([0]*left + log_t + [0]*(14-left-f))
                    row.append((residue, projected))
                options.append(row)
                left += f
            # Each row lists every possible lift for that factor and h.
            for selection in product(*options):
                total += 1
                # No tests on orbit length, disjointness or multiplicities.
                terms = zip(*(entry[1] for entry in selection), strict=True)
                if any((sum(v)-x) % 7 for v, x in zip(terms, alpha, strict=True)):
                    continue
                roots = tuple(x for residue, _ in selection for x in residue)
                check(roots in centers, "unrecognized surviving tuple")
                hits.append((centers.index(roots)+1, h))
        print(LABELS[lab-1], "fiber", ("simple" if kind == 1 else "j=0"),
              "tested", total, "(target,h)", sorted(hits))
        answers.append(sorted(hits))
    check(answers == [
        [[(1, 1), (2, 4), (3, 2)], [(4, 4)]],
        [[(1, 4)]], [[(1, 6)]], [[(1, 2)], []]
    ][lab-1], "unexpected survivors")


for index in range(4):
    sieve(index+1, *verify(index))
