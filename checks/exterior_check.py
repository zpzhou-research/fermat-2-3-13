"""Test the local tuples in Computation 2.9. Pipe exterior_data.gp into this script.

Each factor contributes a residue and a logarithm. Compare the logarithms
modulo the span of the unit and scalar columns, then use the residues to
identify the surviving tuples. The GP labels and target numbers start at 1.
"""
import json
import sys
from collections import defaultdict
from itertools import product

from uniform import LABELS, N, check, rank, verify

basis = defaultdict(dict)
choices = defaultdict(list)

# Computation 2.9. The entries count (digit, tuple) before the unit test.
EXPECTED_TOTALS = {
    (1, 1): 392, (1, 2): 360,
    (2, 1): 98, (3, 1): 98,
    (4, 1): 76832, (4, 2): 22944,
}


def read_lists(lines):
    """Read a basis for each factor and the local lists for each common digit."""
    for line in lines:
        lab, w, kind, h, a, b = json.loads(line)
        if kind == 0:
            # In a basis record h holds the residue degree instead of a digit.
            check(len(a) == N and all(len(col) == h for col in a), "bad CRT basis")
            check(w not in basis[lab], "duplicate CRT block")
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
                v = [(x - c*y) % 7 for x, y in zip(v, b, strict=True)]
        return tuple(x % 7 for x in v)

    for col in columns:
        v = project(col)
        if any(v):
            i = next(i for i, x in enumerate(v) if x)
            inverse = pow(v[i], -1, 7)
            pivots.append((i, [x * inverse % 7 for x in v]))
    check(len(pivots) == rank(columns), "rank")
    return project


def crt_map(lab, ids):
    """Send a power-basis vector to the concatenated residue-field blocks."""
    # Column i contains the images of alpha^i, in the order used by GP.
    columns = [[x for w in ids for x in basis[lab][w][i]] for i in range(N)]
    check(rank(columns) == N, "CRT map")
    rows = list(zip(*columns, strict=True))

    def crt(v):
        return tuple(
            sum(x*y for x, y in zip(v, row, strict=True)) % 7 for row in rows
        )

    return crt


def projected_lists(lab, kind, h, factors, quotient):
    """Embed each local logarithm in its block and project it just once."""
    options = []
    offset = 0
    for w, degree in factors:
        local = choices[lab, w, kind, h]
        context = f"{LABELS[lab - 1]}, factor {w}, case {kind}, digit {h}"
        check(bool(local), f"missing local roots: {context}")
        # The residue and logarithm determine a unit modulo 49.
        lifts = {(tuple(r), tuple(u)) for r, u in local}
        check(len(lifts) == len(local), f"duplicate lift: {context}")
        row = []
        for residue, log_t in local:
            check(len(residue) == len(log_t) == degree, "local coordinates")
            column = [0] * N
            column[offset:offset + degree] = log_t
            row.append((residue, quotient(column)))
        options.append(row)
        offset += degree
    return options


def sieve(lab, units_and_scalar, log_alpha, targets):
    ids = sorted(basis[lab])
    degrees = [len(basis[lab][w][0]) for w in ids]
    expected = [[1, 1, 12], [14], [14], [1, 1, 4, 4, 4]][lab - 1]
    check(sorted(degrees) == expected, "incomplete decomposition")
    factors = list(zip(ids, degrees, strict=True))

    # uniform.py computes each numerator modulo 49 and divides by 7.
    # We can now express the logarithms in the residue-field bases.
    crt = crt_map(lab, ids)
    quotient = reduce_column([crt(v) for v in units_and_scalar])
    alpha = quotient(crt(log_alpha))
    centers = [crt(t) for t in targets]
    check(len(set(centers)) == len(centers), "indistinguishable targets")

    # Lemma 2.1 allows the j = 0 fiber only for 96a2 and 864c1.
    cases = [1, 2] if lab in (1, 4) else [1]
    answers = []
    for kind in cases:
        total = 0
        hits = []
        for h in range(7):
            options = projected_lists(lab, kind, h, factors, quotient)
            # Use the same digit in every factor. Repeated choices are allowed.
            for selection in product(*options):
                total += 1
                # By linearity, the projected logarithm of the tuple is the
                # sum of the projected blocks. Compare it with ell(alpha).
                logs = [log_t for _, log_t in selection]
                terms = zip(*logs, strict=True)
                if any((sum(v) - x) % 7 for v, x in zip(terms, alpha, strict=True)):
                    continue

                roots = tuple(x for residue, _ in selection for x in residue)
                check(roots in centers, "unrecognized surviving tuple")
                hits.append((centers.index(roots) + 1, h))

        expected_total = EXPECTED_TOTALS[lab, kind]
        check(total == expected_total,
              f"{LABELS[lab - 1]}, case {kind}: tested {total}, expected {expected_total}")
        hits.sort()
        fiber = "simple" if kind == 1 else "j=0"
        print(LABELS[lab - 1], "fiber", fiber, "tested", total, "(target,h)", hits)
        answers.append(hits)

    # Target 4 on 96a2 is the intermediate quotient in Lemma 2.7.
    expected_hits = [
        [[(1, 1), (2, 4), (3, 2)], [(4, 4)]],
        [[(1, 4)]],
        [[(1, 6)]],
        [[(1, 2)], []],
    ]
    check(answers == expected_hits[lab - 1], "unexpected survivors")


if __name__ == "__main__":
    read_lists(sys.stdin)
    for index in range(4):
        sieve(index + 1, *verify(index))
