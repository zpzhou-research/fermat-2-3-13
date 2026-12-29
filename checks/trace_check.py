"""Point-count check for Lemma 2.1. Run with --csv FILE for all 49 pairs.

Uses Python 3.8+ and the standard library. The four lines on standard
output have the same format as results/traces.log.
"""
import argparse
import csv
from collections import defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path

Q = 7       # reduction prime
P = 13      # torsion prime
# Each row gives a Cremona label, the coefficients (r, A, B) of
# y^2 = x^3 + r*x^2 + A*x + B, the trace and the allowed j residues.
REFERENCES = [
    ("96a2",  (1, -17, -33), -4, {0, 2}),
    ("864a1", (0, -3, 6),    -3, {1}),
    ("864b1", (0, -24, 48),  -3, {1}),
    ("864c1", (0, 24, -16),   1, {0, 3}),
]
EXPECTED_TABLE = {0: {6}, 1: {0, 3}, 2: {4, 5}, 3: {1}, 4: {0, 2}, 5: {0}}


def point_counts(r, a4, a6):
    """Return the number of y-values for each x = 0,...,6."""
    counts = []
    for x in range(Q):
        rhs = (x**3 + r*x*x + a4*x + a6) % Q
        counts.append(sum(y*y % Q == rhs for y in range(Q)))
    return counts


def trace(counts):
    projective_points = 1 + sum(counts)  # include the point at infinity
    return Q + 1 - projective_points


def check_equal(description, actual, expected):
    if actual != expected:
        raise ValueError(f"{description}: computed {actual}, expected {expected}")


def reference_traces():
    """Check the four models in Table 1 and exclude multiplicative reduction."""
    expected_delta = [2**12 * 3, -2**9 * 3**3, -2**12 * 3**3, -2**12 * 3**5]
    expected_j = [Fraction(140608, 3), -216, -13824, 1536]
    ref_traces = {}
    for i, (label, model, expected_trace, _) in enumerate(REFERENCES):
        r, A, B = model
        delta = 16 * (r*r*A*A - 4*A**3 - 4*r**3*B - 27*B*B + 18*r*A*B)
        c4 = 16*r*r - 48*A
        check_equal(f"{label} discriminant", delta, expected_delta[i])
        check_equal(f"{label} discriminant mod 7", delta % Q, [3, 1, 1, 2][i])
        check_equal("reference j", Fraction(c4**3, delta), expected_j[i])

        ref_traces[label] = trace(point_counts(*model))
        check_equal(f"{label} trace", ref_traces[label], expected_trace)
        # In the multiplicative case the trace would be +/-(7 + 1) mod 13.
        if (ref_traces[label]**2 - (Q + 1)**2) % P == 0:
            raise ValueError(f"{label} is compatible with multiplicative reduction")

    return ref_traces


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, metavar="FILE", help="write one row per (u,v)")
    args = parser.parse_args()

    ref_traces = reference_traces()
    by_trace = defaultdict(set)
    by_label = defaultdict(set)
    rows = []
    y_fields = [f"num_y_at_x{x}" for x in range(Q)]

    # The CSV includes singular pairs. Only the 42 good pairs contribute
    # to the trace table in Lemma 2.1.
    for u, v in product(range(Q), repeat=2):
        s = (u*u + v**3) % Q
        row = {"u": u, "v": v, "s": s, "reduction": "singular" if s == 0 else "good"}
        rows.append(row)
        if s == 0:
            continue

        counts = point_counts(0, 3*v, -2*u)
        t = trace(counts)
        j = 1728 * v**3 * pow(s, -1, Q) % Q
        by_trace[abs(t)].add(j)

        # A marking forces equal traces modulo 13. Comparing squares
        # also admits the opposite sign, which is harmless for this sieve.
        labels = [label for label, a7 in ref_traces.items() if (t*t - a7*a7) % P == 0]
        for label in labels:
            by_label[label].add(j)
        row.update(zip(y_fields, counts))
        row.update(
            points=1 + sum(counts), trace=t, abs_trace=abs(t),
            j_mod_7=j, compatible_labels="|".join(labels),
        )

    check_equal("all pairs", len(rows), 49)
    check_equal("nonsingular pairs", sum(row["s"] != 0 for row in rows), 42)
    check_equal("residues for each value of |a_7|", dict(by_trace), EXPECTED_TABLE)
    for index, (label, _, _, expected) in enumerate(REFERENCES, start=1):
        check_equal(f"{label} residues", by_label[label], expected)
        print(Q, index, ref_traces[label], sorted(by_label[label]))

    if args.csv:
        fields = ["u", "v", "s", "reduction", *y_fields, "points", "trace",
                  "abs_trace", "j_mod_7", "compatible_labels"]
        with args.csv.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
