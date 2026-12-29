#!/usr/bin/env python3
"""Verify the units, comparison coordinates and tangent ranks for (2,3,13).

Run with Python 3.10+ using the standard library only.
Each field is Q[T]/(F(T)-j0*T) in the original coordinate T = alpha.
The witnesses below came from PARI/GP 2.19.1, using bnfinit(...,1).fu
and nfroots followed by an exact change of generator. All witness
identities and ranks are checked from scratch. No use of GRH is made.
The class-group certificates are separate. The exterior sieve uses
verify() to obtain the unit columns, ell(alpha) and target coordinates.
"""
from fractions import Fraction as Q

LABELS = ["96a2", "864a1", "864b1", "864c1"]
CENTERS = [[Q(140608, 3), Q(7301384, 3), Q(97336, 81)], [-216], [-13824], [1536]]
# Rows encode (c0 + c1*T + ... + c13*T^13) / d as [d,c0,...,c13].
UNITS = [
    # 96a2
    [
        [124384, 1352, 3376620, 8789517, 16521720, 20457753, 17402379, 10593390, 4740861, 1579203, 390756, 70467, 8853, 702, 27],
        [248768, -82849, 13220322, 32309010, 57951411, 69128415, 56433750, 32750793, 13859703, 4330734, 998577, 167061, 19434, 1428, 51],
        [248768, 5367739, -2114322, -14406075, -40361763, -59765622, -55758291, -35729145, -16457070, -5567265, -1388025, -251082, -31569, -2502, -96],
        [248768, 676, -2477670, 3733257, 4838232, 11263107, 9028809, 743496, -3277833, -2597013, -1054344, -267255, -43293, -4188, -189],
        [248768, 7319, -24196464, 26244207, 84169569, 94371828, 60812355, 25361775, 6539016, 700773, -183237, -98940, -21591, -2562, -144],
        [248768, 18206591, -29885550, -53844843, -74645637, -25872792, 112988169, 178098885, 132039684, 60880407, 18914337, 4030296, 573963, 50016, 2058],
        [248768, 84360055, -26423610, -224656113, -641881257, -969822222, -924653157, -606119295, -285786834, -98960139, -25224555, -4653786, -594591, -47652, -1836],
    ],
    # 864a1
    [
        [108, 59, 738, -1226, -112878, -327020, -437660, -355814, -195300, -75866, -21194, -4220, -576, -49, -2],
        [324, -1871, -139926, -2069372, -6521128, -10305548, -10107136, -6762998, -3240268, -1136684, -292888, -54536, -7024, -567, -22],
        [324, -101704, -1815432, -16569028, -48170003, -73496161, -70530896, -46459891, -21988661, -7636768, -1951229, -360691, -46160, -3705, -143],
        [324, 5942, 428352, 5684114, 25695583, 50296961, 56267728, 41084723, 20936275, 7688786, 2052817, 393323, 51880, 4275, 169],
        [54, 23416, 1623531, 31880073, 104321877, 166275077, 162951319, 108585303, 51745995, 18048851, 4624171, 856269, 109695, 8809, 340],
        [324, -40, -9441, -157561, -1346009, -3340276, -4212143, -3283099, -1729724, -642127, -170135, -31792, -4013, -309, -11],
        [54, -59915, -4851000, -88280943, -286584936, -455567461, -445931723, -296972148, -141472587, -49335205, -12638246, -2340063, -299763, -24071, -929],
    ],
    # 864b1
    [
        [5184, 242, 133899, 85559, 957040, 2645609, 3341359, 2555564, 1322503, 486125, 128944, 24443, 3181, 258, 10],
        [5184, -2638834, -2718645, -22567018, -64147385, -96731581, -92030786, -60178261, -28290215, -9762094, -2478275, -455095, -57830, -4605, -176],
        [1728, 1049, -269979, -245793, 41686, 6539, -386769, -582336, -431483, -199099, -61590, -12975, -1811, -153, -6],
        [10368, -16495, -138615, -295258, -1447376, -3789862, -5539250, -5166454, -3254180, -1427566, -441704, -95626, -13958, -1251, -53],
        [10368, 101, 128301, 186794, 1009960, 3540062, 4839706, 3818906, 2000464, 739886, 197920, 38162, 5134, 441, 19],
        [10368, 2657, 2975499, 1809434, 7213864, 20035382, 30176026, 27346106, 16504924, 6969374, 2100688, 449114, 65710, 5997, 265],
        [3456, -2779, -2800905, 769050, 8616538, 19058252, 23805282, 19105476, 10526098, 4123406, 1162134, 233148, 31990, 2727, 111],
    ],
    # 864c1
    [
        [64, 63, -3526, 94113, 722907, 1943900, 2711017, 2334213, 1355212, 554299, 162297, 33740, 4795, 424, 18],
        [64, 73, -4478, 84864, 684493, 1869843, 2649432, 2313319, 1359399, 561840, 166023, 34801, 4984, 444, 19],
        [64, -316, 3341, 42952, 155728, 274628, 291976, 208252, 105378, 38872, 10520, 2060, 280, 24, 1],
        [64, -133, 8414, -175931, -838399, -1539226, -1623343, -1130425, -554570, -197489, -51421, -9654, -1253, -102, -4],
        [64, -1233, 51701, 207266, -36637, -1047261, -1839106, -1673967, -973903, -390434, -110759, -22143, -3006, -252, -10],
        [128, 795, -40445, 683494, 5458168, 14387034, 19465814, 16152030, 8938960, 3433090, 924976, 172198, 21058, 1503, 45],
        [64, -164392, 4823953, 37017319, 103187917, 154449300, 146488763, 95692005, 44995410, 15543061, 3952767, 727596, 92745, 7415, 285],
    ],
]
# Two degree-four targets in table order, followed by the degree-two target.
EXTRA = [
    [124384, 128349, 84530, -11520, -1737906, -3836862, -4307034, -3099666, -1554606, -562812, -148458, -28170, -3690, -303, -12],
    [124384, -97617, 265186, -61400, -452710, -428114, -175518, -10254, 24870, 13812, 3906, 666, 66, 3, 0],
    [62192, 3783, 60839, 52316, -313602, -792498, -926460, -683580, -350292, -129516, -34878, -6750, -900, -75, -3],
]


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def product(a, b):
    """Multiply polynomials with coefficients in ascending order."""
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


# F = A_2 * A_4^3. In each quotient algebra X represents alpha.
F = [13, 5, 1]
for _ in range(3):
    F = product(F, [1, 19, 20, 7, 1])
N = 14
ONE = [1] + [0] * (N - 1)
X = [0, 1] + [0] * (N - 2)
ZERO = [0] * N


def residue(q, m):
    return q.numerator * pow(q.denominator, -1, m) % m


def sub(a, b):
    return [x - y for x, y in zip(a, b, strict=True)]


def scale(c, a):
    return [c * x for x in a]


def field_polynomial(j):
    """Return the coefficients of G_j(T) = F(T) - j*T."""
    g = F.copy()
    g[1] -= j
    return g


class Algebra:
    """Arithmetic modulo the monic polynomial g, over Q or Z/m."""

    def __init__(self, g, m=None):
        self.m = m
        self.g = self.reduce_coeffs(g)
        check(len(g) == N + 1 and g[-1] == 1, "expected a monic polynomial of degree 14")

    def reduce_coeffs(self, v):
        return [residue(x, self.m) for x in v] if self.m else v

    def mul(self, a, b):
        c = product(a, b)
        # Eliminate the terms of degree >= N using the monic relation g(X) = 0.
        for k in range(len(c) - 1, N - 1, -1):
            if c[k]:
                for i in range(N):
                    c[k - N + i] -= c[k] * self.g[i]
        return self.reduce_coeffs(c[:N])

    def power(self, a, n):
        r = ONE
        while n:
            if n & 1:
                r = self.mul(r, a)
            n >>= 1
            if n:
                a = self.mul(a, a)
        return r

    def evaluate(self, p, a):
        z = ZERO
        for c in reversed(self.reduce_coeffs(p)):
            z = self.mul(z, a)
            z[0] += c
        return self.reduce_coeffs(z)

    def check_unit(self, u):
        """Prove that u and its inverse are integral by Newton's identities."""
        traces = [0]
        coeffs = [1]
        power = ONE
        for k in range(1, N + 1):
            power = self.mul(power, u)
            # Column i of multiplication by u^k represents u^k * X^i.
            col = power
            trace = 0
            for i in range(N):
                trace += col[i]
                col = self.mul(col, X)
            traces.append(trace)

            # Coefficient of T^(N-k) in the characteristic polynomial.
            numerator = -sum(coeffs[k - i] * traces[i] for i in range(1, k + 1))
            ck = numerator * Q(1, k)
            check(ck.denominator == 1, "nonintegral characteristic polynomial")
            coeffs.append(ck)
        check(abs(coeffs[-1]) == 1, "norm is not a unit")


def trim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def coprime_mod(a, b, p):
    """Apply the Euclidean algorithm to two polynomials over F_p."""
    a, b = trim(a.copy()), trim(b.copy())
    while b:
        inv = pow(b[-1], -1, p)
        while len(a) >= len(b):
            offset = len(a) - len(b)
            c = a[-1] * inv % p
            for i, coeff in enumerate(b):
                a[offset + i] = (a[offset + i] - c * coeff) % p
            trim(a)
        a, b = b, a
    return len(a) == 1


def check_irreducible(g):
    # Rabin's criterion for degree 14 = 2 * 7.
    R = Algebra(g, 83)
    x = X
    for i in range(1, N + 1):
        x = R.power(x, 83)
        if i in (2, 7):
            check(coprime_mod(R.g, sub(x, X), 83), "proper factor mod 83")
    check(x == X, "Frobenius order mod 83")


def check_unique_root_at_43(j):
    # Independent check of the uniqueness proved using the primes above 13.
    # The 96a2 field embeds in Q_43. Each monic target is integral at 43,
    # so a unique simple root modulo 43 gives at most one root in this field.
    g = [residue(c, 43) for c in field_polynomial(j)]
    roots = [x for x in range(43) if sum(c * x**i for i, c in enumerate(g)) % 43 == 0]
    check(len(roots) == 1, "wrong number of roots modulo 43")
    derivative = sum(i * g[i] * roots[0]**(i - 1) for i in range(1, len(g)))
    check(derivative % 43 != 0, "multiple root")
    return roots[0]


def decode(row):
    check(len(row) == N + 1 and row[0] % 7, "bad witness")
    return [Q(c, row[0]) for c in row[1:]]


def rank(cols):
    """Count independent columns over F_7 by successive pivot elimination."""
    basis = {}
    for col in cols:
        v = [c % 7 for c in col]
        for i, b in basis.items():
            v = [c % 7 for c in sub(v, scale(v[i], b))]
        if any(v):
            i = next(i for i, c in enumerate(v) if c)
            basis[i] = [c % 7 for c in scale(pow(v[i], -1, 7), v)]
    return len(basis)


def comparison_targets(lab, R):
    """List (j,t) in sieve order, including the intermediate quotient on 96a2."""
    js = CENTERS[lab]
    targets = [(js[0], X)]
    if lab == 0:
        extra_js = js[1:] + [Q(21952, 9)]
        targets.extend(zip(extra_js, map(decode, EXTRA), strict=True))
        roots43 = [check_unique_root_at_43(j) for j, _ in targets]
        print("96a2 comparison roots mod 43:", roots43)
        reductions = {tuple(R.reduce_coeffs(t)) for _, t in targets}
        check(len(reductions) == 4, "coincident reductions")
    return targets


def tangent(j, t, R, S, q, log7):
    """Compute tau = -1/G_j'(t) mod 7 and verify it at j + 7 and j - 7."""
    g = field_polynomial(j)
    derivative = [i * g[i] for i in range(1, len(g))]
    slope = R.evaluate(derivative, R.reduce_coeffs(t))
    inv = R.power(slope, q - 2)
    check(R.mul(slope, inv) == ONE, "ramified center")
    tau = R.reduce_coeffs(scale(-1, inv))

    # For h = +/-7 the lift is t + h*t/G_j'(t) modulo 49.
    # The minus sign in tau comes from ell(1 + 7*a) = -a modulo 7.
    t49 = S.reduce_coeffs(t)
    for sign in (1, -1):
        h = 7 * sign
        y = S.reduce_coeffs(sub(t49, scale(-h, S.mul(t49, inv))))
        check(S.evaluate(field_polynomial(j + h), y) == ZERO, "lift")
        change = R.reduce_coeffs(sub(log7(y), log7(t49)))
        check(change == R.reduce_coeffs(scale(sign, tau)), "tangent")
    return tau


def verify(lab):
    """Check one field and return the three inputs used by exterior_check.py."""
    js = CENTERS[lab]
    expected_digits = [[9, 30, 16], [29], [43], [17]][lab]
    for j, expected in zip(js, expected_digits, strict=True):
        check(residue(j, 49) == expected, "j mod 49")
        check((81 * Q(j)).denominator == 1, "denominator bound")
        check(((Q(j) / 1728).denominator == 1) == (j == -13824), "integer solution test")

    g = field_polynomial(js[0])
    check_irreducible(g)
    K, R, S = Algebra(g), Algebra(g, 7), Algebra(g, 49)
    # The exponent of 7 is a common multiple of the residue degrees.
    # G divides T^q - T modulo 7, so its reduction is squarefree.
    q = 7 ** [12, 14, 14, 4][lab]
    check(R.power(X, q) == X, "residue algebra")

    def log7(u):
        # Compute the numerator modulo 49 before dividing by 7.
        v = sub(S.power(S.reduce_coeffs(u), q - 1), ONE)
        check(all(x % 7 == 0 for x in v), "nonunit at 7")
        return [(x // 7) % 7 for x in v]

    def delta(v):
        # Drop the constant coefficient to quotient by the common scalar line.
        return [x % 7 for x in sub(R.power(v, 7), v)[1:]]

    # Computation 2.4. The columns of H together with ONE span U.
    units = [decode(row) for row in UNITS[lab]]
    for u in units:
        K.check_unit(u)
    if lab == 1:
        K.check_unit(scale(Q(1, 13), K.power(X, 14)))
    check(log7(scale(13, ONE)) == scale(2, ONE), "wrong cusp coefficient")
    H = [log7(u) for u in units]
    check(rank(H) == 7, "dependent units")
    U = H + [ONE]
    r = rank(U)
    check(r == [8, 7, 8, 8][lab], "unexpected global rank")

    # Computation 5.3. Delta kills precisely the scalar line in U.
    # The extra column is Delta(ell(alpha)).
    log_alpha = log7(X)
    delta_U = [delta(v) for v in U]
    augmented = delta_U + [delta(log_alpha)]
    check(rank(delta_U) == r - 1 and rank(augmented) == r, "kernel test")

    targets = comparison_targets(lab, R)
    for j, t in targets:
        check(K.evaluate(field_polynomial(j), t) == ZERO, "wrong root in K")
        if j not in js:
            continue  # The intermediate quotient is used only for the sieve.
        tau = tangent(j, t, R, S, q, log7)
        last = rank(augmented + [delta(tau)])
        check(last == r + 1, "tangent not separated")
        print(LABELS[lab], str(j), [rank(H), r, rank(delta_U), rank(augmented), last])

    return U, log_alpha, [R.reduce_coeffs(t) for _, t in targets]


if __name__ == "__main__":
    print("label, j, [units, with scalar, Delta, +Delta(log alpha), +Delta(tangent)]")
    for lab in range(4):
        verify(lab)
    print("PASS: all four fields and all six centers.")
