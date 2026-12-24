#!/usr/bin/env python3
"""First check of the paper "Signed permutations by crossings, nestings and flag weak excedances".

The program lists all signed permutations of 1, ..., n for n <= 6, counts their crossings and nestings with the
inequalities (1) and (2) of the paper, and compares the sums with the formulas of the paper as polynomials in y, t, p, q.
Python 3.8 or later, no packages, whole numbers only. The last line is CONFIRMED, or the program stops with an error.
"""
from itertools import permutations, product

N = 6


def check(name, ok):
    if not ok:
        raise SystemExit("ERROR: " + name)


# Polynomials: {(a, b, c, d): v} is the sum of all v * y^a t^b p^c q^d. Only the exponent of q can be negative.

def add(f, g, factor=1):
    h = dict(f)
    for m, v in g.items():
        h[m] = h.get(m, 0) + factor * v
    return {m: v for m, v in h.items() if v}


def mul(f, g):
    h = {}
    for (a, b, c, d), v in f.items():
        for (a2, b2, c2, d2), w in g.items():
            m = (a + a2, b + b2, c + c2, d + d2)
            h[m] = h.get(m, 0) + v * w
    return {m: v for m, v in h.items() if v}


def total(*parts):
    h = {}
    for f in parts:
        h = add(h, f)
    return h


ONE = {(0, 0, 0, 0): 1}
Y = {(1, 0, 0, 0): 1}
T = {(0, 1, 0, 0): 1}
P = {(0, 0, 1, 0): 1}
Q = {(0, 0, 0, 1): 1}
YT = mul(Y, T)
YY = mul(Y, Y)
TT = mul(T, T)


def D(f):
    """The p,q-derivative with respect to t: t^b goes to (p^(b-1) + p^(b-2) q + ... + q^(b-1)) t^(b-1)."""
    h = {}
    for (a, b, c, d), v in f.items():
        for s in range(b):
            m = (a, b - 1, c + b - 1 - s, d + s)
            h[m] = h.get(m, 0) + v
    return {m: v for m, v in h.items() if v}


def recurrence(f):              # (y + t) D((1 + yt) f)
    return mul(add(Y, T), D(mul(add(ONE, YT), f)))


def step_P(f):                  # D (y + (1 + y^2) U + y U^2) f
    return D(mul(total(Y, T, mul(YY, T), mul(Y, TT)), f))


def step_R(f):                  # (D + D U^2) f
    return D(mul(add(ONE, TT), f))


def step_Q(f):                  # (D + U D U) f
    return add(D(f), mul(T, D(mul(T, f))))


def step_free(f):               # (y U D U + (1 + q y^2) U D + y D) f, for signed permutations without fixed points
    return total(mul(YT, D(mul(T, f))), mul(add(ONE, mul(Q, YY)), mul(T, D(f))), mul(Y, D(f)))


def iterates(step, n):
    f = [ONE]
    for _ in range(n):
        f.append(step(f[-1]))
    return f


# Signed permutations

def crossings_and_nestings(s):
    n = len(s)
    crossings, nestings = [], []
    for i in range(1, n + 1):
        a = s[i - 1]
        for j in range(1, n + 1):
            b = s[j - 1]
            if i < j <= a < b or -i < j <= -a < b or i > j > a > b:
                crossings.append((i, j))
            if i < j <= b < a or -i < j <= b < -a or j > i > a > b:
                nestings.append((i, j))
    return crossings, nestings


def fwex(s):
    return 2 * sum(1 for i, a in enumerate(s, 1) if a >= i) + sum(1 for a in s if a < 0)


def signed_sum(f, up, power):
    """Replace y^e by x^(e/2) with x = -q^power, where e/2 is rounded up or down."""
    h = {}
    for (a, b, c, d), v in f.items():
        e = (a + 1) // 2 if up else a // 2
        m = (0, b, c, d + power * e)
        h[m] = h.get(m, 0) + (-1) ** e * v
    return {m: v for m, v in h.items() if v}


def scale(f, sign, power=0):
    return {(a, b, c, d + power): sign * v for (a, b, c, d), v in f.items()}


def value(f, y, t, p, q):
    return sum(v * y ** a * t ** b * p ** c * q ** d for (a, b, c, d), v in f.items())


# The example of the introduction
example = (4, -6, 3, 5, 1, -2)
cr, ne = crossings_and_nestings(example)
check("crossings of the example", sorted(cr) == [(1, 4), (5, 2), (6, 1), (6, 2)])
check("nestings of the example", sorted(ne) == [(1, 3), (2, 1), (2, 3), (2, 4), (5, 6)])
check("flag weak excedances of the example", fwex(example) == 8)
print("example 4 -6 3 5 1 -2: 4 crossings, 5 nestings, 8 flag weak excedances")

Bs, Ps = iterates(recurrence, N), iterates(step_P, N)
Rs, Qs, Fs = iterates(step_R, N), iterates(step_Q, N), iterates(step_free, N)
listed = []
for n in range(N + 1):
    full, free, first = {}, {}, {}
    count = count_free = 0
    for perm in permutations(range(1, n + 1)):
        for signs in product((1, -1), repeat=n):
            s = tuple(e * a for e, a in zip(signs, perm))
            cr, ne = crossings_and_nestings(s)
            neg = sum(1 for a in s if a < 0)
            m = (fwex(s), neg, len(ne), len(cr))
            full[m] = full.get(m, 0) + 1
            count += 1
            if all(a != i for i, a in enumerate(s, 1)):
                free[m] = free.get(m, 0) + 1
                count_free += 1
            if n and s[0] > 0:
                m = (m[0], neg + 1, m[2], m[3])
            first[m] = first.get(m, 0) + 1
    listed.append(full)
    print("n = %d: %d signed permutations, %d without fixed points" % (n, count, count_free))

    check("Theorem 1, the recurrence", full == Bs[n])
    check("Theorem 4, the formula with operators", free == Fs[n])
    check("crossings and nestings can be exchanged", full == {(a, b, d, c): v for (a, b, c, d), v in full.items()})
    if n == 0:
        continue
    check("Theorem 1, second form", full == mul(mul(Y, add(Y, T)), Ps[n - 1]))

    c = {}
    for (a, b, c1, d), v in first.items():
        c.setdefault(a, {})[b, c1, d] = v
    check("Corollary 2, range of k", set(c) <= set(range(1, 2 * n + 1)))
    check("Corollary 2", all(c.get(k) == c.get(2 * n + 1 - k) for k in range(1, 2 * n + 1)))

    plus, minus = mul(add(T, ONE), Rs[n - 1]), mul(add(T, ONE, -1), Rs[n - 1])
    down, up = signed_sum(full, False, 0), signed_sum(full, True, 0)
    if n % 2 == 0:
        check("Theorem 3, rounded down, n even", down == scale(plus, (-1) ** (n // 2)))
        check("Theorem 3, rounded up, n even", up == scale(minus, (-1) ** (n // 2)))
    else:
        check("Theorem 3, rounded down, n odd", down == scale(minus, (-1) ** ((n - 1) // 2)))
        check("Theorem 3, rounded up, n odd", up == scale(plus, (-1) ** ((n + 1) // 2)))

    for rounded_up in (False, True):
        e = (n + 1) // 2 if rounded_up else n // 2
        check("Theorem 4, the signed sum", signed_sum(free, rounded_up, -1) == scale(Qs[n], (-1) ** e, -e))

    even = {m: v for m, v in full.items() if m[1] % 2 == 0}
    even_free = {m: v for m, v in free.items() if m[1] % 2 == 0}
    if n % 2 == 0:
        want, want_free = scale(mul(T, Rs[n - 1]), (-1) ** (n // 2)), scale(Qs[n], (-1) ** (n // 2), -(n // 2))
    else:
        want, want_free = scale(Rs[n - 1], (-1) ** ((n + 1) // 2)), {}
    check("Corollary 9, all signed permutations", signed_sum(even, False, 0) == want)
    check("Corollary 9, without fixed points", signed_sum(even_free, False, -1) == want_free)
    if n == 2:
        B2 = mul(mul(Y, add(Y, T)), total(ONE, YY, mul(P, YT), mul(Q, YT)))
        check("the formula for B_2 in the introduction", full == B2)
        check("the example in Remark 6",
              free == {(2, 0, 0, 0): 1, (1, 1, 0, 0): 1, (3, 1, 0, 1): 1, (2, 2, 1, 0): 1, (2, 2, 0, 1): 1})
print("Theorems 1, 3 and 4 and Corollaries 2 and 9 agree with the lists")

# Proposition 8: the numbers in the proof
b1, b2, b3 = (value(listed[n], 2, 1, 3, 2) for n in (1, 2, 3))
check("B_1, B_2, B_3 at y = 2, t = 1, p = 3, q = 2", (b1, b2, b3) == (6, 6 * 15, 6 * 725))
check("P_1 and P_2 at y = 2, p = 3, q = 2",
      all(value(Ps[1], 2, t, 3, 2) == 5 + 10 * t and value(Ps[2], 2, t, 3, 2) == 45 + 300 * t + 380 * t * t for t in range(4)))
check("the first coefficient lambda", add(listed[2], mul(listed[1], listed[1]), -1)
      == mul(mul(Y, add(Y, T)), total(ONE, mul(P, YT), mul(Q, YT), scale(YT, -1))))
check("9 gamma_1 = 581", 9 * (b3 - 2 * b1 * b2 + b1 ** 3) == 581 * (b2 - b1 ** 2) and 581 % 9 != 0)

# The continued fraction of Corteel, Josuat-Verges and Kim for p = 1 (their Theorem 1.8), by weighted Motzkin paths


def integer(h):
    return {(0, 0, 0, s): 1 for s in range(h)}


def power_q(k):
    return {(0, 0, 0, k): 1}


paths = {0: ONE}
for n in range(1, N + 1):
    new = {}
    for h, f in paths.items():
        gamma = total(mul(YY, integer(h + 1)), integer(h), mul(mul(YT, power_q(h)), add(integer(h), integer(h + 1))))
        new[h] = add(new.get(h, {}), mul(gamma, f))
        new[h + 1] = add(new.get(h + 1, {}), f)
        if h:
            lam = mul(mul(Y, mul(integer(h), integer(h))),
                      mul(add(Y, mul(T, power_q(h - 1))), add(ONE, mul(YT, power_q(h)))))
            new[h - 1] = add(new.get(h - 1, {}), mul(lam, f))
    paths = new
    at_one = {}
    for (a, b, c, d), v in listed[n].items():
        at_one[a, b, 0, d] = at_one.get((a, b, 0, d), 0) + v
    check("the known continued fraction for p = 1", paths[0] == at_one)
print("Proposition 8: B_1, B_2, B_3 = %d, %d, %d at y = 2, t = 1, p = 3, q = 2, and 581 is not a multiple of 9" % (b1, b2, b3))
print("CONFIRMED")
