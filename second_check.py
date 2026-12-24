#!/usr/bin/env python3
"""Second check of the paper "Signed permutations by crossings, nestings and flag weak excedances".

It shares no code with verify.py and follows the proof. For n <= 6 it runs through all sequences of choices of Section 3,
compares every signed permutation that comes out with its picture of arcs, and evaluates the formulas of the paper at
several points (y, t, p, q), also with y*y = -1 and y*y = -1/q. For n <= 12 it compares the formulas with each other.
Python 3.8 or later, no packages, exact fractions only. The last line is CONFIRMED, or the program stops with an error.
"""
from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import factorial


def need(statement, text):
    if not statement:
        raise SystemExit("ERROR in " + text)


# ---------------------------------------------------------------------------------------------------------------------
# The picture. On the line from -n to n every number has two vertices, 2j and 2j + 1 for j > 0 and their mirror images for
# -j. The arc of i starts at 2i, and it ends at 2v + 1 if v > 0 and at 2v - 1 if v < 0, where v is the entry at i. The arc of
# -i is its mirror image. The arcs that run to the right are drawn above the line. There is one of them for every i > 0.

def picture(word):
    arcs = []
    for i, v in enumerate(word, 1):
        end = 2 * v + 1 if v > 0 else 2 * v - 1
        arcs.append((2 * i, end) if end > 2 * i else (-2 * i, -end))
    arcs.sort()
    crossing = nested = 0
    for x in range(len(arcs)):
        for z in range(x + 1, len(arcs)):
            if arcs[z][0] < arcs[x][1]:             # the second arc starts below the first one
                if arcs[z][1] > arcs[x][1]:
                    crossing += 1
                else:
                    nested += 1
    return crossing, nested


# ---------------------------------------------------------------------------------------------------------------------
# All sequences of choices. "above" has the right ends of the open upper arcs, "below" those of the open lower arcs, both in
# increasing order. The numbers y, p, q are the exponents collected so far, "loops" counts arcs that close where they opened.

def all_readings(n):
    word, results = [0] * (n + 1), []

    def right_vertex(j, above, below, y, p, q, loops):
        if j == 0:
            wall(above, below, y, p, q, loops)
            return
        left_vertex(j, [j] + above, below, y, p, q, loops, True)
        for place, i in enumerate(below):
            word[i] = j
            left_vertex(j, above, below[:place] + below[place + 1:], y, p + len(below) - 1 - place, q + place, loops, False)

    def left_vertex(j, above, below, y, p, q, loops, new):
        right_vertex(j - 1, above, [j] + below, y, p, q, loops)
        for place, end in enumerate(above):
            word[j] = end
            loop = 1 if new and place == 0 else 0
            right_vertex(j - 1, above[:place] + above[place + 1:], below, y + 2, p + len(above) - 1 - place, q + place,
                         loops + loop)

    def wall(above, below, y, p, q, loops):
        r = len(above)
        need(r == len(below), "Section 2: as many open arcs above as below")
        for order in permutations(range(r)):
            inversions = sum(1 for a in range(r) for b in range(a + 1, r) if order[a] > order[b])
            for a in range(r):
                word[below[a]] = -above[order[a]]
            results.append((tuple(word[1:]), y + r, r, p + r * (r - 1) // 2 - inversions, q + inversions, loops))

    right_vertex(n, [], [], 0, 0, 0, 0)
    return results


# ---------------------------------------------------------------------------------------------------------------------
# Numbers u + v*s with a fixed square s*s = c

class Number:
    def __init__(self, u, v, c):
        self.u, self.v, self.c = Fraction(u), Fraction(v), Fraction(c)

    def lift(self, x):
        return x if isinstance(x, Number) else Number(x, 0, self.c)

    def __add__(self, x):
        x = self.lift(x)
        return Number(self.u + x.u, self.v + x.v, self.c)

    def __mul__(self, x):
        x = self.lift(x)
        return Number(self.u * x.u + self.c * self.v * x.v, self.u * x.v + self.v * x.u, self.c)

    __radd__, __rmul__ = __add__, __mul__

    def __eq__(self, x):
        x = self.lift(x)
        return self.u == x.u and self.v == x.v


def powers(x, k):
    row = [1]
    for _ in range(k):
        row.append(row[-1] * x)
    return row


# Polynomials in t with numbers as coefficients: [f0, f1, f2, ...]

def bracket(h, p, q):
    return sum(p ** (h - 1 - s) * q ** s for s in range(h))


def derivative(f, p, q):
    return [f[h] * bracket(h, p, q) for h in range(1, len(f))] or [0]


def shift(f):
    return [0] + f


def combine(*terms):
    row = [0] * max(len(f) for _, f in terms)
    for x, f in terms:
        for h, v in enumerate(f):
            row[h] = row[h] + x * v
    return row


def at(f, t):
    return sum(v * x for v, x in zip(f, powers(t, len(f))))


def formula_B(n, y, p, q):                      # the recurrence of Theorem 1
    f = [1]
    for _ in range(n):
        g = derivative(combine((1, f), (y, shift(f))), p, q)
        f = combine((y, g), (1, shift(g)))
    return f


def formula_P(m, y, p, q):                      # the second form in Theorem 1
    f = [1]
    for _ in range(m):
        f = derivative(combine((y, f), (1 + y * y, shift(f)), (y, shift(shift(f)))), p, q)
    return f


def formula_free(n, y, p, q):                   # Theorem 4
    f = [1]
    for _ in range(n):
        low, high = derivative(f, p, q), derivative(shift(f), p, q)
        f = combine((y, shift(high)), (1 + q * y * y, shift(low)), (y, low))
    return f


def formula_R(m, p, q):
    f = [1]
    for _ in range(m):
        f = derivative(combine((1, f), (1, shift(shift(f)))), p, q)
    return f


def formula_Q(m, p, q):
    f = [1]
    for _ in range(m):
        f = combine((1, derivative(f, p, q)), (1, shift(derivative(shift(f), p, q))))
    return f


def walks(n, y, t, p, q):                       # the sum over the walks in Section 3
    row = [1]
    for _ in range(n):
        new = [0] * (len(row) + 1)
        for h, v in enumerate(row):
            new[h + 1] = new[h + 1] + v
            new[h] = new[h] + v * (y * y * bracket(h + 1, p, q) + bracket(h, p, q))
            if h:
                new[h - 1] = new[h - 1] + v * (y * y * bracket(h, p, q) ** 2)
        row = new
    result, factor = 0, 1
    for r, v in enumerate(row):
        if r:
            factor = factor * (y * t * bracket(r, p, q))
        result = result + v * factor
    return result


def evaluate(table, y, t, p, q):
    ys, ts, ps, qs = powers(y, 14), powers(t, 7), powers(p, 40), powers(q, 40)
    return sum(k * ts[b] * ps[c] * qs[d] * ys[a] for (a, b, c, d), k in table.items())


# ---------------------------------------------------------------------------------------------------------------------
# Every sequence of choices gives one signed permutation, with the right weight

tables, free_tables = [], []
for n in range(7):
    results = all_readings(n)
    need(len(results) == 2 ** n * factorial(n) == len({r[0] for r in results}), "Section 3: each signed permutation once")
    table, free = Counter(), Counter()
    for word, y, t, p, q, loops in results:
        need((q, p) == picture(word), "Lemma 5: crossings and nestings of %r" % (word,))
        need(t == sum(v < 0 for v in word), "negative entries")
        above = sum(v >= i for i, v in enumerate(word, 1))
        need(y == 2 * above + t, "flag weak excedances")
        need(loops == sum(v == i for i, v in enumerate(word, 1)), "Section 6: fixed points")
        length = sum(word[a] > word[b] for a in range(n) for b in range(a + 1, n)) + sum(-v for v in word if v < 0)
        need(length == 2 * p + q + n - above, "Remark 7: the length of %r" % (word,))
        table[y, t, p, q] += 1
        if not loops:
            free[y, t, p, q] += 1
    tables.append(table)
    free_tables.append(free)
print("n <= 6: every signed permutation comes from one sequence of choices, with the weight of Lemma 5 and the right length")

# ---------------------------------------------------------------------------------------------------------------------
# Table 1: point, open above, open below, the underlined numbers, exponents of y, p, q, height

word = (4, -6, 3, 5, 1, -2)
above, below, rows = [], [], []
for j in range(6, 0, -1):
    y = p = q = 0
    underlined, lower = [], list(below)
    i = [abs(v) for v in word].index(j) + 1
    if 0 < word[i - 1] < i:
        place = below.index(i)
        q, p = q + place, p + len(below) - 1 - place
        below.remove(i)
        underlined.append(i)
    else:
        above.insert(0, j)
    upper = list(above)
    if word[j - 1] >= j:
        place = above.index(word[j - 1])
        y, q, p = y + 2, q + place, p + len(above) - 1 - place
        above.remove(word[j - 1])
        underlined.append(word[j - 1])
    else:
        below.insert(0, j)
        lower.insert(0, j)
    need(len(above) == len(below), "Table 1, height")
    rows.append((j, upper, lower, underlined, (y, p, q), len(above)))
need(rows == [(6, [6], [6], [], (0, 0, 0), 1),
              (5, [5, 6], [5, 6], [], (0, 0, 0), 2),
              (4, [4, 5, 6], [5, 6], [5], (2, 1, 1), 2),
              (3, [3, 4, 6], [5, 6], [3], (2, 2, 0), 2),
              (2, [2, 4, 6], [2, 5, 6], [], (0, 0, 0), 3),
              (1, [2, 4, 6], [2, 5, 6], [5, 4], (2, 2, 2), 2)], "Table 1")
need((above, below) == ([2, 6], [2, 6]) and picture(word) == (4, 5), "Table 1, the wall and the result")
print("Table 1: as printed")

# ---------------------------------------------------------------------------------------------------------------------
# The formulas at points

POINTS = [(2, 3, 5, 7), (3, -2, 2, 5), (-1, 4, 3, 1), (5, 1, 1, 3), (Fraction(1, 2), 2, -3, 2)]
for n in range(13):
    for y, t, p, q in POINTS:
        b = at(formula_B(n, y, p, q), t)
        need(b == walks(n, y, t, p, q), "Theorem 1 and the walks")
        need(n == 0 or b == y * (y + t) * at(formula_P(n - 1, y, p, q), t), "Theorem 1, second form")
        need(n > 6 or b == evaluate(tables[n], y, t, p, q), "Theorem 1")
        need(n > 6 or at(formula_free(n, y, p, q), t) == evaluate(free_tables[n], y, t, p, q), "Theorem 4")

        # y = i with i*i = -1
        i = Number(0, 1, -1)
        if n:
            r = at(formula_R(n - 1, p, q), t)
            want = powers(i, n)[n] * (i + t) * r
            need(at(formula_B(n, i, p, q), t) == want, "Section 5: the value at y = i")
            if n <= 6:
                need(evaluate(tables[n], i, t, p, q) == want, "Section 5: the sum at y = i")
                down = sum(k * (-1) ** (a // 2) * t ** b * p ** c * q ** d for (a, b, c, d), k in tables[n].items())
                up = sum(k * (-1) ** ((a + 1) // 2) * t ** b * p ** c * q ** d for (a, b, c, d), k in tables[n].items())
                half = n // 2
                need(down == ((-1) ** half * (t + 1) * r if n % 2 == 0 else (-1) ** half * (t - 1) * r), "Theorem 3, down")
                need(up == ((-1) ** half * (t - 1) * r if n % 2 == 0 else (-1) ** (half + 1) * (t + 1) * r), "Theorem 3, up")

        # y*y = -1/q
        x = Fraction(-1, 1) / q
        s = Number(0, 1, x)
        g = at(formula_Q(n, p, q), t)
        need(at(formula_free(n, s, p, q), t) == powers(s, n)[n] * g, "Section 6: the value at y*y = -1/q")
        if n <= 6:
            for extra in (0, 1):
                left = sum(k * x ** ((a + extra) // 2) * t ** b * p ** c * Fraction(q) ** d
                           for (a, b, c, d), k in free_tables[n].items())
                need(left == x ** ((n + extra) // 2) * g, "Theorem 4, the signed sum")

    # the product formula for the length: p = q*q, y*y = 1/q, y*t = 1
    for q in (2, 3, Fraction(1, 2)):
        y = Number(0, 1, 1 / Fraction(q))
        product = Fraction(1)
        for k in range(1, n + 1):
            product *= sum(Fraction(q) ** e for e in range(2 * k))
        need(q ** n * at(formula_B(n, y, q * q, q), y * q) == product, "Remark 7: the product")
print("n <= 6: Theorems 1, 3 and 4 at %d points, with y*y = -1 and y*y = -1/q for the signed sums" % len(POINTS))
print("n <= 12: the two forms of Theorem 1, the walks, the values at y*y = -1 and y*y = -1/q, and the product in Remark 7")

# ---------------------------------------------------------------------------------------------------------------------
# Proposition 8

one, two, three = (evaluate(tables[n], 2, 1, 3, 2) for n in (1, 2, 3))
gamma = Fraction(three - 2 * one * two + one ** 3, two - one ** 2)
need(gamma == Fraction(581, 9), "Proposition 8")
print("Proposition 8: gamma_1 =", gamma, "at y = 2, t = 1, p = 3, q = 2")
print("CONFIRMED")
