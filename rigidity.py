"""High-dimensional theta rigidity test. Only Python's standard library is used.

Input is a nonempty JSON list of rational symmetric matrices of the same size
n >= 5, with positive definite first matrix G. A number is an integer or a
quoted fraction such as "3/7". The conclusion applies to any positive definite
linear combination whose real coefficients are independent over Q. The program
checks the matrices. Positivity of the chosen combination and independence of
its coefficients are hypotheses on the user, not deductions from the input.
"""
import argparse
from fractions import Fraction
from itertools import chain
import json
from math import gcd, isqrt, lcm
from pathlib import Path
import re


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return list(map(list, zip(*a)))


def mul(a, b):
    columns = transpose(b)
    return [[sum(x * y for x, y in zip(row, col) if x and y)
             for col in columns] for row in a]


def combine(a, b, x=1, y=1):
    return [[x * p + y * q for p, q in zip(r, s)] for r, s in zip(a, b)]


def scale(a, c):
    return [[c * x for x in r] for r in a]


def flat(a):
    return list(chain.from_iterable(a))


def matrix(v, n):
    return [v[j:j+n] for j in range(0, len(v), n)]


def primitive(v):
    den = lcm(*(x.denominator for x in v))
    w = [int(x * den) for x in v]
    g = gcd(*w)
    if not g:
        return w
    if next(x for x in w if x) < 0:
        g = -g
    return [x // g for x in w]


def insert(basis, v):
    """Fraction-free row reduction. Keys are increasing pivot columns when sorted."""
    a = primitive(v)
    for j in sorted(basis):
        if a[j]:
            b = basis[j]
            a = primitive([b[j] * x - a[j] * y for x, y in zip(a, b)])
    j = next((i for i, x in enumerate(a) if x), None)
    if j is None:
        return None
    basis[j] = a
    return a


def kernel(rows, n):
    basis = {}
    for v in rows:
        insert(basis, v)
        if len(basis) == n:
            return []
    answers = []
    for j in range(n):
        if j in basis:
            continue
        v = [0] * n
        v[j] = 1
        for i in sorted(basis, reverse=True):
            row = basis[i]
            v[i] = -Fraction(sum(a * b for a, b in zip(row, v)), row[i])
        answers.append(primitive(v))
    return answers


def positive_inverse(g):
    """No row exchanges. Pivot signs test positive definiteness."""
    n = len(g)
    a = [list(map(Fraction, row)) + r for row, r in zip(g, eye(n))]
    for j in range(n):
        d = a[j][j]
        if d <= 0:
            raise ValueError("the first matrix must be positive definite")
        a[j] = [x / d for x in a[j]]
        for i in range(n):
            if i != j and a[i][j]:
                a[i] = [x - a[i][j] * y for x, y in zip(a[i], a[j])]
    return [row[n:] for row in a]


def jordan(forms):
    """Return independent starting operators and the full dimension."""
    inv = positive_inverse(forms[0])
    n = len(inv)
    span, ops = {}, []

    def push(a):
        row = insert(span, flat(a))
        if row is not None:
            ops.append(matrix(row, n))

    for form in forms:
        push(mul(inv, form))
    generators = ops.copy()
    i = 0
    while i < len(ops) and len(ops) < n * (n + 1) // 2:
        for b in ops[:i+1]:
            a = ops[i]
            push(combine(mul(a, b), mul(b, a)))
        i += 1
    return generators, len(ops)


def commutant(generators):
    """Every extremal multiple has exactly three independent commuting operators."""
    n = len(generators[0])

    def equations():
        for a in generators:
            for i in range(n):
                for j in range(n):
                    r = [0] * (n * n)
                    for k in range(n):
                        r[n*i+k] += a[k][j]
                        r[n*k+j] -= a[i][k]
                    yield r

    return [matrix(x, n) for x in kernel(equations(), n*n)]


def cubic_roots(a, b, c, radius):
    """All three roots of x^3+a x^2+b x+c must be distinct integers."""
    delta = a*a - 3*b
    if delta <= 0:
        return []
    d = isqrt(delta)
    lo = -radius
    hi = (-a - d - int(d*d < delta)) // 3  # floor of smaller critical point

    def f(x):
        return ((x + a)*x + b)*x + c

    if hi < lo or f(lo) > 0 or f(hi) < 0:
        return []
    while lo < hi:
        k = (lo + hi) // 2
        if f(k) < 0:
            lo = k + 1
        else:
            hi = k
    if f(lo):
        return []
    p = a + lo
    q = b + lo*p
    disc = p*p - 4*q
    if disc <= 0:
        return []
    d = isqrt(disc)
    if d*d != disc or (p+d) % 2:
        return []
    roots = [lo, (-p-d)//2, (-p+d)//2]
    return roots if len(set(roots)) == 3 and all(f(r) == 0 for r in roots) else []


def splitting(g, generators):
    n = len(g)
    cs = commutant(generators)
    if len(cs) != 3:
        return []
    one = eye(n)
    for t in range(7):
        z = combine(combine(cs[0], cs[1], 1, t), cs[2], 1, t*t)
        square = mul(z, z)
        powers = [one, z, square, mul(square, z)]
        rels = kernel(zip(*(flat(u) for u in powers)), 4)
        if len(rels) != 1 or abs(rels[0][-1]) != 1:
            continue
        c, b, a, h = rels[0]
        roots = cubic_roots(h*a, h*b, h*c, max(sum(map(abs, r)) for r in z))
        if not roots:
            continue
        p = []
        for r in roots:
            j, k = [u for u in roots if u != r]
            numerator = combine(combine(square, z, 1, -j-k), one, 1, j*k)
            p.append(scale(numerator, Fraction(1, (r-j)*(r-k))))
        if combine(combine(p[0], p[1]), p[2]) != one:
            continue
        if any(mul(e, e) != e or mul(g, e) != mul(transpose(e), g)
               or any(mul(e, a) != mul(a, e) for a in generators) for e in p):
            continue
        ranks = [sum(e[i][i] for i in range(n)) for e in p]
        if sorted(ranks) == [1, 2, n-3]:
            return [e for _, e in sorted(zip(ranks, p), key=lambda item: item[0])]
    return []


def binary_test(e, p):
    """Return U, V, a column u and a row v, or None if the test fails."""
    u4, v4 = scale(e, 4), scale(p, 4)
    if any(x.denominator != 1 for x in flat(u4) + flat(v4)):
        return None
    u4, v4 = ([[int(x) for x in row] for row in a] for a in (u4, v4))

    def mod(r):
        return [x % 2 for x in r]

    def odd(r):
        return any(mod(r))

    u = next((r for r in transpose(u4) if odd(r)), None)
    if u is None:
        return None
    c = mod(next(r for r in u4 if odd(r)))
    if any(mod(r) != [bit*y for y in c] for r, bit in zip(u4, mod(u))):
        return None
    v = next((r for r in v4 if odd(r) and mod(r) != c), None)
    if v is None:
        return None
    # V = u v + w c modulo two. The image of ker(c) is <u>.
    # Rank two amounts to w outside that same line.
    residual = [[(x - a*b) % 2 for x, b in zip(r, v)] for r, a in zip(v4, u)]
    j = c.index(1)
    w = [r[j] for r in residual]
    if not any(w) or w == mod(u) or any(r != [b*y for y in c]
                                       for r, b in zip(residual, w)):
        return None
    if sum(a*b for a, b in zip(u, v)):
        raise ArithmeticError("projector orthogonality failed")
    return {"U": u4, "V": v4, "column": u, "row": v}


def number(s):
    if type(s) is int:
        return s
    if type(s) is str and re.fullmatch(r"-?[0-9]+(?:/[1-9][0-9]*)?", s):
        return Fraction(s)
    raise ValueError("use integer entries or quoted fractions with positive denominators")


def parse(a):
    if type(a) is not list or not a or type(a[0]) is not list or len(a[0]) < 5:
        raise ValueError("expected a nonempty list of matrices of order at least five")
    n = len(a[0])
    out = []
    for m in a:
        if (type(m) is not list or len(m) != n or
                any(type(r) is not list or len(r) != n for r in m)):
            raise ValueError("matrix size mismatch")
        x = [list(map(number, r)) for r in m]
        if x != transpose(x):
            raise ValueError("asymmetric matrix")
        out.append(x)
    return out


def decide(forms):
    n = len(forms[0])
    b = (n - 3)*(n - 2)//2 + 4
    gens, d = jordan(forms)
    ans = {"rank": n, "entry_rank": len(gens), "dimension": d, "bound": b}
    if d < b:
        return dict(ans, status="inconclusive")
    if d > b:
        return dict(ans, status="one", reason="above bound")
    blocks = splitting(forms[0], gens)
    if not blocks:
        return dict(ans, status="one", reason="block test")
    data = binary_test(blocks[0], blocks[1])
    if data is None:
        return dict(ans, status="one", reason="projection test")
    return dict(ans, status="two", certificate=data)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("coefficients", type=Path)
    args = ap.parse_args()
    try:
        forms = parse(json.loads(args.coefficients.read_bytes()))
        print(json.dumps(decide(forms), indent=2))
    except (ValueError, OSError) as exc:
        ap.error(str(exc))


if __name__ == "__main__":
    main()
