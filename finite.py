"""Explicit finite-length witnesses for the dimension paper (standard library).

Run python -I -B finite.py for the checks or add --json for the actual Grams.
Only small input sets are checked here. The proof avoids generating the entire
list of lengths through the large sufficient cutoff.
"""
import argparse
from fractions import Fraction as F
from itertools import combinations, product
import json
from math import isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rigidity import combine, eye, flat, positive_inverse, scale
from examples import blocks, check, lift, pull


def prime(n, r):
    p = max(r*r, isqrt(16*r*r*n))+1
    while any(p % j == 0 for j in range(2, isqrt(p)+1)):
        p += 1
    return p


def positions(tags):
    return [(i, j) for i, a in enumerate(tags)
            for j, b in enumerate(tags) if i <= j and a == b]


def construct(tags, r, extra):
    """The digit construction, using upper triangle row order within the list."""
    n = len(tags)
    p = prime(n, r)
    R = 4*r*r*p*p
    D = 4*p*R
    b = 32*n*n*D
    coords = positions(tags)
    top = b**(len(coords)+1)
    C = 6*top
    E = [[0]*n for _ in tags]
    for k, (i, j) in enumerate(coords, 1):
        E[i][j] = E[j][i] = b**k
    G = combine(combine(eye(n), E, 8*top, 2), extra)
    check(all(extra[i][j] == 0 or (tags[i] == tags[j] and
              abs(extra[i][j]) <= 1 and (4*extra[i][j]).denominator == 1)
              for i in range(n) for j in range(n)), "allowed perturbation")
    check(r*r < p and 16*n*r*r < p*p and b > max(4*n*n*D, 16*D))
    for i in range(n):
        radius = sum(abs(G[i][j]) for j in range(n) if i != j)
        check(C <= G[i][i]-radius <= G[i][i]+radius <= 2*C)
    return G, p, R, D, b, C


def signed_digit(t, b):
    # The small tested digits have magnitude strictly less than b/2.
    hi, lo = divmod(t, b)
    if 2*lo > b:
        hi, lo = hi+1, lo-b
    return hi, lo


def decode(tags, b, extra, length):
    """Recover an integral candidate for F from an exact represented length."""
    t = 4*length
    check(t.denominator == 1)
    t, zero = signed_digit(int(t), b)
    out = [[0]*len(tags) for _ in tags]
    for i, j in positions(tags):
        t, digit = signed_digit(t, b)
        d = 8 if i == j else 16
        check(digit % d == 0, "digit", digit)
        out[i][j] = out[j][i] = digit//d
    check(t == 32*sum(row[i] for i, row in enumerate(out)), "leading digit")
    check(zero == 4*sum(x*y for x, y in zip(flat(extra), flat(out))))
    return out


def form(g, x):
    return sum(a*b*c for a, row in zip(x, g) for b, c in zip(row, x))


def profile(tags, x):
    return [[u*v if a == b else 0 for u, a in zip(x, tags)]
            for v, b in zip(x, tags)]


def test_shifts(tags, r, extra, g, p, b, H):
    """Actual shifts in the two models, including the large tests."""
    n = len(tags)
    e = eye(n)
    shifts = [[0]*n] + [[j*x for x in v] for v in e for j in [-p, -1, 1, p]]
    for v, w in combinations(e, 2):
        for a, c in product([-1, 1], repeat=2):
            shifts.append([a*x+c*y for x, y in zip(v, w)])
    total = 0
    for s in [1, -1]:
        for x, y, z in product(range(4), repeat=3):
            if (x-z) % 2:
                continue
            v = [x, y, z, (x+z+s*y) % 4, z] + [1]*(n-5)
            v = [k-4 if k > 2 else k for k in v]
            for w in shifts:
                a = [u+r*t for u, t in zip(v, w)]
                length = form(g, a)
                check(0 <= length <= H)
                check(decode(tags, b, extra, length) == profile(tags, a))
                total += 1
    return total


def json_matrix(a):
    return [[int(x) if x.denominator == 1 else str(x) for x in row] for row in a]


def witness(n, odd, test=True):
    tags = blocks(n)
    r = 4
    extra = [[0]*n for _ in range(n)]
    if odd:
        extra = eye(n)
        extra[0][0] = F(1, 4)
        extra[1][2] = extra[2][1] = F(-1, 4)
        extra[2][2] = F(3, 4)
        extra[3][4] = extra[4][3] = F(1, 4)
    g, p, R, D, b, C = construct(tags, r, extra)
    H = R*C
    q, q2 = [pull(g, lift(n, s)) for s in [1, -1]]
    for m in [q, q2]:
        positive_inverse(m)
    check(all(x.denominator == 1 for x in flat(q)))
    check(q[0][0] % 2 == int(odd))
    defect = [(i,j) for i,row in enumerate(q2) for j,v in enumerate(row)
              if v.denominator != 1]
    check(defect == ([(1,2),(2,1)] if odd else []))
    if odd:
        check(q2[1][2].denominator == 2)
    shifts = test_shifts(tags, r, extra, g, p, b, H) if test else 0
    return dict(dimension=n, parity=int(odd), r=r, p=p, R=R, D0=D, b=b,
                C=C, H=H, ambient=json_matrix(g), first=json_matrix(q),
                second=json_matrix(q2), tested_shifts=shifts)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dimension", type=int, default=5)
    ap.add_argument("--json", action="store_true", help="print both pairs as JSON")
    args = ap.parse_args()
    if args.dimension < 5:
        ap.error("the dimension must be at least five")
    results = [witness(args.dimension, odd) for odd in (False, True)]
    if args.dimension == 5:
        expected = json.loads((HERE/"examples"/"finite5.json").read_bytes())
        check(results == expected, "rank-five data")
    # Python limits decimal conversion by default. Only the locally generated
    # integers below need an enlarged output limit for high ranks.
    if hasattr(sys, "set_int_max_str_digits") and sys.get_int_max_str_digits():
        size = max(case["H"].bit_length() for case in results)
        sys.set_int_max_str_digits(max(sys.get_int_max_str_digits(), size))
    if args.json:
        print(json.dumps(results, indent=2))
        return
    for case in results:
        print("Rank", case["dimension"], "parity", case["parity"],
              "p", case["p"], "base", case["b"], "shifts", case["tested_shifts"])
    print("Sufficient squared length", results[0]["H"])
    print("PASS")


if __name__ == "__main__":
    main()
