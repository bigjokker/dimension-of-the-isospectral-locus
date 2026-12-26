"""Exact examples for the dimension theorem. Run with python -I -B examples.py."""
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rigidity import combine, decide, eye, flat, mul, parse, positive_inverse
from rigidity import transpose


def check(value, *info):
    if not value:
        raise ArithmeticError(info)


def lift(n, s=1):
    # From coordinates (x,b,c,y,w,z) to X | b,c | u,v,z
    a = eye(n)
    a[0][:5] = [2, 0, 1, 0, 0]
    a[3][:5] = [2, s, 2, 4, 0]
    a[4][:5] = [0, 0, 1, 0, 4]
    return a


def blocks(n):
    return [0, 1, 1] + [2]*(n-3)


def family(n, s=1, joined=False):
    tag = blocks(n)
    forms = [eye(n), [[(i+1)*x for x in row] for i, row in enumerate(eye(n))],
             [[int(joined or a == b) for a in tag] for b in tag]]
    return [pull(q, lift(n, s)) for q in forms]


def pull(q, a):
    return mul(transpose(a), mul(q, a))


def inverse(a):
    return mul(positive_inverse(mul(transpose(a), a)), transpose(a))


def shear(ans):
    u = ans["certificate"]["column"]
    v = ans["certificate"]["row"]
    a = [[F(x*y, 2) for y in v] for x in u]
    check(not any(flat(mul(a, a))), "nilpotent")
    return combine(eye(len(u)), a)


def residue_switch():
    """Two-way check in the ambient integer coordinates before changing basis."""
    def in_lattice(x, b, c, u, v, s):
        return (x-c) % 2 == (v-c) % 4 == (u-x-c-s*b) % 4 == 0

    def switch(x, b, c, u, v):
        if not b % 2:
            return x, b, c, u, v
        if c % 2:
            return -x, b, c, u, v
        return -x, -b, -c, u, v

    count = []
    for s in [1, -1]:
        k = 0
        for x in product(range(4), repeat=5):
            if in_lattice(*x, s):
                y = switch(*x)
                check(in_lattice(*y, -s) and switch(*y) == x, x, s, y)
                k += 1
        count.append(k)
    check(count == [32, 32], count)
    print("Residues in the two directions", *count)


def parity_grams(n):
    a = eye(n)
    a[0][0] = F(1, 4)
    a[1][2] = a[2][1] = F(-1, 4)
    a[2][2] = F(3, 4)
    a[3][4] = a[4][3] = F(1, 4)
    return [pull(a, lift(n, s)) for s in [1, -1]]


def parity_test():
    q, r = parity_grams(5)
    for m in (q, r):
        positive_inverse(m)
    check(q[0][0] == 5 and q[1][4] == 1 and r[1][2] == F(-5, 2))
    a, b = lift(5), lift(5, -1)
    change = mul(inverse(a), b)
    check(pull(q, change) == r)
    check(all(x.denominator == 1 for x in flat(q)))
    check([(i, j) for i, row in enumerate(r) for j, x in enumerate(row)
           if x.denominator == 2] == [(1, 2), (2, 1)])
    print("Parity example, diagonal x and both bc entries", q[0][0], q[1][2], r[1][2])

    # This finite check illustrates the character. The identity in the text
    # proves it for every positive integral point in the rational plane.
    good = 0
    for bits in product(range(2), repeat=7):
        block = [[0]*5 for _ in range(5)]
        for (i, j), bit in zip([(0, 0), (1, 1), (1, 2), (2, 2),
                                 (3, 3), (3, 4), (4, 4)], bits):
            block[i][j] = block[j][i] = 2*int(i == j) + bit
        for k in [0, 1]:
            g, h = combine(pull(block, a), q, 1, k), combine(pull(block, b), r, 1, k)
            check(all(x.denominator == 1 for x in flat(g)))
            check(pull(g, change) == h)
            check(g[1][4] % 2 == g[0][0] % 2 == k)
            ok = all(x.denominator == 1 for x in flat(h))
            check(ok == (k == 0))
            good += int(ok)
    print("Integral second matrices in paired sample", good, "of 256")


def basis_check(n):
    forms = family(n)
    ans = decide(forms)
    b = n*(n+1)//2 - (3*n-7)
    check((ans["entry_rank"], ans["bound"], ans["dimension"], ans["status"])
          == (3, b, b, "two"), n, ans)
    a = shear(ans)

    # A fixed block sign may differ from the displayed representative.
    matched = False
    for signs in product([1, -1], repeat=3):
        s = [[signs[i]*x for x in row] for i, row in zip(blocks(n), eye(n))]
        u = mul(mul(inverse(lift(n, -1)), s), mul(lift(n), a))
        if all(x.denominator == 1 for x in flat(u) + flat(inverse(u))):
            check(all(pull(q, a) == pull(r, u) for q, r in zip(forms, family(n, -1))))
            matched = True
            break
    check(matched, n)
    direct = [pull(q, inverse(lift(n))) for q in forms]
    one = decide(direct)
    check(one["status"] == "one" and one["reason"] == "projection test", one)
    joined = decide(family(n, joined=True))
    check(joined["status"] == "one" and joined["dimension"] == n*(n+1)//2)
    return b, joined["dimension"]


def main():
    residue_switch()
    parity_test()
    for file, forms, status in (
            ("two", family(5), "two"), ("one", family(5, joined=True), "one"),
            ("rational", [parity_grams(5)[0]], "inconclusive")):
        data = parse(json.loads((HERE/"examples"/(file+".json")).read_bytes()))
        check(data == forms and decide(data)["status"] == status, file)
    for n in range(5, 9):
        b, full = basis_check(n)
        print("Rank", n, "two classes at", b, "one at", b, "and", full)
    print("PASS")


if __name__ == "__main__":
    main()
