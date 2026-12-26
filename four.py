"""Check the finite calculation for the nine-dimensional family in rank six.

The last coordinates in higher ranks are unrestricted. Global signs change
whole blocks. This file uses labelled integer vectors, without orbit reduction.
"""
from collections import Counter
from itertools import product


def member(i, j, point):
    x, y, z, t, u, v = point
    return ((x - z) % 2 == (y - t) % 2 == 0
            and (u - z - t - (i-1)*y) % 4 == 0
            and (v - j*y - z + x) % 4 == 0)


def move(point, signs):
    return tuple((v * signs[k // 2]) % 4 for k, v in enumerate(point))


def crossing():
    # Work on the first five coordinates of each lattice. The rest are free.
    def member5(e, p):
        x, b, c, u, v = p
        return (x-c) % 2 == (u-x-c-e*b) % 4 == (v-c) % 4 == 0

    def change(e, p):
        x, b, c, u, v = p
        return b, x, (x+c-b) % 4, (-e*v) % 4, (-e*u) % 4

    def finer_signs(p, a, h, k):
        x, b, c, u, v = p
        return (a*x) % 4, (h*b) % 4, (h*b+k*(c-b)) % 4, u, v

    sets = []
    for e in (1, -1):
        group = {p for p in product(range(4), repeat=5) if member5(e, p)}
        if len(group) != 32 or {change(e, p) for p in group} != group:
            raise ArithmeticError("Change of coordinates failed")
        sets.append(group)
    for s in product((1, -1), repeat=3):
        if {finer_signs(p, *s) for p in sets[0]} == sets[1]:
            raise ArithmeticError("Unexpected simultaneous exchange")
    print("Crossing", [len(g) for g in sets], "normalized exchanges 0")


def verify():
    crossing()
    labels = list(product((0, 2), (1, 3)))
    signs = list(product((-1, 1), repeat=3))
    residues = list(product(range(4), repeat=6))
    classes = {m: {p for p in residues if member(*m, p)} for m in labels}
    if len(set(map(len, classes.values()))) != 1 or len(classes[labels[0]]) != 64:
        raise ArithmeticError("Wrong index")
    tables = []
    stabilizers = {}
    for label, group in classes.items():
        counter = Counter()
        fixed = set()
        for sign in signs:
            target = {move(p, sign) for p in group}
            counter.update(target)
            for other in labels:
                if target == classes[other]:
                    if label != other:
                        raise ArithmeticError(("Sign map", label, sign, other))
                    fixed.add(sign)
        if fixed != {(-1, -1, -1), (1, 1, 1)}:
            raise ArithmeticError(("Stabilizer", fixed))
        stabilizers[label] = len(fixed)
        tables.append(counter)
    if not all(table == tables[0] for table in tables):
        raise ArithmeticError("Different orbit counts")
    distribution = Counter(tables[0][p] for p in residues)
    if sum(size * count for size, count in distribution.items()) != 8 * 64:
        raise ArithmeticError("Total multiplicity")
    print("Residues", len(residues), "per member", len(classes[labels[0]]))
    print("Sign counts and frequencies", sorted(distribution.items()))
    print("Different sign classes", len(classes), "stabilizer sizes", list(stabilizers.values()))
    print("PASS")


if __name__ == "__main__":
    verify()
