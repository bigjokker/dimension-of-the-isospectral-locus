"""Three thresholds for the flat five-tori of determinant 165.

Count antipodal pairs. All stored matrices are twice ordinary Grams.
This is an independent standard-library program. No algebra system or
library for lattices is used. Use --json to see all congruences, including the interval maps.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import isqrt
from functools import lru_cache
import argparse
import json


PLUS = ((10, 4, 10, 16, 4), (4, 4, 4, 8, 2), (10, 4, 14, 18, 12),
        (16, 8, 18, 32, 8), (4, 2, 12, 8, 32))
MINUS = ((10, -4, 10, 16, 4), (-4, 4, -5, -8, -2), (10, -5, 14, 18, 12),
         (16, -8, 18, 32, 8), (4, -2, 12, 8, 32))
TARGET = (0, 0, 2, 3, 4, 8, 4, 6, 12, 11, 17)


def check(ok, *reason):
    if not ok:
        raise ArithmeticError(reason)


def gram(sign):
    # Start in ambient coordinates X,b,c,u,v and use the printed model basis.
    base = ((2,0,1,0,0), (0,1,0,0,0), (0,0,1,0,0), (2,sign,2,4,0), (0,0,1,0,4))
    four = ((1,0,0,0,0), (0,4,-1,0,0), (0,-1,3,0,0), (0,0,0,4,1), (0,0,0,1,4))
    a = pull(four, list(zip(*base)))
    check(all(v % 2 == 0 for row in a for v in row))
    return tuple(tuple(v//2 for v in row) for row in a)


def inner(a, x, y):
    return sum(c*d*t for c, row in zip(x, a) for d, t in zip(y, row))


def pull(a, columns):
    return tuple(tuple(inner(a, x, y) for y in columns) for x in columns)


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**i * t * det([row[:i]+row[i+1:] for row in a[1:]])
               for i, t in enumerate(a[0]) if t)


def ball(a, bound):
    """Zero and one of each pair, last nonzero coordinate positive.

    Complete the first square. For u the tail of x, the identity is
    p a[x] = (p*x0+w*u)^2 + (p*C-w^t*w)[u]. Use scaled integer bounds.
    """
    p = a[0][0]
    check(p > 0, "positive pivot")
    if len(a) == 1:
        for k in range(isqrt(bound//p)+1):
            yield p*k*k, (k,)
        return
    w = a[0][1:]
    b = [[p*z-x*y for z, y in zip(row[1:], w)] for row, x in zip(a[1:], w)]
    for v, tail in ball(b, p*bound):
        shift = sum(x*y for x, y in zip(w, tail))
        r = isqrt(p*bound-v)
        first = -((r+shift)//p) if v else 0
        for k in range(first, (r-shift)//p+1):
            value = (k*p+shift)**2 + v
            check(value % p == 0)
            yield value//p, (k,)+tail


def counts(a):
    c = Counter(v//2 for v, _ in ball(a, 20) if v)
    return tuple(c[i] for i in range(11))


def prefix(a):
    """Necessary counts below 9 plus the greedy minimum inequalities."""
    used = [0]*11
    for v, x in ball(a, 20):
        if not v:
            continue
        check(v % 2 == 0, "expected integer squared lengths")
        m = v//2
        used[m] += 1
        if m < 9 and used[m] > TARGET[m]:
            return None
        j = max(i for i, k in enumerate(x) if k)
        if v < a[j][j]:
            return None
    return tuple(used)


def signed_permutations(a):
    n = len(a)
    pairs = list(combinations(range(n), 2))
    for p in permutations(range(n)):
        if any(a[i][i] != a[j][j] for i, j in enumerate(p)):
            continue
        for s in product((1,-1), repeat=n):
            if all(s[i]*s[j]*a[p[i]][p[j]] == a[i][j] for i,j in pairs):
                yield tuple(zip(p, s))


# H = 2G. The only nontrivial intervals have one of these old corners.
K7 = ((4,-1,-1,-1), (-1,4,0,0), (-1,0,6,-2), (-1,0,-2,6))
K8 = ((4,0,-2,0), (0,4,0,0), (-2,0,6,-2), (0,0,-2,6))


def unusual(a, d):
    """Check the exact hypotheses of the layer-rounding argument."""
    check(d in (7,8) and len(a) == 4)
    check([a[i][i] for i in range(4)] == [4,4,6,6])
    # A sign change may be needed in the unreduced replay.
    check(any(all(s[i]*s[j]*a[i][j] <= 0 for i,j in combinations(range(4),2))
              for s in product((1,-1), repeat=4)), "obtuse signs", a)
    check(all(2*r[i] >= sum(map(abs,r)) for i,r in enumerate(a)), "dominance", a)
    if d == 8:
        # Every nonzero off-diagonal edge is on this path.
        edges = {frozenset((i,j)) for i,j in combinations(range(4),2) if a[i][j]}
        check(any(edges <= {frozenset(e) for e in zip(p,p[1:])}
                  for p in permutations(range(4))))


def search(reduce_signs=True):
    # The proof that these ranges are exhaustive for real rivals,
    # including the fractional last row, precedes the finite table.
    first = ((4,),)
    states = [(first, prefix(first))]
    log, unusual_nodes = [], []
    for n in range(2, 6):
        proposals = kept = 0
        work = []
        for a, used in states:
            d = next((i for i in range(2,9) if TARGET[i] > used[i]), None)
            check(d is not None and d >= a[-1][-1]//2)
            lengths = [row[i]//2 for i, row in enumerate(a)]
            # Strict covering bound in each proposed dimension.
            check(sum(lengths)+d < 4*d, "saturation", a, d)
            if lengths[-1]+d > 9:
                unusual(a, d)
                unusual_nodes.append((a,d))
            group = list(signed_permutations(a)) if reduce_signs and n<5 else []
            for row in product(*(range(-k,k+1) for k in lengths)):
                proposals += 1
                if any(tuple(e*row[i] for i,e in g) < row for g in group):
                    continue
                kept += 1
                b = tuple(x+(u,) for x, u in zip(a, row))+(row+(2*d,),)
                if det(b) <= 0:
                    continue
                v = prefix(b)
                if v is None or (n == 5 and (v[:9] != TARGET[:9] or v[9]<1)):
                    continue
                work.append((b,v))
        states = work
        log.append([n, proposals, kept, len(work)])
    return states, log, unusual_nodes


@lru_cache(maxsize=None)
def transport(g, a, h=None, b=None):
    """Find one explicit congruence from the model to the given Gram."""
    max_norm = max(a[j][j] for j in range(5))
    bank = list(ball(g, max_norm))
    def extend(cols):
        j = len(cols)
        if j == 5:
            check(abs(det(cols)) == 1 and pull(g, cols) == a, "basis")
            return tuple(zip(*cols))
        for v, z in bank:
            if v != a[j][j]:
                continue
            for x in (z, tuple(-u for u in z)):
                if h is not None and any(inner(h,x,y) != b[i][j] for i,y in enumerate(cols+[x])):
                    continue
                if all(inner(g, x, y) == a[i][j] for i,y in enumerate(cols)):
                    result = extend(cols+[x])
                    if result is not None:
                        return result
        return None
    return extend([])





def model(d, k):
    a = K7 if d == 7 else K8
    return tuple(x+(v,) for x,v in zip(a,k)) + (tuple(k)+(2*d,),)


def line(d, t):
    if d == 7:
        return model(7, (-1,-1,t-1,2))
    return model(8, (-2,-2,-1,t))


def signed_record(a):
    """All pairs recorded with last nonzero coordinate positive."""
    return {z: v//2 for v,z in ball(a,18) if v}


def name(a):
    c = counts(a)
    if det(a) == 5280:
        return 'plus' if all(x%2 == 0 for r in a for x in r) else 'minus'
    return str(det(a))+'-'+str(c[9])


def catalogue():
    # Each entry gives d, four couplings, det(2G), and pair counts at 9,10.
    table = (
        (7,( 0,-1, 1, 2),5194,14,14),
        (7,(-1, 0,-2, 0),5224,13,15),
        (7,(-1, 1, 1, 2),5226,12,18),
        (7,(-1, 0,-2, 2),5280,11,17),
        (8,(-2,-2, 0,-2),5280,11,17),
        (8,(-1,-2,-2,-1),5296,11,15),
        (7,(-1, 1,-2, 1),5306,10,18),
        (7,(-1,-1,-1, 2),5306,11,16),
        (7,(-1,-1, 0, 2),5336, 9,20),
        (8,(-2,-2,-1, 0),5440, 7,17),
        (8,(-2,-2,-1, 1),5488, 5,23),
        (8,(-2,-2,-1, 2),5376, 9,17),
    )
    reps = {}
    for d,k,delta,nine,ten in table:
        a = model(d,k)
        check(det(a)==delta and counts(a)==TARGET[:9]+(nine,ten), "table", a)
        reps[name(a)] = a
    check(len(reps)==12)
    for label,g in [('plus',PLUS), ('minus',MINUS)]:
        check(transport(g,reps[label]) is not None, label)
        reps[label] = g
    return reps


def interval_data():
    # Endpoint classes, multiplicities of the first moving directions,
    # determinant polynomials and a one-step extension below the first interval.
    for d, const, linear, quad, fixed, na, nb in [
        (7,5306,116,-86,8,3,1), (8,5440,128,-80,5,2,4)
    ]:
        length = d-6
        a, b = line(d,0), line(d,length)
        for t in range(3):
            check(det(line(d,t)) == const + linear*t + quad*t*t)
        for g,h,number in ((a,b,na),(b,a,nb)):
            tick = Counter(inner(h,x,x)//2 for v,x in ball(g,18) if v==18)
            check(tick == {9:fixed, 9+length:number})
    a, b = line(7,-1), line(7,0)
    check(det(a) == 5104 and det(b) == 5306)
    lhs, rhs = signed_record(a), signed_record(b)
    for x in lhs.keys() | rhs.keys():
        if min(lhs.get(x,10),rhs.get(x,10)) < 8:
            check(lhs[x] == rhs[x])
    check(sum(lhs[x] == rhs[x] == 8 for x in lhs.keys() & rhs.keys()) == 12)


def checked_map(g,a,h=None,b=None):
    m = transport(g,a,h,b)
    check(m is not None and abs(det(m))==1, "missing map", g,a)
    check(pull(g,list(zip(*m))) == a)
    if h is not None:
        check(pull(h,list(zip(*m))) == b)
    return m


def run(reduce_signs=True):
    check(gram(1) == PLUS and gram(-1) == MINUS)
    check(det(PLUS) == det(MINUS) == 32*165)
    check(counts(PLUS) == counts(MINUS) == TARGET)
    reps = catalogue()
    interval_data()
    states, log, nodes = search(reduce_signs)
    groups, seen, integral, lines = defaultdict(list), set(), [], []
    for a, v in states:
        label = name(a)
        m = checked_map(reps[label],a)
        integral.append(dict(gram2=a,reference=label,matrix=m))
        seen.add(label)
        d = a[-1][-1]//2
        if d in (7,8):
            low = tuple(sorted((x,v) for x,v in signed_record(a).items() if v<9))
            old = tuple(r[:-1] for r in a[:-1])
            groups[old,d,low].append(a)
    check(seen == set(reps))
    sizes = sorted(Counter(map(len,groups.values())).items())
    for (old,d,low),pool in groups.items():
        if len(pool) == 1:
            continue
        start, stop = line(d,0), line(d,d-6)
        a, b = sorted(pool,key=det)[:2]
        if d == 8:
            a, b = b, a
        check(len(pool)==d-5)
        if d == 8:
            c = max(pool,key=det)
            check(all(2*z==x+y for u,v,w in zip(a,b,c) for x,y,z in zip(u,v,w)))
        m = checked_map(start,a,stop,b)
        lines.append(dict(d=d,start=a,stop=b,matrix=m))
    if reduce_signs:
        check(log == [[2,5,3,2],[3,50,15,10],[4,1750,628,22],[5,31150,31150,172]])
        check(len(nodes)==5 and sizes==[(1,92),(2,4),(3,24)])
    return dict(stages=log, exceptional=nodes, group_sizes=sizes,
                classes=sorted(seen), integral=integral, intervals=lines)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--json', action='store_true', help='show all integral congruences')
    ap.add_argument('--no-reduction', action='store_true', help='omit signed permutations')
    args = ap.parse_args()
    data = run(not args.no_reduction)
    if args.json:
        print(json.dumps(data, indent=2))
        return
    print('Rank, proposed, tested, retained')
    for row in data['stages']:
        print(*row)
    print('Fractional-row checks',len(data['exceptional']))
    print('Group sizes and frequencies',data['group_sizes'])
    print('Integral rows and classes',len(data['integral']),len(data['classes']))
    print('Intervals by final minimum',sorted(Counter(s['d'] for s in data['intervals']).items()))
    print('PASS')


if __name__ == '__main__':
    main()
