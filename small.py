"""Balance on the first three visible shells at 11 and at powers of 5."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from charts import (basis_coordinates, candidates, normals, orbits, profile,
                    roots, rows, symmetries)
from cones import det, dot, gram, shell_faces


def label_rows(k, p):
    def normalize(u):
        t = pow(next(x for x in u if x % p), -1, p)
        return tuple(t*x % p for x in u)
    return orbits(rows(k, p), lambda u: [normalize(w) for w in symmetries(k, u, True)])


def lifts(k, u):
    # Lift a projective mod-5 row to mod 25, keeping its first unit pivot 1.
    for w in product(range(5), repeat=4):
        if w[u.index(1)]:
            continue
        a = tuple(x+5*y for x, y in zip(u, w))
        yield a+(-sum(a) % 25,) if k == 'A' else a


def balanced(u, shell, mode):
    m = 11 if mode == '11' else 25
    def tag(t):
        return min(t % m, (-t) % m)
    counts = Counter(tag(dot(u, v)) for v in shell)
    if mode == 'higher':
        return all(n % 5 == 0 for n in counts.values())
    multiplier = 2 if mode == '11' else 6
    return all(n == counts[tag(multiplier*t)] for t, n in counts.items())


def congruence(vectors, G):
    return tuple(tuple(sum(x*dot(row, w) for x, row in zip(v, G)) for w in vectors)
                 for v in vectors)


def aggregate(k, first, u, face):
    # The oriented sum in each residue is canonical even if two lines
    # have that residue. This removes the need for stored map witnesses.
    def total(j):
        return tuple(map(sum, zip(*(tuple(sign*x for x in basis_coordinates(k, v))
                                    for v in first for sign in (1, -1)
                                    if (sign*dot(v, u)-j) % 11 == 0))))
    W = [total(j) for j in range(1, 6)]
    Y = [total(2*j) for j in range(1, 6)]
    if abs(det(W[:4])) != 1 or abs(det(Y[:4])) != 1:
        return False
    for r in face:
        G = gram(normals(k), r[1:])
        if congruence(W, G) != congruence(Y, G):
            return False
    return True


def common_parity(label, b, c, d):
    if not (0 <= b <= min(c, d) and c+d == 3*b):
        return False
    def tag(v):
        t = dot(label, v) % 11
        return min(t, 11-t)
    five = [(2, 0, 0)] + [(1, x, y) for x, y in product((1, -1), repeat=2)]
    return (sorted(map(tag, five)) == [1, 2, 3, 4, 5]
            and tag((0, 2, 0)) != 0 and tag((0, 0, 2)) != 0)


def line_case(k, u, face):
    """Verify the whole-region hypotheses for the parallel line argument."""
    if k == 'A':
        if u != (0, 1, 2, 3, 5):
            return False
        active = [i for i in range(4) if any(r[i+1] for r in face)]
        if len(active) != 1:
            return False
        leaf = active[0]+1
        forms = (tuple(int(j == 0)-int(j == leaf) for j in range(4)),
                 (0, 1, -1, 1), (0, 1, 1, -1), (0, 1, -1, -1))
        assert abs(det(forms)) == 4
        label = (2, 7, 3)
        assert tuple(dot((0, *label), t) % 11 for t in zip(*forms)) == u[:4]
        for r in face:
            a, p, q = r[leaf], r[5], r[7]
            b, c, d = p+q, p+2*q, 2*p+q
            G = gram(normals(k), r[1:])
            if gram(forms, (2*a, b, c, d)) != tuple(tuple(2*x for x in t) for t in G):
                return False
            assert a >= 0 and common_parity(label, b, c, d)
        return 'leaf'
    if u != (0, 1, 2, 4):
        return False
    for h, i, s in product((1, 3), (1, 2, 3), (1, -1)):
        if h == 3 and i != 1:
            continue
        linear = (h, *(s*int(j == i) for j in (1, 2, 3)))
        for r in face:
            G = gram(roots(k), r[1:])
            a = Fraction(G[0][0], h*h)
            H = tuple(tuple(x-a*y*z for x, z in zip(t, linear)) for t, y in zip(G, linear))
            if any(H[j][l] for j, l in combinations(range(4), 2)):
                break
            if not common_parity(u[1:], H[1][1], H[2][2], H[3][3]):
                break
            assert H[0][0] == 0 and a >= 0
        else:
            return 'shear' if h == 3 else 'split'
    return False


def check(k, mode):
    p = 11 if mode == '11' else 5
    totals = Counter()

    def walk(row, marks, seen):
        level = len(seen)+1
        vs = candidates(k, p, row, seen)
        old = [[profile(k, v) for v in shell] for shell in seen]
        for ids, face in shell_faces(normals(k), old, [profile(k, v) for v in vs]):
            shell = [vs[i] for i in ids]
            good = [u for u in marks if balanced(u, shell, mode)]
            if not good:
                continue
            totals['sets '+str(level)] += 1
            totals['marks '+str(level)] += len(good)
            assert level <= 2, (k, mode, row, shell, 'balanced third shell')
            if level == 2 and mode == '11':
                if aggregate(k, seen[0], row, face):
                    totals['map'] += 1
                    continue
                case = line_case(k, row, face)
                if case:
                    totals[case] += 1
                    continue
            if level == 2:
                totals['third test'] += 1
            walk(row, good, seen+[shell])

    for row, size in label_rows(k, p):
        totals['row orbits'] += 1
        totals['rows'] += size
        marks = [row] if p == 11 else list(lifts(k, row))
        assert len(marks) == (1 if p == 11 else 125)
        walk(row, marks, [])
    assert totals['rows'] == 1+p+p**2+p**3
    return dict(totals)
