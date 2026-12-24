"""Uniform finite test for every prime p = 1 mod 5 larger than 11."""
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import gcd, isqrt
from charts import basis_coordinates, canonical, layer, normals, orbits, profile, rows, symmetries
from cones import det, dot, shell_faces


def norm(c):
    """Product of the values of sum c_i X^i at the four primitive fifth roots."""
    a, b, d = (sum(x*c[(i+j) % 5] for i, x in enumerate(c)) for j in range(3))
    return (a-d)**2 - (a-d)*(b-d) - (b-d)**2


@cache
def primes(n):
    assert n > 0
    return [p for p in range(31, n+1, 10)
            if n % p == 0 and all(p % t for t in range(2, isqrt(p)+1))]


@cache
def possible(relations):
    """Necessary primes for one orbit. A 0 means no prime is excluded.

    Fix the first label to 1 and name the signed second label z.
    The last three are signed permutations of z^2,z^3,z^4.
    """
    result = set()
    for order in permutations((2, 3, 4)):
        for signs in product((1, -1), repeat=4):
            coeffs = []
            g = 0
            for r in relations:
                c = [r[0], 0, 0, 0, 0]
                for h, j, s in zip((1, *order), range(1, 5), signs):
                    c[h] = s*r[j]
                coeffs.append(c)
                g = gcd(g, norm(c))
                if g == 1:
                    break
            if not g:
                assert all(len(set(c)) == 1 for c in coeffs)
                result.add(0)
            elif g > 1:
                for p in primes(g):
                    for z in range(2, p):
                        if pow(z, 5, p) == 1 and all(
                            sum(x*z**j for j, x in enumerate(c)) % p == 0 for c in coeffs
                        ):
                            result.add(p)
    return frozenset(result)


def relations_for(vectors):
    """Complete independent rows to a basis of the rational span of the chart.

    Each rejected live row gives a determinant identity. Zero rows must
    be included first. Rows used only to complete the basis have zero
    coefficients in these dependencies.
    """
    ids = range(len(vectors))
    minors = {a: det([vectors[i] for i in a]) for a in combinations(ids, 4)}
    bound = max(map(abs, minors.values()))
    assert 0 < bound < 11
    bases = [a for a in minors if minors[a]]
    containing = [sum(1 << j for j, a in enumerate(bases) if i in a) for i in ids]

    def signed(b):
        inversions = sum(i > j for i, j in combinations(b, 2))
        return (-1)**inversions * minors[tuple(sorted(b))]

    def relations(zero, five):
        basis, dependent = [], []
        choices = (1 << len(bases))-1
        for i in zero + five:
            if choices & containing[i]:
                choices &= containing[i]
                basis.append(i)
            elif i in five:
                dependent.append(i)
        extension = bases[(choices & -choices).bit_length()-1]
        basis.extend(i for i in extension if i not in basis)
        volume = signed(basis)
        res = []
        for i in dependent:
            c = [0]*len(vectors)
            c[i] = volume
            for j, index in enumerate(basis):
                c[index] = -signed(basis[:j]+[i]+basis[j+1:])
            assert all(sum(c[t]*v[k] for t, v in enumerate(vectors)) == 0 for k in range(4))
            assert all(x == 0 or t in zero + five for t, x in enumerate(c))
            row = [c[j] for j in five]
            factor = gcd(*row)
            assert 1 <= factor <= bound
            if next(x for x in row if x) < 0:
                factor = -factor
            res.append(tuple(x//factor for x in row))
        assert res
        return tuple(res), abs(volume)
    return relations, bound


def first_shell(k):
    rays = list(layer(k, 1))
    rels, bound = relations_for([basis_coordinates(k, v) for v in rays])
    zeros = {tuple(i for i, v in enumerate(rays) if dot(v, u) % 31 == 0)
             for u in rows(k, 31)}
    permutations_of_rays = list(zip(*[
        [rays.index(canonical(k, w)) for w in symmetries(k, v)] for v in rays
    ]))
    for perm in permutations_of_rays:
        assert sorted(perm) == list(range(len(rays)))

    def neighbours(zero):
        for perm in permutations_of_rays:
            yield tuple(sorted(perm[i] for i in zero))

    totals = Counter()
    for zero, size in orbits(zeros, neighbours):
        totals['zero patterns'] += size
        totals['representatives'] += 1
        live = [i for i in range(len(rays)) if i not in zero]
        profiles = [profile(k, rays[i]) for i in live]
        for face, _ in shell_faces(normals(k), [], profiles):
            m = tuple(live[i] for i in face)
            totals['size '+str(len(m))] += 1
            assert len(m) in (5, 10)
            accepted = set()
            for five in combinations(m, 5):
                totals['subsets'] += 1
                c, index = rels(zero, five)
                ps = possible(c)
                if not ps:
                    continue
                accepted.add(frozenset(five))
                if zero:
                    totals['exceptional subsets'] += 1
                    assert ps == {31, 41}
                else:
                    # For every actual assignment the oriented relation
                    # has equal coefficients, so its superbase sums to zero.
                    assert ps == {0} and index == 1 and len(c) == 1
                    assert all(abs(x) == 1 for x in c[0])
                    totals['superbases'] += 1
            if zero:
                assert not any(len(m) == 5 or set(m)-s in accepted for s in accepted)
            elif accepted:
                totals['surviving sets'] += 1
    return dict(minor=bound, **totals)


def check_cycle():
    # A collision of the cycle and diagonal pair-label orbits would
    # give a primitive root of X^5-1 annihilating one of ten polynomials.
    values = []
    for i in range(5):
        for sign in (1, -1):
            c = [1, 0, 1, 0, 0]
            c[i] += sign
            c[(i+1) % 5] += sign
            n = norm(c)
            assert n and not primes(n)
            values.append(n)
    return sorted(values)
