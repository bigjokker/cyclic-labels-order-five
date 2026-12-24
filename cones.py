"""Exact intersections of a nonnegative orthant with homogeneous halfspaces.

Only Python integers are used. The leading coordinate is the new shell level.
Zero there is allowed on a generating ray, never at the representative point.
"""
from math import gcd


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b, strict=True))


def axes(n):
    return [tuple(int(i == j) for i in range(n)) for j in range(n)]


def bits(m):
    while m:
        low = m & -m
        yield low.bit_length()-1
        m -= low


def generators(dimension, equations, inequalities):
    """Incremental double description, with the combinatorial edge criterion."""
    # used[r] lists inequalities that are strict at r. In the initial
    # orthant exactly one coordinate inequality is strict on each axis.
    used = {r: 1 << i for i, r in enumerate(axes(dimension))}
    for step, row in enumerate(equations + inequalities, dimension):
        equation = step < dimension + len(equations)
        val = {r: dot(r, row) for r in used}
        pos = [r for r in used if val[r] > 0]
        neg = [r for r in used if val[r] < 0]
        new = {r: mask for r, mask in used.items() if val[r] == 0}
        if not equation:
            for r in pos:
                new[r] = used[r] | (1 << step)
        if pos and neg:
            # zero[j] is the bit set of old rays on the j-th hyperplane.
            all_rays = (1 << len(used))-1
            zero = [all_rays] * step
            for i, flags in enumerate(used.values()):
                for j in bits(flags):
                    zero[j] ^= 1 << i
            # A face of dimension two needs at least dimension-2 equations.
            for p in pos:
                for n in neg:
                    flags = used[p] | used[n]
                    if step - flags.bit_count() < dimension - 2:
                        continue
                    tight = (1 << step)-1-flags
                    on_face = all_rays
                    while tight:
                        bit = tight & -tight
                        on_face &= zero[bit.bit_length()-1]
                        tight -= bit
                        if on_face.bit_count() == 2:
                            break
                    if on_face.bit_count() != 2:
                        continue
                    r = tuple(val[p]*y-val[n]*x for x, y in zip(p, n))
                    factor = gcd(*r)
                    new[tuple(x//factor for x in r)] = flags
        used = new
    return tuple(sorted(used))


def det(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**i * x * det([r[:i]+r[i+1:] for r in rows[1:]])
               for i, x in enumerate(rows[0]) if x)


def gram(normals, weights):
    return tuple(tuple(sum(w*v[i]*v[j] for w, v in zip(weights, normals, strict=True))
                       for j in range(4)) for i in range(4))


def shell_faces(normals, old, candidates):
    """Yield contact indices and all generators of their closed region.

    old is a list of shells of squared evaluation profiles. Some regions
    may be unnecessary. A genuine next shell of size divisible by five
    always appears. The proof only uses this direction.
    """
    if len(candidates) < 5:
        return
    eq = [(0, *sub(q, shell[0])) for shell in old for q in shell[1:]]
    levels = [shell[0] for shell in old]
    ineq = [(0, *sub(b, a)) for a, b in zip(levels, levels[1:])]
    if levels:
        ineq.append((1, *(-x for x in levels[-1])))
    ineq.extend((-1, *q) for q in candidates)
    rays = generators(1+len(normals), eq, ineq)
    contacts = {r: sum(1 << i for i, q in enumerate(candidates)
                       if dot(q, r[1:]) == r[0]) for r in rays}
    sets = {s for r, s in contacts.items() if r[0] and s.bit_count() >= 5}
    for mask in set(contacts.values()):
        sets.update(t & mask for t in list(sets) if (t & mask).bit_count() >= 5)
    # A sum of all compatible rays realizes all simultaneously possible
    # strict inequalities. Their kernels intersect because they are PSD.
    ranks = {}
    for s in sorted(sets):
        if s.bit_count() % 5:
            continue
        face = tuple(r for r in rays if contacts[r] & s == s)
        height, *w = map(sum, zip(*face))
        values = [0] + [dot(w, q) for q in levels] + [height]
        if any(a >= b for a, b in zip(values, values[1:])):
            continue
        support = tuple(int(x > 0) for x in w)
        if support not in ranks:
            ranks[support] = det(gram(normals, support)) > 0
        if not ranks[support]:
            continue
        assert all((dot(q, w) == height) == bool(s & (1 << i))
                   for i, q in enumerate(candidates))
        yield tuple(bits(s)), face
