"""Two perfect cones. Vectors are stored in ambient coordinates, up to sign."""
from functools import cache
from itertools import combinations, product
from cones import axes, dot, sub


def canonical(k, v):
    if k == 'A':
        return min(tuple(x-min(v) for x in v), tuple(max(v)-x for x in v))
    return tuple(v) if next(x for x in v if x) > 0 else tuple(-x for x in v)


def basis_coordinates(k, v):
    if k == 'A':
        return tuple(x-v[-1] for x in v[:4])
    assert all((x-v[3]) % 2 == 0 for x in v)
    return tuple((x-v[3])//2 for x in v[:3])+(v[3],)


def basis(k):
    if k == 'A':
        return [e+(0,) for e in axes(4)]
    return [tuple(2*x for x in e) for e in axes(4)[:3]] + [(1, 1, 1, 1)]


@cache
def roots(k):
    if k == 'A':
        return tuple(sub(a, b) for a, b in combinations(axes(5), 2))
    return tuple(tuple(x+s*y for x, y in zip(a, b))
                 for a, b in combinations(axes(4), 2) for s in (1, -1))


@cache
def normals(k):
    return tuple(tuple(dot(u, e) for e in basis(k)) for u in roots(k))


@cache
def profile(k, v):
    return tuple(dot(v, u)**2 for u in roots(k))


def decompose(k, v):
    if k == 'A':
        return [tuple(int(x >= i) for x in v) for i in range(min(v)+1, max(v)+1)]
    order = sorted(range(4), key=lambda i: -abs(v[i]))
    a, b, c, d = (abs(v[i]) for i in order)
    coeffs = ((a-b)//2, (b-c)//2, (c-d)//2, (c+d)//2)
    rays = ((2, 0, 0, 0), (2, 2, 0, 0), (1, 1, 1, -1), (1, 1, 1, 1))
    summands = []
    for ray, count in zip(rays, coeffs):
        t = [0]*4
        for i, x in zip(order, ray):
            t[i] = x if v[i] >= 0 else -x
        summands.extend([tuple(t)]*count)
    return summands


@cache
def layer(k, h):
    """For a given height, list every line and all its proper partial sums."""
    rows = {}
    if k == 'A':
        box = (v for v in product(range(h+1), repeat=5) if min(v) == 0 and max(v) == h)
    else:
        box = (v for t in (0, 1) for v in product(range(t-2*h, 2*h+1, 2), repeat=4) if any(v))
    for v in box:
        if v != canonical(k, v):
            continue
        parts = decompose(k, v)
        if len(parts) != h:
            continue
        assert v == tuple(map(sum, zip(*parts)))
        assert all(dot(a, r)*dot(b, r) >= 0 for a, b in combinations(parts, 2) for r in roots(k))
        sums = set()
        for j in range(1, h):
            for chunk in combinations(parts, j):
                u = canonical(k, tuple(map(sum, zip(*chunk))))
                assert len(decompose(k, u)) == j
                sums.add(u)
        rows[v] = sums
    return rows


def candidates(k, prime, label, previous):
    seen = {v for shell in previous for v in shell}
    h = 1+max((len(decompose(k, v)) for v in seen), default=0)
    assert h < prime
    return [v for i in range(1, h+1) for v, partial in layer(k, i).items()
            if v not in seen and dot(label, v) % prime
            and all(u in seen or not dot(label, u) % prime for u in partial)]


def symmetries(k, v, projective=False):
    yield v[1:]+v[:1]
    yield (v[1], v[0], *v[2:])
    if k == 'D':
        yield (-v[0], *v[1:])
        if projective:
            yield tuple(2*x-sum(v) for x in v)
        else:
            assert sum(v) % 2 == 0
            yield tuple(x-sum(v)//2 for x in v)


def rows(k, p):
    """Projective rows on the four ambient coordinates, or five with sum zero."""
    for j in range(4):
        for tail in product(range(p), repeat=3-j):
            w = (0,)*j+(1,)+tail
            yield w+(-sum(w) % p,) if k == 'A' else w


def orbits(items, neighbours):
    pending = set(items)
    while pending:
        seed = min(pending)
        pending.remove(seed)
        orbit = [seed]
        for y in orbit:
            for t in neighbours(y):
                if t in pending:
                    pending.remove(t)
                    orbit.append(t)
        yield seed, len(orbit)
