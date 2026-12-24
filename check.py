"""Run with python -I -B check.py. No downloaded data, packages or solver."""
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit('Assertions must be enabled. Remove -O or -OO.')
if sys.version_info < (3, 10):
    raise SystemExit('Use Python 3.10 or newer.')

sys.path.insert(0, str(Path(__file__).resolve().parent))
import argparse
from collections import Counter
from itertools import combinations, product
import charts
import cones
import prime
import small


def examples():
    """Controls with a visible answer, including a change which breaks balance."""
    V = list(charts.layer('A', 1))
    assert len(V) == 15 and len(charts.layer('D', 1)) == 24
    lab = (1, 2, 4, 8, 16)
    pairs = list(combinations(range(5), 2))

    def histogram(weights):
        hist = {}
        for v in V:
            t = cones.dot(v, lab) % 31
            d = cones.dot(weights, charts.profile('A', v))
            hist.setdefault(d, []).append(min(t, 31-t))
        return {d: sorted(h) for d, h in hist.items()}

    def good(labels):
        return sorted(min(2*t % 31, -2*t % 31) for t in labels) == labels

    plus = [2 if (j-i) in (1, 4) else 3 for i, j in pairs]
    h = histogram(plus)
    assert sorted(h) == [10, 14, 16] and all(map(good, h.values()))
    # The cyclic shift realizes multiplier two on a basis, preserving all weights.
    assert all((2*x-y) % 31 == 0 for x, y in zip(lab, lab[1:]+lab[:1]))
    assert all(plus[i] == plus[pairs.index(tuple(sorted(((a+1) % 5, (b+1) % 5))))]
               for i, (a, b) in enumerate(pairs))
    minus = [2]*10
    for edge, change in [((0, 1), 1), ((2, 3), 1), ((1, 2), -1), ((0, 3), -1)]:
        minus[pairs.index(edge)] += change
    g = histogram(minus)
    assert min(g) == 8 and good(g[8])
    assert sorted(g)[1] == 10 and g[10] == [3, 12] and not good(g[10])
    print('31: positive cycle, then balanced at 8 and unbalanced at 10 (3, 12).')

    # At 25, use literal potentials with the last set to zero. A point
    # outside the box has norm at least 25*min(w) > 24.
    w = (10, 4, 3, 3, 4, 3, 3, 6, 6, 8)
    u = (5, 1, 21, 9, 14)
    full = {}
    for a in product(range(-4, 5), repeat=4):
        v = a+(0,)
        t = cones.dot(u, v) % 25
        if t % 5:
            e = cones.dot(w, charts.profile('A', v))
            full.setdefault(e, Counter())[min(t, 25-t)] += 1
    assert sorted(full)[:2] == [20, 24]
    assert full[20] == Counter({x: 2 for x in (1, 4, 6, 9, 11)})
    assert full[24] == Counter({2: 2})
    print('25: first primitive shell at 20, failure at 24 (two vectors of tag 2).')

    # Simple pointed cone cuts, including a lower-dimensional equality.
    assert set(cones.generators(3, [(1, -1, 0)], [(0, -1, 1)])) == {(0, 0, 1), (1, 1, 1)}
    assert not cones.generators(2, [], [(-1, -1)])
    assert prime.check_cycle() == [1, 5, 5, 5, 5, 11, 11, 11, 11, 25]


def run(group):
    examples()
    if group in ('all', 'prime'):
        for k, target in [('A', (3, 116, 9, 975, 20, 6015, 145, 0, 13)),
                          ('D', (8, 267, 11, 5838, 166, 47670, 624, 48, 96))]:
            stats = prime.first_shell(k)
            keys = ('minor', 'zero patterns', 'representatives', 'size 5', 'size 10',
                    'subsets', 'superbases', 'exceptional subsets', 'surviving sets')
            result = tuple(stats.get(t, 0) for t in keys)
            print('p > 11', k, result, flush=True)
            assert result == target
    if group in ('all', 'small'):
        keys = ('row orbits', 'sets 1', 'marks 1', 'sets 2', 'marks 2',
                'map', 'third test', 'leaf', 'split', 'shear')
        for m, k, target in [
            ('11', 'A', (30, 206, 206, 43, 43, 9, 30, 4, 0, 0)),
            ('11', 'D', (13, 233, 233, 130, 130, 4, 118, 0, 6, 2)),
            ('25', 'A', (8, 44, 352, 0, 0, 0, 0, 0, 0, 0)),
            ('25', 'D', (5, 126, 1008, 8, 64, 0, 8, 0, 0, 0)),
            ('higher', 'A', (8, 44, 44, 0, 0, 0, 0, 0, 0, 0)),
            ('higher', 'D', (5, 126, 126, 8, 8, 0, 8, 0, 0, 0)),
        ]:
            stats = small.check(k, m)
            result = tuple(stats.get(t, 0) for t in keys)
            print(m, k, result, flush=True)
            assert result == target
    print('PASS', group)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--group', choices=('examples', 'prime', 'small', 'all'), default='all')
    run(parser.parse_args().group)
