"""Exact small instances, no sampling. Site zero is the low bit."""

from fractions import Fraction as F
from collections import defaultdict
from itertools import product


def pairs(width, t):
    return list(range(1 - t % 2, width - 1, 2))


def support_step(f, sites):
    for i in sites:
        bit = 1 << i
        for q in range(len(f)):
            if q & (3 * bit):
                continue
            w = sum(f[q + s * bit] for s in (1, 2, 3)) / 5
            f[q + bit] = f[q + 2 * bit] = w
            f[q + 3 * bit] = 3 * w


def signs_step(s, sites):
    for i in sites:
        z = defaultdict(F)
        for q, w in s.items():
            root = q & ~(3 << i)
            for b, t in (
                [(0, 9), (3, 1)] if (q >> i) & 3 in (0, 3) else [(1, 5), (2, 5)]
            ):
                z[root + (b << i)] += w * t / 10
        s = z
    return s


def char(q, b):
    return (-1) ** (q & ((1 << b) - 1)).bit_count()


def walls(mask, m):
    return [i for i in range(1, m) if ((mask >> i) ^ (mask >> (i - 1))) & 1]


def swaps(m, rows):
    """First Haar slice, then pair twirls. rows are lists of left indices."""
    blocks = [3 << i for i in rows[0]]
    blocks.extend(1 << i for i in range(m) if not (sum(blocks) >> i) & 1)
    c = F(1)
    for block in blocks:
        dim = 1 << block.bit_count()
        c *= F(dim, dim + 1)
    v = {
        sum(b * t for b, t in zip(blocks, flags)): c
        for flags in product((0, 1), repeat=len(blocks))
    }
    for j, sites in enumerate(rows, 1):
        if j > 1:
            for i in sites:
                z = defaultdict(F)
                for mask, w in v.items():
                    b = 3 << i
                    if mask & b in (0, b):
                        z[mask] += w
                    else:
                        z[mask & ~b] += w * F(2, 5)
                        z[mask | b] += w * F(2, 5)
                v = z
        assert sum(w / (1 << q.bit_count()) for q, w in v.items()) == 1
        yield v


def rectangles():
    equal = bad = spin = 0
    for n in (4, 6, 8, 10):
        f = [F(1)] * (1 << n)
        s = {0: F(1)}
        rows = [pairs(n, t) for t in range(1, 11)]
        for d, c in enumerate(swaps(n, rows), 1):
            support_step(f, rows[d - 1])
            s = signs_step(s, rows[d - 1])
            assert sum(s.values()) == 1
            assert all(
                w <= c[0] * F(4, 5) ** ((d - 1) * len(walls(t, n)))
                for t, w in c.items()
            )
            for q in range(1 << n):
                if q.bit_count() % 2:
                    continue
                prob = sum(w * (-1) ** ((q & t).bit_count()) for t, w in c.items()) * F(
                    3 ** (n - q.bit_count()), 4**n
                )
                assert prob == s.get(q, 0)
                spin += 1
            for i in range(d + 1, n - d):
                if i % 2 != d % 2:
                    assert sum(p * char(q, i) for q, p in s.items()) == F(4, 5) ** (
                        d - 1
                    )
            for b in range(1, n - 1):
                for m in range(1, n - b):
                    y = ((1 << m) - 1) << b
                    left = (1 << b) - 1
                    # Normalized squared mass minus squared reduced norm.
                    val = sum(
                        w
                        / F(3 ** (q & y).bit_count())
                        * ((q & left == 0) - F(1, 1 << b))
                        for q, w in enumerate(f)
                        if not q & ~(left | y)
                    )
                    prob = sum(
                        p for q, p in s.items() if not q & y and char(q, b) == -1
                    )
                    assert val == 2 * F(4, 3) ** m * prob
                    equal += 1
                    bad += int(
                        val
                        != 2
                        * F(4, 3) ** m
                        * sum(p for q, p in s.items() if not q & y and char(q, b) == 1)
                    )
    print(
        "sector probabilities",
        spin,
        "run identities",
        equal,
        "wrong sign detected",
        bad,
    )
    assert bad == equal


def triangles():
    masks = frozen = miss = 0
    for m in range(4, 11):
        for d in range(2, m):
            if (m - d) % 2 != 1:
                continue
            rows = [pairs(m - i, d - i) for i in range(d)]
            for j, v in enumerate(swaps(m, rows), 1):
                for t, w in v.items():
                    steps = [min(j - 1, m - i) for i in walls(t, m)]
                    assert w <= v[0] * F(4, 5) ** sum(steps)
                    frozen += int(any(x < j - 1 for x in steps))
                    miss += int(w > v[0] * F(4, 5) ** ((j - 1) * len(steps)))
                    masks += 1
                # Backwards support test for each possible input support, initialized
                # isotropically on an idle left endpoint (auxiliary rotation).
                test = [F(1, 3 ** q.bit_count()) for q in range(1 << m)]
                for row in rows[:j]:
                    for i in row:
                        b = 1 << i
                        for q in range(1 << m):
                            if q & (3 * b):
                                continue
                            a = (
                                test[q + b] + test[q + 2 * b] + 3 * test[q + 3 * b]
                            ) / 5
                            for r in (1, 2, 3):
                                test[q + r * b] = a
                weights = [v.get(t, F(0)) / (1 << t.bit_count()) for t in range(1 << m)]
                for i in range(m):
                    b = 1 << i
                    for q in range(1 << m):
                        if not q & b:
                            weights[q] += weights[q + b]
                assert test == weights
    print(
        "triangular slices, nonzero masks",
        masks,
        "with frozen walls of shorter age",
        frozen,
        "false uniform age violated",
        miss,
    )
    assert miss


if __name__ == "__main__":
    rectangles()
    triangles()
