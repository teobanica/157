"""Section 7 with binary middle group, and the walk of length 28 in Section 10."""
from itertools import product
from math import comb, gcd

def labels(k, n):
    # Relabel by first appearance. Fix the initial value at 0.
    def extend(w, count):
        if len(w) == k:
            yield w, count
            return
        r = 1 + max(w)
        for t in range(r):
            yield from extend(w + (t,), count)
        if r < n:
            yield from extend(w + (r,), count * (n - r))
    yield from extend((0,), 1)

def rational_rank(rows):
    # Exact fraction-free elimination, removing common divisors.
    basis = {}
    for row in rows:
        while any(row):
            i = next(i for i, x in enumerate(row) if x)
            if i not in basis:
                divisor = gcd(*row)
                basis[i] = [x // divisor for x in row]
                break
            b = basis[i]
            row = [b[i] * x - row[i] * y for x, y in zip(row, b)]
    return len(basis)

def count(p, z):
    # Binary variables are normalized to y_1=0, with y_1 the low bit.
    k = len(z)
    p = p + (0,)
    allowed = {}
    mask = (1 << k) - 1
    for y in range(0, 1 << k, 2):
        balance = {}
        for j in range(k):
            for a, sign in ((p[j], 1), (p[j+1], -1)):
                key = (z[j], (y >> j) & 1, a)
                balance[key] = balance.get(key, 0) + sign
        if not any(balance.values()):
            allowed[y] = len(allowed)
    if not allowed:
        return 0
    def rows():
        for y in range(0, 1 << k, 2):
            eq = {}
            for j in range(k):
                for l, sign in ((j, 1), (j+1, -1)):
                    t = y ^ ((mask >> l) << l)
                    if t & 1:
                        t ^= mask
                    if t in allowed:
                        eq.setdefault((z[j], p[l]), [0]*len(allowed))[allowed[t]] += sign
            yield from eq.values()
    return len(allowed) - rational_rank(rows())

def moment(a, c, k):
    return sum(u*v*count(p, z) for p, u in labels(k, a) for z, v in labels(k, c))

def reference(a, c, k):
    # Lagrange inversion for the color law. Add the degree 6 correction.
    f = sum((-1)**(k-1-i-j-l)*comb(k, i)*comb(k, j)*comb(k, l)*a**i*2**j*c**l*comb(3*k-2-i-j-l, k-1-i-j-l)
            for i in range(k) for j in range(k-i) for l in range(k-i-j))
    assert f % k == 0
    return f//k + ((a-1)*(a-2)+(c-1)*(c-2) if k == 6 else 0)

for a, c, end in [(2, 2, 6), (3, 2, 5), (3, 3, 5)]:
    values = [moment(a, c, k) for k in range(1, end+1)]
    assert values == [reference(a, c, k) for k in range(1, end+1)]
    print((a, 2, c), values)

# The 28-step example in the comparison with operator entries.
def cycle(a, b):
    return [(x, y, i) for (x, y), i in zip([(a, b), (b, a)]*3, [0, 1, 2]*2)]

def reverse(path):
    return [(b, a, i) for a, b, i in reversed(path)]

u, v, t = cycle(0, 1), cycle(2, 3), [(0, 2, 3)]
w = t + v + reverse(t)
path = u + w + reverse(u) + reverse(w)
assert len(path) == 28
assert all(x != y and y == z and i != j for (x, y, i), (z, _, j) in zip(path, path[1:] + path[:1]))
for s, r, d in product(range(4), repeat=3):
    # A list alternates powers of the exceptional entry and diagonal words.
    word = []
    for x, y, i in path:
        for a, b, sign in ((i, x, 1), (i^d, x, -1), (i^d, y, 1), (i, y, -1)):
            cell = tuple(sorted((a^s, b^r)))
            kind = cell == (0, 0)
            if not word or word[-1][0] != kind:
                word.append((kind, {}))
            data = word[-1][1]
            data[cell] = data.get(cell, 0) + sign
            if not data[cell]:
                del data[cell]
            if not data:
                word.pop()
    assert not word
print("28 steps: reduced, all 64 operator tests passed")
