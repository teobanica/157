"""Sections 7-8. Exact checks of the resolvent estimates and both word tests.

Only the Python standard library is needed. The finite examples use canonical
labels for the two end lists, integer elimination for the two cut equations,
and the prime cyclotomic polynomial for the Fourier transform. No tolerance.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, gcd, lcm


def bounds():
    def moment(j):
        s = sum((comb(j, r) * comb(j-r, u))**2
                for r in range(j+1) for u in range(j-r+1))
        return Q(s, 9**j)
    t = Q(53, 50)
    tail = moment(10) / (t**21 * (1 - 1/t**2))
    upper = sum(moment(j)/t**(2*j+1) for j in range(10)) + tail
    assert upper < Q(871, 500) < Q(7, 4)
    w = (1+t)/2
    G = 1/(3*w) + Q(7, 3)
    D = t - Q(4, 7)
    large_end = w - 1/(2*G)
    both_binary = Q(1, 2) + (t*t + D*D)/4
    assert large_end == Q(69113, 82100) < Q(27, 32)
    assert both_binary == Q(205941, 245000) < Q(27, 32) == Q(27, 4)/8
    print("g3 upper bound including the tail", upper, "< 871/500")
    print("large end", large_end, "binary ends, odd prime", both_binary)


def lists(k, size, w=(0,), weight=1):
    # All labelings up to relabeling, with first label fixed to zero.
    if len(w) == k:
        yield w, weight
        return
    used = max(w) + 1
    for v in range(used):
        yield from lists(k, size, w+(v,), weight)
    if used < size:
        yield from lists(k, size, w+(used,), weight*(size-used))


def add(v, key, value):
    v[key] = v.get(key, 0) + value
    if not v[key]:
        del v[key]


def identity(r, z, y):
    # r[j] is the boundary BEFORE slot j. Store signed steps in absolute
    # coordinates. Popped blocks have equal endpoints, so adjacent blocks
    # of the same color can be merged by ordinary addition.
    stack = []
    for c, b, u, v in zip(z, y, r, r[1:]+r[:1]):
        if not stack or stack[-1][0] != c:
            stack.append((c, {}))
        vec = stack[-1][1]
        add(vec, (b, u), 1)
        add(vec, (b, v), -1)
        if not vec:
            stack.pop()
    return not stack


@lru_cache(None)
def variables(k, p):
    words = [(0,)+tail for tail in product(range(p), repeat=k-1)]
    index = {y: i for i, y in enumerate(words)}
    shifts = [[index[y[:i+1]+tuple((v+h) % p for v in y[i+1:])]
               for i in range(k)] for y in words for h in range(1, p)]
    # q[0]=0 is a choice of common translation. Fourier coefficient
    # extraction uses the conjugate of the character in the synthesis.
    angles = [[sum((q[i]-q[i-1])*y[i] for i in range(k)) % p for y in words]
              for q in words]
    return words, shifts, angles


def equations(r, z, p):
    words, shifts, _ = variables(len(z), p)
    after = r[1:]+r[:1]
    for i, y in enumerate(words):
        balance = {}
        for c, b, u, v in zip(z, y, r, after):
            add(balance, (c, b, u), 1)
            add(balance, (c, b, v), -1)
        if balance:
            yield {i: 1}
    for maps in shifts:
        rows = {}
        for u, c, d, i in zip(after, z, z[1:]+z[:1], maps):
            if c != d:
                add(rows.setdefault((u, c), {}), i, -1)
                add(rows.setdefault((u, d), {}), i, 1)
        yield from (row for row in rows.values() if row)


def pivots(rows):
    basis = {}
    for row in rows:
        row = dict(row)
        while row:
            i = min(row)
            if i not in basis:
                divisor = gcd(*row.values())
                basis[i] = {j: v//divisor for j, v in row.items()}
                break
            v, w = basis[i][i], row[i]
            row = {j: a*v for j, a in row.items()}
            for j, b in basis[i].items():
                add(row, j, -b*w)
    return basis


def null_vectors(basis, L):
    order = sorted(basis, reverse=True)
    for free in sorted(set(range(L))-basis.keys()):
        x = {free: Q(1)}
        for i in order:
            row = basis[i]
            a = sum((v*x[j] for j, v in row.items() if j in x), Q(0))
            if a:
                x[i] = -a/row[i]
        den = lcm(*(v.denominator for v in x.values()))
        yield {j: int(v*den) for j, v in x.items()}


def check(r, z, p):
    words, _, angles = variables(len(z), p)
    L = len(words)
    rev = (z, r[1:]+r[:1])
    U = pivots(equations(r, z, p))
    V = pivots(equations(*rev, p))
    dim = L-len(U)
    assert L-len(V) == dim
    ok = [identity(r, z, y) for y in words]
    dual = [identity(*rev, q) for q in words]
    assert L*dim <= sum(ok)*sum(dual)
    for x in null_vectors(U, L):
        assert all(ok[i] for i in x)
        H = []
        for j, phase in enumerate(angles):
            counts = [0]*p
            for i, v in x.items():
                counts[phase[i]] += v
            # At a primitive p-th root, subtract a multiple of 1+...+X^(p-1).
            H.append([v-counts[-1] for v in counts[:-1]])
            assert dual[j] or not any(H[-1])
        for row in V.values():
            assert all(sum(a*H[j][h] for j, a in row.items()) == 0
                       for h in range(p-1))
    return dim, sum(ok), sum(dual)


def moment_check(a, p, n, k):
    d = uv = uu = vv = count = single = 0
    for r, m in lists(k, a):
        for z, l in lists(k, n):
            dim, u, v = check(r, z, p)
            w = m*l
            count += w
            single += w*u
            d += w*dim
            uv += w*u*v
            uu += w*u*u
            vv += w*v*v
    assert count == (a*n)**(k-1)
    assert d*p**(k-1) <= uv and uv*uv <= uu*vv
    if a == n:
        assert uu == vv
    if (a, p, n, k) == (2, 3, 2, 4):
        assert (single, Q(uv,p**(k-1)), d) == (443, 197, 197)
        print("degree 4, one support / both supports / dimension", single, uv//p**(k-1), d)
    return d


if __name__ == "__main__":
    bounds()
    r, z, y = (0,1)*4, (0,0,1,1)*2, (0,1,0,1,1,0,1,0)
    assert sorted(zip(z[::2], y[::2])) == sorted(zip(z[1::2], y[1::2]))
    assert not identity(r, z, y)
    for chain, expected in [
        ((2, 2, 2), [1, 4, 19, 98, 531, 2974]),
        ((2, 3, 2), [1, 5, 30, 197, 1366]),
        ((3, 2, 3), [1, 6, 44, 356, 3056]),
        ((3, 3, 2), [1, 6, 44, 356]),
        ((2, 3, 3), [1, 6, 44, 356]),
        ((2, 5, 2), [1, 7, 58, 527]),
        ((3, 3, 3), [1, 7, 61, 591]),
    ]:
        values = [moment_check(*chain, k) for k in range(1, len(expected)+1)]
        assert values == expected
        print(chain, values, "Fourier reversal, both word tests and trace bound OK")
