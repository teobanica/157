"""Exact orbit of words in the two-layer model. No external packages."""
from collections import deque
from math import gcd


def test(m, n, q, walsh=False):
    # A state records current position on the n columns and the first m-1
    # rows of the exponent matrix after subtraction of its last row.
    start = (0, (0,) * ((m-1)*n))
    todo, seen = deque([start]), {start}
    bad = 0
    while todo:
        pos, a = todo.popleft()
        if pos == 0 and any(a):
            if all(len(set(a[r*n:(r+1)*n])) == 1 for r in range(m-1)):
                bad += 1
        for i in range(m):
            for move in range(1, n):
                dest = pos ^ move if walsh else (pos + move) % n
                b = list(a)
                for r in range(m-1):
                    sign = int(i == r) - int(i == m-1)
                    b[r*n+pos] = (b[r*n+pos] + sign) % q
                    b[r*n+dest] = (b[r*n+dest] - sign) % q
                state = dest, tuple(b)
                if state not in seen:
                    todo.append(state)
                    seen.add(state)
    dim = m * len(seen)
    assert dim == m*n*q**((m-1)*(n-1)) // gcd(m, q)**(n-1)
    # H consists of the counted nontrivial closed states and the identity.
    h = gcd(q, n)**(m-2) * gcd(q//gcd(q, m), n)
    assert bad + 1 == h and dim % h == 0
    effective = q if m > 2 else q // gcd(2, q)
    assert bool(bad) == (gcd(n, effective) > 1)
    print(m, n, q, "Walsh" if walsh else "cyclic", dim, bad)


if __name__ == "__main__":
    print("M L q type dimension nonzero_constant_differences")
    for m, n, orders in [(2, 2, range(1, 9)), (2, 3, range(1, 7)),
                         (3, 2, range(1, 7)), (3, 3, range(1, 6))]:
        for q in orders:
            test(m, n, q)
    for q in (1, 2, 3):
        test(4, 4, q, True)
