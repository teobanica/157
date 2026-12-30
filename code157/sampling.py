"""Small exact checks for tensor degrees and selected phase samples."""
from itertools import product, combinations
from math import comb, factorial, gcd


def moment_gap(m, l, k, levels):
    # Fix the first row and starting column to zero. A closed path has
    # k-1 free remaining rows and k-1 free column positions.
    extra = [0] * len(levels)
    matrix = [[0] * l for i in range(m)]

    def step(index, start):
        for row in (range(m) if index else [0]):
            matrix[row][start] += 1
            if index == k - 1:
                matrix[row][0] -= 1
                div = 0
                for c in range(l):
                    a = matrix[0][c]
                    for i in range(1, m):
                        div = gcd(div, matrix[i][c] - a)
                if div:
                    for j, q in enumerate(levels):
                        extra[j] += (div % q == 0)
                matrix[row][0] += 1
            else:
                for end in range(l):
                    matrix[row][end] -= 1
                    step(index + 1, end)
                    matrix[row][end] += 1
            matrix[row][start] -= 1

    step(0, 0)
    return extra


def test_gap(m, l, kmax):
    levels = list(range(1, kmax + 1))
    first = {}
    for k in range(1, kmax + 1):
        for q, x in zip(levels, moment_gap(m, l, k, levels)):
            if x:
                first.setdefault(q, (k, x))
    for q in levels:
        k, x = 2*q, (m-1)*(l-1)
        if q % m == 0:
            s = q // m
            k -= 2*s
            x = (1 if m == 2 else 2)*(l-1)*factorial((m-1)*s)//factorial(s)**(m-1)
        elif m == 4 and q % 4 == 2:
            x += 3*(l-1)*comb(q, q//2)**2//2
        if k <= kmax:
            assert first[q] == (k, x)
            print(m, l, q, k, x)
        else:
            assert q not in first


def test_samples(m, l, q):
    # Generate every array with zero row and column sums. Quotient out
    # identical rows by taking all the differences from row zero.
    closed = set()
    for data in product(range(q), repeat=(m-1)*(l-1)):
        rows = [data[i*(l-1):(i+1)*(l-1)] for i in range(m-1)]
        rows = [line + (-sum(line) % q,) for line in rows]
        last = tuple(-sum(col) % q for col in zip(*rows))
        closed.add(tuple((x-y) % q for row in rows for x,y in zip(row, last)))
    Q = q // gcd(m, q)
    assert len(closed) == q**((m-2)*(l-1))*Q**(l-1)
    count = 0
    for n in range(1, q+1):
        for exps in combinations(range(q), n):
            if gcd(q, *exps) != 1:
                continue
            count += 1
            h = 0
            for state in closed:
                if all(len({a*b % q for b in state[i*l:(i+1)*l] for a in exps}) == 1
                       for i in range(m-1)):
                    h += 1
            delta = gcd(q, *(a-exps[0] for a in exps))
            assert h == gcd(q, l, delta)**(m-2)*gcd(Q, l, delta)
    print(m, l, q, len(closed), count)


if __name__ == '__main__':
    print("M L q first_degree extra_dimension")
    for args in [(2, 2, 10), (2, 3, 7), (3, 2, 7), (3, 3, 6), (4, 4, 6),
                 (5, 2, 5), (6, 2, 5), (8, 2, 4)]:
        test_gap(*args)
    print("M L q closed_classes samples")
    for args in [(2, 2, 8), (2, 3, 6), (3, 2, 6), (3, 3, 6),
                 (4, 2, 4), (4, 4, 2), (4, 4, 4)]:
        test_samples(*args)
