"""Check the Jacobian rank used in the common-basis lower bound.

All arithmetic in the Jacobian and its row reduction is over the two-element
field. The binary digits in each integer encode one row, low columns first.
Run with python3 verify_trace.py. No external dependencies are needed.
"""

from itertools import product


def matrices(a, b, seed):
    # Read X, Y and Z in this order. For each list, fill one matrix at a time,
    # from the first row to the last and from left to right in each row.
    def next_bit():
        nonlocal seed
        seed = (1664525 * seed + 1013904223) % (1 << 32)
        return seed >> 31

    return [[[[next_bit() for v in range(a)] for u in range(a)]
             for i in range(b)] for _ in range(3)]


def pair_products(P, Q, a):
    # The (u,v) entry of a product is the coefficient of the (v,u)
    # variable in the differential of the trace.
    def packed_product(p, q):
        return sum((sum(p[u][t] * q[t][v] for t in range(a)) % 2)
                   << (a * u + v) for u, v in product(range(a), repeat=2))

    return [[packed_product(p, q) for q in Q] for p in P]


def jacobian_rank(a, b, seed):
    x, y, z = matrices(a, b, seed)
    xy = pair_products(x, y, a)
    yz = pair_products(y, z, a)
    zx = pair_products(z, x, a)
    pivots = {}
    for i, j, k in product(range(b), repeat=3):
        row = ((yz[j][k] << (a * a * i)) |
               (zx[k][i] << (a * a * (b + j))) |
               (xy[i][j] << (a * a * (2 * b + k))))
        while row:
            h = row.bit_length() - 1
            if h not in pivots:
                pivots[h] = row
                break
            row ^= pivots[h]
    return len(pivots)


if __name__ == '__main__':
    a, b, seed = 13, 22, 6
    r = jacobian_rank(a, b, seed)
    if r != b ** 3:
        raise ArithmeticError("trace Jacobian rank", r)
    print(f"Trace Jacobian over F2: {b**3} rows, {3*b*a*a} columns, rank {r}.")
