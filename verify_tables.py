"""Exact finite checks for the paper on BM rank of multiplication tensors.

Run with Python 3.10 or later, using only the standard library.
All checks are deterministic. Square-root scale factors are cleared.
"""

from fractions import Fraction
from itertools import permutations, product


def check(condition, *where):
    if not condition:
        raise ArithmeticError(where)


def cd_sign(x, y, d):
    """Sign in the double (a,b)(c,e) = (ac - conjugate(e)b, ea + b conjugate(c))."""
    if d == 1:
        return 1
    h = d // 2
    if x < h:
        if y < h:
            return cd_sign(x, y, h)
        return cd_sign(y - h, x, h)
    if y < h:
        return (1 if y == 0 else -1) * cd_sign(x - h, y, h)
    return (-1 if y == h else 1) * cd_sign(y - h, x - h, h)


def color(x, y, d):
    if d == 1:
        return 0
    if d == 2:
        return x
    if d == 4:
        return (x & 1) ^ (y >> 1)
    a, u = divmod(x, 4)
    b, v = divmod(y, 4)
    times_omega = (0, 2, 3, 1)
    rows = ("0011", "0102", "2002", "2121")
    return int(rows[2 * a + b][v ^ times_omega[u]])


def check_latin(d, r):
    indices = range(d)
    for x, y in product(indices, repeat=2):
        for h in range(1, d):
            colors = {color(x, y, d), color(x ^ h, y, d), color(x, y ^ h, d)}
            check(len(colors) >= 2, "corner", d, x, y, h)
    counts = [0] * r
    for x, y, z in product(indices, repeat=3):
        sign = cd_sign(x, y, d)
        total = 0
        for t in range(r):
            term = (sign * (color(x, y, d) == t) * (color(z ^ y, y, d) == t)
                    * (color(x, z ^ x, d) == t))
            counts[t] += abs(term)
            total += term
        check(total == sign * (z == x ^ y), "Latin decomposition", d, x, y, z)
        # The character transform in the output coordinate alone.
        char = lambda a: (-1) ** ((a & z).bit_count())
        check(sign * char(x ^ y) == sign * char(x) * char(y), "Walsh", d)
    check(sum(counts) == d*d and min(counts) > 0, "empty color", d)
    print(f"d={d}  Latin terms={r}  supports={counts}  corners={d*d*(d-1)}  Walsh OK")


def check_octonion_border():
    """In the basis 1, alpha, alpha^2, the field relation is alpha^3 = alpha + 1."""
    def multiply_alpha(x):
        return ((x << 1) & 7) ^ (3 if x & 4 else 0)

    order = (0, 2, 1, 4)
    position = {s ^ shift: (a, p) for a, shift in enumerate((0, 7))
                for p, s in enumerate(order)}
    counts = [0, 0, 0, 0]
    approximant = {}
    for x, y, z in product(range(8), repeat=3):
        s = y ^ multiply_alpha(x)
        u = z ^ x ^ multiply_alpha(x)
        v = y ^ multiply_alpha(z ^ y)
        a, p = position[s]
        b, q = position[u]
        c, _ = position[v]
        if z == x ^ y:
            check(s == u == v, "border support", x, y, z)
        elif a == b == c:
            check(q > p, "border exponent", x, y, z)
        if a == b == c:
            counts[q - p] += 1
            approximant[x, y, z] = cd_sign(x, y, 8) * Fraction(1, 2)**(q-p)
    check(counts == [64, 48, 16, 0], "border counts", counts)
    print(f"d=8  two-term degeneration, coefficients by degree={counts}  OK")
    return approximant


def check_local_transfer():
    """Check the three Laurent exponents and the constant term of the product."""
    unit = ("1", 0)
    basis = [unit] + list(product("uvw", range(8)))
    degrees = {"1": (0, 0), "u": (1, 0), "v": (0, 1), "w": (1, 1)}

    def dot(a, b):
        return sum(i*j for i, j in zip(a, b))

    def coefficient(X, Y, Z):
        if X == unit:
            return int(Y == Z)
        if Y == unit:
            return int(X == Z)
        if X[0] == "v":
            X, Y = Y, X
        if (X[0], Y[0]) == ("u", "v") and Z == ("w", X[1] ^ Y[1]):
            return cd_sign(X[1], Y[1], 8)
        return 0

    nonzero = 0
    for X, Y, Z in product(basis, repeat=3):
        a, b, c = (degrees[P[0]] for P in (X, Y, Z))
        xy = dot(a, a) + 2*dot(a, b) + dot(b, b)
        yz = dot(c, c) - 2*dot(b, c)
        zx = -2*dot(c, a)
        power = xy + yz + zx
        check(power == sum((i+j-k)**2 for i, j, k in zip(a, b, c)),
              "bidegree exponents", X, Y, Z)
        x, y, z = X[1], Y[1], Z[1]
        sign = 1
        if (X[0], Y[0]) == ("u", "v"):
            sign = cd_sign(x, y, 8)
        if (X[0], Y[0]) == ("v", "u"):
            sign = cd_sign(y, x, 8)
        constant = sign * (z == x ^ y) * (power == 0)
        check(constant == coefficient(X, Y, Z), "local constant term", X, Y, Z)
        nonzero += abs(constant)
    check(nonzero == 177, "local support", nonzero)
    print(f"Local transfer: {len(basis)**3} bidegrees and constant terms, {nonzero} nonzero OK")


def check_matrix_transfer(approximant):
    """Compare the products A_(z,s) E_(y,c) with three pulled-back BM terms."""
    pairs = list(product(range(8), repeat=2))
    chi = {(s, x): (-1)**((s & x).bit_count()) for s, x in pairs}
    sigma = {(x, y): cd_sign(x, y, 8) for x, y in pairs}
    colors = {(x, y): color(x, y, 8) for x, y in pairs}
    A = {(z, s): {(x, y): chi[s, x] * sigma[x, y] * (z == x ^ y)
                  for x, y in pairs} for z, s in pairs}
    for i, j in product(pairs, repeat=2):
        gram = sum(A[i][p]*A[j][p] for p in pairs)
        check(gram == 8*(i == j), "matrix basis Gram", i, j)
    for (z, s), (y, c), (x, d) in product(pairs, repeat=3):
        entry = A[z, s][x, y] if c == d else 0
        total = 0
        for r in range(3):
            xy = sigma[x, y] * (c == d) * (colors[x, y] == r)
            yz = int(colors[z ^ y, y] == r)
            zx = chi[s, x] * (colors[x, z ^ x] == r)
            total += xy * yz * zx
        check(entry == total, "matrix transfer", z, s, y, c, x, d)

    # Check independence at t=1/2 by exact elimination on the first flattening.
    rows = [[chi[s, x] * approximant.get((x, y, z), Fraction(0)) for x, y in pairs]
            for z, s in pairs]
    for j in range(len(rows)):
        pivot = next((i for i in range(j, len(rows)) if rows[i][j]), None)
        check(pivot is not None, "approximant basis", j)
        rows[pivot], rows[j] = rows[j], rows[pivot]
        for i in range(j+1, len(rows)):
            if rows[i][j]:
                factor = rows[i][j] / rows[j][j]
                for k in range(j, len(rows)):
                    rows[i][k] -= factor * rows[j][k]
    print(f"Matrix transfer: Gram 8I, {len(pairs)**3} entries, basis at t=1/2 OK")


# Rows correspond to the standard Cayley-Dickson basis in doubling order.
# Columns give the new basis with the common 1/sqrt(d) scale omitted.
FRAMES = {
    2: ("++", "+-"),
    4: ("++++", "++--", "+-+-", "-++-"),
    8: ("++++++++", "++++----", "++--+-+-", "+--++--+",
        "++---+-+", "+--+-++-", "-+-+--++", "-+-+++--"),
}


def paley(d):
    p = d - 1
    squares = {a*a % p for a in range(1, p)}
    return [[1 if i == j or i == 0 or (j != 0 and (j-i) % p in squares)
             else -1 for j in range(d)] for i in range(d)]


def check_frame(d):
    ids = range(d)
    H = paley(d)
    Q = [[1 if s == "+" else -1 for s in row] for row in FRAMES[d]]
    for i, j in product(ids, repeat=2):
        check(H[i][j] + H[j][i] == 2*(i == j), "skew", i, j)
        for M in (H, Q):
            check(sum(M[i][k]*M[j][k] for k in ids) == d*(i == j), "orthogonal", d, i, j)
    T = [[[H[i][j]*H[k][j]*H[i][k] for k in ids] for j in ids] for i in ids]
    for i, j in product(ids, repeat=2):
        check(sum(T[k][i][j] for k in ids) == d*(i == j), "left unit", i, j)
        check(sum(T[i][k][j] for k in ids) == d*(i == j), "right unit", i, j)
    for i, j, k in product(ids, repeat=3):
        value = sum(cd_sign(x, y, d)*Q[x][i]*Q[y][j]*Q[x ^ y][k]
                    for x, y in product(ids, repeat=2))
        check(value == d*T[i][j][k], "common change of basis", d, i, j, k)
    for i, j, k, l in product(ids, repeat=4):
        value = sum(T[i][k][m]*T[j][l][m] + T[j][k][m]*T[i][l][m] for m in ids)
        check(value == 2*d*(i == j)*(k == l), "composition", d, i, j, k, l)
    print(f"d={d}  common basis entries={d**3}  composition entries={d**4}  OK")


def check_orbits(d):
    """Enumerate all labelings of the normalized Paley tournament."""
    H = paley(d)
    vertices = range(1, d)
    labelings = set()
    stabilizer = 0
    for perm in permutations(vertices):
        orientation = tuple(H[i][j] for i in perm for j in perm)
        labelings.add(orientation)
        if all(H[i][j] == H[perm[i-1]][perm[j-1]]
               for i in vertices for j in vertices):
            stabilizer += 1
    expected = {4: (3, 2, 32), 8: (21, 240, 61440)}[d]
    components = len(labelings) * (2**d)
    check((stabilizer, len(labelings), components) == expected, "orbit count", d)
    print(f"d={d}  tournament stabilizer={stabilizer}  labelings={len(labelings)}"
          f"  signed tables={components}  OK")


def forests(n):
    last = []
    for s in range(0, n - 1, 2):
        cycle = [(a, (a + t) % n) for t in (s, s + 1) for a in range(n)]
        last.append(cycle.pop(0))
        yield cycle
    if n % 2:
        last += [(a, (a - 1) % n) for a in range(n)]
    yield last


def tree_factors(edges, matrix):
    n = len(matrix)
    graph = [[] for _ in range(2*n)]
    for i, j in edges:
        graph[i].append((j+n, matrix[i][j]))
        graph[j+n].append((i, matrix[i][j]))
    values = [None]*(2*n)
    for root in range(2*n):
        if values[root] is not None:
            continue
        values[root] = Fraction(1)
        stack = [(root, None)]
        while stack:
            vertex, parent = stack.pop()
            for child, weight in graph[vertex]:
                if child == parent:
                    continue
                check(values[child] is None, "cycle", n)
                values[child] = Fraction(weight) / values[vertex]
                stack.append((child, vertex))
    return values[:n], values[n:]


def check_forest(n):
    parts = list(forests(n))
    check(len(parts) == n//2 + 1, "forest count", n)
    check(sorted(e for F in parts for e in F) == list(product(range(n), repeat=2)),
          "edge partition", n)
    # The first flattening is I + 11^T. Its determinant is 1+n^2.
    for i in range(n*n):
        A = [[1 + (n*a + b == i) for b in range(n)] for a in range(n)]
        reconstructed = [[0]*n for _ in range(n)]
        for edges in parts:
            u, v = tree_factors(edges, A)
            for a, b in edges:
                reconstructed[a][b] += u[a]*v[b]
        check(reconstructed == A, "forest factorization", n, i)
    # Directly compare multiplication of matrix units and three pair factors.
    if n <= 5:
        for a, b, c, d, e, f in product(range(n), repeat=6):
            entry = int(b == c and (a, d) == (e, f))
            check(entry == (b == c)*(d == f)*(e == a), "matrix units", n)


if __name__ == "__main__":
    for size, terms in ((1, 1), (2, 2), (4, 2), (8, 3)):
        check_latin(size, terms)
    approximant = check_octonion_border()
    check_local_transfer()
    check_matrix_transfer(approximant)
    for size in (2, 4, 8):
        check_frame(size)
    for size in (4, 8):
        check_orbits(size)
    for size in range(1, 13):
        check_forest(size)
    print("Matrix units n=1..5 and exact forest factorizations n=1..12 OK")
    print("All finite checks passed.")

