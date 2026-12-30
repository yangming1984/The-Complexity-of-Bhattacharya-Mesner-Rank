"""End-to-end examples for the reduction to exact BM rank.

Run alongside verify_anchor.py and verify_gates.py. Only sparse matrices are
stored. The first two examples force a=2, b=a*a=4 and c=a+a=4. Their final
tests are b=c and b=a respectively. The last two examples use the difference
variables to test the one-entry perturbation of the constant gate.
"""

from fractions import Fraction as Q
from itertools import product

from verify_anchor import realizes
from verify_gates import FIRST, SECOND, SUM, Slice, check, check_algebra


ZERO = (0, 0)
OLD = range(4)
P1, P2, P3 = (1, 1, 1, 1), (-1, 1, 1, 1), (1, -1, 1, 1)
PAIRS = ((P1, P2), (P1, P3), (P3, P2))


def circuit(positive):
    s = Slice({"1": 1, "a": 2, "b": 4, "c": 4})
    s.gate("+", "1", "1", "a")
    s.gate("*", "a", "a", "b")
    s.gate("+", "a", "a", "c")
    last = s.gate("=", "b", "c" if positive else "a")
    check(list(s.failures()) == ([] if positive else [last]), "final equality")
    return s, (last[0]+4, last[1]+4)


def evaluate(coeff, row, col):
    """Sum both products at all cells with possibly nonzero factors."""
    out = {}
    for i, (x, y) in row.items():
        for j, (u, v) in col.items():
            a, b = coeff[i, j]
            val = a*x*u + b*y*v
            if val:
                out[i, j] = val
    return out


def build(s, complete):
    """Construct targets from the masks and circuit, then supply factors.

    In the version for matrix spaces, unspecified cells have nonzero
    coefficient pairs chosen using the assignment. No target uses them.
    """
    m, n = len(s.rows)+4, len(s.cols)+4
    I, J = range(4, m), range(4, n)
    cells = {(4+i, 4+j): z for (i, j), z in s.cells.items()}
    coeff = {}
    for i, j in product(range(m), range(n)):
        if i < 4 and j < 4:
            coeff[i, j] = FIRST if (j-i) % 4 < 2 else SECOND
        elif i < 4 or j < 4:
            coeff[i, j] = SUM
        elif (i, j) in cells:
            coeff[i, j] = cells[i, j][0]
        elif complete:
            x, y = s.rows[i-4]
            u, v = s.cols[j-4]
            pair = (y*v, -x*u)
            coeff[i, j] = FIRST if pair == ZERO else pair
        else:
            coeff[i, j] = ZERO

    slices = []
    pattern = [1 if coeff[i, j] == FIRST else 2 for i, j in product(OLD, repeat=2)]
    supports = [{4*i+j for i, j in product(OLD, repeat=2) if (i+j) % 4 == h}
                for h in OLD] + [{0, 1, 5, 7, 14}, set(range(16))]
    for support in supports:
        check(realizes(pattern, support), "anchor support")
        target = {divmod(cell, 4): 1 for cell in support}
        row = {i: tuple(int(any(p//4 == i and pattern[p] == t for p in support))
                        for t in (1, 2)) for i in OLD}
        col = {j: tuple(int(any(p % 4 == j and pattern[p] == t for p in support))
                        for t in (1, 2)) for j in OLD}
        slices.append((target, row, col))

    def probe(pair, t, active_rows, active_cols):
        old = {i: (pair[0][i], pair[1][i]) for i in OLD}
        e = (FIRST, SECOND)[t]
        row = {**old, **dict.fromkeys(active_rows, e)}
        col = {**old, **dict.fromkeys(active_cols, e)}
        target = {}
        for i, j in product(OLD, repeat=2):
            p = pair[int((j-i) % 4 >= 2)]
            target[i, j] = p[i]*p[j]
        for i, j in product(active_rows, OLD):
            target[i, j] = pair[t][j]
        for i, j in product(OLD, active_cols):
            target[i, j] = pair[t][i]
        for i, j in product(active_rows, active_cols):
            val = cells.get((i, j), (ZERO, 0))[0][t]
            if val:
                target[i, j] = val
        slices.append((target, row, col))

    for pair in PAIRS:
        for t in range(2):
            if complete:
                probe(pair, t, I, ())
                probe(pair, t, (), J)
            else:
                probe(pair, t, I, J)
    if complete:
        for i, j in cells:
            for t in range(2):
                probe(PAIRS[0], t, (i,), (j,))
    target = {cell: value for cell, (_, value) in cells.items() if value}
    slices.append((target, dict(enumerate(s.rows, 4)), dict(enumerate(s.cols, 4))))
    check(len(slices) == (19 + 2*len(cells) if complete else 13), "slice count")
    return m, n, coeff, slices


def verify_slices(s, positive, last, complete):
    m, n, coeff, slices = build(s, complete)
    for h, (target, row, col) in enumerate(slices):
        check(set(target.values()) <= {-1, 1}, "entry alphabet", h)
        result = evaluate(coeff, row, col)
        if h == len(slices)-1 and not positive:
            # The gate inputs are forced. The failing equality is 4/2 = 1.
            check(result.get(last) == 2 and target.get(last) == 1, "negative test")
            check(result == {**target, last: 2}, "only the final equality may fail")
        else:
            check(result == target, "target mismatch", h)
    if not positive:
        # Replace the two products on the last slice by one extra BM term.
        slices[-1] = (slices[-1][0], {}, {})
    return m, n, coeff, slices


def thirteen(s, positive, last):
    m, n, coeff, slices = verify_slices(s, positive, last, False)
    terms = [(lambda i, j, t=t: coeff[i, j][t],
              lambda j, h, t=t: slices[h][2].get(j, ZERO)[t],
              lambda h, i, t=t: slices[h][1].get(i, ZERO)[t]) for t in range(2)]
    if not positive:
        terms.append((lambda i, j: slices[-1][0].get((i, j), 0),
                      lambda j, h: int(h == 12), lambda h, i: int(h == 12)))
    for h, (target, _, _) in enumerate(slices):
        for i, j in product(range(m), range(n)):
            val = sum(a(i, j)*b(j, h)*c(h, i) for a, b, c in terms)
            check(val == target.get((i, j), 0), "13-slice reconstruction", h, i, j)
    print(f"Thirteen slices: {m} x {n} x 13, {len(terms)} terms OK")
    check_algebra(m, n, 13, terms)


def matrix_basis(s, positive, last):
    m, n, coeff, slices = verify_slices(s, positive, last, True)
    d, q = max(m, n), len(slices)
    size = d + q
    private = {(d+h, d+h) for h in range(q)}
    for i, j in product(range(size), repeat=2):
        if i >= d or j >= d:
            coeff[i, j] = FIRST if min(i, j) >= d else SECOND
        elif i >= m or j >= n:
            coeff[i, j] = FIRST
        check(coeff[i, j] != ZERO, "uncovered cell", i, j)

    pivots = set()
    nonzeros = 0
    # Sparse columns of all matrix units. The lifted factor on indices
    # (a,k),(b,c) multiplies each original coefficient by delta_ck.
    delta = [[k for k in range(size) if k == c] for c in range(size)]

    def basis_matrix(target, row, col, pivot, third=None):
        nonlocal nonzeros
        result = evaluate(coeff, row, col)
        if third is not None:
            # This term has row and column factors supported on the original block.
            check(not result.keys() & third.keys(), "extra term overlap")
            result.update(third)
        check(result == target, "basis slice", pivot)
        check(target[pivot] == 1 and pivot not in pivots, "basis pivot")
        check(private.intersection(target) == {pivot} & private, "private block")
        pivots.add(pivot)
        # A E_bc copies column b of A into column c. Compare flattened
        # matrix coordinates with the coefficient lift for every nonzero.
        count = 0
        for (a, b), value in result.items():
            for c, outputs in enumerate(delta):
                for k in outputs:
                    input_index, output_index = b*size + c, a*size + k
                    b0, c0 = divmod(input_index, size)
                    a0, k0 = divmod(output_index, size)
                    check(c0 == k0 and target.get((a0, b0)) == value,
                          "matrix unit action", input_index, output_index)
                    count += 1
        check(count == len(target)*size, "matrix product support")
        nonzeros += count

    for h, (target, row, col) in enumerate(slices):
        i = d+h
        p = (i, i)
        extra = target if not positive and h == q-1 else None
        basis_matrix({**target, p: 1}, {**row, i: FIRST}, {**col, i: FIRST}, p, extra)
    for (i, j), pair in coeff.items():
        if (i, j) not in private:
            a, b = pair
            row = (Q(1)/a, 0) if a else (0, Q(1)/b)
            col = FIRST if a else SECOND
            basis_matrix({(i, j): 1}, {i: row}, {j: col}, (i, j))
    check(len(pivots) == size**2, "basis incomplete")
    print(f"Matrix basis: {q} private pivots and {size**2-q} units in M_{size}, "
          f"{nonzeros} nonzero multiplication entries OK")


def difference_circuit(positive, t):
    """Encode e=1, z=0, a=e+z, b=a*e, with b=e (yes) or b=z (no).

    At t=0 use the forced values before the last equality. At t>0 all
    original differences vanish. Each sum and product in a translated
    equation has its own output, independent of the other equations.
    """
    h = 1/t if t else Q(1)
    values = {"1": Q(1)}
    for x, value in (("e", 1), ("z", 0), ("a", 1), ("b", 1)):
        values["p"+x] = h if t else h+value
        values["q"+x] = h
    gates = [("+", "qe", "1", "pe"), ("=", "pz", "qz")]

    def binary(op, x, y):
        out = f"v{len(gates)}"
        gates.append((op, x, y, out))
        u, v = values[x], values[y]
        values[out] = u+v if op == "+" else u*v
        return out

    def add(x, y):
        return binary("+", x, y)

    def mul(x, y):
        return binary("*", x, y)

    left = add(add("pe", "pz"), "qa")
    right = add(add("qe", "qz"), "pa")
    gates.append(("=", left, right))
    left = add(add(mul("pa", "pe"), mul("qa", "qe")), "qb")
    right = add(add(mul("pa", "qe"), mul("qa", "pe")), "pb")
    gates.append(("=", left, right))
    other = "e" if positive else "z"
    left, right = add("pb", "q"+other), add("qb", "p"+other)
    gates.append(("=", left, right))

    s = Slice(values)
    cells = [s.gate(*gate) for gate in gates]
    bad = [cells[0]] if t else ([] if positive else [cells[-1]])
    check(list(s.failures()) == bad, "translated gates and copies", positive, t)
    check(s.cells[cells[0]] == (SUM, 1), "constant gate")
    if t:
        check(set(s.values.values()) <= {1, h, 2*h, 3*h, h*h, 2*h*h, 2*h*h+h},
              "intermediate values", t)
    return s, tuple(v+4 for v in cells[0]), tuple(v+4 for v in cells[-1])


def check_perturbation(positive):
    """Check both slice constructions before adjoining the private pivots."""
    parameters = (Q(1), Q(2, 3), Q(1, 17))
    base, one, last = difference_circuit(positive, Q(0))
    check(one != last, "distinct gates")
    for complete in (False, True):
        targets = [entry[0] for entry in build(base, complete)[3]]
        # On the old block the ones use every pair exactly once. The
        # off-support triples use each pair three times, ruling out even
        # a limit of one term by the product identity.
        for h in OLD:
            check(targets[h] == {(i, j): 1 for i, j in product(OLD, OLD)
                                 if (i+j) % 4 == h}, "Latin restriction", h)
        check(targets[-1][one] == targets[-1][last] == 1, "target values")
        check(all(set(target.values()) <= {-1, 1} for target in targets),
              "original alphabet")
        for t in (Q(0), *parameters):
            s, pos, end = difference_circuit(positive, t)
            check(s.cells == base.cells and (pos, end) == (one, last),
                  "fixed gate data", t)
            m, n, coeff, slices = build(s, complete)
            check([item[0] for item in slices] == targets, "fixed slices", t)
            if complete:
                check(all(pair != ZERO for pair in coeff.values()), "unit coverage")
            for h, (target, row, col) in enumerate(slices):
                expected = target
                if h == len(slices)-1:
                    if t:
                        expected = {**target, one: 1+t}
                    elif not positive:
                        # The original assignment gives (p_b+q_z)/(q_b+p_z).
                        expected = {**target, last: Q(3, 2)}
                actual = evaluate(coeff, row, col)
                check(actual.keys() == target.keys(), "support", h, t)
                check(actual == expected, "perturbed entry", positive, complete, h, t)
        print(f"Single-entry perturbation ({'yes' if positive else 'no'}): "
              f"{m} x {n} x {len(targets)}, t=1, 2/3, 1/17 OK")


def check_rescaling(s, complete):
    """Recover the prescribed coefficients after independent rational scalings.

    Change both shared coefficient matrices and rescale each slice separately.
    The normalization uses only the transformed factors, the three sign pairs
    and the prescribed cells. Agreement with the original data is checked last.
    """
    m, n, coeff, data = build(s, complete)
    rows, cols = range(m), range(n)
    labels = range(2)
    def scale(i, t, offset):
        return Q((-1)**(i+t)*(i+offset+t), i+3*t+1)
    A = {(i, j): tuple(coeff[i, j][t]*scale(i, t, 3)*scale(j, t, 7)
                       for t in labels) for i, j in product(rows, cols)}
    factors = []
    for h, (target, row, col) in enumerate(data):
        x = {i: [row.get(i, ZERO)[t]*scale(h, t, 11)/scale(i, t, 3)
                 for t in labels] for i in rows}
        u = {j: [col.get(j, ZERO)[t]/scale(h, t, 11)/scale(j, t, 7)
                 for t in labels] for j in cols}
        check(evaluate(A, x, u) == target, "scaling", h)
        factors.append((x, u))

    def absorb(r, c):
        for i, j in A:
            A[i, j] = tuple(A[i, j][t]*r[i][t]*c[j][t] for t in labels)
        for x, u in factors:
            for i in rows:
                for t in labels:
                    x[i][t] /= r[i][t]
            for j in cols:
                for t in labels:
                    u[j][t] /= c[j][t]

    # (i) Normalize the old coefficient block by the sixth slice.
    x, u = factors[5]
    absorb({i: tuple(x[i]) if i < 4 else SUM for i in rows},
           {j: tuple(u[j]) if j < 4 else SUM for j in cols})
    for i, j in product(OLD, OLD):
        check(A[i, j] == coeff[i, j], "old block")
    # (ii) Fix the scalar allowed by each connected cycle on every probe.
    probes = [pair for pair in PAIRS for _ in range(4 if complete else 2)]
    if complete:
        probes += [PAIRS[0]]*(2*len(s.cells))
    check(len(probes)+7 == len(data), "auxiliary slice count")
    for h, pair in enumerate(probes, 6):
        x, u = factors[h]
        for t in labels:
            ratio = x[0][t]/pair[t][0]
            for i in rows:
                x[i][t] /= ratio
            for j in cols:
                u[j][t] *= ratio
            check(all(x[k][t] == u[k][t] == pair[t][k] for k in OLD),
                  "old factors", h, t)
    # (iii) Read the constants on the two off-diagonal rectangles.
    for i in rows[4:]:
        check(all(A[i, j] == A[i, 0] for j in OLD) and all(A[i, 0]), "new row")
    for j in cols[4:]:
        check(all(A[i, j] == A[0, j] for i in OLD) and all(A[0, j]), "new column")
    absorb({i: tuple(1/a for a in A[i, 0]) if i >= 4 else SUM for i in rows},
           {j: tuple(1/a for a in A[0, j]) if j >= 4 else SUM for j in cols})
    for i, j in A:
        if not complete or i < 4 or j < 4 or (i-4, j-4) in s.cells:
            check(A[i, j] == coeff[i, j], "coefficient recovery", i, j)
    for h, (x, u) in enumerate(factors):
        target, row, col = data[h]
        check(evaluate(A, x, u) == target, "normalized slice", h)
        if 6 <= h < len(data)-1:
            check(all(tuple(x[i]) == row.get(i, ZERO) for i in rows), "probe rows")
            check(all(tuple(u[j]) == col.get(j, ZERO) for j in cols), "probe columns")
    print(f"Normalization: {len(data)} slices, all prescribed coefficients recovered")


if __name__ == "__main__":
    for partial in (False, True):
        check_rescaling(circuit(True)[0], partial)
    for positive in (True, False):
        print("Test b=c (4=4)" if positive else "Test b=a (4!=2)")
        s, last = circuit(positive)
        thirteen(s, positive, last)
        matrix_basis(s, positive, last)
    for positive in (True, False):
        check_perturbation(positive)
