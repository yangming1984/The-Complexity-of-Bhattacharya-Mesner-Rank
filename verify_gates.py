"""Exact examples for the two-term reduction and the unital algebra construction.

Run with Python 3.10 or later. All arithmetic uses integers and fractions.
"""

from fractions import Fraction as Q
from itertools import product


def check(condition, *where):
    if not condition:
        raise ArithmeticError(where)


FIRST, SECOND = (1, 0), (0, 1)
DIF, SUM = (1, -1), (1, 1)


class Slice:
    """Store prescribed cells separately from one assignment to their vectors."""

    def __init__(self, values):
        self.rows, self.cols, self.cells = [], [], {}
        self.values = {name: Q(value) for name, value in values.items()}
        check(self.values["1"] == 1 and all(self.values.values()), "scalars")
        self.R, self.C = {}, {}
        for name, value in self.values.items():
            self.R[name] = self.row(value, value)
            self.C[name] = self.col(1 / value, 1 / value)

        i, j = self.R["1"], self.C["1"]
        self.put(i, j, FIRST, 1)
        # The three other edges of the rectangle fix the second product.
        p, q = self.row(0, 1), self.col(0, 1)
        for a, b in [(i, q), (p, q), (p, j)]:
            self.put(a, b, SECOND, 1)
        for name in self.values:
            if name != "1":
                a, b = self.R[name], self.C[name]
                self.put(a, j, DIF, 0)
                self.put(i, b, DIF, 0)
                self.put(a, b, FIRST, 1)

    def row(self, a, b):
        self.rows.append((Q(a), Q(b)))
        return len(self.rows) - 1

    def col(self, a, b):
        self.cols.append((Q(a), Q(b)))
        return len(self.cols) - 1

    def put(self, i, j, mask, target):
        check((i, j) not in self.cells, "cell reused", i, j)
        self.cells[i, j] = mask, target

    def gate(self, op, x, y, z=None):
        if op == "+":
            left, right, mask, target = (x, y), (z, z), SUM, 1
        elif op == "*":
            left, right, mask, target = (x, z), ("1", y), DIF, 0
        elif op == "=":
            left, right, mask, target = (x, "1"), (y, "1"), FIRST, 1
        else:
            raise ValueError(op)
        i = self.row(*(self.values[v] for v in left))
        j = self.col(*(1 / self.values[v] for v in right))
        # Each copy uses a private two-edge path.
        for v, e in zip(left, (FIRST, SECOND)):
            k = self.col(*(t / self.values[v] for t in e))
            self.put(i, k, e, 1)
            self.put(self.R[v], k, e, 1)
        for v, e in zip(right, (FIRST, SECOND)):
            h = self.row(*(t * self.values[v] for t in e))
            self.put(h, j, e, 1)
            self.put(h, self.C[v], e, 1)
        self.put(i, j, mask, target)
        return i, j

    def failures(self):
        for (i, j), (mask, rhs) in self.cells.items():
            value = sum(a * x * y for a, x, y in zip(mask, self.rows[i], self.cols[j]))
            if value != rhs:
                yield i, j


def check_gates():
    values = [Q(-2), Q(-1), Q(1, 2), Q(1), Q(2), Q(3)]
    counts = {}
    for op, arity in [("+", 3), ("*", 3), ("=", 2)]:
        valid, invalid = 0, 0
        names = ("x", "y", "z")[:arity]
        for args in product(values, repeat=arity):
            s = Slice({"1": 1, **dict(zip(names, args))})
            gate = s.gate(op, *names)
            x, y = args[:2]
            ok = (x == y if op == "=" else
                  (x + y if op == "+" else x * y) == args[2])
            check(list(s.failures()) == ([] if ok else [gate]), op, args)
            valid += int(ok)
            invalid += int(not ok)
        counts[op] = (valid, invalid)
    print("Gate tests (true, false):", counts)

    # Repeated input, reuse of an output, and equality of two different names.
    s = Slice({"1": 1, "a": 2, "b": 3, "c": 6, "d": 6})
    s.gate("+", "1", "1", "a")
    s.gate("+", "a", "1", "b")
    s.gate("*", "a", "b", "c")
    s.gate("+", "b", "b", "d")
    s.gate("=", "c", "d")
    check(not list(s.failures()), "shared scalars")
    print(f"Shared scalars: {len(s.rows)} rows, {len(s.cols)} columns, "
          f"{len(s.cells)} prescribed cells OK")
    return s


def check_algebra(m, n, p, terms):
    """Check each lifted summand separately, including all off-support entries.

    An original term consists of functions a(i,j), b(j,k), c(k,i).
    The unit has label 0, followed by the bases of U, V and W.
    """
    d = 1 + m + n + p
    U, V, W = range(1, 1+m), range(1+m, 1+m+n), range(1+m+n, d)
    check(len(terms) >= 2, "need two labels")
    total_unit = {}
    for label, (a, b, c) in enumerate(terms):
        A, B, C, expected = {}, {}, {}, {}
        for i, j in product(range(m), range(n)):
            A[U[i], V[j]] = A[V[j], U[i]] = a(i, j)
        for j, k in product(range(n), range(p)):
            B[V[j], W[k]] = C[W[k], V[j]] = b(j, k)
        for k, i in product(range(p), range(m)):
            C[W[k], U[i]] = B[U[i], W[k]] = c(k, i)
        for i, j, k in product(range(m), range(n), range(p)):
            term = a(i, j) * b(j, k) * c(k, i)
            expected[U[i], V[j], W[k]] = expected[V[j], U[i], W[k]] = term

        if label < 2:
            unit = [(0, 0, 0)] if label == 0 else []
            for x in range(1, d):
                unit.append((0, x, x) if label == int(x in W) else (x, 0, x))
            for x, y, z in unit:
                A[x, y] = B[y, z] = C[z, x] = expected[x, y, z] = 1
        for x, y, z in product(range(d), repeat=3):
            value = A.get((x, y), 0) * B.get((y, z), 0) * C.get((z, x), 0)
            check(value == expected.get((x, y, z), 0), "term", label, x, y, z)
            if not x or not y:
                total_unit[x, y, z] = total_unit.get((x, y, z), 0) + value
    for (x, y, z), value in total_unit.items():
        check(value == int(x + y == z), "unit", x, y, z)
    print(f"Unital commutative algebra: dimension {d}, {len(terms)} terms, "
          f"{len(terms)*d**3} entries OK")


def check_copies():
    """Check every placement of repeated names and constants in a single gate."""
    count = 0
    for op, arity in (("+", 3), ("*", 3), ("=", 2)):
        for args in product(("1", "x", "y", "z"), repeat=arity):
            s = Slice({"1": 1, "x": -2, "y": 3, "z": 4})
            t = Slice({"1": 1, "x": 1, "y": 1, "z": 1})
            i, j = s.gate(op, *args)
            t.gate(op, *args)
            check(s.cells == t.cells, "assignment-dependent input")
            check((len(s.rows), len(s.cols), len(s.cells)) == (8, 8, 22), "sizes")
            x, y = args[:2]
            left, right = {"+": ((x, y), (args[-1], args[-1])),
                           "*": ((x, args[-1]), ("1", y)),
                           "=": ((x, "1"), (y, "1"))}[op]
            for a, mask in enumerate((FIRST, SECOND)):
                col, row = j+1+a, i+1+a
                for cell in [(i, col), (s.R[left[a]], col), (row, j), (row, s.C[right[a]])]:
                    check(s.cells[cell] == (mask, 1), "copy path", cell)
            count += 1
    print(f"Coordinate copies: {count} name patterns, masks and targets independent of values")


def check_differences():
    """Evaluate both sides of the five translated equations, including zeros."""
    values = range(-3, 4)
    for x, y, z in product(values, repeat=3):
        # Unequal nonzero shifts ensure that only the differences matter.
        p, q, a, b, c, d = x+5, 5, y+6, 6, z+7, 7
        check((p+a+d == q+b+c) == (x+y == z), "sum of differences")
        check((p*a+q*b+d == p*b+q*a+c) == (x*y == z), "product of differences")
        check((p+b == q+a) == (x == y), "equality of differences")
        check((p == q) == (x == 0) and (p == q+1) == (x == 1), "constants")
    print("Difference equations: 343 signed triples including zeros")


def main():
    check_differences()
    check_copies()
    s = check_gates()
    terms = [(lambda i, j, t=t: s.cells.get((i, j), ((0, 0), 0))[0][t],
              lambda j, k, t=t: s.cols[j][t],
              lambda k, i, t=t: s.rows[i][t]) for t in range(2)]
    check_algebra(len(s.rows), len(s.cols), 1, terms)
    # Full supports expose any extra triangle, including in a third summand.
    dense = [(lambda i, j, t=t: i + 2*j + t + 1,
              lambda j, k, t=t: (-1)**j * (j + k + t + 1),
              lambda k, i, t=t: 2*k + 3*i + t + 1) for t in range(3)]
    check_algebra(2, 3, 4, dense)


if __name__ == "__main__":
    main()
