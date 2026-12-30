"""Check the six binary slices in the BM rank-two reduction (Python 3)."""

from itertools import product


def edges(i, j, h):
    return 4*i+j, 16+4*i+h, 32+4*j+h


points = [edges(i, j, (i+j) % 4) for i, j in product(range(4), repeat=2)]
zeros = [edges(i, j, h) for i, j, h in product(range(4), repeat=3)
         if (i+j-h) % 4]


def close(labels):
    # Each label is 1, 2, or 3 according as the first, second, or both
    # factor entries are nonzero.  A zero triangle with one surviving
    # term needs the other term as well.
    changed = True
    while changed:
        changed = False
        for a, b, c in zeros:
            if (labels[a] & labels[b] & labels[c]) in (1, 2):
                labels[a] = labels[b] = labels[c] = 3
                changed = True
    return labels


def realizes(pattern, support):
    # For a pattern of disjoint labels, each label meets the support
    # in the intersection of its entries with a row-by-column rectangle.
    for p, q in product(support, repeat=2):
        cross = 4*(p//4)+q%4
        if pattern[p] == pattern[q] == pattern[cross] and cross not in support:
            return False
    return True


def signed_count():
    """Check the triangle sums and the local contradiction in Lemma 2.2.

    Edge supports are bit masks 1, 2, 3. Signs are +1, -1 or 0. At an entry
    one the chosen sign must come from the common support. At a zero the
    chosen signs come from distinct matching triples, independently.
    """
    masks = (1, 2, 3)
    sign = {1: 1, 2: -1, 3: 0}
    choices = {1: (1,), 2: (-1,), 3: (1, -1)}
    for t in product(masks, repeat=3):
        common = t[0] & t[1] & t[2]
        singles = 3 - t.count(3)
        r = [sign[e] for e in t]
        if common:
            for c in choices[common]:
                assert sum(r[i]*c for i in range(3) for j in range(3)
                           if i != j) == 2*singles
        if common in (0, 3):
            assert singles in (0, 2, 3)
            for c in product(*(choices[e] for e in t)):
                h = sum(r[i]*c[j] for i in range(3) for j in range(3) if i != j)
                assert h == (-2 if singles else 0)

    # For fixed A_ij, R_ih list all supports possible for C_jh.
    allowed = {}
    for a, b, one in product(masks, masks, (False, True)):
        allowed[a, b, one] = {c for c in masks if
                              (bool(a & b & c) if one else
                               (a & b & c) in (0, 3))}

    def can_add_row(a, b, shift):
        # Row zero and the additional row must admit the same C_jh
        # at each cell. The supports of that row are otherwise arbitrary.
        I = range(4)
        for ar in product(masks, repeat=4):
            if all(any(all(allowed[a[j], b[h], j == h] &
                           allowed[ar[j], u, (shift+j) % 4 == h]
                           for j in I) for u in masks) for h in I):
                return True
        return False

    # Match the two lists through the entries one and choose a common
    # sign at each matched pair. All vertices reduce to a row by symmetry.
    local = [(a, b, c) for a, b in product(masks, repeat=2) if a & b
             for c in choices[a & b]]
    total = negative = 0
    for profile in product(local, repeat=4):
        a, b, c = zip(*profile)
        total += 1
        value = sum(c) * sum(sign[e] for e in a+b)
        assert value == sum(sign[a[j]]*c[h] + sign[b[h]]*c[j]
                            for j, h in product(range(4), repeat=2))
        if value < 0:
            negative += 1
            assert not all(can_add_row(a, b, t) for t in (1, 3))
    assert (total, negative) == (4096, 72)
    print(f"Signed count: {total} local choices, {negative} negative, none extend")

    seen = {0}
    for _ in range(48):
        for t in zeros:
            if seen.intersection(t):
                seen.update(t)
    assert seen == set(range(48))
    assert [p for p in product((0, 1), (0, 1), (0, 3))
            if (sum(p[:2])-p[2]) % 4 == 0] == [(0, 0, 0)]


def balanced_patterns():
    """Recover the last two signed rows by the difference formula."""
    rows = [p for p in product((1, -1), repeat=4) if not sum(p)]
    results = []
    for first, second in product(rows, repeat=2):
        if first[0] < 0:
            continue
        delta = [first[h-3]-first[h]+second[h-3]-second[h-1] for h in range(4)]
        candidates = [r for r in rows
                      if all(r[h-2]-r[h-3] == delta[h] for h in range(4))]
        assert len(candidates) <= 1
        for third in candidates:
            last = tuple(-sum(t) for t in zip(first, second, third))
            if last not in rows:
                continue
            table = first, second, third, last
            assert all(sum(table[i][h-i] for i in range(4)) == 0 for h in range(4))
            results.append([1 if x == 1 else 2 for row in table for x in row])
    assert len(results) == 6
    fifth = {0, 1, 5, 7, 14}
    # Each witness is a pair of cells in decimal row/column notation.
    for pattern, (p, q) in zip(results[1:], [(13, 32), (1, 13), (0, 32),
                                           (11, 0), (11, 32)]):
        i, j = divmod(p, 10)
        k, h = divmod(q, 10)
        a, b, cross = 4*i+j, 4*k+h, 4*i+h
        assert a in fifth and b in fifth and cross not in fifth
        assert pattern[a] == pattern[b] == pattern[cross]
    print("Balanced rows: 18 initial pairs, 6 completions, 5 conflicts")
    return results


def check():
    signed_count()
    dense = [3]*48
    patterns = []
    for choices in product((1, 2), repeat=15):
        labels = [0]*48
        for (a, b, c), winner in zip(points, (1,) + choices):
            labels[a] = labels[b] = labels[c] = winner
        if close(labels) == dense:
            continue
        assert 3 not in labels
        # Any strict enlargement doubles at least one edge.
        for a in range(48):
            larger = labels.copy()
            larger[a] = 3
            assert close(larger) == dense
        patterns.append(labels[:16])
    assert patterns == balanced_patterns()
    print("Latin slices: 32762 dense closures and 6 single-label patterns")
    for p in patterns:
        print(" ".join("".join(map(str, p[i:i+4])) for i in range(0, 16, 4)))
    support = {0, 1, 5, 7, 14}
    survivors = [p for p in patterns if realizes(p, support)]
    target = [1 + ((j-i) % 4 >= 2) for i, j in product(range(4), repeat=2)]
    assert survivors == [target]
    for h in range(4):
        matching = {4*i+(h-i) % 4 for i in range(4)}
        assert realizes(target, matching)
    assert realizes(target, set(range(16)))
    print("Unique pattern after slice 5:", "".join(map(str, target)))
    print("All six binary slices realized.")


if __name__ == "__main__":
    check()
