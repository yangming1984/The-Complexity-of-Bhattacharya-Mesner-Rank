The Complexity of Bhattacharya–Mesner Rank
Ming Yang

Supplementary material for Sections 2–5

Keep all seven programs in one directory. Run the commands below from
that directory with Python 3.10 or later. Only the standard library is
needed. Leave assertions enabled. The combined output, in the order
shown, is recorded in expected_output.txt.

    python3 verify_anchor.py
    python3 verify_gates.py
    python3 verify_reduction.py
    python3 verify_tables.py
    python3 verify_corners.py
    python3 verify_common.py
    python3 verify_trace.py

verify_anchor.py
    Checks the two counts of H in Lemma 2.2 and all 4,096 local choices
    of matched labels and signs. None of the 72 negative choices extends
    to both odd rows. Checks the difference formula on 18 pairs of rows
    and the five conflicts on slice five. An independent enumeration
    fixes the term at (0,0,0), propagates the 32,768 remaining choices
    on the first four slices, and tests all 48 single-edge enlargements
    of each surviving pattern. Both methods give the same six patterns.

verify_gates.py
    Tests the conversion to nonzero scalars on 343 integer triples
    and the four coordinate copies on 144 patterns of repeated names.
    Checks 468 addition, multiplication and equality instances, a system
    with shared scalars, and the extension to a commutative algebra with
    a unit. Arithmetic uses exact fractions.

verify_reduction.py
    Imports verify_anchor.py and verify_gates.py. Changes the scales
    of the factors by nonzero rational numbers, normalizes them as in
    Lemma 2.3, and recovers the prescribed coefficients for the 13-slice
    and 117-slice examples. Constructs the two systems
    with a = 1+1, b = a*a and c = a+a. The final tests are b = c and
    b = a, respectively. Checks exact decompositions in all three families,
    using a sparse representation of a basis of M_138 for the matrix case.

    For the perturbation in Corollary 2.5 it starts from e = 1, z = 0,
    a = e+z, b = ae with b = e or b = z. After the difference substitution
    it checks all entries for t = 1, 2/3, 1/17. In both the 13-slice array
    and the 501 slices before basis completion only the specified entry
    changes, from 1 to 1+t. The supports stay fixed.

verify_tables.py
    Reconstructs the weighted Cayley–Dickson tables, tests the three-color
    construction and checks the signs after the Walsh transform. For the
    octonion degeneration in Theorem 3.3 it computes the exponents at all
    512 positions. The 64 target entries have degree zero. The 48 linear
    and 16 quadratic terms give the squared error in the paper.
    For Corollary 3.8 it checks the exponents and the constant terms of all
    15,625 entries in the local algebra. It verifies the Gram matrix of the
    64 signed permutation matrices, all 262,144 multiplication entries and
    independence of the approximating basis at t = 1/2.
    It checks the displayed changes of basis and the polarized norm
    identities exactly, counts the labeled tournaments for Corollary 4.7,
    and tests the matrix-unit and forest constructions of Section 5.

verify_corners.py
    Uses the two blocks of Table 3.1 in the proof of Theorem 3.5.
    Checks that their supports agree and contain 133 pairs, and verifies
    all 385 strict inequalities. The smallest difference is 1 and the
    largest is 3774.

verify_common.py
    Checks the moving edge in each cycle and the weights of Theorem 5.2
    for even array sizes 4 through 26. Verifies the determinant, structure
    constants and ratios of the four displayed 2 by 2 matrices. Reproduces
    the ranks 64 and 392 in Proposition 5.5 by modular row reduction.

verify_trace.py
    Reproduces the full row rank calculation in Theorem 5.4. Each integer
    encodes one binary row of the differential. The program uses row
    addition modulo two to count 10,648 distinct pivots in 11,154 columns.

The finite-field calculations use integer matrices specified in the proofs.
The nonzero minors give lower bounds for the ranks in characteristic zero.
