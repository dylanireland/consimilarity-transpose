#!/usr/bin/env python3
"""Checks the theorems of the paper on matrices with entries in Q(i), from the definitions, in exact arithmetic.

For a square matrix A the program writes the condition A conj(U) = U A^T as a system of linear equations for the
real and imaginary parts of the entries of U and solves it. It does the same with the additional condition that
U is Hermitian, or skew-Hermitian, and it finds the dimension d of the space of the matrices that commute with
A conj(A). It tests

  - the example of the introduction,
  - Theorem 1.1 and Theorem 1.2 for all 2 x 2 matrices with entries in {0, 1, -1, i, -i} and for many matrices of
    order 3 and 4 with a prescribed Jordan form,
  - the skew-Hermitian matrices of formula (2.5), and the one for singular A,
  - Theorem 1.3 for direct sums: it builds the matrices S of Lemma 3.1 with Cayley transforms.

Python 3, no packages. The last line is CONFIRMED, or the program stops with an error.
"""
from fractions import Fraction as Q
from itertools import product
import random


# ---------------------------------------------------------------- numbers x + iy and matrices of them

class C:
    __slots__ = ("x", "y")

    def __init__(self, x, y=0):
        self.x, self.y = Q(x), Q(y)

    def __add__(self, o):
        return C(self.x + o.x, self.y + o.y)

    def __sub__(self, o):
        return C(self.x - o.x, self.y - o.y)

    def __neg__(self):
        return C(-self.x, -self.y)

    def __mul__(self, o):
        return C(self.x * o.x - self.y * o.y, self.x * o.y + self.y * o.x)

    def __eq__(self, o):
        return self.x == o.x and self.y == o.y

    def __bool__(self):
        return bool(self.x or self.y)

    def conj(self):
        return C(self.x, -self.y)

    def inverse(self):
        m = self.x ** 2 + self.y ** 2
        return C(self.x / m, -self.y / m)


ZERO, ONE, I = C(0), C(1), C(0, 1)


def mat(rows):
    return [[e if isinstance(e, C) else C(e) for e in row] for row in rows]


def unit(n):
    return [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]


def mul(*ms):
    p = ms[0]
    for b in ms[1:]:
        q = []
        for row in p:
            new = []
            for j in range(len(b[0])):
                s = ZERO
                for k, e in enumerate(row):
                    if e and b[k][j]:
                        s = s + e * b[k][j]
                new.append(s)
            q.append(new)
        p = q
    return p


def add(a, b):
    return [[x + y for x, y in zip(r, s)] for r, s in zip(a, b)]


def times(c, a):
    return [[c * x for x in r] for r in a]


def conj(a):
    return [[x.conj() for x in r] for r in a]


def transpose(a):
    return [list(c) for c in zip(*a)]


def star(a):
    return conj(transpose(a))


def is_zero(a):
    return not any(x for r in a for x in r)


def inverse(a):
    n = len(a)
    m = [list(r) + u for r, u in zip(a, unit(n))]
    for c in range(n):
        p = next((r for r in range(c, n) if m[r][c]), None)
        if p is None:
            return None
        m[c], m[p] = m[p], m[c]
        t = m[c][c].inverse()
        m[c] = [t * x for x in m[c]]
        for r in range(n):
            if r != c and m[r][c]:
                t = m[r][c]
                m[r] = [x - t * y for x, y in zip(m[r], m[c])]
    return [r[n:] for r in m]


# ---------------------------------------------------------------- linear equations

def null_space(rows, n):
    """Basis of the solutions of a homogeneous system over Q or Q(i); rows are dictionaries column -> entry."""
    piv = {}
    for row in rows:
        row = {k: v for k, v in row.items() if v}
        for k in sorted(row):
            if k in row and k in piv:
                t = row[k]
                for l, v in piv[k].items():
                    w = row[l] - t * v if l in row else -(t * v)
                    if w:
                        row[l] = w
                    else:
                        row.pop(l, None)
        # pivots are reduced among each other only at the end, so repeat until no pivot column is left
        while True:
            k = next((k for k in row if k in piv), None)
            if k is None:
                break
            t = row[k]
            for l, v in piv[k].items():
                w = row[l] - t * v if l in row else -(t * v)
                if w:
                    row[l] = w
                else:
                    row.pop(l, None)
        if row:
            k = min(row)
            t = row[k].inverse() if isinstance(row[k], C) else 1 / row[k]
            piv[k] = {l: v * t for l, v in row.items()}
    order = sorted(piv, reverse=True)
    for k in order:
        for l in [l for l in piv[k] if l != k and l in piv]:
            t = piv[k][l]
            for j, v in piv[l].items():
                w = piv[k][j] - t * v if j in piv[k] else -(t * v)
                if w:
                    piv[k][j] = w
                else:
                    piv[k].pop(j, None)
    basis = []
    for free in range(n):
        if free not in piv:
            v = {free: 1}
            for k, row in piv.items():
                if free in row:
                    v[k] = -row[free]
            basis.append(v)
    return basis


def consimilarities(A, kind=0):
    """Real basis of the U with A conj(U) = U A^T; kind = 1: Hermitian ones, kind = -1: skew-Hermitian ones."""
    n = len(A)
    # unknown: U = X + iY, X[i][j] has number 2(ni+j), Y[i][j] has number 2(ni+j)+1
    rows = []
    for i in range(n):
        for j in range(n):
            re, im = {}, {}

            def put(k, c, sign):          # adds c * conj(U)_k (sign = -1) or c * U_k (sign = 1), k = n i + j
                re[2 * k] = re.get(2 * k, 0) + c.x
                re[2 * k + 1] = re.get(2 * k + 1, 0) - sign * c.y
                im[2 * k] = im.get(2 * k, 0) + c.y
                im[2 * k + 1] = im.get(2 * k + 1, 0) + sign * c.x

            for k in range(n):
                put(n * k + j, A[i][k], -1)
                put(n * i + k, -A[j][k], 1)
            rows += [re, im]
            if kind:                      # U_ij = kind * conj(U_ji)
                a, b = n * i + j, n * j + i
                r1 = {2 * a: Q(1)}
                r1[2 * b] = r1.get(2 * b, Q(0)) - kind
                r2 = {2 * a + 1: Q(1)}
                r2[2 * b + 1] = r2.get(2 * b + 1, Q(0)) + kind
                rows += [r1, r2]
    out = []
    for v in null_space(rows, 2 * n * n):
        out.append([[C(v.get(2 * (n * i + j), 0), v.get(2 * (n * i + j) + 1, 0)) for j in range(n)] for i in range(n)])
    return out


def solutions(L, R, sign=0):
    """Complex basis of the Z with L Z = Z R, and Z^T = sign Z if sign is not 0."""
    n, m = len(L), len(R)
    rows = []
    for i in range(n):
        for j in range(m):
            row = {}
            for k in range(n):
                row[m * k + j] = row.get(m * k + j, ZERO) + L[i][k]
            for k in range(m):
                row[m * i + k] = row.get(m * i + k, ZERO) - R[k][j]
            rows.append(row)
            if sign:
                row = {m * i + j: ONE}
                row[m * j + i] = row.get(m * j + i, ZERO) - C(sign)
                rows.append(row)
    out = []
    for v in null_space(rows, n * m):
        v = {k: x if isinstance(x, C) else C(x) for k, x in v.items()}
        out.append([[v.get(m * i + j, ZERO) for j in range(m)] for i in range(n)])
    return out


def is_consimilarity(A, U):
    return mul(A, conj(U)) == mul(U, transpose(A))


# ---------------------------------------------------------------- tests of Theorems 1.1 and 1.2

def test(A):
    """Returns (d, dim E_+, dim E_-) for nonsingular A, and checks the statements for this A."""
    n = len(A)
    everything, plus, minus = consimilarities(A), consimilarities(A, 1), consimilarities(A, -1)
    assert len(everything) == len(plus) + len(minus)
    assert all(is_consimilarity(A, U) for U in everything)
    assert all(star(U) == U for U in plus) and all(star(U) == times(C(-1), U) for U in minus)
    B = mul(A, conj(A))
    d = len(solutions(B, B))
    Ainv = inverse(A)
    if Ainv is None:
        k = null_space([{j: A[i][j] for j in range(n)} for i in range(n)], n)[0]
        k = [[k[j] if isinstance(k.get(j), C) else C(k.get(j, 0))] for j in range(n)]
        U = times(I, mul(conj(k), transpose(k)))
        assert is_consimilarity(A, U) and star(U) == times(C(-1), U) and not is_zero(U)
        assert minus
        return "singular"
    assert (2 * len(plus), 2 * len(minus)) == (d + n, d - n), "Theorem 1.2"
    W = solutions(B, transpose(B), -1)
    assert len(W) == len(minus) and len(solutions(B, transpose(B), 1)) == len(plus)
    if d > n:
        X = mul(W[0], transpose(Ainv))
        found = 0
        for c in (ONE, I):
            U = add(times(c, X), times(-c.conj(), star(X)))
            assert is_consimilarity(A, U) and star(U) == times(C(-1), U)
            found += not is_zero(U)
        assert found
        # a nonsingular non-Hermitian one: V + tU with a nonsingular Hermitian V
        rnd = random.Random(1)
        U = minus[0]
        while True:
            V = [[ZERO] * n for _ in range(n)]
            for P in plus:
                V = add(V, times(C(rnd.randint(-3, 3)), P))
            if inverse(V) is not None:
                break
        for t in range(1, n + 2):
            S = add(V, times(C(t), U))
            if inverse(S) is not None:
                break
        assert mul(inverse(S), A, conj(S)) == transpose(A) and star(S) != S
    return d


def jordan(lam, k):
    return [[C(lam) if i == j else ONE if j == i + 1 else ZERO for j in range(k)] for i in range(k)]


def real_pair(a, b, k):
    """Real matrix with one Jordan block of size k for a + ib and one for a - ib."""
    m = [[ZERO] * (2 * k) for _ in range(2 * k)]
    for t in range(k):
        m[2 * t][2 * t] = m[2 * t + 1][2 * t + 1] = C(a)
        m[2 * t][2 * t + 1], m[2 * t + 1][2 * t] = C(b), C(-b)
        if t + 1 < k:
            m[2 * t][2 * t + 2] = m[2 * t + 1][2 * t + 3] = ONE
    return m


def direct_sum(*ms):
    n = sum(map(len, ms))
    out = [[ZERO] * n for _ in range(n)]
    s = 0
    for m in ms:
        for i, r in enumerate(m):
            for j, e in enumerate(r):
                out[s + i][s + j] = e
        s += len(m)
    return out


def random_matrix(rnd, n, size=2):
    while True:
        S = [[C(rnd.randint(-size, size), rnd.randint(-size, size)) for _ in range(n)] for _ in range(n)]
        T = inverse(S)
        if T is not None:
            return S, T


# ---------------------------------------------------------------- tests of Theorem 1.3

def reversal(k):
    return [[ONE if i + j == k - 1 else ZERO for j in range(k)] for i in range(k)]


def H(mu, k):
    m = [[ZERO] * (2 * k) for _ in range(2 * k)]
    J = jordan(0, k)
    for i in range(k):
        m[i][k + i] = ONE
        for j in range(k):
            m[k + i][j] = mu if i == j else J[i][j]
    return m


def cayley(X):
    n = len(X)
    T = inverse(add(unit(n), times(C(-1), X)))
    return None if T is None else mul(T, add(unit(n), X))


def two_summands(A1, S1, A2, S2, conjugate):
    """Lemma 3.1: a matrix S with S A S^T = A^T, S^2 != 1 (or S A S^* = A^T, S conj(S) != 1), A = A1 + A2."""
    flip = star if conjugate else transpose
    bar = conj if conjugate else (lambda m: m)
    for A0, S0 in ((A1, S1), (A2, S2)):
        assert mul(S0, A0, flip(S0)) == transpose(A0) and mul(S0, bar(S0)) == unit(len(A0))
    C1, C2 = mul(A1, inverse(flip(A1))), mul(A2, inverse(flip(A2)))
    Y = solutions(C1, C2)
    assert Y, "the two cosquares have no common eigenvalue"
    Y = Y[0]
    Z = times(C(-1), mul(A2, flip(Y), inverse(A1)))
    n1, n2 = len(A1), len(A2)
    A = direct_sum(A1, A2)
    good = 0
    for t in (Q(1), Q(1, 2), Q(1, 3), Q(2)):
        X = [[ZERO] * n1 + [C(t) * y for y in Y[i]] for i in range(n1)]
        X += [[C(t) * z for z in Z[i]] + [ZERO] * n2 for i in range(n2)]
        assert add(mul(X, A), mul(A, flip(X))) == [[ZERO] * (n1 + n2) for _ in range(n1 + n2)]
        G = cayley(X)
        if G is None:
            continue
        for eps in (ONE, C(-1)):
            S = mul(direct_sum(S1, times(eps, S2)), G)
            assert mul(S, A, flip(S)) == transpose(A)
            good += mul(S, bar(S)) != unit(n1 + n2)
    assert good, "Lemma 3.1"


def single_block(mu, k):
    """H_2k(mu) with mu = 1/mu: S = cL^T + (1/c) J L^{-1} is a congruence with the transpose, S^2 != 1."""
    J = [[mu if i == j else ONE if j == i + 1 else ZERO for j in range(k)] for i in range(k)]
    L = next(L for L in combinations_of(solutions(J, inverse(J))) if inverse(L) is not None)
    A = H(mu, k)
    good = 0
    for c in (ONE, C(2), C(1, 1)):
        S = direct_sum(times(c, transpose(L)), times(c.inverse(), mul(J, inverse(L))))
        assert mul(S, A, transpose(S)) == transpose(A)
        good += mul(S, S) != unit(2 * k)
    assert good >= 2


def combinations_of(basis):
    rnd = random.Random(5)
    while True:
        m = [[ZERO] * len(basis[0]) for _ in basis[0]]
        for b in basis:
            m = add(m, times(C(rnd.randint(-2, 2)), b))
        yield m


def main():
    # the example of the introduction
    A = mat([[1, C(0, 2)], [0, 1]])
    U = mat([[C(0, -2), 1], [-1, 0]])
    V = mat([[2, I], [-I, 1]])
    assert mul(A, conj(A)) == unit(2)
    assert mul(A, conj(U)) == mul(U, transpose(A)) == mat([[0, 1], [-1, 0]]) and star(U) == times(C(-1), U)
    assert is_consimilarity(A, V) and star(V) == V
    assert mul(inverse(U), A, conj(U)) == transpose(A)
    assert test(A) == 4
    print("example of the introduction: right")

    # all 2 x 2 matrices with entries 0, 1, -1, i, -i
    count = {}
    for e in product((ZERO, ONE, C(-1), I, C(0, -1)), repeat=4):
        r = test([[e[0], e[1]], [e[2], e[3]]])
        count[r] = count.get(r, 0) + 1
    print("2 x 2 matrices with entries in {0, 1, -1, i, -i}: %d singular, %d with d = 2, %d with d = 4"
          % (count["singular"], count[2], count[4]))

    # A = S R conj(S)^(-1) with real R of prescribed Jordan form
    rnd = random.Random(2026)
    J, P = jordan, real_pair
    forms = [
        [J(1, 1), J(1, 1), J(-1, 1)], [J(1, 2), J(-1, 1)], [J(1, 2), J(1, 1)], [J(1, 3)], [J(1, 1), J(2, 2)],
        [J(1, 1), J(-1, 1), J(2, 1)], [P(0, 1, 1), J(1, 1)], [P(0, 2, 1), J(2, 1)], [P(1, 1, 1), J(3, 1)],
        [J(2, 1), J(2, 1), J(2, 1)], [J(1, 1), J(2, 1), J(3, 1)],
        [J(1, 2), J(-1, 2)], [J(1, 2), J(1, 2)], [J(1, 3), J(-1, 1)], [J(1, 4)], [P(0, 1, 2)], [P(0, 1, 1), P(0, 1, 1)],
        [P(1, 1, 1), P(-1, 1, 1)], [P(1, 1, 1), P(1, 1, 1)], [P(1, 1, 2)], [P(1, 2, 1), P(2, 1, 1)],
        [J(1, 1), J(1, 1), J(-1, 1), J(-1, 1)], [J(1, 2), J(-1, 1), J(2, 1)], [P(0, 1, 1), J(1, 1), J(-1, 1)],
        [J(1, 1), J(2, 1), J(3, 1), J(4, 1)], [J(0, 2), J(1, 1)], [J(0, 1), J(1, 1), J(2, 1)], [J(0, 2), J(0, 1), J(3, 1)],
    ]
    seen = {}
    for form in forms:
        R = direct_sum(*form)
        S, T = random_matrix(rnd, len(R))
        r = test(mul(S, R, conj(T)))
        seen[len(R), r] = seen.get((len(R), r), 0) + 1
    for (n, r), c in sorted(seen.items(), key=str):
        print("order %d, %s: %d matrices with a prescribed form" % (n, r if r == "singular" else "d = %d" % r, c))
    for n, times_ in ((3, 8), (4, 4)):
        for _ in range(times_):
            test([[C(rnd.randint(-2, 2), rnd.randint(-2, 2)) for _ in range(n)] for _ in range(n)])
    print("Theorems 1.1 and 1.2: right in all cases, also for 12 random matrices of order 3 and 4")

    # Theorem 1.3
    def block(mu, k):                      # H_2k(mu) with the involution (0 F; F 0), F the reversal matrix
        F = reversal(k)
        S = [[ZERO] * k + r for r in F] + [r + [ZERO] * k for r in F]
        return H(mu, k), S

    def gamma(k):                          # Gamma_k with the involution diag(1, -1, 1, ...) or its negative
        G = [[ZERO] * k for _ in range(k)]
        for i in range(k):
            s = C((-1) ** (k - 1 - i))
            G[i][k - 1 - i] = s
            if i:
                G[i][k - i] = s
        return G, [[C((-1) ** (k - 1 - i)) if i == j else ZERO for j in range(k)] for i in range(k)]

    def delta(lam, k):                     # lam Delta_k is symmetric, so the identity matrix is a coninvolution for it
        G = [[ZERO] * k for _ in range(k)]
        for i in range(k):
            G[i][k - 1 - i] = lam
            if i:
                G[i][k - i] = lam * I
        return G, unit(k)

    pairs = [(gamma(1), gamma(1)), (gamma(2), gamma(2)), (gamma(3), gamma(1)), (gamma(3), gamma(3)), (gamma(4), gamma(2)),
             (block(C(2), 1), block(C(2), 1)), (block(C(2), 2), block(C(2), 1)), (block(C(Q(1, 2)), 1), block(C(2), 2)),
             (block(C(1, 1), 2), block(C(1, 1), 2)), (block(C(-1), 1), gamma(2)), (block(ONE, 2), gamma(3))]
    for (A1, S1), (A2, S2) in pairs:
        two_summands(A1, S1, A2, S2, False)
    single = [(C(-1), 1), (ONE, 2), (C(-1), 3), (ONE, 4)]
    for mu, k in single:
        single_block(mu, k)
    phase = C(Q(3, 5), Q(4, 5))
    star_pairs = [(delta(ONE, 1), delta(ONE, 1)), (delta(ONE, 1), delta(C(-1), 1)), (delta(phase, 2), delta(phase, 1)),
                  (delta(phase, 3), delta(-phase, 2)), (block(C(2), 1), block(C(2), 1)), (block(C(2, 1), 2), block(C(2, 1), 1)),
                  (block(C(0, 2), 2), block(C(0, 2), 2))]
    for (A1, S1), (A2, S2) in star_pairs:
        two_summands(A1, S1, A2, S2, True)
    print("Theorem 1.3: a matrix S that is not an involution found for %d + %d matrices A," % (len(pairs), len(single))
          + " and one that is not a coninvolution for %d" % len(star_pairs))

    # for comparison: nonderogatory cosquares, where every S has to be an involution
    count = 0
    for A, S0 in (gamma(2), gamma(3), gamma(4), block(C(2), 1), block(C(2), 2), block(C(1, 1), 1)):
        n = len(A)
        assert mul(S0, A, transpose(S0)) == transpose(A) and mul(S0, S0) == unit(n)
        rows = []
        for i in range(n):
            for j in range(n):             # X A + A X^T = 0
                row = {}
                for k in range(n):
                    row[n * i + k] = row.get(n * i + k, ZERO) + A[k][j]
                    row[n * j + k] = row.get(n * j + k, ZERO) + A[i][k]
                rows.append(row)
        basis = null_space(rows, n * n)
        for _ in range(3):
            X = [[ZERO] * n for _ in range(n)]
            for v in basis:
                c = C(Q(rnd.randint(-3, 3), 2), rnd.randint(-1, 1))
                for k, e in v.items():
                    X[k // n][k % n] = X[k // n][k % n] + c * (e if isinstance(e, C) else C(e))
            G = cayley(X)
            if G is not None:
                S = mul(S0, G)
                assert mul(S, A, transpose(S)) == transpose(A) and mul(S, S) == unit(n)
                count += 1
    print("   for 6 matrices with a nonderogatory cosquare all %d matrices S that were tried are involutions" % count)
    print("CONFIRMED")


if __name__ == "__main__":
    main()
