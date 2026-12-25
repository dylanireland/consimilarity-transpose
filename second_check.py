#!/usr/bin/env python3
"""Second check of the paper. It shares no code with verify.py and uses another way to count.

Every square matrix A is consimilar to a real matrix R: S^(-1) A conj(S) = R. Then U = S M S^* gives all solutions
of A conj(U) = U A^T, where M = X + iY runs through the solutions of R conj(M) = M R^T, that is, X and Y are real with

    R X = X R^T   and   R Y = -Y R^T.

U is Hermitian if X is symmetric and Y is skew-symmetric, and skew-Hermitian if X is skew-symmetric and Y is symmetric.
So Theorem 1.2 can be tested with real matrices only. The program goes through all real Jordan forms with eigenvalues
from a small list up to order 6. It finds the four dimensions with fractions, and compares them with

    d = sum of min(p, q) over all ordered pairs of Jordan blocks of R^2 with the same eigenvalue (p, q their orders).

It also builds a skew-Hermitian solution from two eigenvectors of R^2 (another proof that it exists), and it tests
Theorem 1.3 for A = K + K (direct sum) with the matrices S0 x rotation (tensor product).

Python 3, no packages. The last line is CONFIRMED, or the program stops with an error.
"""
from fractions import Fraction
import random


def rank(rows):
    rows = [r[:] for r in rows if any(r)]
    rk = 0
    width = len(rows[0]) if rows else 0
    for c in range(width):
        p = next((i for i in range(rk, len(rows)) if rows[i][c]), None)
        if p is None:
            continue
        rows[rk], rows[p] = rows[p], rows[rk]
        top = rows[rk]
        for i in range(rk + 1, len(rows)):
            if rows[i][c]:
                t = Fraction(rows[i][c]) / top[c]
                rows[i] = [x - t * y if y else x for x, y in zip(rows[i], top)]
        rk += 1
    return rk


def dimension(R, sign, sym):
    """Dimension of the real Z with R Z = sign Z R^T and Z^T = sym Z."""
    n = len(R)
    index, k = {}, 0
    for i in range(n):
        for j in range(i, n):
            if i != j or sym == 1:
                index[i, j] = (k, 1)
                index[j, i] = (k, sym)
                k += 1
    if not k:
        return 0
    rows = []
    for i in range(n):
        for j in range(n):
            row = [0] * k
            for l in range(n):
                if R[i][l] and (l, j) in index:
                    m, s = index[l, j]
                    row[m] += s * R[i][l]
                if R[j][l] and (i, l) in index:
                    m, s = index[i, l]
                    row[m] -= sign * s * R[j][l]
            rows.append(row)
    return k - rank(rows)


# A real Jordan form is a list of (a, b, k): b = 0 one block of order k for the eigenvalue a,
# b > 0 a block of order 2k for the pair a + ib, a - ib.

def build(form):
    n = sum(k if b == 0 else 2 * k for a, b, k in form)
    R = [[0] * n for _ in range(n)]
    s = 0
    for a, b, k in form:
        if b == 0:
            for i in range(k):
                R[s + i][s + i] = a
                if i + 1 < k:
                    R[s + i][s + i + 1] = 1
            s += k
        else:
            for i in range(k):
                p = s + 2 * i
                R[p][p] = R[p + 1][p + 1] = a
                R[p][p + 1], R[p + 1][p] = b, -b
                if i + 1 < k:
                    R[p][p + 2] = R[p + 1][p + 3] = 1
            s += 2 * k
    return R


def blocks_of_square(form):
    """(eigenvalue as a pair of integers, order) for the Jordan blocks of R^2, R nonsingular."""
    out = []
    for a, b, k in form:
        for c in {b, -b}:
            out.append(((a * a - c * c, 2 * a * c), k))
    return out


def forms(n):
    kinds = [(a, 0) for a in (1, -1, 2, -2)] + [(0, 1), (0, 2), (1, 1), (-1, 1), (1, 2)]
    parts = [(a, b, k) for a, b in kinds for k in range(1, n + 1) if (k if b == 0 else 2 * k) <= n]

    def rest(first, left):
        if not left:
            yield ()
        for t in range(first, len(parts)):
            size = parts[t][2] * (1 if parts[t][1] == 0 else 2)
            if size <= left:
                for f in rest(t, left - size):
                    yield (parts[t],) + f

    return rest(0, n)


# ---------------------------------------------------------------- complex matrices as lists of pairs, small helper set

def cmul(p, q):
    return (p[0] * q[0] - p[1] * q[1], p[0] * q[1] + p[1] * q[0])


def product(A, B):
    n, m, l = len(A), len(B[0]), len(B)
    out = []
    for i in range(n):
        row = []
        for j in range(m):
            x = y = 0
            for k in range(l):
                u, v = cmul(A[i][k], B[k][j])
                x += u
                y += v
            row.append((x, y))
        out.append(row)
    return out


def conjugate(A):
    return [[(x, -y) for x, y in r] for r in A]


def trans(A):
    return [list(c) for c in zip(*A)]


def adjoint(A):
    return conjugate(trans(A))


def random_pair(rnd, n):
    """S and S^(-1), both with entries in Z[i], as a product of elementary matrices."""
    S = [[(int(i == j), 0) for j in range(n)] for i in range(n)]
    T = [r[:] for r in S]
    for _ in range(3 * n):
        i, j = rnd.sample(range(n), 2) if n > 1 else (0, 0)
        if i == j:
            break
        c = (rnd.randint(-1, 1), rnd.randint(-1, 1))
        for k in range(n):                       # S -> S (1 + c E_ij), T -> (1 - c E_ij) T
            u, v = cmul(S[k][i], c)
            S[k][j] = (S[k][j][0] + u, S[k][j][1] + v)
        for k in range(n):
            u, v = cmul(c, T[j][k])
            T[i][k] = (T[i][k][0] - u, T[i][k][1] - v)
    assert product(S, T) == [[(int(i == j), 0) for j in range(n)] for i in range(n)]
    return S, T


def eigenvector_solution(rnd, form):
    """For real eigenvalues only: M from two eigenvectors u, v of R^2 for the same eigenvalue, then U = i S M S^*."""
    start, s = [], 0
    for a, b, k in form:
        start.append((a, s))
        s += k
    n = s
    for x in range(len(start)):
        for y in range(x):
            (a, p), (c, q) = start[x], start[y]
            if abs(a) != abs(c):
                continue
            M = [[(0, 0)] * n for _ in range(n)]    # u = e_p, v = e_q are eigenvectors of R for a and c
            if a == -c:
                M[p][q] = M[q][p] = (1, 0)          # symmetric, R M = -M R^T
            else:
                M[p][q], M[q][p] = (0, 1), (0, -1)  # i times a skew-symmetric matrix, R conj(M) = -M R^T
            R = [[(e, 0) for e in r] for r in build(form)]
            S, T = random_pair(rnd, n)
            A = product(product(S, R), conjugate(T))
            U = [[(-y1, x1) for x1, y1 in r] for r in product(product(S, M), adjoint(S))]
            assert product(A, conjugate(U)) == product(U, trans(A))
            assert adjoint(U) == [[(-x1, -y1) for x1, y1 in r] for r in U]
            assert any(e != (0, 0) for r in U for e in r)
            return True
    return False


def congruence_test(rnd, k, conjugated):
    """A = K + K, K = H_2k(m): S = S0 x (3/5 4/5; -4/5 3/5) is a congruence of A with A^T, but no (con)involution."""
    f = Fraction
    m = (rnd.choice([2, 3, -2, 1, -1]), rnd.randint(1, 2))
    n = 2 * k
    K = [[(0, 0)] * n for _ in range(n)]
    S0 = [[(0, 0)] * n for _ in range(n)]
    for i in range(k):
        K[i][k + i] = (1, 0)
        K[k + i][i] = m
        if i + 1 < k:
            K[k + i][i + 1] = (1, 0)
        S0[i][n - 1 - i] = S0[n - 1 - i][i] = (1, 0)
    rot = [[f(3, 5), f(4, 5)], [f(-4, 5), f(3, 5)]]
    two = [[1, 0], [0, 1]]

    def tensor(X, Y):
        return [[(e[0] * y, e[1] * y) for e in r for y in s] for r in X for s in Y]

    A, S = tensor(K, two), tensor(S0, rot)
    flip = adjoint if conjugated else trans
    assert product(product(S, A), flip(S)) == trans(A)
    square = product(S, conjugate(S) if conjugated else S)
    assert square != [[(int(i == j), 0) for j in range(2 * n)] for i in range(2 * n)]


def main():
    rnd = random.Random(12)
    total = 0
    for n in range(1, 7):
        count = derogatory = built = 0
        for form in forms(n):
            R = build(form)
            sq = blocks_of_square(form)
            assert sum(k for _, k in sq) == n
            d = sum(min(p, q) for e, p in sq for g, q in sq if e == g)
            hermitian = dimension(R, 1, 1) + dimension(R, -1, -1)
            skew = dimension(R, 1, -1) + dimension(R, -1, 1)
            assert 2 * hermitian == d + n and 2 * skew == d - n, (form, d, hermitian, skew)
            repeated = len({e for e, _ in sq}) < len(sq)
            assert (skew > 0) == repeated
            derogatory += repeated
            if n <= 4 and all(b == 0 for _, b, _ in form):
                assert eigenvector_solution(rnd, form) == repeated
                built += repeated
            count += 1
        total += count
        print("order %d: %d real Jordan forms, R^2 is not nonderogatory for %d of them, dimensions right%s"
              % (n, count, derogatory, "; %d solutions from eigenvectors" % built if built else ""))
    for k in range(1, 4):
        for conjugated in (False, True):
            congruence_test(rnd, k, conjugated)
    print("congruences with the transpose that are not involutions (coninvolutions): right")
    print("CONFIRMED")


if __name__ == "__main__":
    main()
