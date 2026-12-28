"""Exact four-spin tests. No floating point arithmetic."""

from itertools import combinations, product
from collections import Counter
from sympy import Matrix


def basis(a, b=0, c=0, d=0, e=0):
    # Coefficients in the Pauli basis, on the three bonds of an open chain.
    t = ((a + b, c, d), (c, a - b, e), (d, e, -2 * a))
    return {
        tuple([0] * j + [i + 1, k + 1] + [0] * (2 - j)): t[i][k]
        for j, i, k in product(range(3), repeat=3)
        if t[i][k]
    }


def bracket(A, B):
    # [A,B]/(2i) on Hermitian Pauli combinations
    out = Counter()
    for x, a in A.items():
        for y, b in B.items():
            j = 0
            for u, v in zip(x, y):
                if u and v and u != v:
                    j += 1 if (v - u) % 3 == 1 else -1
            if j % 2:
                z = tuple(u ^ v for u, v in zip(x, y))
                out[z] += (1 if j % 4 == 1 else -1) * a * b
    return {k: v for k, v in out.items() if v}


def matrix(columns):
    rows = sorted(set().union(*columns))
    return rows, Matrix([[col.get(row, 0) for col in columns] for row in rows])


def axes():
    X, Y = basis(1, 3), basis(1, -3)
    P = bracket(X, Y)
    L = [bracket(a, P) for a in [X, Y]]
    M = [bracket(X, L[0]), bracket(Y, L[0]), bracket(Y, L[1])]
    N = [bracket(a, b) for a, b in product([X, Y], M)]
    for j, level in enumerate(([X, Y], [P], L, M, N), 1):
        rows, A = matrix(level)
        pick = A.T.rref()[1]
        assert len(pick) == len(level)
        det = A[list(pick), :].det()
        assert det
        print(
            j,
            "rank",
            len(pick),
            "minor",
            det,
            ["".join("IXYZ"[t] for t in rows[i]) for i in pick],
        )


def arbitrary():
    V = [basis(*[int(i == j) for i in range(5)]) for j in range(5)]
    idx = [(i, j, k) for i in range(5) for j, k in combinations(range(5), 2)]
    cols = [bracket(V[i], bracket(V[j], V[k])) for i, j, k in idx]
    rows, A = matrix(cols)
    pick = A.T.rref()[1]
    sub = A[list(pick), :]
    rhs = Matrix([int(j == 0 and i == k and i in [1, 2]) for i, j, k in idx])
    coeff = sub.T.gauss_jordan_solve(rhs)[0]
    assert sub.T * coeff == rhs
    print("third rank", len(pick), "equations checked", len(rhs))
    for row, v in zip(pick, coeff):
        if v:
            print("".join("IXYZ"[t] for t in rows[row]), v)
    single = Matrix([int(j == 0 and i == k == 1) for i, j, k in idx])
    assert sub.col_join(single.T).rank() > len(pick)
    print("single transverse component not isolated on this chain")


if __name__ == "__main__":
    axes()
    arbitrary()
