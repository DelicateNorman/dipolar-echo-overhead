"""Independent integer matrix jets for a four-spin chain, and construction checks."""

from math import comb, lcm
import numpy as np
import sympy as s
from words import sample, check, cubic


def hamiltonians():
    # Diagonal zz, and pair flips from xx and yy. Pauli rather than spin units.
    ops = np.zeros((3, 16, 16), dtype=object)
    for i in range(16):
        for j in range(3):
            a, b = 1 << j, 1 << (j + 1)
            sign = (1 - 2 * int(bool(i & a))) * (1 - 2 * int(bool(i & b)))
            ops[0, i ^ (a | b), i] += 1
            ops[1, i ^ (a | b), i] -= sign
            ops[2, i, i] += sign
    return {name: 3 * ops[k] - sum(ops) for k, name in enumerate("XYZ")}


def matrix_check(rows):
    G = hamiltonians()
    d = lcm(2, *(t.denominator for _, t in rows))
    jet = [np.eye(16, dtype=object)] + [
        np.zeros((16, 16), dtype=object) for _ in range(5)
    ]
    # Increment powers by repeated multiplication on the left.
    for axis, t in rows:
        h = G[axis] * int(t * d)
        out = list(jet)
        for k in range(5):
            v = jet[k]
            for j in range(k + 1, 6):
                v = h @ v
                out[j] = out[j] + comb(j, k) * v
        jet = out
    h = -G["Z"] * (d // 2)
    target = np.eye(16, dtype=object)
    for k in range(1, 6):
        target = h @ target
        if not np.array_equal(jet[k], target):
            return k
    return 6


def constants():
    h = s.Rational(1, 3)
    b = s.Rational(4, 15) + 2 * (h**3 / 3 - h**5 / 5)
    loss = (1 / (4 * h * h) - 1 + h * h) / 96
    cube1 = 54 * b**2 / 12
    cube2 = (s.Rational(1, 12) + loss) * 96 / 25
    print("lower cubes", cube1, cube2)
    assert min(cube1, cube2) > s.Rational(18, 25) ** 3
    t, q = s.symbols("t q", positive=True)
    A = s.Rational(1, 2)
    mom = 2 * ((A - t) ** 2 / (A - q) ** 2 * (A**3 - t**3) + t**5 / q**2) / 3
    assert s.simplify(mom.subs(t, q)) == s.Rational(1, 12)
    assert s.simplify(mom.diff(t).subs(t, q) + (1 + 2 * q) / 3) == 0
    upper = 2**5 / (2 - s.root(8, 5))
    assert s.Rational(4043, 1000) ** 3 > upper
    print("upper", s.N(upper ** s.Rational(1, 3), 15))


def main():
    constants()
    for h in [1, 2, 4, 8, 16]:
        w = cubic(h)
        assert check(w, 3)[1] == s.Rational(1, 8 * h * h + 2)
        assert len(w) == 4 * h**3 + 5
        print("cubic", len(w), check(w, 3))
    a = sample()
    b = sample(altered=True)
    print("good", len(a), check(a, 5))
    print("control", len(b), check(b, 4))
    try:
        check(b, 5)
    except ValueError as error:
        print("rejected:", error)
    else:
        raise AssertionError("accepted an altered sequence")
    for name, w, bad in [("sample", a, 6), ("control", b, 5), ("cubic", cubic(1), 4)]:
        k = matrix_check(w)
        print("matrix", name, "matched through", k - 1, flush=True)
        assert k == bad


if __name__ == "__main__":
    main()
