"""Check through degree k in both free letters. Input rows: axis and rational duration."""

import argparse
from fractions import Fraction as Q
from itertools import product
from math import comb, lcm
import json


def flip(word, p):
    return [(p["XYZ".index(a)], t) for a, t in word]


def merge(rows):
    out = []
    for a, t in rows:
        if out and a == out[-1][0]:
            out[-1] = (a, out[-1][1] + t)
        else:
            out.append((a, t))
    return out


def sample(*, altered=False):
    A = [("X", 1), ("Y", 2), ("X", 1)]
    B = flip(A, "YXZ")
    C = [("X", 2), ("Z", 1), ("Y", 2)]
    library = [A + B + C, A + C + B, C + B + A, B + A + C, B + C + A, C + A + B]
    recipe = [
        (0, "XYZ", 7),
        (0, "XZY", 3),
        (1, "ZXY", 1),
        (2, "XYZ", 4),
        (2, "ZXY", 5),
        (4, "XZY", 5),
    ]
    if altered:
        recipe[0] = (1, "XYZ", 7)
    out = []
    for i, p, k in recipe:
        x = flip(library[i], p)
        x = x + x[::-1]
        if p[2] != "Z":
            x = x + [(p[2], 10)]
        out += (x + flip(x, "YXZ")) * k
    return [(a, Q(t, 440)) for a, t in merge(out)]


def cubic(h=1):
    if type(h) is not int or h < 1:
        raise ValueError("positive integer required")
    n = 2 * h**3
    a = Q(1, 4 * n + 2 * h)
    A = [("X", a), ("Y", 2 * a), ("X", a)]
    C = [("X", 2 * h * a), ("Z", h * a), ("Y", 2 * h * a)]
    return merge(A * (n // 2) + flip(A, "YXZ") * (n // 2) + C)


def check(rows, k=5):
    if not rows or any(a not in ("X", "Y", "Z") or d <= 0 for a, d in rows):
        raise ValueError("axes or positive durations")
    unit = lcm(2, *(d.denominator for _, d in rows))
    keys = ["".join(w) for j in range(k, 0, -1) for w in product("XY", repeat=j)]
    state = {w: 0 for w in keys}
    state[""] = 1
    for a, d in rows:
        step = int(unit * d) * (-1 if a == "Z" else 1)
        for w in keys:
            for i, b in enumerate(w[::-1], 1):
                if b != a and a != "Z":
                    break
                state[w] += comb(len(w), i) * step**i * state[w[:-i]]
    for w in reversed(keys):
        if state[w] != (unit // 2) ** len(w):
            raise ValueError("wrong coefficient at " + w)
    return len(keys), sum(d for a, d in rows if a == "Z")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("path", nargs="?")
    p.add_argument("--degree", choices=(3, 4, 5), type=int, default=5)
    p.add_argument("--bound", type=Q, help="maximum allowed total Z time")
    p.add_argument("--export", action="store_true", help="print the sample as JSON")
    opt = p.parse_args()
    if opt.export:
        print(json.dumps([[a, str(d)] for a, d in sample()]))
        return
    try:
        if opt.path:
            with open(opt.path) as f:
                data = json.load(f)
            if type(data) is not list or any(
                type(r) is not list or len(r) != 2 or type(r[1]) not in (str, int)
                for r in data
            ):
                raise ValueError("use [axis,integer or quoted rational] rows")
            rows = [(a, Q(d)) for a, d in data]
        else:
            rows = sample()
        count, cost = check(rows, opt.degree)
        if opt.bound is not None and cost > opt.bound:
            raise ValueError("Z budget exceeded")
        print(len(rows), "intervals;", count, "word coefficients matched; Z time", cost)
    except (ValueError, ZeroDivisionError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
