"""Outward integer rounding for a finite-box survival recurrence."""

import json
from pathlib import Path

import numpy as np
from flint import arb, ctx

ctx.prec = 160
RADIUS = 8
SCALE = 1 << 43
STEPS = 72


def require(ok):
    if not ok:
        raise ValueError("uncertified bound")


def trajectory(r, steps):
    require(1 <= r <= 8)
    bonds = 2 * r - 1
    states = np.arange(1 << (2 * r), dtype=np.int64)
    tables = []
    for i in range(bonds):
        flux = ((states >> i) & 1) - ((states >> (i + 1)) & 1)
        change = states ^ (abs(flux) * (3 << i))
        if i == r - 1:
            special = change
            jumps = flux
        else:
            tables.append(change)
    hot = jumps == 1
    h = np.full((r + 1, states.size), SCALE, dtype=np.int64)
    for m in range(steps + 1):
        mean = arb(int(h[0].sum())) / (states.size * SCALE)
        selected = arb(int(h[0, hot].sum())) / (int(hot.sum()) * SCALE)
        yield mean, selected
        if m == steps:
            break
        result = np.zeros_like(h)
        for perm in tables:
            result[:-1] += h[:-1, perm]
        for j in range(r):
            result[j] += np.where(j >= jumps, h[j - jumps, special], 0)
        h = result // bonds
        h[r] = SCALE


def values(r, steps, times):
    records = list(trajectory(r, steps))
    for t in times:
        lam = arb(2 * r - 1) * t / 2
        w = (-lam).exp()
        a, b = arb(0), arb(0)
        norm = arb(0)
        for m, (p, q) in enumerate(records):
            norm += w
            a += w * p
            b += w * q
            w = w * lam / (m + 1)
        err = 1 - norm + arb(steps) / SCALE
        for name, val in (("q", a), ("hot", b)):
            path = 2 * (arb(t) / 2) ** r / arb.fac_ui(r)
            yield name + str(t), val - path, val + path + err


def check(row, lo, hi):
    require(type(row) is list and len(row) == 2 and all(type(a) is int for a in row))
    a, b = row
    require(0 < a < 10**6 * lo < 10**6 * hi < b < 10**6 and b - a <= 110)


def main():
    data = json.loads(Path(__file__).with_name("bounds.json").read_text())
    require(set(data) == {"q1", "q2", "hot1", "hot2"})
    bad = 0
    for key, lo, hi in values(RADIUS, STEPS, (1, 2)):
        row = data[key]
        check(row, lo, hi)
        print(key, row, "in millionths")
        a, b = row
        for wrong in ([b, a], [b, b + 1], [a - 1, a], [a, float(b)]):
            try:
                check(wrong, lo, hi)
            except ValueError:
                bad += 1
            else:
                raise RuntimeError("accepted a negative control")
    print("rejected", bad)


if __name__ == "__main__":
    main()
