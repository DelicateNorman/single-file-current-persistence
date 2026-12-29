"""Exhaustive labelled histories on small boxes."""

from fractions import Fraction
from itertools import product

from verify import SCALE, trajectory


def require(ok):
    if not ok:
        raise ArithmeticError("mismatch")


def audit(r, steps):
    bonds = 2 * r - 1
    mcount = [0] * (steps + 1)
    alive = [0] * (steps + 1)
    hot = [0] * (steps + 1)
    total = [0] * (steps + 1)

    def tree(a, initial, selected, m, record):
        # Net current equals final minus initial population in the right half.
        j = sum(a[r:]) - initial
        peak = max(j, record)
        total[m] += 1
        mcount[m] += peak
        if peak == 0:
            alive[m] += 1
            hot[m] += int(selected)
        if m < steps:
            for i in range(bonds):
                a[i], a[i + 1] = a[i + 1], a[i]
                tree(a, initial, selected, m + 1, peak)
                a[i], a[i + 1] = a[i + 1], a[i]

    for bits in product((0, 1), repeat=2 * r):
        tree(list(bits), sum(bits[r:]), bits[r - 1 : r + 1] == (1, 0), 0, 0)
    for m, (p, q) in enumerate(trajectory(r, steps)):
        require(total[m] == 2 ** (2 * r) * bonds**m)
        for actual, num in ((p, alive[m]), (q, 4 * hot[m])):
            exact = Fraction(num, total[m])
            lower = Fraction(
                int((actual * SCALE * 2 ** (2 * r)).unique_fmpz()), SCALE * 2 ** (2 * r)
            )
            require(lower <= exact <= lower + Fraction(m, SCALE))
        if m < steps:
            require(mcount[m + 1] - bonds * mcount[m] == hot[m])
    print(
        "sites",
        2 * r,
        "terminal histories",
        total[steps],
        "all lower counts and record increments agree",
    )


def main():
    for r, n in ((1, 7), (2, 8), (3, 6)):
        audit(r, n)


if __name__ == "__main__":
    main()
