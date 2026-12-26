"""Exact path and sparse-entry checks for The first missing path.

Run with Python 3.10+ and its standard library. No simulation code is imported.
If long.csv is alongside this file, also check every saved operation count.
"""
import csv
from fractions import Fraction
from itertools import combinations_with_replacement
from math import comb, factorial
from pathlib import Path


def path_ratio(r, start, reverse):
    """Enumerate assignments of the r+1 shortest-path hops to the five layers.

    Divide out the common hopping product and (-i h)^(r+1). For k hops in
    one exponential the remaining coefficient is its signed duration^k / k!.
    The exact unsplit path has coefficient 1 / (r+1)! in these units.
    """
    m = r + 1
    a, b, c = {0}, {r}, {0, r}
    # Read the symmetric product in application order. Durations use half steps.
    layers = ((a, 1), (c, -1), (b, 2), (c, -1), (a, 1))
    edges = [(start + j) % (2*r) for j in range(m)]
    if reverse:
        edges.reverse()
    total = Fraction(0)
    for assignment in combinations_with_replacement(range(len(layers)), m):
        if any(edge in layers[i][0] for edge, i in zip(edges, assignment)):
            continue
        weight = Fraction(1)
        for i, (_, duration) in enumerate(layers):
            k = assignment.count(i)
            weight *= Fraction(duration, 2)**k / factorial(k)
        total += weight
    return total * factorial(m)


def check_paths():
    for r in range(1, 9):
        # Start on either cut and traverse the same edges in both directions.
        ratios = [path_ratio(r, start, rev)
                  for start in (0, r) for rev in (False, True)]
        missing = Fraction(1, 2**r) if r % 2 == 0 else Fraction(0)
        assert ratios == [1 - missing]*4, (r, ratios)
        if r == 2:
            # At J=1, (-i)^3 times three negative hops gives -i.
            # Each endpoint factor restores half the missing coefficient.
            assert (1-ratios[0]) / (2*factorial(3)) == Fraction(1, 48)
        print(f"r={r}  retained={ratios[0]}  missing={missing}")


def entries(width):
    """Count allowed row-column pairs at fixed spin populations.

    For one spin choose a shared exterior configuration, then independently
    choose the occupied input and output modes within the block. The two spins
    have equal counts. An endpoint rotation has the width-two pattern because
    intermediate occupations affect its sign but cannot change.
    """
    one_spin = sum(comb(11-width, 8-k) * comb(width, k)**2
                   for k in range(width+1))
    return one_spin**2


def operation_counts():
    """Return matrix applications and stored entries over 500 reporting steps.

    The archived gates store the full number-conserving pattern. A diagonal
    phase counts as width one. This checks storage, not elapsed time or FLOPs.
    """
    a, b, c = (1, 4, 4, 2), (3, 4, 4), (1, 2, 2, 2, 2, 2)
    symmetric = a + c + b + c + a
    repair = (2,)*4
    bonds = (2,)*5
    # Five Suzuki stages share four adjacent outer half-layers. The dimer
    # even layer has an uncovered site requiring its own diagonal phase.
    steps = {
        "Suzuki4": bonds*16 + (1,)*5,
        "dimer4": (bonds + (1,))*6 + bonds*5,
        "overlap": a + c + b,
        "symmetric": symmetric,
        "corrected": repair + symmetric + repair,
    }
    return {name: (500*len(widths), 500*sum(map(entries, widths)))
            for name, widths in steps.items()}


def check_costs():
    counts = operation_counts()
    assert counts == {
        "Suzuki4": (42500, 2314822500),
        "dimer4": (30500, 1626322500),
        "overlap": (6500, 1084954500),
        "symmetric": (11500, 1689007500),
        "corrected": (15500, 1913683500),
    }, counts
    for method, (calls, stored) in counts.items():
        print(f"{method:10} {calls:6,} applications  {stored:13,} entries")

    archive = Path(__file__).with_name("long.csv")
    if not archive.is_file():
        print("No long.csv present. Checked the quoted counts only.")
        return
    seen = set()
    with archive.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            method, u = row["method"], int(row["U"])
            assert (method, u) not in seen and Fraction(row["h"]) == Fraction(1, 10)
            observed = int(row["matvecs"]), int(row["stored_entries_applied"])
            assert observed == counts[method], (method, u, observed)
            seen.add((method, u))
    assert seen == {(method, u) for method in counts for u in range(21)}
    print(f"Verified all {len(seen)} archived operation counts.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the checks.")
    check_paths()
    check_costs()
