"""Benchmark tables for ulamanticode-lab.  Run: python3 -m benchmarks.bench

Every number is exact (integer / Fraction) except the explicitly seeded
random samples (greedy anticodes, maximal-extension counts), whose seeds
are fixed so the tables reproduce.
"""

import itertools
import random
import time
from fractions import Fraction
from math import factorial

from ulamanticodelab.core import (
    all_cylinders,
    all_lifted_r1,
    ball_bound,
    ball_size_rsk,
    cylinder_members,
    distance_distribution,
    enum_max_anticodes,
    falling,
    family_diameter,
    greedy_anticode,
    intersection_distribution,
    lifted_members,
    lifted_size_formula,
    maximal_extensions,
    max_anticode,
)


def table1_distance_distribution():
    print("== 1. Distance distribution from identity (exact census) ==")
    for n in range(2, 9):
        dist = distance_distribution(n)
        row = [dist[d] for d in range(n)]
        print(f"n={n}: {row}  |B_1|={(n - 1) ** 2 + 1} (=(n-1)^2+1)")


def table2_max_census():
    print("\n== 2. Maximum anticode census vs (n)_d (seeded branch & bound) ==")
    for n, d in [(4, 1), (4, 2), (5, 1), (5, 2), (5, 3), (6, 1), (6, 2),
                 (7, 2), (8, 2), (9, 2), (10, 2)]:
        t0 = time.time()
        best, nodes, proved = max_anticode(n, d)
        print(
            f"n={n} d={d}: max={best} (n)_d={falling(n, d)} "
            f"proved={proved} nodes={nodes} t={time.time() - t0:.2f}s"
        )
    # d=3 at n=6: the colouring bound is too weak to finish quickly;
    # report the cap honestly instead of hiding it.
    best, nodes, proved = max_anticode(6, 3, node_cap=20_000)
    print(
        f"n=6 d=3: best found={best} (n)_d={falling(6, 3)} proved={proved} "
        f"nodes>{nodes} (cap; cylinder gives 120, proof unfinished)"
    )


def table3_extremals():
    print("\n== 3. Extremal anticodes containing identity: cylinders? ==")
    for n, d in [(4, 1), (4, 2), (5, 1), (5, 2), (6, 1), (6, 2)]:
        count, cyl, nodes, done = enum_max_anticodes(n, d)
        note = "d=n-2 degenerate" if d == n - 2 else "d<n-2"
        print(
            f"n={n} d={d} ({note}): extremals={count} cylinders={cyl} "
            f"nodes={nodes} done={done}"
        )


def table4_lifted_sizes():
    print("\n== 4. Lifted ball sizes and diameters (formula vs brute force) ==")
    for n, d in [(6, 2), (6, 3), (7, 3), (7, 4), (8, 4)]:
        for r in range(d // 2 + 1):
            f = d - 2 * r
            formula = lifted_size_formula(n, d, r)
            ratio = Fraction(formula, falling(n, d))
            line = (
                f"n={n} d={d} r={r} free={f}: size={formula} "
                f"(n)_d={falling(n, d)} ratio={ratio} ~{float(ratio):.4f}"
            )
            if n <= 7:
                fam = lifted_members(n, range(f), tuple(range(f, n)), r)
                assert len(fam) == formula
                line += f" diameter={family_diameter(fam)} (brute)"
            print(line)
    print("r=1, d=2 ratio ((n-1)^2+1)/(n(n-1)) as n grows:")
    for n in [6, 10, 20, 50, 200]:
        ratio = Fraction(lifted_size_formula(n, 2, 1), falling(n, 2))
        print(f"  n={n}: {ratio} ~{float(ratio):.6f}")


def table5_intersections():
    print("\n== 5. Intersections of distinct maximal families, n=6 d=2 ==")
    cyls = all_cylinders(6, 2)
    lifted = all_lifted_r1(6, 2)
    print(f"cylinders={len(cyls)} (size 30), lifted r=1={len(lifted)} (size 26)")
    for name, dist in [
        ("cylinder-cylinder", intersection_distribution(cyls)),
        ("cylinder-lifted  ", intersection_distribution(cyls, lifted)),
        ("lifted-lifted    ", intersection_distribution(lifted)),
    ]:
        print(f"{name}: {sorted(dist.items())}")


def table6_unique_extension():
    print("\n== 6. Maximal extensions of an s-subset (n=6, d=2, 8 seeded trials) ==")
    cyl = sorted(cylinder_members(6, (0, 1), (2, 3, 4, 5)))
    lifted = sorted(lifted_members(6, (), tuple(range(6)), 1))
    for name, fam in [("cylinder", cyl), ("lifted r=1", lifted)]:
        rng = random.Random(1)
        for s in [2, 3, 4, 6, 8, 10, 14, 20]:
            counts = [
                maximal_extensions(6, 2, rng.sample(fam, s))[0]
                for _ in range(8)
            ]
            print(
                f"{name} s={s}: extensions min={min(counts)} "
                f"median={sorted(counts)[4]} max={max(counts)}"
            )


def table7_greedy():
    print("\n== 7. Greedy random-order anticodes vs (n)_d (seeded trials) ==")
    rng = random.Random(3)
    for n, d, trials in [(7, 2, 20), (7, 3, 20), (8, 2, 5), (8, 3, 5)]:
        perms = list(itertools.permutations(range(n)))
        sizes = []
        for _ in range(trials):
            rng.shuffle(perms)
            sizes.append(len(greedy_anticode(n, d, perms)))
        print(
            f"n={n} d={d}: greedy min={min(sizes)} median={sorted(sizes)[len(sizes) // 2]} "
            f"max={max(sizes)} (n)_d={falling(n, d)}"
        )


def table8_trivial_bound():
    print("\n== 8. Trivial ball bound |B_d| vs conjectured (n)_d ==")
    for n, d in [(6, 2), (8, 2), (10, 2), (10, 3), (20, 3), (50, 4)]:
        bound = ball_bound(n, d)
        print(
            f"n={n} d={d}: |B_d|={bound} (n)_d={falling(n, d)} "
            f"ratio={Fraction(bound, falling(n, d))} "
            f"~{bound / falling(n, d):.2f}"
        )


def table9_degenerate():
    print("\n== 9. Degenerate diameters d=n-2 and d=n-1 ==")
    for n in range(3, 9):
        # d=n-2 forbids exactly reverse pairs: max = n!/2, extremals are
        # transversals of the reverse matching: 2^(n!/2) of them.
        print(
            f"n={n} d={n - 2}: max=n!/2={factorial(n) // 2} "
            f"(n)_d={falling(n, n - 2)} extremals=2^{factorial(n) // 2} "
            f"cylinders={n * (n - 1)}"
        )
    for n in range(3, 8):
        print(
            f"n={n} d={n - 1}: whole S_n, max=n!={factorial(n)} "
            f"(n)_d={falling(n, n - 1)}"
        )


def table10_ball_growth():
    print("\n== 10. Ball sizes |B_r(S_n)| by RSK hook-length (exact) ==")
    for n in [10, 15, 20, 30]:
        row = [ball_size_rsk(n, r) for r in range(5)]
        print(f"n={n}: r=0..4 -> {row}")


if __name__ == "__main__":
    t0 = time.time()
    table1_distance_distribution()
    table2_max_census()
    table3_extremals()
    table4_lifted_sizes()
    table5_intersections()
    table6_unique_extension()
    table7_greedy()
    table8_trivial_bound()
    table9_degenerate()
    table10_ball_growth()
    print(f"\ntotal {time.time() - t0:.1f}s")
