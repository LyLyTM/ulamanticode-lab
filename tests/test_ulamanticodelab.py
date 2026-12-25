import itertools
import random
import unittest
from fractions import Fraction
from math import factorial

from ulamanticodelab.core import (
    all_cylinders,
    all_lifted_r1,
    ball_bound,
    ball_members,
    ball_size_rsk,
    cylinder_members,
    distance_distribution,
    enum_max_anticodes,
    falling,
    family_diameter,
    greedy_anticode,
    hook_f,
    intersection_distribution,
    lifted_members,
    lifted_size_formula,
    lis_len,
    maximal_extensions,
    max_anticode,
    ulam_dist,
)


class TestDistance(unittest.TestCase):
    def test_lis(self):
        self.assertEqual(lis_len([3, 1, 2]), 2)
        self.assertEqual(lis_len([5, 4, 3, 2, 1]), 1)
        self.assertEqual(lis_len([]), 0)

    def test_dist_examples(self):
        self.assertEqual(ulam_dist((0, 1, 2), (0, 1, 2)), 0)
        self.assertEqual(ulam_dist((0, 1, 2), (2, 1, 0)), 2)
        self.assertEqual(ulam_dist((0, 1, 2, 3), (1, 0, 3, 2)), 2)

    def test_metric_census_n5(self):
        perms = list(itertools.permutations(range(5)))
        for p in perms:
            for q in perms:
                self.assertEqual(ulam_dist(p, q), ulam_dist(q, p))
                self.assertEqual(ulam_dist(p, q) == 0, p == q)
        rng = random.Random(7)
        for _ in range(3000):
            p, q, r = (rng.choice(perms) for _ in range(3))
            self.assertLessEqual(
                ulam_dist(p, r), ulam_dist(p, q) + ulam_dist(q, r)
            )

    def test_max_distance_is_n_minus_1_unique(self):
        # distance n-1 iff q is the exact reverse of p
        for n in range(2, 7):
            dist = distance_distribution(n)
            self.assertEqual(dist[n - 1], 1)
            self.assertEqual(sum(dist.values()), factorial(n))

    def test_distribution_n6(self):
        dist = distance_distribution(6)
        self.assertEqual(
            [dist[d] for d in range(6)], [1, 25, 181, 381, 131, 1]
        )


class TestBalls(unittest.TestCase):
    def test_hook_f(self):
        self.assertEqual(hook_f((3, 2, 1)), 16)
        self.assertEqual(hook_f((4,)), 1)
        self.assertEqual(hook_f((1, 1, 1, 1)), 1)

    def test_ball1_closed_form(self):
        for n in range(2, 13):
            self.assertEqual(ball_size_rsk(n, 1), (n - 1) ** 2 + 1)

    def test_rsk_matches_bruteforce(self):
        for n in range(2, 8):
            for r in range(n):
                self.assertEqual(ball_size_rsk(n, r), len(ball_members(n, r)))

    def test_ball_bound_far_above_falling(self):
        # the trivial bound |B_d| is much weaker than (n)_d
        self.assertEqual(ball_bound(10, 2), 2603)
        self.assertEqual(falling(10, 2), 90)


class TestFamilies(unittest.TestCase):
    def test_cylinder_size_and_diameter(self):
        for n, d in [(5, 2), (6, 2), (6, 3), (7, 3)]:
            cyl = cylinder_members(n, range(d), range(d, n))
            self.assertEqual(len(cyl), falling(n, d))
            self.assertEqual(family_diameter(cyl), d)

    def test_lifted_size_formula_matches_bruteforce(self):
        for n, d in [(5, 2), (6, 2), (6, 3), (7, 3), (7, 4)]:
            for r in range(d // 2 + 1):
                f = d - 2 * r
                fam = lifted_members(n, range(f), tuple(range(f, n)), r)
                self.assertEqual(len(fam), lifted_size_formula(n, d, r))
                self.assertEqual(family_diameter(fam), d)

    def test_lifted_r1_ratio_exact(self):
        # |lifted r=1| / (n)_2 = ((n-1)^2+1) / (n(n-1)) -> 1 from below
        for n in range(4, 30):
            ratio = Fraction(lifted_size_formula(n, 2, 1), falling(n, 2))
            self.assertEqual(
                ratio, Fraction((n - 1) ** 2 + 1, n * (n - 1))
            )
            self.assertLess(ratio, 1)

    def test_distinct_family_counts(self):
        self.assertEqual(len(all_cylinders(6, 2)), 360)  # 6! / 2!
        self.assertEqual(len(all_lifted_r1(6, 2)), 720)  # every centre

    def test_intersections_n6_d2(self):
        cyls = all_cylinders(6, 2)
        lifted = all_lifted_r1(6, 2)
        self.assertEqual(
            max(intersection_distribution(cyls)), 12
        )
        self.assertEqual(
            max(intersection_distribution(cyls, lifted)), 12
        )
        self.assertEqual(
            max(intersection_distribution(lifted)), 10
        )


class TestCensus(unittest.TestCase):
    def test_max_anticode_equals_falling(self):
        for n, d in [(4, 1), (4, 2), (5, 1), (5, 2), (5, 3),
                     (6, 1), (6, 2), (7, 2), (8, 2)]:
            best, nodes, proved = max_anticode(n, d)
            self.assertTrue(proved, (n, d))
            self.assertEqual(best, falling(n, d), (n, d))

    def test_extremals_are_exactly_cylinders(self):
        # d < n-2: extremals containing identity = cylinders through it
        for n, d, expected in [(5, 1, 5), (5, 2, 10), (6, 1, 6), (6, 2, 15)]:
            count, cyl, nodes, done = enum_max_anticodes(n, d)
            self.assertTrue(done)
            self.assertEqual(count, expected)
            self.assertEqual(cyl, expected)

    def test_d_equals_n_minus_2_extremals_explode(self):
        # n=4, d=2=n-2: 2^11 extremals through identity, only 6 cylinders
        count, cyl, nodes, done = enum_max_anticodes(4, 2)
        self.assertTrue(done)
        self.assertEqual(count, 2048)
        self.assertEqual(cyl, 6)

    def test_reverse_matching_obstruction(self):
        # d = n-2 forbids exactly the reverse pairs: max = n!/2
        n = 5
        perms = list(itertools.permutations(range(n)))
        bad = [
            (p, q)
            for p in perms
            for q in perms
            if ulam_dist(p, q) > n - 2
        ]
        self.assertTrue(all(q == p[::-1] for p, q in bad))
        self.assertEqual(len(bad), factorial(n))  # one reverse per p


class TestExtensionsAndGreedy(unittest.TestCase):
    def test_unique_extension_for_large_subset(self):
        n, d = 6, 2
        cyl = sorted(cylinder_members(n, (0, 1), (2, 3, 4, 5)))
        rng = random.Random(1)
        # a 20-subset of the 30-cylinder extends uniquely (to the cylinder)
        count, lo, hi = maximal_extensions(n, d, rng.sample(cyl, 20))
        self.assertEqual(count, 1)
        self.assertEqual(hi, 30)

    def test_many_extensions_for_small_subset(self):
        n, d = 6, 2
        cyl = sorted(cylinder_members(n, (0, 1), (2, 3, 4, 5)))
        rng = random.Random(1)
        count, lo, hi = maximal_extensions(n, d, rng.sample(cyl, 2))
        self.assertGreater(count, 100)
        self.assertEqual(hi, 30)  # max extension is still a cylinder

    def test_greedy_never_beats_bound(self):
        rng = random.Random(3)
        for n, d in [(7, 2), (7, 3), (8, 2)]:
            perms = list(itertools.permutations(range(n)))
            for _ in range(5):
                rng.shuffle(perms)
                fam = greedy_anticode(n, d, perms)
                self.assertLessEqual(len(fam), falling(n, d))
                self.assertLessEqual(family_diameter(fam), d)


if __name__ == "__main__":
    unittest.main()
