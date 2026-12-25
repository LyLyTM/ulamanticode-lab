"""Exact-arithmetic laboratory for the Ulam diametric problem.

Inspired by Sun--Zhao--Ge, "The Ulam diametric problem for permutations:
structure, exact bounds, and stability" (arXiv:2612.40620, abstract only).

The Ulam distance between permutations p, q of {0, ..., n-1} is
    d(p, q) = n - LCS(p, q),
the minimum number of symbols to delete from each so the remainders agree.
An anticode of diameter at most d is a family pairwise at distance <= d.
The abstract states the Devlin--Douhovnikoff conjecture, confirmed there
for n above a threshold of the form 2^{d + O(d^{2/3})}: every anticode of
diameter at most d has size at most (n)_d = n! / (n-d)!, and for d < n-2
the extremal families are precisely the cylinders with d free symbols
(the other n-d symbols keep a fixed relative order).  More generally,
large anticodes have a unique maximal extension, a "lifted Ulam ball":
insert d - 2r free symbols arbitrarily into a Ulam ball of radius r.
Lifted balls of radii 0 and 1 both have size n^d + O_d(n^{d-1}), yet two
distinct maximal lifted balls meet in only O_d(n^{d-1}) permutations.

This lab does not reproduce the authors' proof or threshold.  It checks
the statements exactly at small n: full max-clique censuses of the
diameter-d graph (seeded branch and bound with a colouring bound),
enumeration of extremal anticodes, exact sizes/diameters/intersections
of cylinders and lifted balls, ball sizes by the RSK hook-length formula,
unique-maximal-extension counts by Bron--Kerbosch, and the degenerate
cases d = n-2 and d = n-1 where extremals are far from unique.

Standard library only; all counts are exact integers or Fractions.
"""

from bisect import bisect_left
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import factorial

__all__ = [
    "lis_len",
    "lcs_len",
    "ulam_dist",
    "dist_from_identity",
    "falling",
    "distance_distribution",
    "partitions_of",
    "hook_f",
    "ball_size_rsk",
    "ball_members",
    "cylinder_members",
    "lifted_members",
    "lifted_size_formula",
    "family_diameter",
    "max_anticode",
    "enum_max_anticodes",
    "maximal_extensions",
    "all_cylinders",
    "all_lifted_r1",
    "intersection_distribution",
    "greedy_anticode",
    "ball_bound",
]


# --------------------------------------------------------------------------
# Ulam distance
# --------------------------------------------------------------------------

def lis_len(seq):
    """Length of a longest strictly increasing subsequence (patience)."""
    tails = []
    for x in seq:
        i = bisect_left(tails, x)
        if i == len(tails):
            tails.append(x)
        else:
            tails[i] = x
    return len(tails)


def lcs_len(p, q):
    """LCS length of two permutations of the same symbol set.

    Relabelling symbols by their position in p turns a common subsequence
    into an increasing subsequence of the relabelled q.
    """
    pos = [0] * len(p)
    for i, v in enumerate(p):
        pos[v] = i
    return lis_len([pos[v] for v in q])


def ulam_dist(p, q):
    return len(p) - lcs_len(p, q)


def dist_from_identity(q):
    return len(q) - lis_len(q)


def falling(n, d):
    """(n)_d = n! / (n-d)!."""
    if not 0 <= d <= n:
        raise ValueError("need 0 <= d <= n")
    out = 1
    for i in range(d):
        out *= n - i
    return out


def distance_distribution(n):
    """Counter of d(identity, q) over all q in S_n (by symmetry, the
    distance distribution from any centre)."""
    return Counter(dist_from_identity(q) for q in permutations(range(n)))


# --------------------------------------------------------------------------
# Ball sizes by RSK: #{q : LIS(q) = k} = sum_{lambda |- n, lambda_1 = k}
# (f^lambda)^2, f^lambda by the hook-length formula.
# --------------------------------------------------------------------------

def partitions_of(n, max_part=None):
    if n == 0:
        yield ()
        return
    if max_part is None:
        max_part = n
    for first in range(min(n, max_part), 0, -1):
        for rest in partitions_of(n - first, first):
            yield (first,) + rest


def hook_f(lam):
    """Number f^lambda of standard Young tableaux of shape lambda."""
    n = sum(lam)
    # conjugate partition
    conj = []
    for j in range(lam[0] if lam else 0):
        conj.append(sum(1 for row in lam if row > j))
    denom = 1
    for i, row in enumerate(lam):
        for j in range(row):
            hook = (row - j - 1) + (conj[j] - i - 1) + 1
            denom *= hook
    return factorial(n) // denom


def ball_size_rsk(n, r):
    """|{q in S_n : d(identity, q) <= r}| = #{q : LIS(q) >= n - r}.

    Only shapes with lambda_1 >= n - r contribute; writing
    lambda = (n - k, mu) with mu a partition of k <= r enumerates them
    without listing all partitions of n."""
    if r >= n - 1:
        return factorial(n)
    total = 0
    for k in range(r + 1):
        for mu in partitions_of(k):
            if mu and mu[0] > n - k:
                continue
            lam = (n - k,) + mu
            f = hook_f(lam)
            total += f * f
    return total


def ball_members(n, r):
    return [q for q in permutations(range(n)) if dist_from_identity(q) <= r]


# --------------------------------------------------------------------------
# Cylinders and lifted Ulam balls
# --------------------------------------------------------------------------

def _insert_free(n, free, rest_seq):
    """All permutations of range(n) whose non-free symbols appear in the
    relative order rest_seq (free symbols inserted arbitrarily)."""
    free = list(free)
    out = set()
    for positions in combinations(range(n), len(rest_seq)):
        base = [None] * n
        for pos, v in zip(positions, rest_seq):
            base[pos] = v
        holes = [i for i in range(n) if base[i] is None]
        for fill in permutations(free):
            q = list(base)
            for pos, v in zip(holes, fill):
                q[pos] = v
            out.add(tuple(q))
    return out


def cylinder_members(n, free, order):
    """Permutations where the non-free symbols appear in the fixed
    relative order `order`; free symbols go anywhere."""
    return _insert_free(n, free, tuple(order))


def lifted_members(n, free, center, r):
    """Insert the free symbols arbitrarily into a radius-r Ulam ball:
    deleting the free symbols leaves a permutation within distance r
    of `center` (a permutation of the non-free symbols)."""
    center = tuple(center)
    out = set()
    for s in ball_members(len(center), r):
        rest_seq = tuple(center[x] for x in s)
        out |= _insert_free(n, free, rest_seq)
    return out


def lifted_size_formula(n, d, r):
    """(n)_{d-2r} * |B_r(S_{n-d+2r})|: choose ordered positions for the
    d-2r free symbols, then a ball element for the rest."""
    f = d - 2 * r
    if f < 0:
        raise ValueError("need 2r <= d")
    return falling(n, f) * ball_size_rsk(n - f, r)


def family_diameter(family):
    fam = list(family)
    return max(
        (ulam_dist(p, q) for i, p in enumerate(fam) for q in fam[i + 1 :]),
        default=0,
    )


# --------------------------------------------------------------------------
# Max anticode census: max clique in the diameter-d graph.
# Relabelling symbols moves any anticode to one containing the identity,
# so it suffices to search the induced subgraph on B_d(identity) \ {id}
# and add 1.  Adjacency is Cayley: q is adjacent to p iff the relabelled
# sequence s_i = pos_p[q_i] lies in B_d(identity), i.e. q_i = p[s_i].
# Branch and bound (Tomita) with greedy colouring; seeded with the
# cylinder size (n)_d - 1 so the search only has to rule out anything
# larger.  Returns (best_size_including_identity, nodes, proved).
# --------------------------------------------------------------------------

def _diameter_graph(n, d):
    identity = tuple(range(n))
    perms = [
        q
        for q in permutations(range(n))
        if q != identity and dist_from_identity(q) <= d
    ]
    index = {q: i for i, q in enumerate(perms)}
    ball = ball_members(n, d)
    adj = []
    for i, p in enumerate(perms):
        bits = 0
        for s in ball:
            j = index.get(tuple(p[x] for x in s))
            if j is not None and j != i:
                bits |= 1 << j
        adj.append(bits)
    return perms, adj


def _color_sort(adj, P):
    """Greedy colouring of the induced subgraph on bitmask P.
    Returns (order, colours) with colours nondecreasing along order."""
    order, colours = [], []
    uncoloured = P
    colour = 0
    while uncoloured:
        colour += 1
        avail = uncoloured
        while avail:
            v = (avail & -avail).bit_length() - 1
            order.append(v)
            colours.append(colour)
            uncoloured &= ~(1 << v)
            avail &= ~(1 << v)
            avail &= ~adj[v]
    return order, colours


class _NodeCap(Exception):
    pass


def max_anticode(n, d, node_cap=2_000_000):
    """Exact maximum anticode size (diameter <= d) if the search finishes
    within node_cap; otherwise the best size found (at least the cylinder
    bound (n)_d, by seeding) with proved=False."""
    perms, adj = _diameter_graph(n, d)
    best = [falling(n, d) - 1]  # cylinder minus identity: a real clique
    nodes = [0]

    def expand(P, depth):
        nodes[0] += 1
        if nodes[0] > node_cap:
            raise _NodeCap
        order, colours = _color_sort(adj, P)
        for k in range(len(order) - 1, -1, -1):
            if depth + colours[k] <= best[0]:
                return
            v = order[k]
            new_p = P & adj[v]
            if new_p:
                expand(new_p, depth + 1)
            elif depth + 1 > best[0]:
                best[0] = depth + 1
            P &= ~(1 << v)

    proved = True
    try:
        expand((1 << len(perms)) - 1, 0)
    except _NodeCap:
        proved = False
    return best[0] + 1, nodes[0], proved


def enum_max_anticodes(n, d, node_cap=2_000_000):
    """Count maximum anticodes (size (n)_d) containing the identity, and
    how many of them are cylinders.  Assumes (n)_d is the maximum (check
    with max_anticode first).  Returns (count, cylinder_count, nodes,
    completed)."""
    bound = falling(n, d)
    perms, adj = _diameter_graph(n, d)
    index = {q: i for i, q in enumerate(perms)}
    cylinder_sets = set()
    for free in combinations(range(n), d):
        rest = tuple(v for v in range(n) if v not in free)
        members = frozenset(
            index[q]
            for q in perms
            if tuple(v for v in q if v not in set(free)) == rest
        )
        cylinder_sets.add(members)
    count = [0]
    cyl_count = [0]
    nodes = [0]

    def expand(P, depth, chosen):
        nodes[0] += 1
        if nodes[0] > node_cap:
            raise _NodeCap
        if depth == bound - 1:
            count[0] += 1
            if frozenset(chosen) in cylinder_sets:
                cyl_count[0] += 1
            return
        order, colours = _color_sort(adj, P)
        for k in range(len(order) - 1, -1, -1):
            if depth + colours[k] < bound - 1:
                return
            v = order[k]
            expand(P & adj[v], depth + 1, chosen + [v])
            P &= ~(1 << v)

    completed = True
    try:
        expand((1 << len(perms)) - 1, 0, [])
    except _NodeCap:
        completed = False
    return count[0], cyl_count[0], nodes[0], completed


# --------------------------------------------------------------------------
# Maximal extensions (Bron--Kerbosch with pivot on common neighbours)
# --------------------------------------------------------------------------

def maximal_extensions(n, d, A):
    """All maximal anticodes (diameter <= d) containing A.
    Returns (count, min_size, max_size)."""
    A = list(A)
    a_set = set(A)
    cand = [
        q
        for q in permutations(range(n))
        if q not in a_set and all(ulam_dist(q, a) <= d for a in A)
    ]
    m = len(cand)
    adj = []
    for i, p in enumerate(cand):
        bits = 0
        for j, q in enumerate(cand):
            if i != j and ulam_dist(p, q) <= d:
                bits |= 1 << j
        adj.append(bits)
    sizes = []

    def bk(R, P, X):
        if not P and not X:
            sizes.append(R.bit_count() + len(A))
            return
        union = P | X
        pivot, best = -1, -1
        u = union
        while u:
            v = (u & -u).bit_length() - 1
            u &= ~(1 << v)
            c = (P & adj[v]).bit_count()
            if c > best:
                best, pivot = c, v
        todo = P & ~adj[pivot]
        while todo:
            v = (todo & -todo).bit_length() - 1
            bk(R | (1 << v), P & adj[v], X & adj[v])
            P &= ~(1 << v)
            X |= 1 << v
            todo &= ~(1 << v)

    bk(0, (1 << m) - 1, 0)
    return len(sizes), min(sizes), max(sizes)


# --------------------------------------------------------------------------
# Families as bitmasks over S_n, for intersection censuses
# --------------------------------------------------------------------------

def _family_masks(n, families):
    index = {q: i for i, q in enumerate(permutations(range(n)))}
    masks = []
    for fam in families:
        mask = 0
        for q in fam:
            mask |= 1 << index[q]
        masks.append(mask)
    return masks


def all_cylinders(n, d):
    """Bitmasks of all distinct cylinders with d free symbols."""
    fams = []
    for free in combinations(range(n), d):
        rest = [v for v in range(n) if v not in free]
        for order in permutations(rest):
            fams.append(cylinder_members(n, free, order))
    return list(dict.fromkeys(_family_masks(n, fams)))


def all_lifted_r1(n, d):
    """Bitmasks of all distinct lifted balls of radius 1 (d >= 2):
    d-2 free symbols inserted into a radius-1 ball."""
    f = d - 2
    fams = []
    for free in combinations(range(n), f):
        rest = [v for v in range(n) if v not in free]
        for center in permutations(rest):
            fams.append(lifted_members(n, free, center, 1))
    return list(dict.fromkeys(_family_masks(n, fams)))


def intersection_distribution(masks_a, masks_b=None):
    """Counter of |A cap B| over pairs (A in masks_a, B in masks_b);
    with masks_b=None, over unordered distinct pairs within masks_a."""
    dist = Counter()
    if masks_b is None:
        for i in range(len(masks_a)):
            ai = masks_a[i]
            for j in range(i + 1, len(masks_a)):
                dist[(ai & masks_a[j]).bit_count()] += 1
    else:
        for a in masks_a:
            for b in masks_b:
                dist[(a & b).bit_count()] += 1
    return dist


# --------------------------------------------------------------------------
# Baselines
# --------------------------------------------------------------------------

def greedy_anticode(n, d, order):
    """Greedy maximal anticode scanning permutations in the given order."""
    chosen = []
    for q in order:
        if all(ulam_dist(q, p) <= d for p in chosen):
            chosen.append(q)
    return chosen


def ball_bound(n, d):
    """Trivial bound: an anticode of diameter d lies inside the radius-d
    ball around any of its members, so |A| <= |B_d|.  Compare with the
    conjectured (n)_d: the ball is far larger, which is exactly why the
    diametric bound is not a one-line argument."""
    return ball_size_rsk(n, d)
