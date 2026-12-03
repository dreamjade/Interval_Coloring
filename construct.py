"""Construct optimal interval colorings and split Latin squares.

Reference implementation of the directed packing in the manuscript.
Deterministic O(n^2) time and space in the word-RAM model.
Vertices are numbered from 0; edge colors start at 1.
"""

import argparse
import csv
from collections import deque
from itertools import combinations


def is_int(x):
    return isinstance(x, int) and not isinstance(x, bool)


def deficit(n):
    """D(n), computed without floating-point arithmetic."""
    if not is_int(n) or n < 1:
        raise ValueError("order must be a positive integer")
    q = (n - 1).bit_length()
    return q + int(3 * (1 << q) < 4 * n < 4 * (1 << q))


def profile(g, upper=False):
    """Rounded dyadic cut multiplicities and pre-pay indicators."""
    if not is_int(g) or g < 7 or g % 2 == 0:
        raise ValueError("profile requires an odd integer g >= 7")
    d = deficit(g)
    tau = (g * d + bool(upper)) // 2

    def twice_L(x):
        if x <= 1:
            return 0
        k = (x - 1).bit_length()
        return (k + 1) * x - (1 << k)

    Q = [max(twice_L(i), 2 * (d * i - tau) + twice_L(g - i)) // 2
         for i in range(g + 1)]
    ell = [0] + [Q[i] - Q[i - 1] for i in range(1, g + 1)]
    r = [0] + [1 + ell[i] - ell[i + 1] for i in range(1, g)]
    pre = [False] * g
    for c in range(3, g, 2):
        pre[c] = r[c] > 0 and ell[c] == ell[(c + 1) // 2]
    return r, pre


def one_side(g, upper=False):
    """Regular prefix digraphs in the strict half-digraph, for odd g >= 7.

    Each stack contains unused positions in ONE directional capacity pool.
    The proof permits at most one temporarily skipped position per scan.
    """
    r, pre = profile(g, upper)
    active = [c for c in range(1, g) if r[c]]
    pending = [[[0] * c for c in range(g)] for _ in range(2)]
    arcs = [[] for _ in range(g)]
    for s in range(g - 2):
        stacks = [[], []]
        frontier = 0
        for c in active:
            if c <= s:
                continue
            a = min(s, c - s)
            while frontier <= min(a, s - 1):
                stacks[0].append(frontier)
                stacks[1].append(frontier)
                frontier += 1
            if c <= 2 * s:
                demand = (r[c], r[c])
            elif c == 2 * s + 1:
                demand = (1 - int(pre[c]), r[c] - 1)
            elif c == 2 * s + 3:
                demand = (0, int(pre[c]))
            else:
                demand = (0, 0)

            for side in range(2):
                pi = pending[side][c]
                stack = stacks[side]
                remaining = demand[side]
                skipped = None

                # Excess pass, followed by the exceptional single-arc base pass.
                while remaining and stack:
                    p = stack.pop()
                    if pi[p] > (r[c] - 1) * (p < a):
                        if not (pi[p] > 0 and p < s and p + s < g - 1):
                            raise RuntimeError("invalid arc placement in excess pass")
                        pi[p] -= 1
                        remaining -= 1
                        arcs[c].append((p, s) if side == 0 else (s, p))
                    else:
                        if skipped is not None:
                            raise RuntimeError("more than one skipped vertex in scan")
                        skipped = p
                if remaining:
                    if not (remaining == 1 and skipped == a - 1 and r[c] == 2 and c <= 2 * s):
                        raise RuntimeError("unexpected base-pass state")
                    if not (pi[skipped] > 0 and skipped < s and skipped + s < g - 1):
                        raise RuntimeError("invalid arc placement in base pass")
                    pi[skipped] -= 1
                    remaining = 0
                    arcs[c].append((skipped, s) if side == 0 else (s, skipped))
                    skipped = None
                if skipped is not None:
                    stack.append(skipped)
                pi[s] = r[c] - demand[1 - side]
            if c == s + 1 and (any(pending[0][c]) or any(pending[1][c])):
                raise RuntimeError("unmatched stubs left after closing cut")
    return arcs, r


def euler_circuits(n, edges):
    """Hierholzer's algorithm; preserve edge IDs, including loops and parallels."""
    adj = [[] for _ in range(n)]
    for i, (u, v) in enumerate(edges):
        adj[u].append((i, v))
        adj[v].append((i, u))
    used = bytearray(len(edges))
    for root in range(n):
        if not adj[root]:
            continue
        vertices, trail, circuit = [root], [], []
        while vertices:
            u = vertices[-1]
            while adj[u] and used[adj[u][-1][0]]:
                adj[u].pop()
            if adj[u]:
                i, v = adj[u].pop()
                used[i] = 1
                vertices.append(v)
                trail.append((i, u, v))
            else:
                vertices.pop()
                if trail:
                    circuit.append(trail.pop())
        if circuit:
            yield circuit[::-1]
    if not all(used):
        raise RuntimeError("Euler circuit traversal missed edges")


def perfect_matchings(n, arcs, degree):
    """Decompose a regular bipartite multigraph into perfect matchings (edge IDs).

    Degree two is handled in linear time by alternating Euler circuits.
    Otherwise use Hopcroft--Karp, with iterative layered DFS and edge cursors.
    In this construction the remaining degree is D(n)=O(log n).
    """
    if len(arcs) != n * degree:
        raise RuntimeError("arc count does not match n * degree")
    if degree == 0:
        return
    if degree == 1:
        yield list(range(n))
        return
    if degree == 2:
        bipartite = [(u, n + v) for u, v in arcs]
        factors = [[], []]
        for circuit in euler_circuits(2 * n, bipartite):
            if len(circuit) % 2 != 0:
                raise RuntimeError("odd circuit in bipartite Euler decomposition")
            for j, (i, _, _) in enumerate(circuit):
                factors[j % 2].append(i)
        yield from factors
        return

    adj = [[] for _ in range(n)]
    for i, (u, v) in enumerate(arcs):
        adj[u].append((v, i))
    live = bytearray([1]) * len(arcs)
    inf = n + 1
    for _ in range(degree):
        left, right, chosen = [-1] * n, [-1] * n, [-1] * n
        while True:
            # BFS finds the length of the shortest augmenting paths.
            dist = [inf] * n
            queue = deque(u for u in range(n) if left[u] == -1)
            for u in queue:
                dist[u] = 0
            limit = inf
            while queue:
                u = queue.popleft()
                if dist[u] >= limit:
                    continue
                for v, i in adj[u]:
                    if not live[i]:
                        continue
                    z = right[v]
                    if z == -1:
                        limit = dist[u] + 1
                    elif dist[z] == inf:
                        dist[z] = dist[u] + 1
                        queue.append(z)
            if limit == inf:
                break

            # Each adjacency entry is inspected at most once per BFS phase.
            cursor = [0] * n
            for root in range(n):
                if left[root] != -1:
                    continue
                path = []
                u = root
                while True:
                    while cursor[u] < len(adj[u]):
                        v, i = adj[u][cursor[u]]
                        cursor[u] += 1
                        if not live[i]:
                            continue
                        z = right[v]
                        if z == -1 and dist[u] + 1 == limit:
                            path.append((u, v, i))
                            for x, y, e in path:
                                left[x], right[y], chosen[x] = y, x, e
                            break
                        if z != -1 and dist[z] == dist[u] + 1 and dist[z] < limit:
                            path.append((u, v, i))
                            u = z
                            break
                    else:
                        dist[u] = inf
                        if not path:
                            break
                        u, _, _ = path.pop()
                        continue
                    if z == -1:
                        break
        if not all(i >= 0 for i in chosen):
            raise RuntimeError("incomplete matching in regular bipartite graph")
        for i in chosen:
            live[i] = 0
        yield chosen
    if any(live):
        raise RuntimeError("unused edges after regular bipartite decomposition")


def split_derangements(g):
    """An optimal list of (cut, arcs) in the complete loopless digraph."""
    if not is_int(g) or g < 1:
        raise ValueError("order must be a positive integer")
    if g in (1, 3):
        return []
    if g == 5:
        return [(2, [(0, 1), (1, 0), (2, 3), (3, 4), (4, 2)])]
    if g % 2 == 0:
        h = g // 2
        result = [(2 * c, [(2 * u + z, 2 * v + z) for z in range(2) for u, v in f])
                  for c, f in split_derangements(h)]
        for k in range(1, h):
            f = []
            for z in range(h):
                u, v = 2 * z, 2 * ((k - 1 - z) % h) + 1
                f.extend(((u, v), (v, u)))
            result.append((2 * k, f))
        return result

    left, r = one_side(g)
    right, _ = one_side(g, upper=True)
    result = []
    for c in range(1, g):
        if r[c]:
            arcs = left[c] + [(g - 1 - u, g - 1 - v) for u, v in right[g - c]]
            for ids in perfect_matchings(g, arcs, r[c]):
                result.append((c, [arcs[i] for i in ids]))
    if len(result) != g - 1 - deficit(g):
        raise RuntimeError("unexpected split-derangement count")
    return result


def construct_latin(n):
    """Return an extremal constant-zero-diagonal Latin square of order n."""
    packing = split_derangements(n)
    square = [[0] * n for _ in range(n)]
    for color, (_, arcs) in enumerate(packing, 1):
        for u, v in arcs:
            square[u][v] = color
    residual = [(u, v) for u in range(n) for v in range(n)
                if u != v and square[u][v] == 0]
    for color, ids in enumerate(perfect_matchings(n, residual, deficit(n)), len(packing) + 1):
        for i in ids:
            u, v = residual[i]
            square[u][v] = color
    return square


def construct(n):
    """Return an optimal interval coloring of K_n as (u, v, color) triples."""
    if not is_int(n) or n < 2 or n % 2:
        raise ValueError("complete graph order must be an even integer >= 2")
    g = n // 2
    factors = split_derangements(g)
    used = [bytearray(g) for _ in range(g)]
    for _, arcs in factors:
        for u, v in arcs:
            a, b = min(u, v), max(u, v)
            used[a][b] += 1

    # Base 2-factors in the second copy of 2K_g, including loops.
    for k in range(g):
        edges = []
        for u in range(g):
            v = (k - u) % g
            if u == v:
                edges.append((u, u))
            elif u < v:
                edges.extend(((u, v), (u, v)))
        factors.append((k + 1 if k < g - 1 else None, edges))

    # Euler-orient the unused part of the first copy of 2K_g.
    residual = [(u, v) for u, v in combinations(range(g), 2)
                for _ in range(2 - used[u][v])]
    oriented = [None] * len(residual)
    for circuit in euler_circuits(g, residual):
        for i, u, v in circuit:
            oriented[i] = (u, v)
    for ids in perfect_matchings(g, oriented, deficit(g)):
        factors.append((None, [residual[i] for i in ids]))
    if len(factors) != 2 * g - 1:
        raise RuntimeError("unexpected 2-factor count")

    # Detach each vertex into two clones by alternating auxiliary Euler circuits.
    ends, factor_of = [], []
    incidence = [[] for _ in range(g)]
    for f, (_, edges) in enumerate(factors):
        for u, v in edges:
            i = len(ends)
            ends.append((u, v))
            factor_of.append(f)
            incidence[u].append((i, 0))
            incidence[v].append((i, 1))
    labels = [[-1, -1] for _ in ends]
    for v, half_edges in enumerate(incidence):
        auxiliary = []
        for i, z in half_edges:
            u = ends[i][1 - z]
            clone = labels[i][1 - z] if u < v else 0
            auxiliary.append((factor_of[i], len(factors) + 2 * u + clone))
        for circuit in euler_circuits(len(factors) + 2 * g, auxiliary):
            if len(circuit) % 2 != 0:
                raise RuntimeError("odd circuit in auxiliary detachment graph")
            for j, (edge, _, _) in enumerate(circuit):
                i, z = half_edges[edge]
                labels[i][z] = j % 2

    # Bucket-order split factors by cut, then assign the interval colors.
    buckets = [[] for _ in range(g + 1)]
    for f, (cut, _) in enumerate(factors):
        buckets[g if cut is None else cut].append(f)
    rank = [0] * len(factors)
    for t, f in enumerate((f for bucket in buckets for f in bucket), 1):
        rank[f] = t
    result = []
    for i, (u, v) in enumerate(ends):
        f = factor_of[i]
        t, cut = rank[f], factors[f][0]
        if cut is not None and u >= cut:
            if v < cut:
                raise RuntimeError("edge crosses assigned split cut")
            t += n - 1
        a, b = 2 * u + labels[i][0], 2 * v + labels[i][1]
        result.append((min(a, b), max(a, b), t))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("output", nargs="?", default=None)
    parser.add_argument("--latin", action="store_true", help="construct a Latin square instead")
    args = parser.parse_args()
    rows = construct_latin(args.n) if args.latin else construct(args.n)
    path = args.output or ("latin.csv" if args.latin else "coloring.csv")
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        if not args.latin:
            writer.writerow(("u", "v", "color"))
        writer.writerows(rows)


if __name__ == "__main__":
    main()
