"""Finite regression checks for the manuscript's reference implementation."""
import array
import io
from construct import construct, construct_latin, one_side, split_derangements
from verify import deficit, read_edges, read_latin, verify, verify_latin


def check(condition, message="regression check failed"):
    if not condition:
        raise AssertionError(message)


class MisleadingSeq:
    """Container whose __len__ disagrees with the items yielded by __iter__."""

    def __init__(self, reported_len, items):
        self.reported_len = reported_len
        self.items = items

    def __len__(self):
        return self.reported_len

    def __iter__(self):
        return iter(self.items)


def test_pack(g):
    used = [bytearray(g) for _ in range(g)]
    packing = split_derangements(g)
    check(len(packing) == g - 1 - deficit(g), f"wrong split count at g={g}")
    for cut, arcs in packing:
        incoming, outgoing = bytearray(g), bytearray(g)
        check(len(arcs) == g and 0 < cut < g, f"invalid cut or size at g={g}")
        for u, v in arcs:
            check(0 <= u < g and 0 <= v < g and u != v and (u < cut) == (v < cut))
            check(not used[u][v] and not incoming[v] and not outgoing[u])
            used[u][v] = incoming[v] = outgoing[u] = 1


def test_prefix(g, upper):
    pack, r = one_side(g, upper)
    used = [bytearray(g) for _ in range(g)]
    for c, arcs in enumerate(pack):
        incoming, outgoing = [0] * c, [0] * c
        check(len(arcs) == c * r[c], f"wrong arc count at g={g}, c={c}")
        for u, v in arcs:
            check(0 <= u < c and 0 <= v < c and u != v and u + v < g - 1)
            check(not used[u][v])
            used[u][v] = 1
            incoming[v] += 1
            outgoing[u] += 1
        check(incoming == outgoing == [r[c]] * c)


def reject(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise AssertionError("invalid certificate accepted")


def main():
    for g in range(7, 202, 2):
        for upper in (False, True):
            test_prefix(g, upper)
    print("196 one-sided profiles passed", flush=True)
    for g in range(1, 201):
        test_pack(g)
    print("200 split-derangement packings passed", flush=True)
    orders = list(range(2, 201, 2)) + [254, 256, 258, 384, 512, 514, 1000]
    for n in orders:
        verify(n, construct(n))
    print(f"{len(orders)} optimal complete-graph colorings passed (largest K_1000)", flush=True)
    orders = list(range(1, 201)) + [253, 254, 255, 256, 257, 258, 383, 384, 511, 512, 513, 514, 1000]
    for n in orders:
        verify_latin(construct_latin(n))
    check(verify_latin([array.array("i", [0, 1]), array.array("i", [1, 0])]) == (2, 0))
    check(verify_latin([bytes([0, 1]), bytearray([1, 0])]) == (2, 0))
    print(f"{len(orders)} extremal Latin squares passed (largest order 1000, including array/bytes rows)", flush=True)
    # Canonical dyadic multiplicity, from the actual vertex spectra.
    for q in range(1, 11):
        n = 1 << q
        starts, ends = [2 * n] * n, [0] * n
        for u, v, c in construct(n):
            starts[u] = min(starts[u], c)
            starts[v] = min(starts[v], c)
            ends[u] = max(ends[u], c)
            ends[v] = max(ends[v], c)
        w = max(ends)
        events = [0] * (w + 2)
        for s, e in zip(starts, ends):
            events[s] += 1
            events[e + 1] += 1
        coordinate, multiplicities = 0, [0] * n
        for c in range(1, w + 1):
            coordinate += events[c]
            check(coordinate % 2 == 0)
            multiplicities[coordinate // 2] += 1
        check(multiplicities[1:] == [(x & -x).bit_length() for x in range(1, n)])
    print("10 canonical dyadic multiplicity profiles passed", flush=True)
    pack, _ = one_side(19)
    for s, c, expected in [(2, 7, {(2, 0)}), (3, 7, set()), (8, 9, {(0, 8), (8, 0), (1, 8), (8, 1)})]:
        check({(u, v) for u, v in pack[c] if max(u, v) == s} == expected)
    print("All three worked example rows passed", flush=True)
    # Invalid certificates and mistyped inputs must fail with ValueError even under python -O.
    sq8 = construct_latin(8)
    reject(verify, 4, [(0, 1, 1), (0, 1, 2)], False)
    reject(verify, 4, [(0, 1, 1), (0, 2, 1)], False)
    reject(verify, 4, [(0, 1, 1), (2, 3, 3), (0, 2, 3)], False)
    reject(verify, 4, [(0, 1, 1), (2, 3, 2), (0, 2, 3)], False)
    reject(verify, 4, [(0, 4, 1)], False)
    reject(verify, 4, [(0, 1, 1), (2, 3, 1), (0, 2, 2), (1, 3, 2), (0, 3, 3), (1, 2, 3)])
    reject(verify, 2, [(0, 1, True)], False)
    reject(verify, True, [], False)
    reject(verify, 4, None, False)
    reject(verify, 4, [(0, 1, "1")], False)
    reject(verify_latin, [[0, 1], [1, 1]])
    reject(verify_latin, [[1, 0], [0, 1]])
    reject(verify_latin, [[0, 1, 2], [1, 0, 2], [2, 2, 0]])
    reject(verify_latin, [[(j - i) % 4 for j in range(4)] for i in range(4)])
    reject(verify_latin, [[False, True], [True, False]])
    reject(verify_latin, None)
    reject(verify_latin, ["01", "10"])
    reject(verify_latin, bytes([0]))
    reject(verify_latin, [{0, 1}, {1, 0}])
    reject(verify_latin, MisleadingSeq(2, []))
    reject(verify_latin, MisleadingSeq(8, sq8[:-1]))
    reject(verify_latin, MisleadingSeq(8, sq8 + [sq8[0]]))
    reject(verify_latin, [MisleadingSeq(2, [0]), [1, 0]])
    reject(verify_latin, [MisleadingSeq(2, [0, 1, 0]), [1, 0]])
    reject(construct, True)
    reject(construct_latin, True)
    reject(lambda s: verify(2, read_edges(io.StringIO(s))), "u,v,color,color\n0,1,999,1\n")
    reject(lambda s: verify(2, read_edges(io.StringIO(s))), "u,v,color\n0,1,1,extra\n")
    reject(lambda s: verify(2, read_edges(io.StringIO(s))), 'u,v,color\n0,1,"1')
    reject(lambda s: read_latin(2, io.StringIO(s)), "0,1,2\n1,0,2\n")
    print("30 malformed or nonoptimal certificates correctly rejected", flush=True)


if __name__ == "__main__":
    main()
