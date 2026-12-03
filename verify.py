"""Independent deterministic quadratic certificate verifier.

No constructor imports, hashing, or comparison sorting. The edge verifier
checks properness, every vertex spectrum, every used color, and optimality
for complete graphs. The Latin verifier checks all rows, columns, and splits.
"""

import argparse
import csv
from collections.abc import Mapping, Set


def is_int(x):
    return isinstance(x, int) and not isinstance(x, bool)


def is_sized_seq(x):
    if isinstance(x, (list, tuple, bytes, bytearray)):
        return True
    if isinstance(x, (str, Mapping, Set)):
        return False
    try:
        len(x)
        iter(x)
    except TypeError:
        return False
    return True


def require(condition, message):
    if not condition:
        raise ValueError(message)


def deficit(n):
    """Independent integer computation of D(n)."""
    require(is_int(n) and n >= 1, "order must be a positive integer")
    p, q = 1, 0
    while p < n:
        p *= 2
        q += 1
    return q + int(3 * p < 4 * n < 4 * p)


def verify(n, rows, complete=True):
    """Verify a simple interval-colored graph; return (edge count, span)."""
    require(is_int(n) and n >= 2, "graph order must be an integer at least two")
    require(isinstance(complete, bool), "complete flag must be a boolean")
    try:
        iterator = iter(rows)
    except TypeError as exc:
        raise ValueError("edge collection must be iterable") from exc
    max_edges = n * (n - 1) // 2
    seen = [bytearray(n) for _ in range(n)]
    edges = []
    span = 0
    for entry in iterator:
        try:
            u, v, c = entry
        except (TypeError, ValueError) as exc:
            raise ValueError("each edge must unpack as (u, v, color)") from exc
        require(is_int(u) and is_int(v) and is_int(c), "edge fields must be integers")
        require(0 <= u < v < n, "invalid edge: expected 0 <= u < v < n")
        require(1 <= c <= max_edges, "color outside possible range")
        require(not seen[u][v], "duplicate edge")
        seen[u][v] = 1
        edges.append((u, v, c))
        if c > span:
            span = c
    m = len(edges)
    require(0 < span <= m, "empty coloring or too many colors")

    # Color buckets are sized by span + 1 <= m + 1 rather than max_edges + 1.
    by_color = [[] for _ in range(span + 1)]
    for u, v, c in edges:
        by_color[c].extend((u, v))

    # Traverse colors in order. At each vertex the next color must be its
    # first color or exactly one above the previous color (no gaps or ties).
    last = [0] * n
    for c in range(1, span + 1):
        if not by_color[c]:
            raise ValueError(f"missing color {c}")
        for v in by_color[c]:
            if last[v] != 0 and last[v] != c - 1:
                raise ValueError(f"repeated color or gap at vertex {v}, color {c}")
            last[v] = c
    if complete:
        require(n % 2 == 0 and m == max_edges, "not an even complete graph")
        require(span == 2 * n - 2 - deficit(n), "not the optimal span")
    return m, span


def verify_latin(square):
    """Verify a constant-zero-diagonal Latin square and its exact split count."""
    require(is_sized_seq(square) and len(square) >= 1, "empty or invalid square")
    n = len(square)
    columns = [bytearray(n) for _ in range(n)]
    prefix_max = [-1] * n
    split = bytearray(n)
    row_count = 0
    for i, row in enumerate(square):
        row_count += 1
        require(row_count <= n and is_sized_seq(row) and len(row) == n, "not a square")
        row_seen = bytearray(n)
        col_count = 0
        for j, c in enumerate(row):
            col_count += 1
            require(col_count <= n, "not a square")
            require(is_int(c) and 0 <= c < n, "symbol outside range")
            require(not row_seen[c] and not columns[j][c], "repeated symbol")
            require((i == j) == (c == 0), "zero diagonal condition failed")
            row_seen[c] = columns[j][c] = 1
            if j > prefix_max[c]:
                prefix_max[c] = j
        require(col_count == n, "not a square")
        if i < n - 1:
            for c in range(1, n):
                if prefix_max[c] == i:
                    split[c] = 1
    require(row_count == n, "not a square")
    count = sum(split)
    require(count == n - 1 - deficit(n), "not the optimal split count")
    return n, count


def read_rows(stream):
    """Yield CSV rows strictly, translating csv.Error into ValueError."""
    try:
        yield from csv.reader(stream, strict=True)
    except (csv.Error, TypeError) as exc:
        raise ValueError(f"malformed CSV: {exc}") from exc


def read_edges(stream):
    """Parse (u, v, color) records from a CSV stream with strict header/arity."""
    reader = read_rows(stream)
    require(next(reader, None) == ["u", "v", "color"], "expected header u,v,color")
    for row in reader:
        require(len(row) == 3, "expected exactly three fields per edge row")
        yield int(row[0]), int(row[1]), int(row[2])


def read_latin(n, stream):
    """Parse an n x n integer matrix from a headerless CSV stream."""
    require(is_int(n) and n >= 1, "wrong square order")
    square = []
    for row in read_rows(stream):
        require(len(square) < n and len(row) == n, "wrong square size")
        square.append(list(map(int, row)))
    require(len(square) == n, "wrong square order")
    return square


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("input")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--latin", action="store_true")
    mode.add_argument("--general", action="store_true", help="omit complete-graph optimality check")
    args = parser.parse_args()
    with open(args.input, newline="") as f:
        if args.latin:
            print("Verified order, split symbols:", verify_latin(read_latin(args.n, f)))
        else:
            print("Verified edges, span:", verify(args.n, read_edges(f), not args.general))


if __name__ == "__main__":
    main()
