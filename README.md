# The Takagi Function and the Maximum Span of Interval Edge-Colorings

Companion code for **Yu-Chia Lin**, *The Takagi Function and the Maximum Span of Interval Edge-Colorings*: reference implementation of the directed vertex-level construction and standalone certificate verifier (Python 3, standard library only).

## Files

- `interval_coloring.tex`, `Interval_Coloring.pdf`: manuscript.
- `construct.py`: directed prefix scan, reflection and gluing, directed doubling, residual factorization, complete-graph lift, and Latin-square completion (enforces internal invariants via explicit exceptions, safe under `python -O`).
- `verify.py`: standalone verifier using explicit exceptions (`ValueError`, safe under `python -O`), without constructor imports, hashing, or comparison sorting.
- `test.py`: finite regression suite (uses explicit exceptions rather than `assert`, so `python -O test.py` also executes every check).

## Usage

```sh
python construct.py 200 coloring.csv
python verify.py 200 coloring.csv
python construct.py 201 latin.csv --latin
python verify.py 201 latin.csv --latin
python test.py
python -O test.py
```

The edge-coloring CSV has header `u,v,color` (`0 <= u < v < n`, `color >= 1`); pass `--general` to `verify.py` to check interval-coloring validity on an arbitrary simple graph without requiring completeness or span optimality (still using the `n x n` adjacency byte matrix, so `O(n^2)` memory, without hashing or sorting). The Latin-square CSV is a headerless `n x n` matrix over `0, ..., n-1`.

Python entry points:
- `construct(n)` returns `(u, v, color)` triples for even `n >= 2`.
- `construct_latin(n)` returns an `n x n` constant-zero-diagonal Latin square (not necessarily symmetric at even `n`).
- `split_derangements(n)` returns `(cut, arcs)` pairs.
- `verify(n, rows, complete=True)` and `verify_latin(square)` validate certificates and exact extremal counts (`square` and its rows may be any sized integer sequences, such as `list`, `tuple`, `array.array`, `bytes`, or `bytearray`).

## Complexity

All complexity bounds count deterministic operations and words in the word-RAM model with `O(log n)`-bit words on in-memory integer arrays (excluding decimal CSV text serialization, which writes `O(n^2 log n)` characters, and CPython object/GC overhead):

- **Odd-core vertex scan:** Each stage scans `O(g)` active cuts; a frontier pointer pushes each eligible vertex `p < s` onto each directional capacity-`1` stack at most once per direction per stage, and each scan performs at most `r_c + 1 <= 3` pops and at most one re-push of a temporarily skipped vertex, giving `O(g^2)` time. Cuts of multiplicity `2` split into two derangements in `O(g)` time by `2`-coloring even cycles of the `2`-regular out-in bipartite graph.
- **Doubling and residual matching:** Directed doubling sums geometrically to `O(g^2)`. Residual completion extracts `D(g) = O(log g)` matchings from a `D(g)`-regular bipartite multigraph of size `g D(g)` directly for `D(g) <= 1`, by alternating Euler circuits for `D(g) = 2`, and via Hopcroft-Karp (BFS layers plus iterative cursor DFS) in `O(g^(3/2) (log g)^2) = o(g^2)` time for `D(g) >= 3`.
- **Lifting and verification:** Euler orientation, base reflection `2`-factors, sequential vertex detachment, and bucket ordering all run in `O(n^2)` time and `O(n^2)` words without comparison sorting. Likewise, `verify` (`n x n` adjacency byte matrix plus `span + 1 <= m + 1` color buckets) and `verify_latin` (row/column byte arrays and per-symbol prefix maxima) run in `O(n^2)` time and space.

All general theorems are proved analytically in the manuscript; `test.py` provides finite regression checks.
