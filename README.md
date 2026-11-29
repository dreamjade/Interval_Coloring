# The Takagi Function and the Maximum Span of Interval Edge-Colorings

Companion repository to **Yu-Chia Lin**, *The Takagi Function and the Maximum Span of Interval Edge-Colorings* ([Zenodo: 10.5281/zenodo.24588731](https://doi.org/10.5281/zenodo.24588731)).

## Overview

An **interval $w$-coloring** of a graph $G$ is a proper edge-coloring with colors $1, \dots, w$ (each used at least once) such that the colors incident to every nonisolated vertex form a contiguous integer interval. Writing $\mathcal{T}(x) = \sum_{j=0}^{\infty} 2^{-j} \operatorname{dist}(2^j x, \mathbb{Z})$ for the Takagi function and
$$D(n) = \lceil n\mathcal{T}(1/n) \rceil = q + \mathbf{1}_{\{3\cdot 2^{q-2} < n < 2^q\}}, \qquad q = \lceil \log_2 n \rceil,$$
this work establishes:

- **Universal upper bound:** Every interval-colorable simple graph $G$ on $n \ge 2$ vertices with at least one edge satisfies
  $$W(G) \le 2n - 2 - \lceil n\mathcal{T}(1/n) \rceil = 2n - 2 - D(n).$$
- **Exact maximum span for even complete graphs:** For every even $n = 2g \ge 2$,
  $$W(K_{2g}) = 2n - 2 - D(n) = 4g - 3 - \lceil g\mathcal{T}(1/g) \rceil = 4g - 3 - D(g),$$
  resolving the 1990 problem on $W(K_{2g})$ with a deterministic $O(n^2)$-time and $O(n^2)$-space construction.

All mathematical results in the paper are proved analytically and do not rely on computational verification.

## Repository Contents

- `Interval_Coloring.pdf`: Full manuscript containing the analytic proofs of the universal upper bound, the directed Latin-square bound, the complete-graph construction, and the $O(n^2)$ complexity analysis.
- `Interval_Coloring_code.pdf`: Two-page reference sheet summarizing the explicit construction equations (dyadic cut profiles, one-sided block scan, balanced detachment, reflection, doubling, and color assignment).
- `construct.py`: Standalone Python 3 implementation of the deterministic $O(n^2)$ complete-graph constructor. Passing `--slow` runs the equivalent backwards linear scan instead of the $O(n^2)$ monotone frontier stack.
- `verify.py`: Independent certificate verifier (with no imports from `construct.py`) that checks a generated edge-coloring CSV (`.csv` or `.csv.gz`) against all interval-coloring conditions and the exact maximum span $W(K_n) = 2n - 2 - D(n)$.

## Usage

Requires Python 3 (standard library only; no third-party dependencies). For any positive even integer $n = 2g$:

```sh
# Construct an optimal interval coloring of K_1000 and write the edge list to CSV
python3 construct.py 1000 --output K1000.csv

# Independently verify the generated CSV certificate
python3 verify.py 1000 K1000.csv
```

### CSV Format

Vertex indices are 0-based (`0, ..., n-1`) and colors are 1-based (`1, ..., W(K_n)`):

```csv
u,v,color
0,1,1
0,2,2
...
```
