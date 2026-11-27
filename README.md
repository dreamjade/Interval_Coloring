# Construction equations and implementation

Companion to Yu-Chia Lin, *The Exact Maximum Span of Interval Edge-Colorings of Complete Graphs*.

- `Interval_Coloring.pdf`: manuscript with the original-capacity construction and special-pair detachment proof.
- `Interval_Coloring_code.pdf`: two-page constructive rules, not the proof of optimality.
- `construct.py`: standalone Python 3 constructor implementing the original-capacity scan and detachment in the manuscript. The optional `--slow` flag uses the equivalent backward scan rather than the quadratic stack implementation.
- `verify.py`: independent CSV certificate checker (no constructor import).

No third-party Python dependencies. All indices are zero-based; CSV columns are `u,v,color`, and colors start at 1.

```sh
python construct.py 1000 --output K1000.csv
python verify.py 1000 K1000.csv
```
