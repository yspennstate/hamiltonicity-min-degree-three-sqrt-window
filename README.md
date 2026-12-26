# Hamiltonicity of random minimum-degree-three graphs in the square-root window above the cubic threshold

Zenodo: [doi:10.5281/zenodo.24908186](https://doi.org/10.5281/zenodo.24908186) (all versions).

Yitzchak Shmalo

`main.tex` and [`main.pdf`](main.pdf) are the paper. `code/` holds the programs behind Section 5:

- `code/check_contraction.py` reproduces `expected/data/check_contraction.txt`.
- `code/section5/` recomputes the exact numbers of Section 5 and tests its Monte Carlo figures for consistency with the exact finite predictions: `nums.py` and `fin.py` (exact values and the ratios in (1) and (2)), `elig.py`, `enum8.py`, `tgt.py`, `mc_consistency.py` (Monte Carlo cross-check with its output) and `iso/` (isomorphism-class counts).

The scripts need Python 3 with NumPy, mpmath and NetworkX; the C programs compile with any C99 compiler.
