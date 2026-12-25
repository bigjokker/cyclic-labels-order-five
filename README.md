# Order-five symmetries of cyclic labels on rank-four lattices

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25617648.svg)](https://doi.org/10.5281/zenodo.25617648)

**bigjokker · Version 1.0.0 · 24 December 2026 · Computer-assisted preprint**

[Read the paper](paper.pdf) · [Follow the proof checks](VERIFY.md) · [TeX source](paper.tex) · [Cite this work](CITATION.cff) · [Licenses](LICENSE.md)

Can one symmetry of a lattice account for a pattern that repeats at every length?

Label the vectors of a rank-four lattice by a surjective homomorphism to the integers modulo *m*. At each length, count how many vectors have each label. Suppose multiplying all labels by the same unit *a* preserves every count, and *a* has order five after identifying a unit with its negative.

**Theorem 1** proves that one lattice isometry realizes this multiplication on every vector. The result holds for all moduli and all positive definite real quadratic forms in rank four.

## What it says about five gluings

Attach an orthogonal integer coordinate *z* of weight *N*. Keep the vectors satisfying *z* ≡ *c*ℓ(*x*) modulo *m*, where ℓ is the fixed label. Use the five multipliers 1, *a*, *a*², *a*³ and *a*⁴ from the theorem.

**Corollary 2** says that if the gluings for 1 and *a* have the same theta series throughout an open interval of positive weights, then at each positive weight the five gluings are mutually isometric. The transverse lattice, its metric and the label stay fixed.

The result leaves open arbitrary choices of five multipliers, coincidence at a single exceptional weight, and the maximum number of isospectral classes in rank five.

## Try it in a minute

Download and extract the full source archive. Open a terminal in the directory containing `check.py`. The checks run offline with the Python standard library. We tested Python 3.11 on Windows and Python 3.12 on Linux. Substitute `python3` if needed.

```sh
python -I -B integrity.py
python -I -B check.py --group examples
python -I -B check.py
```

1. The integrity check verifies 17 files against [SHA256SUMS](SHA256SUMS). Keep the original line endings.
2. The examples show a symmetry at 31, a small change that breaks it on the next shell, and a label at 25 that first fails at squared length 24. The [guide](VERIFY.md) explains each number.
3. The full computation should finish in roughly 10–30 seconds on a current laptop. Expect exit status zero and the final line **`PASS all`**. Compare all lines with [EXPECTED.txt](EXPECTED.txt). The program reconstructs the cases from two geometric descriptions and uses exact arithmetic. It reads no saved classification and writes no output files.

The computation establishes the finite steps of the proof. The reductions to those steps and the construction of the isometry are arguments in the paper. For a short reading route, start with the question on page 1, the examples on page 2 and the two calculations on page 11.

## Review and use

OpenAI Codex, Claude and AI research assistants working under the names Opus, L-Fable, Neon and Fable522 contributed to the arguments, programs, tests, writing and internal review. Separate implementations checked the finite cases. No independent human referee report or line-by-line human verification is claimed.

Please cite **bigjokker, *Order-five symmetries of cyclic labels on rank-four lattices*, version 1.0.0 (2026)**. If reporting a discrepancy, include the page or command, Python version, actual output and the smallest example that reproduces it.

The code is available under MIT. The paper, TeX source and documentation are available under CC BY 4.0. See [LICENSE.md](LICENSE.md) for details.
