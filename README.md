# Sharp Discrete Ashbaugh-Benguria Eigenvalue Ratio Bound on the Path for Zero-Extended Discrete-Concave Potentials

Michaël Perreault, ORCID [0009-0003-0017-7658](https://orcid.org/0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-30. (DOI: [10.5281/zenodo.25798719](https://doi.org/10.5281/zenodo.25798719))

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25798719.svg)](https://doi.org/10.5281/zenodo.25798719)

Consider the Dirichlet path Laplacian $L \in \mathbb{R}^{N\times N}$ on $P_N$ ($N \ge 3$) and a real potential $V \in \mathbb{R}^N$ extended by $V_0 = V_{N+1} = 0$ satisfying discrete concavity $(LV)_i = 2V_i - V_{i-1} - V_{i+1} \ge 0$ for all $1 \le i \le N$. We prove that the lowest two eigenvalues of $L + \mathrm{diag}(V)$ satisfy $\lambda_2(L + \mathrm{diag}(V)) / \lambda_1(L + \mathrm{diag}(V)) \le 2 + 2\cos(\pi/(N+1)) = 4\cos^2(\pi/(2(N+1)))$, with equality if and only if $V = 0$.

## Main results

- **Sharp finite-$N$ discrete ratio bound.** For every $N \ge 3$ and every zero-extended discrete-concave potential $V$ ($LV \ge 0$ entrywise), $\lambda_2(L + \mathrm{diag}(V)) / \lambda_1(L + \mathrm{diag}(V)) \le R(N) := 2 + 2\cos(\pi/(N+1))$, with equality if and only if $V = 0$. Automatic positivity $V_i > 0$ holds whenever $V \neq 0$.
- **Three-step global proof.** The argument combines compactified cone existence via the positive Green inverse $G = L^{-1}$ (showing escaping sequences satisfy $\limsup \lambda_2/\lambda_1 \le 2 < R(N)$), Wronskian monotonicity and Hellmann-Feynman cone optimality reducing maximizers to the affine boundary ray $V_i = t i$, and a first-moment envelope $9 K M^2 \ge 8$ with a truncated subpath comparison excluding $t > 0$.
- **Sharpness when dropping boundary constraints.** Unrestricted nonnegative potentials, interior-only concave nonnegative potentials, and weakly single-barrier potentials can all violate $R(N)$ with $\lambda_2/\lambda_1 \to \infty$ as amplitude grows, for every $N \ge 3$, whereas zero-extended concavity is sufficient rather than necessary (e.g. $V = (0, s, 0)$ on $P_3$ stays below $R(3)$).

## Contents

| Path | What it is |
|:--|:--|
| `paper.md`, `discrete-path-ashbaugh-benguria-concave-ratio.pdf` | the research paper |
| `intro/intro.md`, `intro/intro.pdf` | an introduction for non-specialists |
| `lean/` | Lean 4 project on Mathlib v4.36.0 with compact `Challenge.lean` |
| `code/` | Exact-rational, 45-digit `mpmath`, and binary64 `numpy` verifier (`code/verify_discrete_ab.py`), zero-libm C99 interval certifier (`code/cert_discrete_ab.c`), and figure script |
| `figures/` | the three figures, as PDF and PNG |
| `results/` | outputs of the numerical, C99, and Lean checks, and file checksums |
| `PROVENANCE.md` | how the paper was made and what has not been done |

## Verification

```
pip install -r code/requirements.txt
make check      # exact rational, 45-digit mpmath, and binary64 numpy checks
make c99        # zero-libm C99 interval certifier (-O0 == -O2 == UBSan, FMA=0, 3 sabotage controls)
make figures    # redraws the figures
make pdf        # needs mdtexpdf
make lean       # needs elan; builds DiscreteABRatio, AxiomsCheck, and leanchecker
```

The Lean 4 project builds without `sorry` and without custom axioms, proving the four core structural theorems (`noInteriorContact`, `shiftRatioDrop`, `momentEnvelope`, `shortPathStrict`) verified against `lean/Challenge.lean`. Spectral min-max, Sturm sequence oscillation, compactness, and simple-eigenvalue differentiability are proved in the paper.

## Cite as

Michaël Perreault, *Sharp Discrete Ashbaugh-Benguria Eigenvalue Ratio Bound on the Path for Zero-Extended Discrete-Concave Potentials*, research paper, version 1.0.1, 2026. See `CITATION.cff`.

## Licenses

The text and figures are licensed under CC BY 4.0 (`LICENSE-paper.md`). The code and the Lean project are licensed under the MIT License (`LICENSE`).
