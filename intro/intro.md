---
title: "When does a pinned spring chain stay below its free squared-frequency ratio?"
description: "A plain-language introduction to the sharp discrete Ashbaugh-Benguria bound on a finite path: adding positive on-site springs to a vibrating chain can send its eigenvalue ratio arbitrarily high, unless the stiffness bends downward all the way to pinned zero ends."
author: "Michaël Perreault"
date: "2026-12-30"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
header_title: "When does a spring chain stay below its free ratio?"
---

**Abstract.** Stretch an elastic string between two walls and load it with any positive pinning stiffness: Ashbaugh and Benguria showed that the ratio of its second squared frequency to its lowest squared frequency never exceeds four. Replace the continuous string by a finite chain of $N$ identical unit-mass beads coupled by unit springs, and the rule breaks down dramatically: adding stiff on-site pinning springs onto the first $N-1$ masses can make the eigenvalue ratio as large as you like. The paper shows that the bound returns cleanly once the pinning stiffness is discrete-concave all the way out to two zero-pinned wall sites, with the exact finite threshold $2 + 2\cos(\pi/(N+1))$. It accompanies the research paper that contains the proofs.

**Keywords.** Eigenvalue ratio; vibrating spring chain; path graph; discrete concavity; Ashbaugh-Benguria bound.

*Version 1.0.1, 2026-12-30. DOI: [10.5281/zenodo.25798719](https://doi.org/10.5281/zenodo.25798719). This text is licensed under CC BY 4.0.*

# From a smooth string to a chain of springs {#sec.chain}

A uniform string pinned at both ends has pure harmonics whose squared angular frequencies grow like $1, 4, 9, \dots$, so the ratio of the second eigenvalue to the first is $4$ (the literal frequency ratio is $\sqrt{4} = 2$). In 1987 Ashbaugh and Benguria proved that adding any nonnegative pinning stiffness $V \ge 0$ along the string can only bring this eigenvalue ratio down: $\lambda_2/\lambda_1 \le 4$ always [AB87; AB92].

Now replace the continuous string by a discrete chain of $N$ equal unit masses connected by identical unit springs, anchored to fixed walls at positions $0$ and $N + 1$. With no extra on-site springs ($V = 0$), the lowest two eigenvalues (squared angular frequencies) are $4\sin^2(\frac{\pi}{2(N+1)})$ and $4\sin^2(\frac{\pi}{N+1})$, whose ratio is
$$R(N) = 2 + 2\cos\!\left(\frac{\pi}{N+1}\right) = 4\cos^2\!\left(\frac{\pi}{2(N+1)}\right).$$
For three masses, $R(3) = 2 + \sqrt{2} \approx 3.414$; as $N$ grows, $R(N)$ rises steadily toward the continuous limit $4$.

One might guess that adding any nonnegative on-site spring stiffness $V_i \ge 0$ at each mass would keep $\lambda_2/\lambda_1 \le R(N)$. That guess fails immediately. Even on three masses, placing stiffness $M$ on the first two sites and zero on the third leaves the lowest mode sitting quietly on the third mass with eigenvalue at most $2$, while the second mode must feel the stiff sites and climbs past $M + 1$. The ratio $\lambda_2/\lambda_1$ exceeds $(M+1)/2$ and grows without bound.

# Why bending at the ends matters {#sec.concavity}

What went wrong in the counterexample $(M, M, 0)$? Look at the second differences across the whole chain including the zero-extended wall sites $V_0 = V_{N+1} = 0$. At each site $i$, discrete concavity requires $V_i \ge \frac{1}{2}(V_{i-1} + V_{i+1})$, meaning the graph of $V$ arches downward like a dome anchored at height zero at both walls.

If you check concavity only on the interior sites, you can still tilt a flat ramp $V_i = M(N-i)/(N-1)$ up at one wall and down to zero at the other. At the last site $i = N$, $V_N = 0$ sits below the midpoint between $V_{N-1} > 0$ and $V_{N+1} = 0$, breaking concavity right at the boundary and sending $\lambda_2/\lambda_1$ to infinity again. Requiring $(LV)_i = 2V_i - V_{i-1} - V_{i+1} \ge 0$ at every site $1 \le i \le N$, with $V_0 = V_{N+1} = 0$, is sufficient to prevent stiff regions from trapping the lowest mode in a single unpinned corner (though it is not necessary: on three sites, a centered spike $V = (0, s, 0)$ violates both wall conditions yet still satisfies $\lambda_2/\lambda_1 < R(3)$).

![Left: normalized stiffness profiles on a four-site chain with zero anchor ends, contrasting two zero-extended concave profiles in blue and green with a non-concave ramp in orange. Right: the eigenvalue ratio lambda_2 / lambda_1 versus amplitude t, staying strictly below R(4) = 3.618 for both concave profiles while diverging for the ramp and barrier.](../figures/fig1_cone_vs_counterexamples.png){width=96%}

<!-- audio-description
Figure 1 has two panels for N = 4. Left: normalized potential profiles at sites 0 to 5 with zero endpoints, comparing a peaked cone ray (solid blue) and an affine ramp up to site 4 (dashed green) against a decreasing interior ramp (dash-dot orange). Right: eigenvalue ratio lambda_2 / lambda_1 versus amplitude t; both concave profiles stay below the horizontal dashed bound R(4) = 3.618, whereas the interior ramp and barrier climb rapidly above it.
-->

This contrast shows why discrete concavity must reach both zero walls rather than stopping one site inside.

# Three steps to the sharp bound {#sec.steps}

The main theorem of the research paper proves that for every $N \ge 3$ and every nonzero zero-extended discrete-concave stiffness $V$, $\lambda_2/\lambda_1 < R(N)$ strictly, with equality only when $V = 0$. The proof removes candidate profiles in three steps:

1. **Large stiffness cannot win.** Any concave dome anchored at zero ends has its smallest value at one of the two end sites, and the next site is at most twice as high. Testing on those first two sites forces $\lambda_2/\lambda_1$ toward a limiting upper bound of at most $2$ as the amplitude grows, well below $R(N) > 2$. So a maximizer must exist at finite amplitude.
2. **Interior bends flatten out.** Orienting the second eigenvector with $v_1 > 0$ shows that the ratio of the second to the first eigenvector decreases strictly from one end of the chain to the other. Combining this with the derivative of $\lambda_2/\lambda_1$ shows that a maximizer cannot have an interior bend; reversing the path if needed and dropping any positive constant shift $b$ then reduces candidate maximizers to straight ramps $V_i = t i$ anchored at $V_0 = 0$.
3. **A short subpath rules out ramps.** For a straight ramp $V_i = t i$ ($t > 0$), a moment inequality links the kinetic energy $K$ of the lowest mode to its center of mass $M$ via $9 K M^2 \ge 8$. Truncating the chain at $l = \min(N, \lfloor R(N) M \rfloor)$ sites bounds $\lambda_2$ strictly below $R(N) \lambda_1$, leaving $V = 0$ as the unique maximizer.

Figure 2 shows this third step in action: the moment product stays safely above $8/9$, and every nonzero ramp stays strictly below the free ratio $R(N)$.

![Left: the moment product K M^2 along straight ramps V_i = t i stays above the horizontal dashed threshold 8/9 for N = 3, 4, 10, and 25. Right: the normalized eigenvalue ratio (lambda_2 / lambda_1) / R(N) stays strictly below 1 for all slopes t > 0.](../figures/fig3_moment_and_subpath.png){width=96%}

<!-- audio-description
Figure 2 has two panels versus affine slope t on a log scale for N = 3, 4, 10, and 25. Left: K M^2 remains above the dashed line at 8/9 across all tested t. Right: (lambda_2 / lambda_1) / R(N) remains strictly below 1 for all t > 0.
-->

Positive ramps therefore stay strictly below the free-path ceiling, leaving only zero stiffness at equality.

# Scope and checks {#sec.scope}

The theorem covers paths of $N \ge 3$ sites with Dirichlet zero endpoints and potentials satisfying zero-extended discrete concavity; $N = 2$ also holds by a short quadratic calculation, while general graphs, higher eigenvalue ratios, and potentials violating the boundary constraints fall outside the theorem. Four core scalar inequalities of the proof are verified in Lean 4; finite-range identities and Hellmann-Feynman derivatives are checked in 45-digit arithmetic (with exact rational checks for $G = L^{-1}$), ray sweeps and counterexamples in IEEE-754 binary64, and threshold enclosures in zero-libm interval C99 code.

# Concluding remarks {#sec.concluding}

Discrete concavity with zero-extended boundaries is a clean sufficient condition that prevents pinning stiffness from isolating the ground state in an unpinned pocket on $P_N$, restoring the sharp Ashbaugh-Benguria ratio bound $2 + 2\cos(\pi/(N+1))$ at every finite path length $N \ge 3$.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Mark S. Ashbaugh and Rafael D. Benguria, whose sharp continuum bound in *Best constant for the ratio of the first two eigenvalues of one-dimensional Schrödinger operators with positive potentials*, Proceedings of the American Mathematical Society, led us to the discrete zero-extended concave path bound on which the paper is built.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

*Sharp Discrete Ashbaugh-Benguria Eigenvalue Ratio Bound on the Path for Zero-Extended Discrete-Concave Potentials*, Michaël Perreault. Research paper, version 1.0, 2026-12-30 (in the same archive as this text). It contains the full proofs, the Lean 4 development, the C99 interval certifier, and the numerical verification scripts.

# References {#sec.refs .unnumbered}

- **[AB87]** M. S. Ashbaugh, R. D. Benguria, *Best constant for the ratio of the first two eigenvalues of one-dimensional Schrödinger operators with positive potentials*, Proc. Amer. Math. Soc. **99** (1987), no. 3, 598-599, doi:10.1090/s0002-9939-1987-0875408-4.
- **[AB92]** M. S. Ashbaugh, R. D. Benguria, *A sharp bound for the ratio of the first two eigenvalues of Dirichlet Laplacians and extensions*, Ann. of Math. **135** (1992), no. 3, 601-628, doi:10.2307/2946578.
