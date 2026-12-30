---
title: "Sharp Discrete Ashbaugh-Benguria Eigenvalue Ratio Bound on the Path for Zero-Extended Discrete-Concave Potentials"
description: "For every path graph of at least three vertices and every zero-extended discrete-concave potential, the ratio of the second to the first eigenvalue of the Dirichlet Laplacian plus potential is at most 2 + 2 cos(pi/(N+1)), with equality if and only if the potential vanishes."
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
header_title: "Discrete Ashbaugh-Benguria ratio on paths"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** On a bounded interval, Ashbaugh and Benguria proved that the Dirichlet eigenvalue ratio $\lambda_2/\lambda_1$ never exceeds $4$ for arbitrary nonnegative potentials. On the finite Dirichlet path $P_N$, arbitrary nonnegative potentials, interior-concave nonnegative potentials, and single-barrier potentials all fail, driving $\lambda_2/\lambda_1$ arbitrarily high. We identify a sufficient discrete structural condition restoring the sharp upper bound: for every integer $N \ge 3$, let $L \in \mathbb{R}^{N\times N}$ be the Dirichlet path Laplacian and extend $V \in \mathbb{R}^N$ by $V_0 = V_{N+1} = 0$. Whenever $(LV)_i = 2V_i - V_{i-1} - V_{i+1} \ge 0$ for all $1 \le i \le N$, the lowest two eigenvalues of $L + \mathrm{diag}(V)$ satisfy $\lambda_2/\lambda_1 \le R(N) := 2 + 2\cos(\pi/(N+1)) = 4\cos^2(\pi/(2(N+1)))$, with equality if and only if $V = 0$. The proof runs in three steps: compactified existence in the Green cone $V = Gw$, Sturm Wronskian monotonicity and Hellmann-Feynman cone optimality reducing maximizers to the affine boundary ray $V_i = ti$, and a discrete first-moment envelope $9KM^2 \ge 8$ paired with a truncated subpath bound excluding $t > 0$. Four core structural inequalities are formalized in Lean 4 on Mathlib v4.36.0 and backed by a zero-libm C99 interval certifier and 45-digit numerical checks.

**Keywords.** Ashbaugh-Benguria inequality, eigenvalue ratio, discrete Laplacian, path graph, discrete concavity, Sturm oscillation, Jacobi matrices.

**MSC 2020.** 34L15 (primary); 39A12, 47B36, 15A42 (secondary).

*Version 1.0.1, 2026-12-30. DOI: [10.5281/zenodo.25798719](https://doi.org/10.5281/zenodo.25798719). Research paper. The text is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

```{=latex}
\newtheorem{proposition}[theorem]{Proposition}
\theoremstyle{remark}
\newtheorem{remark}[theorem]{Remark}
```

# Introduction {#sec.intro}

## The continuum ratio bound and its discrete breakdown {#sec.breakdown}

For the one-dimensional Dirichlet Schrödinger operator $-d^2/dx^2 + V(x)$ on a bounded interval, Ashbaugh and Benguria [AB87] proved that every nonnegative potential $V \ge 0$ satisfies $\lambda_2/\lambda_1 \le 4$, with equality at $V \equiv 0$; higher-dimensional generalizations and related single-well, vibrating-string, and $p$-Laplacian ratio bounds were developed in [AB92; Hua99; HK06; CLLW13]. In the discrete setting, Sturm-Liouville spectral problems and universal Payne-Pólya-Weinberger inequalities on paths and lattices have been studied in [JLS01; HLS23], Jarret and Jordan [JJ14] established additive fundamental-gap lower bounds $\lambda_2 - \lambda_1$ for discrete convex potentials on paths and hypercubes, and Guo, Kuo, and Shieh [GKS26] studied variational fundamental-gap estimates for graph Laplacians under edge perturbations $L_0 + t L_1$.

Replacing the continuum interval by the $N$-vertex path $P_N$ changes the multiplicative ratio problem completely. Let $L \in \mathbb{R}^{N \times N}$ be the Dirichlet path Laplacian with entries $L_{ii} = 2$ ($1 \le i \le N$), $L_{i,i\pm 1} = -1$, and all other entries $0$. If $V \ge 0$ is unrestricted, setting $V = (M, \dots, M, 0)$ pins the ground state to the single unperturbed site $i = N$ with $\lambda_1 \le 2$ while pushing $\lambda_2$ up linearly with $M$, so $\lambda_2/\lambda_1 \to \infty$ as $M \to \infty$. The same blowup occurs even if $V \ge 0$ is weakly single-barrier (monotone up to a peak and down to an endpoint) or discrete-concave on all interior vertices $2 \le i \le N-1$. Imposing discrete concavity across the Dirichlet boundary values $V_0 = V_{N+1} = 0$ suffices to restore the sharp finite-$N$ Ashbaugh-Benguria bound (though it is not necessary, as shown in Remark \ref{rem:n2}).

## Main result {#sec.main}

Extend each vector $V \in \mathbb{R}^N$ by $V_0 = V_{N+1} = 0$, and define the zero-extended discrete-concave cone
$$\mathcal{C}_N := \big\{ V \in \mathbb{R}^N : (LV)_i = 2V_i - V_{i-1} - V_{i+1} \ge 0 \text{ for all } 1 \le i \le N \big\}. \tag{1}$$
For $V \in \mathcal{C}_N$, let $H(V) := L + \mathrm{diag}(V)$ and write $\lambda_1(V) < \lambda_2(V) < \dots < \lambda_N(V)$ for its eigenvalues in increasing order.

```{=latex}
\begin{theorem}[Sharp discrete path ratio]\label{thm:main}
```

For every integer $N \ge 3$ and every zero-extended discrete-concave potential $V \in \mathcal{C}_N$,
$$\frac{\lambda_2(L + \mathrm{diag}\,V)}{\lambda_1(L + \mathrm{diag}\,V)} \le R(N) := 2 + 2\cos\!\left(\frac{\pi}{N+1}\right) = 4\cos^2\!\left(\frac{\pi}{2(N+1)}\right), \tag{2}$$
with equality if and only if $V = 0$. Moreover, $V_i \ge 0$ for all $1 \le i \le N$, and $V_i > 0$ for every $1 \le i \le N$ whenever $V \neq 0$.

```{=latex}
\end{theorem}
```

<!-- statement
id: thm.main
label: PROVED
-->

Figure \ref{fig:cone} contrasts the behavior of the ratio $\lambda_2/\lambda_1$ inside the zero-extended cone $\mathcal{C}_4$ against non-zero-extended interior-concave and single-barrier potentials on $P_4$.

![Left: normalized potential profiles on $P_4$ with zero boundary extension $V_0 = V_5 = 0$, comparing the cone ray $G e_2$ and the affine ray $V_i \propto i$ in $\mathcal{C}_4$ against the interior-linear ramp $(3,2,1,0) \notin \mathcal{C}_4$. Right: eigenvalue ratio $\lambda_2/\lambda_1$ versus amplitude $t$ for $N=4$, showing $t G e_2$ and $t i$ strictly below $R(4) \approx 3.618$ while the interior ramp and barrier $(t,t,t,0)$ diverge above $R(4)$.\label{fig:cone}](figures/fig1_cone_vs_counterexamples.png){width=96%}

<!-- audio-description
Figure 1 has two panels for N = 4. Left: normalized potential values at sites 0 through 5 with V_0 = V_5 = 0, plotting the peaked cone ray G e_2 (solid blue), the increasing affine ray V_i proportional to i (dashed green), and the decreasing ramp (3, 2, 1, 0) (dash-dot orange). Right: eigenvalue ratio lambda_2 / lambda_1 against amplitude t on a log scale from 0.01 to 300; both t G e_2 (solid blue) and t i (dashed green) remain strictly below the horizontal dashed threshold R(4) = 3.618 and approach values at or below 2, while the interior ramp (dash-dot orange) and barrier (t, t, t, 0) (dotted purple) climb sharply above R(4) past t = 5.
-->

```{=latex}
\begin{remark}[Small paths and continuum limit]\label{rem:n2}
```

As $N \to \infty$, the bound $R(N) = 2 + 2\cos(\frac{\pi}{N+1}) \uparrow 4$, recovering the continuum Ashbaugh-Benguria constant [AB87]. At the excluded index $N = 2$, $R(2) = 3$ still holds for all $V \in \mathcal{C}_2$ by the direct quadratic inequality $(4 + V_1 + V_2)^2 \le \frac{16}{3}\big((2+V_1)(2+V_2) - 1\big)$, since $2V_1 \ge V_2 \ge 0$ and $2V_2 \ge V_1 \ge 0$ imply $9 V_1 V_2 \ge 2(V_1 + V_2)^2$. Step 1's two-site bound also holds at $N = 2$; the unified three-step proof of Theorem \ref{thm:main} assumes $N \ge 3$ because Step 3 truncates to a subpath of length $l \ge 3$. Moreover, membership in $\mathcal{C}_N$ is sufficient rather than necessary for (2): for $N = 3$, the symmetric peak $V = (0, s, 0)$ ($s > 0$) violates both endpoint inequalities $(LV)_1 = (LV)_3 = -s < 0$, yet $\lambda_2(V) = 2$ and $\lambda_1(V) = 2 + s/2 - \sqrt{2 + s^2/4} > 2 - \sqrt{2}$, so $\lambda_2/\lambda_1 < R(3)$ for all $s > 0$.

```{=latex}
\end{remark}
```

To see that dropping either boundary condition in (1) destroys Theorem \ref{thm:main}, consider explicit non-zero-extended potentials on $P_N$.

```{=latex}
\begin{proposition}[Failure without zero-extended concavity]\label{prop:counterexample}
```

For every integer $N \ge 3$ and every $M > 0$, both the monotone interior-linear ramp $V^{(1)}_i := M \frac{N-i}{N-1}$ ($1 \le i \le N$), which is nonnegative, single-barrier, and satisfies $(V^{(1)}_{i-1} - 2V^{(1)}_i + V^{(1)}_{i+1}) = 0$ for all $2 \le i \le N-1$ as well as $2V^{(1)}_1 - V^{(1)}_2 > 0$, and the single-barrier step $V^{(2)} := (M, \dots, M, 0)$ satisfy
$$\frac{\lambda_2(L + \mathrm{diag}\,V^{(r)})}{\lambda_1(L + \mathrm{diag}\,V^{(r)})} \ge \frac{M/(N-1) + \lambda_1(L_{N-1})}{2} \xrightarrow{M \to \infty} \infty \qquad (r \in \{1, 2\}), \tag{3}$$
where $L_{N-1}$ is the Dirichlet Laplacian on $P_{N-1}$. Adding $\varepsilon + \delta i(N+1-i)$ with small $\varepsilon, \delta > 0$ to $V^{(1)}$ preserves the divergence while making the potential strictly positive and strictly interior-concave at every interior vertex.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.counterexample
label: PROVED
-->

*Proof of Proposition \ref{prop:counterexample}.* For $r \in \{1, 2\}$, $V^{(r)}_N = 0$, so testing the Rayleigh quotient of $H(V^{(r)})$ against the basis vector $e_N$ gives $\lambda_1(V^{(r)}) \le \langle e_N, H(V^{(r)}) e_N \rangle = 2$. On the other hand, removing the last row and column leaves the principal $(N-1) \times (N-1)$ submatrix $L_{N-1} + \mathrm{diag}(V^{(r)}_1, \dots, V^{(r)}_{N-1})$, whose entries satisfy $V^{(r)}_i \ge M/(N-1)$ for all $1 \le i \le N-1$. By Cauchy interlacing, $\lambda_2(V^{(r)}) \ge \lambda_1(L_{N-1} + \mathrm{diag}(V^{(r)}_1, \dots, V^{(r)}_{N-1})) \ge M/(N-1) + \lambda_1(L_{N-1})$, giving (3). For small $\varepsilon, \delta > 0$, $\lambda_1 \le 2 + \varepsilon + \delta N$ while $\lambda_2$ only increases, and $2(\delta i(N+1-i)) - \delta(i-1)(N+2-i) - \delta(i+1)(N-i) = 2\delta > 0$ on $2 \le i \le N-1$. $\square$

We searched OpenAlex, Crossref, Zenodo, GitHub, Hexagon, the Lean Zulip archive up to 2026-10-25, and targeted arXiv listings on 2026-12-30; no prior proof of Theorem \ref{thm:main} was found. Section \ref{sec.prelim} records the Green matrix and spectral simplicity. Sections \ref{sec.step1}, \ref{sec.step2}, and \ref{sec.step3} carry out the three steps of the proof. Section \ref{sec.checks} details the scope, Lean 4 formalization, zero-libm C99 certifier, and 45-digit numerical verification.

# Preliminaries on the path Laplacian and Green cone {#sec.prelim}

We collect the explicit inverse of $L$ and the spectral simplicity of $H(V)$.

```{=latex}
\begin{lemma}[Free spectrum and Green inverse]\label{lem:green}
```

For every $N \ge 3$, the eigenvalues of $L$ are $\lambda_k(L) = 2 - 2\cos(\frac{k\pi}{N+1}) = 4\sin^2(\frac{k\pi}{2(N+1)})$ ($1 \le k \le N$), with free ratio $\lambda_2(L)/\lambda_1(L) = R(N) > 2$. Moreover, $L$ is invertible with Green matrix $G := L^{-1}$ having strictly positive entries
$$G_{ij} = \frac{\min(i,j)\big(N+1-\max(i,j)\big)}{N+1} > 0 \qquad (1 \le i, j \le N). \tag{4}$$
Consequently, $\mathcal{C}_N = \{ G w : w \in \mathbb{R}_{\ge 0}^N \}$, every $V \in \mathcal{C}_N$ satisfies $V_i \ge 0$, and if $V \neq 0$ then $V_i > 0$ for every $1 \le i \le N$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.green
label: PROVED
-->

*Proof.* For each $1 \le k \le N$, the sine vector $s^{(k)}_i := \sin(\frac{i k \pi}{N+1})$ vanishes at $i = 0$ and $i = N+1$ and satisfies $(L s^{(k)})_i = \big(2 - 2\cos(\frac{k\pi}{N+1})\big) s^{(k)}_i$ by the angle-addition identity. Hence $\lambda_2(L)/\lambda_1(L) = \sin^2(\frac{\pi}{N+1})/\sin^2(\frac{\pi}{2(N+1)}) = 4\cos^2(\frac{\pi}{2(N+1)}) = R(N)$. Because $N \ge 3$, $\cos(\frac{\pi}{N+1}) \ge \cos(\frac{\pi}{4}) = \frac{\sqrt{2}}{2} > 0$, so $R(N) > 2$.

To verify $LG = I$, fix $1 \le j \le N$ and extend $g_i := G_{ij}$ by $g_0 = g_{N+1} = 0$. On $0 \le i \le j$, $g_i = i(N+1-j)/(N+1)$ is linear, and on $j \le i \le N+1$, $g_i = j(N+1-i)/(N+1)$ is linear. Thus $2g_i - g_{i-1} - g_{i+1} = 0$ for $i \neq j$, while at $i = j$,
$$(g_j - g_{j-1}) + (g_j - g_{j+1}) = \frac{N+1-j}{N+1} + \frac{j}{N+1} = 1.$$
Because every entry $G_{ij}$ is strictly positive, $V = G w$ with $w \in \mathbb{R}_{\ge 0}^N \setminus \{0\}$ has $V_i = \sum_{j=1}^N G_{ij} w_j > 0$ for all $1 \le i \le N$. $\square$

```{=latex}
\begin{lemma}[Simplicity and positivity]\label{lem:simplicity}
```

For every $V \in \mathcal{C}_N$, all eigenvalues of $H(V) = L + \mathrm{diag}(V)$ are positive and strictly simple, $\lambda_1(V) < \lambda_2(V) < \dots < \lambda_N(V)$, and the normalized ground state $u \in \mathbb{R}^N$ may be chosen strictly positive: $u_i > 0$ for all $1 \le i \le N$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.simplicity
label: PROVED
-->

*Proof.* Since $V_i \ge 0$, $H(V) \ge L > 0$ as quadratic forms, so $\lambda_1(V) \ge \lambda_1(L) > 0$. If $H(V) x = \lambda x$ for some $\lambda \in \mathbb{R}$, then $x_1 = 0$ forces $x_2 = (2 + V_1 - \lambda)x_1 = 0$ and inductively $x_3 = \dots = x_N = 0$; hence every eigenspace is one-dimensional and all eigenvalues are simple. For a normalized ground state $u$, replacing $u$ by $|u| = (|u_1|, \dots, |u_N|)$ leaves $\|u\|_2 = 1$ unchanged and satisfies $\langle |u|, H(V) |u| \rangle \le \langle u, H(V) u \rangle = \lambda_1(V)$ because the off-diagonal entries of $H(V)$ are $-1 < 0$. By simplicity, $|u|$ is itself a ground-state eigenvector; if $|u|_i = 0$ for some $i$, then $(H(V)|u|)_i = -|u|_{i-1} - |u|_{i+1} = 0$ forces adjacent entries to vanish and inductively $|u| = 0$, a contradiction. Thus we may choose $u = |u| > 0$ everywhere. $\square$

# Step 1: Existence of a maximizer in the cone {#sec.step1}

Define the eigenvalue ratio functional $\rho(V) := \lambda_2(V)/\lambda_1(V)$ on $\mathcal{C}_N$.

```{=latex}
\begin{lemma}[Endpoint bound and escaping limit]\label{lem:escape}
```

Let $N \ge 3$ and $V \in \mathcal{C}_N$. Then $m := \min_{1 \le i \le N} V_i$ is attained at an endpoint $i \in \{1, N\}$ and satisfies $m \ge \|V\|_\infty / N$. Moreover,
$$\lambda_1(V) \ge m + \lambda_1(L) \qquad \text{and} \qquad \lambda_2(V) \le 2m + 3. \tag{5}$$
In particular, $\limsup_{V \in \mathcal{C}_N,\, \|V\|_\infty \to \infty} \rho(V) \le 2 < R(N)$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.escape
label: PROVED
-->

*Proof.* Let $M_0 := \|V\|_\infty = V_{j_0}$ for some $1 \le j_0 \le N$. Since $V_0 = V_{N+1} = 0$ and $(LV)_i \ge 0$, the piecewise-linear extension of $V$ to $[0, N+1]$ is concave, so $V_i \ge \frac{i}{j_0} M_0$ for $1 \le i \le j_0$ and $V_i \ge \frac{N+1-i}{N+1-j_0} M_0$ for $j_0 \le i \le N$. In particular, any minimum $m$ of $V$ on $\{1, \dots, N\}$ is attained at an endpoint $i \in \{1, N\}$, and $m = \min(V_1, V_N) \ge M_0 / N$.

Because $V_i \ge m$ for all $1 \le i \le N$, the Rayleigh quotient gives $\lambda_1(V) \ge \lambda_1(L) + m$. For $\lambda_2(V)$, by path-reversal symmetry $i \mapsto N+1-i$ (which preserves $\mathcal{C}_N$ and the spectrum of $H(V)$), assume without loss of generality that $m = V_1$. Zero-extended concavity at $i = 1$ reads $2m - V_2 - 0 = (LV)_1 \ge 0$, so $V_2 \le 2m$. Since $N \ge 3$, the coordinate subspace $E_2 := \mathrm{span}\{e_1, e_2\} \subset \mathbb{R}^N$ has dimension $2$. For any unit vector $x = (x_1, x_2, 0, \dots, 0)^T \in E_2$ ($x_1^2 + x_2^2 = 1$),
$$\langle x, H(V) x \rangle = 2 x_1^2 - 2 x_1 x_2 + 2 x_2^2 + V_1 x_1^2 + V_2 x_2^2 \le 2 - 2 x_1 x_2 + m x_1^2 + 2m x_2^2 \le 3 + 2m,$$
since $|2 x_1 x_2| \le x_1^2 + x_2^2 = 1$. By Courant-Fischer min-max on $E_2$, $\lambda_2(V) \le 2m + 3$. When $\|V\|_\infty \to \infty$, $m \ge \|V\|_\infty / N \to \infty$, so $\limsup \rho(V) \le \limsup \frac{2m + 3}{m + \lambda_1(L)} = 2 < R(N)$ by Lemma \ref{lem:green}. $\square$

```{=latex}
\begin{proposition}[Existence of a maximizer]\label{prop:existence}
```

For every $N \ge 3$, the functional $\rho$ attains its global supremum $\sup_{V \in \mathcal{C}_N} \rho(V)$ at some $V^* \in \mathcal{C}_N$, with $\rho(V^*) \ge R(N) > 2$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.existence
label: PROVED
-->

*Proof.* Since $0 \in \mathcal{C}_N$, $\sup_{\mathcal{C}_N} \rho \ge \rho(0) = R(N) > 2$. By Lemma \ref{lem:escape}, there exists $B > 0$ such that every $V \in \mathcal{C}_N$ with $\|V\|_\infty > B$ satisfies $\rho(V) < \frac{1}{2}(2 + R(N)) < R(N)$. Hence $\sup_{\mathcal{C}_N} \rho = \sup_{\mathcal{C}_N \cap \{ \|V\|_\infty \le B \}} \rho$. Because $\mathcal{C}_N \cap \{ \|V\|_\infty \le B \}$ is compact and $\lambda_1(V) \ge \lambda_1(L) > 0$, the continuous function $\rho = \lambda_2/\lambda_1$ attains its maximum at some $V^* \in \mathcal{C}_N$. $\square$

# Step 2: Wronskian monotonicity and affine reduction {#sec.step2}

Let $V^* \in \mathcal{C}_N$ be a maximizer of $\rho$ on $\mathcal{C}_N$ with $\rho := \rho(V^*) \ge R(N) > 2$, and write $w^* := L V^* \in \mathbb{R}_{\ge 0}^N$. Let $u, v \in \mathbb{R}^N$ be normalized eigenvectors of $H(V^*)$ for $\lambda_1 = \lambda_1(V^*)$ and $\lambda_2 = \lambda_2(V^*)$, with $u_i > 0$ for all $1 \le i \le N$ by Lemma \ref{lem:simplicity}. By the recurrence in Lemma \ref{lem:simplicity}, $v_1 \neq 0$, so we orient $v$ with $v_1 > 0$. Extend $u_0 = u_{N+1} = v_0 = v_{N+1} = 0$, and define the eigenvector quotient and discrete Wronskian
$$z_i := \frac{v_i}{u_i} \quad (1 \le i \le N), \qquad W_i := u_i v_{i+1} - v_i u_{i+1} \quad (0 \le i \le N). \tag{6}$$

```{=latex}
\begin{lemma}[Sturm sign structure and discrete Wronskian]\label{lem:wronskian}
```

There exists an index $k \in \{1, \dots, N-1\}$ such that $v_1, \dots, v_k > 0$, $v_{k+1} \le 0$, and $v_{k+2}, \dots, v_N < 0$ (where the last list is empty if $k = N - 1$ and $v_N \le 0$; in fact $v_N < 0$ always). Consequently, $W_i < 0$ for every $1 \le i \le N - 1$, and $z_1 > z_2 > \dots > z_N$ strictly.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.wronskian
label: PROVED
-->

*Proof of Lemma \ref{lem:wronskian}.* Let $p_0(\lambda) := 1$, $p_1(\lambda) := 2 + V^*_1 - \lambda$, and $p_m(\lambda) := (2 + V^*_m - \lambda) p_{m-1}(\lambda) - p_{m-2}(\lambda)$ for $2 \le m \le N$, so $p_m(\lambda) = \det(H(V^*)_{1..m} - \lambda I_m)$. By induction on the eigenvalue equation $(H(V^*) v)_j = \lambda_2 v_j$, we have $v_j = p_{j-1}(\lambda_2) v_1$ for all $1 \le j \le N + 1$.

For $\lambda \in \mathbb{R}$, whenever $p_m(\lambda) = 0$ for some $1 \le m < N$, the three-term recurrence gives $p_{m-1}(\lambda) p_{m+1}(\lambda) = -p_{m-1}(\lambda)^2 < 0$ (since consecutive $p_{m-1}, p_m$ cannot both vanish without forcing $p_0 = 0$). By Cauchy interlacing for Jacobi matrices with off-diagonals $-1$, the roots of $p_{m-1}$ strictly interlace those of $p_m$, and $p_N$ has simple roots $\lambda_1 < \lambda_2 < \dots < \lambda_N$. Hence $p_{N-1}$ has a unique root in $(\lambda_1, \lambda_2)$ and satisfies $p_{N-1}(\lambda_2) < 0$, so $v_N = p_{N-1}(\lambda_2) v_1 < 0$. Moreover, for $\varepsilon > 0$ sufficiently small, $\lambda = \lambda_2 - \varepsilon$ lies strictly between $\lambda_1$ and $\lambda_2$, so by the Sturm chain theorem the sequence $(p_0(\lambda), p_1(\lambda), \dots, p_N(\lambda))$ has exactly one sign change; since $p_{N-1}(\lambda) < 0$ and $p_N(\lambda) < 0$ share the same sign, the truncated sequence $(p_0(\lambda), \dots, p_{N-1}(\lambda))$ also has exactly one sign change. If $v_m = p_{m-1}(\lambda_2) v_1 = 0$ for some $2 \le m \le N-1$, then $p_{m-2}(\lambda_2) p_m(\lambda_2) < 0$, so $v_{m-1}$ and $v_{m+1}$ have opposite signs and inserting either sign at $m$ counts one sign change across $(v_{m-1}, v_m, v_{m+1})$. Therefore $v$ cannot change sign more than once: letting $k \in \{1, \dots, N-1\}$ be the last index before the first nonpositive entry $v_{k+1} \le 0$, we have $v_1, \dots, v_k > 0$, $v_{k+1} \le 0$, and $v_j < 0$ for all $k + 2 \le j \le N$ (and if $v_{k+1} = 0$, then $v_{k+2} = -v_k < 0$ forces $k + 1 < N$).

Now subtract $v_j (H(V^*) u)_j = \lambda_1 u_j v_j$ from $u_j (H(V^*) v)_j = \lambda_2 u_j v_j$ to obtain
$$W_{j-1} - W_j = (\lambda_2 - \lambda_1) u_j v_j \qquad (1 \le j \le N).$$
Summing from $1$ to $i$ and from $i+1$ to $N$ using $W_0 = W_N = 0$ and $\langle u, v \rangle = 0$ gives
$$W_i = -(\lambda_2 - \lambda_1) \sum_{j=1}^i u_j v_j = (\lambda_2 - \lambda_1) \sum_{j=i+1}^N u_j v_j \qquad (1 \le i \le N-1). \tag{7}$$
Since $\lambda_2 > \lambda_1$ and $u_j > 0$, for $1 \le i \le k$ every term in the first sum is strictly positive, so $W_i < 0$; for $k + 1 \le i \le N - 1$, every term in the second sum is strictly negative, so again $W_i < 0$. Finally, $z_{i+1} - z_i = W_i / (u_i u_{i+1}) < 0$ for all $1 \le i \le N - 1$. (Compare [Hua99, Section 2] for the continuous string Wronskian and [JJ14, Lemma 1] for its discrete path analogue.) $\square$

Figure \ref{fig:wronskian} illustrates the strict decrease of $z_i$ across the band $|z_i| < \sqrt{\rho}$ and the strict negativity of $W_i$ across all edges on $P_8$.

![Left: strictly decreasing eigenvector quotient $z_i = v_i/u_i$ for $N = 8$ and $V_i = 0.6 i$, crossing the translucent band $|z_i| < \sqrt{\rho}$. Right: strictly negative discrete Wronskian $W_i = u_i v_{i+1} - v_i u_{i+1} < 0$ across all seven edges $1 \le i \le 7$.\label{fig:wronskian}](figures/fig2_wronskian_and_contact.png){width=96%}

<!-- audio-description
Figure 2 has two panels for N = 8, V_i = 0.6 i. Left: discrete points z_i = v_i / u_i (solid blue circles connected by segments) decrease strictly from roughly 1 at i = 1 to -15.5 at i = 8, crossing a translucent green horizontal band between -sqrt(rho) and +sqrt(rho) bounded by dashed green lines. Right: discrete Wronskian W_i (solid orange squares) rises from -0.40 at edge i = 1 toward 0 at edge i = 7 while staying strictly below the black dashed zero line at every edge.
-->

Across the illustrated path, the decreasing eigenvector ratio prepares the boundary-cone derivative via a wall-pinned auxiliary potential.

At the maximizer $V^* = G w^*$, put $d_j := v_j^2 - \rho u_j^2 = u_j^2 (z_j^2 - \rho)$ for $1 \le j \le N$ and $f := G d \in \mathbb{R}^N$, extended by $f_0 = f_{N+1} = 0$ so that $L f = d$.

```{=latex}
\begin{lemma}[Cone derivative and interior contact exclusion]\label{lem:contact}
```

At $w^* \in \mathbb{R}_{\ge 0}^N$, $\rho(G w)$ is differentiable with $\frac{\partial \rho}{\partial w_i}(w^*) = \frac{f_i}{\lambda_1}$ for every $1 \le i \le N$. Consequently, $f_i \le 0$ for all $1 \le i \le N$, and $w^*_i > 0$ implies $f_i = 0$. Moreover, if any $f \in \mathbb{R}^{\mathbb{N}}$ and $i > 1$ satisfy $f(0) = 0$, $f(j) \le 0$ for all $j \le i$, and $f(j-1) + f(j+1) < 2 f(j)$ for all $0 < j < i$, then $f(i) < 0$. Applying this to $f = Gd$ rules out $f_i = 0$ for every interior index $1 < i < N$, so $w^*_i = 0$ for all $1 < i < N$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.contact
label: PROVED
-->

*Proof.* Because $\lambda_1(V)$ and $\lambda_2(V)$ are simple eigenvalues of the symmetric matrix $L + \mathrm{diag}(V)$ (Lemma \ref{lem:simplicity}), they are real-analytic near $V^*$ with Hellmann-Feynman derivatives $\frac{\partial \lambda_1}{\partial V_j}(V^*) = u_j^2$ and $\frac{\partial \lambda_2}{\partial V_j}(V^*) = v_j^2$. By the chain rule and symmetry $G_{ji} = G_{ij}$ from (4),
$$\frac{\partial \rho}{\partial w_i}(w^*) = \frac{1}{\lambda_1}\sum_{j=1}^N G_{ji} (v_j^2 - \rho u_j^2) = \frac{(G d)_i}{\lambda_1} = \frac{f_i}{\lambda_1}.$$
Because $w^*$ maximizes $\rho(G w)$ over $w \in \mathbb{R}_{\ge 0}^N$, we must have $f_i \le 0$ for all $1 \le i \le N$ and $f_i = 0$ whenever $w^*_i > 0$.

For the discrete concavity claim (formalized as `noInteriorContact` in Lean 4), let $\Delta_j := f(j+1) - f(j)$. Then $\Delta_0 = f(1) - f(0) \le 0$, and the hypothesis $f(j-1) + f(j+1) < 2 f(j)$ gives $\Delta_j < \Delta_{j-1}$ for all $1 \le j < i$. Since $i > 1$, induction yields $\Delta_j < 0$ for all $1 \le j < i$ and $f(j) < 0$ for all $2 \le j \le i$, so $f(i) < 0$.

Now suppose for contradiction that $f_i = 0$ for some $1 < i < N$. Since $f_{i-1} \le 0$ and $f_{i+1} \le 0$,
$$u_i^2 (z_i^2 - \rho) = d_i = (Lf)_i = 2f_i - f_{i-1} - f_{i+1} = -f_{i-1} - f_{i+1} \ge 0,$$
so $|z_i| \ge \sqrt{\rho}$. If $z_i \ge \sqrt{\rho}$, then Lemma \ref{lem:wronskian} gives $z_j > z_i \ge \sqrt{\rho}$ for all $1 \le j < i$, whence $(Lf)_j = d_j = u_j^2(z_j^2 - \rho) > 0$, i.e., $f_{j-1} + f_{j+1} < 2 f_j$ for all $0 < j < i$. Since $f_0 = 0$, the contact lemma gives $f_i < 0$, contradicting $f_i = 0$. If instead $z_i \le -\sqrt{\rho}$, then Lemma \ref{lem:wronskian} gives $z_j < z_i \le -\sqrt{\rho}$ for all $i < j \le N$, so $d_j > 0$; applying the contact lemma to the reversed sequence $\tilde{f}_k := f_{N+1-k}$ at index $\tilde{i} := N + 1 - i > 1$ yields $f_i = \tilde{f}_{\tilde{i}} < 0$, again a contradiction. Thus $f_i < 0$ and hence $w^*_i = 0$ for all $1 < i < N$. $\square$

```{=latex}
\begin{proposition}[Reduction to an affine boundary ray]\label{prop:affine}
```

After possibly reversing the path $i \mapsto N + 1 - i$, any maximizer $V^* \in \mathcal{C}_N$ has the form $V^*_i = t i$ ($1 \le i \le N$) for some $t \ge 0$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.affine
label: PROVED
-->

*Proof.* By Lemma \ref{lem:contact}, $(LV^*)_i = 2V^*_i - V^*_{i-1} - V^*_{i+1} = 0$ for all $1 < i < N$, so $V^*_i = \alpha + \beta i$ ($1 \le i \le N$) for some $\alpha, \beta \in \mathbb{R}$. The remaining cone inequalities at $i = 1$ and $i = N$ read $w^*_1 = 2(\alpha + \beta) - (\alpha + 2\beta) = \alpha \ge 0$ and $w^*_N = 2(\alpha + N\beta) - (\alpha + (N-1)\beta) = \alpha + (N+1)\beta \ge 0$. Replacing $V^*_i$ by $V^*_{N+1-i} = (\alpha + (N+1)\beta) - \beta i$ preserves $\mathcal{C}_N$ and the spectrum of $H(V^*)$, so we may assume $\beta \ge 0$, writing $V^*_i = b + t i$ with $b := \alpha \ge 0$ and $t := \beta \ge 0$.

If $b > 0$, then $V^{(0)}_i := t i$ also lies in $\mathcal{C}_N$ (since $(L V^{(0)})_1 = \dots = (L V^{(0)})_{N-1} = 0$ and $(L V^{(0)})_N = (N+1)t \ge 0$), and $H(V^*) = H(V^{(0)}) + b I$, so $\lambda_k(V^*) = \lambda_k(V^{(0)}) + b$ ($k = 1, 2$). Because $0 < \lambda_1(V^{(0)}) < \lambda_2(V^{(0)})$ and $b > 0$,
$$\frac{\lambda_2(V^{(0)}) + b}{\lambda_1(V^{(0)}) + b} < \frac{\lambda_2(V^{(0)})}{\lambda_1(V^{(0)})}$$
(formalized as `shiftRatioDrop` in Lean 4), contradicting maximality of $V^*$. Hence $b = 0$ and $V^*_i = t i$ with $t \ge 0$. (Unlike [JJ14, Lemma 2], which reduces convex additive-gap minimizers to linear potentials via single-crossing perturbations, the present ratio reduction uses the $\rho$-weighted Green potential $f = Gd$ and interior contact exclusion.) $\square$

# Step 3: First-moment envelope and short-subpath exclusion {#sec.step3}

It remains to show that $V_i = t i$ ($1 \le i \le N$) with $t > 0$ always satisfies $\rho(t i) < R(N)$ strictly. For $t > 0$, let $u \in \mathbb{R}^N$ be the normalized positive ground state of $H(t i)$ extended by $u_0 = u_{N+1} = 0$, and define its kinetic energy and first moment
$$K := \sum_{i=1}^{N+1} (u_i - u_{i-1})^2 > 0, \qquad M := \sum_{i=1}^N i u_i^2 \ge 1, \tag{8}$$
where $M \ge \sum_{i=1}^N u_i^2 = 1$ and $\lambda_1(t i) = \langle u, H(t i) u \rangle = K + t M$.

```{=latex}
\begin{lemma}[First-moment envelope]\label{lem:moment}
```

For $K$ and $M$ in (8), $u_i^2 \le i K$ for every $i \ge 1$ (setting $u_i = 0$ for $i > N$), $M \ge n - \frac{K}{6}(n^3 - n)$ for every integer $n \ge 0$, and consequently
$$9 K M^2 \ge 8. \tag{9}$$

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.moment
label: PROVED
-->

*Proof of Lemma \ref{lem:moment}.* Extending $u_i = 0$ for $i > N$, writing $u_i = \sum_{j=1}^i (u_j - u_{j-1})$ and applying Cauchy-Schwarz gives $u_i^2 \le i \sum_{j=1}^i (u_j - u_{j-1})^2 \le i K$ for every $i \ge 1$. Since $\sum_{i=1}^\infty u_i^2 = 1$, for every integer $n \ge 0$ we have $(i - n) u_i^2 \ge 0$ for $i \ge n$, so
$$M = n + \sum_{i=1}^\infty (i - n) u_i^2 \ge n - \sum_{i=1}^{n-1} (n - i) u_i^2 \ge n - K \sum_{i=1}^{n-1} (n - i) i = n - \frac{K}{6}(n^3 - n).$$
Set $x := \sqrt{2/K} > 0$, $m := \lfloor x \rfloor \in \mathbb{N}$, and $s := x - m \in [0, 1)$. Taking the convex combination $(1 - s)$ times the bound at $n = m$ plus $s$ times the bound at $n = m + 1$ gives
$$M \ge (1-s)m + s(m+1) - \frac{K}{6}\Big((1-s)(m^3 - m) + s\big((m+1)^3 - (m+1)\big)\Big).$$
The linear part simplifies to $x$, while the exact polynomial identity
$$x^3 - \Big((1-s)(m^3 - m) + s\big((m+1)^3 - (m+1)\big)\Big) = m(1 - 3s + 3s^2) + s^3 \ge 0$$
holds because $1 - 3s + 3s^2 = 3(s - \frac{1}{2})^2 + \frac{1}{4} > 0$, $m \ge 0$, and $s \ge 0$. Hence $M \ge x - \frac{K}{6} x^3 = \frac{2}{3}\sqrt{2/K}$, which squares to $9 K M^2 \ge 8$ (formalized as `momentEnvelope` in Lean 4). $\square$

```{=latex}
\begin{lemma}[Short-subpath strict bound]\label{lem:subpath}
```

For $N \ge 3$ and $V_i = t i$ with $t > 0$, set $R := R(N)$ and $l := \min(N, \lfloor R M \rfloor)$. Then $l = 3 = N$ when $N = 3$, $l \ge 3$ and $R \ge R(4) > 18/5$ when $N \ge 4$, and in every case
$$\lambda_2(t i) \le 4\sin^2\!\left(\frac{\pi}{l+1}\right) + t l < R(K + t M) = R \lambda_1(t i). \tag{10}$$

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.subpath
label: PROVED
-->

*Proof.* When $N = 3$, $R(3) = 2 + \sqrt{2} > 3$ and $M \ge 1$ imply $R M > 3$, so $l = \min(3, \lfloor R M \rfloor) = 3 = N$. When $N \ge 4$, $R(N) \ge R(4) = \frac{5+\sqrt{5}}{2} > \frac{18}{5}$, so $R M > \frac{18}{5} > 3$ gives $l \ge 3$. Restricting $H(t i)$ to the $l$-dimensional coordinate subspace $\mathbb{R}^l \times \{0\}^{N-l}$ (valid since $3 \le l \le N$), every unit vector $y$ supported on $\{1, \dots, l\}$ satisfies $\langle y, H(t i) y \rangle \le \langle y, L_l y \rangle + t l$. By Courant-Fischer min-max on the span of the first two eigenvectors of $L_l$, Lemma \ref{lem:green} yields the left inequality in (10).

Because $l \le R M$ and $t > 0$, we have $t l \le R t M$. To prove the strict right inequality in (10), it suffices to show $4\sin^2(\frac{\pi}{l+1}) < R K$:
- **Case 1 ($l = N$).** Here $4\sin^2(\frac{\pi}{N+1}) = \lambda_2(L) = R \lambda_1(L)$. By the variational principle, $\lambda_1(L) \le \langle u, L u \rangle = K$. If $\lambda_1(L) = K$, then the positive vector $u$ must be the unique positive unit ground state of $L$, namely $u_i = \sqrt{\frac{2}{N+1}}\sin(\frac{i\pi}{N+1})$. Subtracting $L u = \lambda_1(L) u$ from $(L + \mathrm{diag}(t i)) u = \lambda_1(t i) u$ gives $t i u_i = (\lambda_1(t i) - \lambda_1(L)) u_i$, which is impossible since $u_i > 0$, $t > 0$, and $N \ge 3$. Thus $\lambda_1(L) < K$ strictly, giving $4\sin^2(\frac{\pi}{N+1}) < R K$.
- **Case 2 ($l < N$).** By the $N = 3$ calculation, this branch occurs only when $N \ge 4$, so $R > \frac{18}{5}$ and $l = \lfloor R M \rfloor$ satisfies $l \le R M < l + 1$. Set $a := l$ and $b := 4\sin^2(\frac{\pi}{l+1})$. Using $\sin\theta < \theta$ for $\theta = \frac{\pi}{l+1} > 0$ and $\pi < \frac{22}{7}$ gives $b (a+1)^2 < 4\pi^2 < \frac{1936}{49} < 40$. Since $R \ge \frac{18}{5}$, $(18/5)^3 = 46.656 > 45 = \frac{9 \cdot 40}{8}$, and $9 K M^2 \ge 8$ (Lemma \ref{lem:moment}), we obtain
$$9 b R^2 M^2 < 9 b (a+1)^2 \le 360 < 8 R^3 \le R^3 (9 K M^2) = 9 (R K) R^2 M^2,$$
whence $b < R K$ (formalized as `shortPathStrict` in Lean 4). Adding $t l \le R t M$ completes (10). $\square$

Figure \ref{fig:envelope} shows the moment product $KM^2$ staying well above $8/9$ and the normalized ratio $(\lambda_2/\lambda_1)/R(N)$ remaining strictly below $1$ along the affine ray $V_i = ti$ for $t > 0$.

![Left: moment product $K M^2$ along the affine ray $V_i = t i$ across $N \in \{3, 4, 10, 25\}$, lying everywhere above the envelope bound $8/9$ (black dashed line). Right: normalized ratio $(\lambda_2/\lambda_1)/R(N)$ along $V_i = t i$, remaining strictly below $1$ for all $t > 0$ and tending to $1$ only as $t \to 0^+$.\label{fig:envelope}](figures/fig3_moment_and_subpath.png){width=96%}

<!-- audio-description
Figure 3 has two panels plotted against affine slope t from 10^-3 to 10^3 on a log scale for N = 3 (solid blue), N = 4 (dashed orange), N = 10 (dash-dot green), and N = 25 (dotted purple). Left: the moment product K M^2 dips near t = 2 to around 1.66 and stays everywhere strictly above the horizontal black dashed line at 8/9. Right: the normalized eigenvalue ratio (lambda_2 / lambda_1) / R(N) sits near 1 at small t, drops below 0.5 near t = 2, and stabilizes between 0.50 and 0.59 at large t, remaining strictly below the horizontal dashed threshold at 1.
-->

Across every positive slope, the moment product clears the critical threshold and lets the subpath bound rule out all positive affine tilts.

*Proof of Theorem \ref{thm:main}.* By Lemma \ref{lem:green}, every $V \in \mathcal{C}_N$ satisfies $V_i \ge 0$, with $V_i > 0$ for all $1 \le i \le N$ whenever $V \neq 0$. By Proposition \ref{prop:existence}, $\rho = \lambda_2/\lambda_1$ attains its global maximum on $\mathcal{C}_N$ at some $V^* \in \mathcal{C}_N$. Up to path reversal, Proposition \ref{prop:affine} yields $V^*_i = t i$ for some $t \ge 0$. If $t > 0$, Lemma \ref{lem:subpath} gives $\rho(V^*) < R(N) = \rho(0)$, contradicting maximality of $V^*$. Hence $t = 0$, so $V^* = 0$ is the unique maximizer of $\rho$ on $\mathcal{C}_N$. Therefore $\rho(V) \le R(N)$ for all $V \in \mathcal{C}_N$, with equality if and only if $V = 0$. $\square$

# Scope, formal verification, and numerical checks {#sec.checks}

## Scope {#sec.scope}

Theorem \ref{thm:main} proves a sufficient upper bound for the lowest two eigenvalues of the Dirichlet path Laplacian $L + \mathrm{diag}(V)$ on $P_N$ for $N \ge 3$ and zero-extended discrete-concave potentials $V \in \mathcal{C}_N$ (Remark \ref{rem:n2} covers $N = 2$ and shows that zero-extended concavity is not necessary). Higher eigenvalue ratios $\lambda_k/\lambda_1$ ($k \ge 3$), general trees or graphs with cycles, Robin or Neumann boundary conditions, and potentials violating the zero-extended boundary constraints (which can violate (2) by Proposition \ref{prop:counterexample}) lie outside the scope of Theorem \ref{thm:main}.

## Lean 4 verification {#sec.lean}

The Lean 4 formalization in `lean/` (Mathlib v4.36.0) proves the four core structural inequalities in `DiscreteABRatio.Core` with zero `sorry` placeholders in `DiscreteABRatio.Core`, passes `leanchecker`, and depends exclusively on the standard axioms `propext`, `Classical.choice`, and `Quot.sound`: `noInteriorContact` (Lemma \ref{lem:contact}), `shiftRatioDrop` (Proposition \ref{prop:affine}), `momentEnvelope` (Lemma \ref{lem:moment}), and `shortPathStrict` (Lemma \ref{lem:subpath}). The compact statement file `lean/Challenge.lean` (45 lines) matches the compiled library.

The trust boundary is explicit: the Green inverse and positivity (Lemma \ref{lem:green}), spectral simplicity and Courant-Fischer min-max bounds (Lemmas \ref{lem:simplicity}, \ref{lem:escape}, and \ref{lem:subpath}), compactified existence (Proposition \ref{prop:existence}), Sturm sequence sign counting and discrete Wronskian monotonicity (Lemma \ref{lem:wronskian}), simple-eigenvalue Hellmann-Feynman differentiation (Lemma \ref{lem:contact}), the Cauchy-Schwarz moment setup $u_i^2 \le i K$ (Lemma \ref{lem:moment}), the full-length strictness $\lambda_1(L) < K$ at $l = N$ (Lemma \ref{lem:subpath}), and the final uniqueness assembly of Theorem \ref{thm:main} are proved in prose in Sections \ref{sec.prelim} through \ref{sec.step3}.

## Numerical and C99 checks {#sec.numerics}

An exact-rational and 45-digit `mpmath` verifier paired with IEEE-754 binary64 `numpy` eigensolvers (`code/verify_discrete_ab.py`) and a zero-libm outward-interval C99 certifier (`code/cert_discrete_ab.c`) check finite-range identities, intermediate bounds, cone samples, and counterexamples. Table \ref{tab:checks} summarizes the runs; they confirm finite instances and do not substitute for the proofs.

| Check | Range tested | Runs | Outcome |
|:--|:--|:--:|:--|
| Exact $LG = I$ (rational) | $N \in \{3,4,5,8,12\}$ | 5 | exact $I_N$ |
| Free $R(N)$ (`mpmath`, `numpy`) | $N = 3, 4, 5,$ $10, 25, 60$ | 12 | $< 10^{-40}$, $< 10^{-12}$ |
| Large-$t$ escaping rays | $V = 10^5 G e_k$, $N \le 25$ | 47 | $\rho < 1.999941$ |
| Wronskian and HF gradient | $N \le 8$, $t \in \{0.1, 1, 5\}$ | 12 | $\le 3.45 \times 10^{-23}$ |
| Affine ray and $9 K M^2 \ge 8$ | $N \le 60$, $t \in [10^{-4}, 10^4]$ | 42 | $K M^2 \ge 1.692$ |
| Extreme rays and cone draws | $G e_k$ + 200 draws, $N \le 60$ | 1949 | $\rho < R(N)$ |
| Counterexamples off $\mathcal{C}_N$ | Ramp, barrier, $M = 100$ | 9 | $\rho \ge 6.806$ |
| Zero-libm C99 intervals | $\pi$, $R(N)$, subpath | 1 | `FMA=0`, 3 killed |

: Summary of exact rational, 45-digit `mpmath` (free identities and Wronskian/HF), binary64 `numpy` (eigenvalue sweeps, rays, mixtures, and counterexamples), and zero-libm C99 interval checks.\label{tab:checks}

All verified finite-range checks agree with Theorem \ref{thm:main} and Proposition \ref{prop:counterexample}.

# Concluding remarks {#sec.concluding}

On the finite Dirichlet path $P_N$ ($N \ge 3$), arbitrary nonnegative potentials, interior-only discrete-concave potentials, and weakly single-barrier potentials fail the Ashbaugh-Benguria ratio bound completely. Imposing discrete concavity across the zero-extended endpoints $V_0 = V_{N+1} = 0$ suffices to restore the exact finite-$N$ bound $\lambda_2/\lambda_1 \le 2 + 2\cos(\pi/(N+1))$ with $V = 0$ as the unique maximizer.

The mechanism blends discrete potential theory with a finite-path envelope: the positive Green inverse bounds the minimum potential at an endpoint and keeps escaping sequences below $\limsup \le 2$, discrete Sturm Wronskian monotonicity and Hellmann-Feynman cone optimality exclude all interior weights and reduce maximizers to the affine boundary ray $V_i = ti$, and the first-moment bound $9 K M^2 \ge 8$ controls a truncated subpath whose kinetic energy beats the ground-state energy along every nonzero affine tilt.

# Code and data {#sec.code}

This archive contains the Lean 4 project in `lean/` (`DiscreteABRatio.Core`, `lean/Challenge.lean`, `AxiomsCheck.lean`, and theorems `noInteriorContact`, `shiftRatioDrop`, `momentEnvelope`, and `shortPathStrict`, verified with `leanchecker` and `lean-challenge-check`), the 45-digit Python and exact rational verification script (`code/verify_discrete_ab.py`) and figure script (`code/make_figures.py`), the zero-libm C99 interval certifier (`code/cert_discrete_ab.c` and `code/verify_c99.sh`, compiled with `-std=c99`, `-Wall`, `-Wextra`, `-Werror`, `-ffp-contract=off`, `-mno-fma`, and `-fno-builtin`, verified byte-identical across `-O0`, `-O2`, and `UBSan+ASan` on GCC 13.3 and GCC 15.2 with `FMA=0`, exact `%a` enclosures, and three rejected sabotage mutants), archived outputs in `results/`, figures in `figures/`, and a companion introduction in `intro/`. Run `make check` for the Python verifier, `make c99` for the C99 certifier, `make figures` to redraw the figures, and `make lean` to build and verify the Lean project.

The code and data are archived at https://github.com/mik-tf/discrete-path-ashbaugh-benguria-concave-ratio (DOI: 10.5281/zenodo.25798719).

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Mark S. Ashbaugh and Rafael D. Benguria, whose sharp continuum eigenvalue ratio inequality in *Best constant for the ratio of the first two eigenvalues of one-dimensional Schrödinger operators with positive potentials* [AB87] and *A sharp bound for the ratio of the first two eigenvalues of Dirichlet Laplacians and extensions* [AB92] is the starting point of the discrete path bound in this paper.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

- **[AB87]** M. S. Ashbaugh, R. D. Benguria, *Best constant for the ratio of the first two eigenvalues of one-dimensional Schrödinger operators with positive potentials*, Proc. Amer. Math. Soc. **99** (1987), no. 3, 598-599, doi:10.1090/s0002-9939-1987-0875408-4.
- **[AB92]** M. S. Ashbaugh, R. D. Benguria, *A sharp bound for the ratio of the first two eigenvalues of Dirichlet Laplacians and extensions*, Ann. of Math. **135** (1992), no. 3, 601-628, doi:10.2307/2946578.
- **[CLLW13]** C.-Z. Chen, C. K. Law, W.-C. Lian, W.-C. Wang, *Optimal upper bounds for the eigenvalue ratios of one-dimensional $p$-Laplacian*, Proc. Amer. Math. Soc. **141** (2013), no. 3, 883-893, doi:10.1090/S0002-9939-2012-11365-6.
- **[GKS26]** Y.-J. L. Guo, Y.-C. Kuo, S.-F. Shieh, *On the estimation of the fundamental gaps of graph Laplacians by variation*, Taiwanese J. Math. **30** (2026), no. 6, 1325-1342, doi:10.11650/tjm/250908.
- **[HK06]** M. Horváth, M. Kiss, *A bound for ratios of eigenvalues of Schrödinger operators with single-well potentials*, Proc. Amer. Math. Soc. **134** (2006), no. 5, 1425-1434, doi:10.1090/S0002-9939-05-08100-1.
- **[HLS23]** B. Hua, Y. Lin, Y. Su, *Payne-Pólya-Weinberger, Hile-Protter and Yang's inequalities for Dirichlet Laplace eigenvalues on integer lattices*, J. Geom. Anal. **33** (2023), 217, doi:10.1007/s12220-023-01284-z.
- **[Hua99]** M.-J. Huang, *On the eigenvalue ratio for vibrating strings*, Proc. Amer. Math. Soc. **127** (1999), no. 6, 1805-1813, doi:10.1090/S0002-9939-99-05015-7.
- **[JJ14]** M. Jarret, S. P. Jordan, *The fundamental gap for a class of Schrödinger operators on path and hypercube graphs*, J. Math. Phys. **55** (2014), no. 5, 052104, doi:10.1063/1.4878120.
- **[JLS01]** J. Juang, W.-W. Lin, S.-F. Shieh, *Eigenvalue problems for one-dimensional discrete Schrödinger operators with symmetric boundary conditions*, SIAM J. Matrix Anal. Appl. **23** (2001), no. 2, 524-533, doi:10.1137/S0895479800371530.
