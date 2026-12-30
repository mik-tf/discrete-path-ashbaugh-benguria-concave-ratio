"""Generate the three Annals figures for discrete-path-ashbaugh-benguria-concave-ratio."""
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parent.parent / "figures"
OUT.mkdir(parents=True, exist_ok=True)
BLUE, ORANGE, GREEN, PURPLE, GREY = "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#555555"

plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "cm",
    "font.size": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
    "pdf.fonttype": 42,
})


def save(fig, name):
    for ext in ("pdf", "png"):
        meta = {"CreationDate": None} if ext == "pdf" else None
        fig.savefig(OUT / f"{name}.{ext}", dpi=220, bbox_inches="tight", metadata=meta)
    plt.close(fig)


def path_eigs(V):
    N = len(V)
    H = np.diag(2.0 + np.asarray(V, dtype=float)) - np.diag(np.ones(N - 1), 1) - np.diag(np.ones(N - 1), -1)
    vals, vecs = np.linalg.eigh(H)
    u = vecs[:, 0].copy()
    v = vecs[:, 1].copy()
    if u[0] < 0:
        u = -u
    if v[0] < 0:
        v = -v
    return float(vals[0]), float(vals[1]), u, v


def free_R(N):
    return 2.0 + 2.0 * math.cos(math.pi / (N + 1))


def green_matrix(N):
    G = np.zeros((N, N), dtype=float)
    for i in range(N):
        for j in range(N):
            G[i, j] = min(i + 1, j + 1) * (N + 1 - max(i + 1, j + 1)) / (N + 1.0)
    return G


def fig1_cone_vs_counterexamples():
    N = 4
    R4 = free_R(N)
    G4 = green_matrix(N)
    xs = np.arange(0, N + 2)

    v_ray = np.concatenate(([0.0], G4[:, 1] / np.max(G4[:, 1]), [0.0]))
    v_aff = np.concatenate(([0.0], np.arange(1, N + 1) / float(N), [0.0]))
    v_ramp = np.concatenate(([0.0], np.array([3.0, 2.0, 1.0, 0.0]) / 3.0, [0.0]))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.0))

    ax1.plot(xs, v_ray, "-o", color=BLUE, lw=1.5, ms=4, label=r"cone ray $G e_2$")
    ax1.plot(xs, v_aff, "--s", color=GREEN, lw=1.5, ms=4, label=r"affine ray $V_i \propto i$")
    ax1.plot(xs, v_ramp, "-.^", color=ORANGE, lw=1.5, ms=4, label=r"ramp $(3,2,1,0)$ (not in $\mathcal{C}_4$)")
    ax1.axvline(0.0, color=GREY, lw=0.7, ls=":")
    ax1.axvline(5.0, color=GREY, lw=0.7, ls=":")
    ax1.set_xticks(xs)
    ax1.set_xticklabels([r"$0$", r"$1$", r"$2$", r"$3$", r"$4$", r"$5$"])
    ax1.set_xlabel(r"site index $i$ (extended by $V_0=V_5=0$)")
    ax1.set_ylabel(r"normalized potential $V_i / \|V\|_\infty$")
    ax1.set_ylim(-0.05, 1.42)
    ax1.set_title(r"Zero-extended concavity vs. ramp ($N=4$)", fontsize=9.5)
    ax1.legend(loc="upper center", fontsize=7.8)

    ts = np.logspace(-2, 2.5, 90)
    r_ray, r_aff, r_ramp, r_bar = [], [], [], []
    for t in ts:
        l1, l2, _, _ = path_eigs(t * G4[:, 1])
        r_ray.append(l2 / l1)
        l1, l2, _, _ = path_eigs(t * np.arange(1, N + 1))
        r_aff.append(l2 / l1)
        l1, l2, _, _ = path_eigs(t * np.array([1.0, 2.0 / 3.0, 1.0 / 3.0, 0.0]))
        r_ramp.append(l2 / l1)
        l1, l2, _, _ = path_eigs(t * np.array([1.0, 1.0, 1.0, 0.0]))
        r_bar.append(l2 / l1)

    ax2.semilogx(ts, r_ray, color=BLUE, lw=1.5, label=r"cone ray $t G e_2$")
    ax2.semilogx(ts, r_aff, color=GREEN, lw=1.5, ls="--", label=r"affine ray $t i$")
    ax2.semilogx(ts, r_ramp, color=ORANGE, lw=1.5, ls="-.", label=r"interior ramp")
    ax2.semilogx(ts, r_bar, color=PURPLE, lw=1.4, ls=":", label=r"barrier $(t,t,t,0)$")
    ax2.axhline(R4, color="black", lw=1.0, ls="--")
    ax2.text(0.013, R4 + 0.35, rf"$R(4) \approx {R4:.3f}$", fontsize=8.0)
    ax2.axhline(2.0, color=GREY, lw=0.7, ls=":")
    ax2.set_ylim(0.8, 12.0)
    ax2.set_xlabel(r"amplitude $t$")
    ax2.set_ylabel(r"eigenvalue ratio $\lambda_2 / \lambda_1$")
    ax2.set_title(r"Sharp bound vs. failure off $\mathcal{C}_4$", fontsize=9.5)
    ax2.legend(loc="upper left", fontsize=7.6)

    fig.tight_layout(w_pad=1.8)
    save(fig, "fig1_cone_vs_counterexamples")


def fig2_wronskian_and_contact():
    N = 8
    t = 0.6
    V = t * np.arange(1, N + 1, dtype=float)
    lam1, lam2, u, v = path_eigs(V)
    rho = lam2 / lam1
    z = v / u
    W = np.array([u[i] * v[i + 1] - v[i] * u[i + 1] for i in range(N - 1)])
    sites = np.arange(1, N + 1)
    edges = np.arange(1, N)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.0))

    r_sqrt = math.sqrt(rho)
    ax1.axhspan(-r_sqrt, r_sqrt, color=GREEN, alpha=0.14, label=r"$|z_i| < \sqrt{\rho}$")
    ax1.axhline(r_sqrt, color=GREEN, lw=0.8, ls="--")
    ax1.axhline(-r_sqrt, color=GREEN, lw=0.8, ls="--")
    ax1.axhline(0.0, color=GREY, lw=0.6, ls=":")
    ax1.plot(sites, z, "-o", color=BLUE, lw=1.5, ms=4, label=r"$z_i = v_i / u_i$")
    ax1.set_xticks(sites)
    ax1.set_xlabel(r"site index $i$")
    ax1.set_ylabel(r"eigenvector quotient $z_i = v_i / u_i$")
    ax1.set_title(r"Strict monotonicity of $z_i$ ($N=8, V_i=0.6i$)", fontsize=9.5)
    ax1.legend(loc="lower left", fontsize=8.0)

    ax2.axhline(0.0, color="black", lw=0.8, ls="--")
    ax2.plot(edges, W, "-s", color=ORANGE, lw=1.5, ms=4.5, label=r"$W_i = u_i v_{i+1} - v_i u_{i+1}$")
    ax2.fill_between(edges, W, 0.0, color=ORANGE, alpha=0.15)
    ax2.set_xticks(edges)
    ax2.set_xlabel(r"edge index $i$ (between sites $i$ and $i+1$)")
    ax2.set_ylabel(r"discrete Wronskian $W_i$")
    ax2.set_title(r"Negativity of $W_i$ across all edges", fontsize=9.5)
    ax2.legend(loc="lower right", fontsize=8.0)

    fig.tight_layout(w_pad=1.8)
    save(fig, "fig2_wronskian_and_contact")


def fig3_moment_and_subpath():
    ts = np.logspace(-3, 3, 120)
    Ns = [(3, BLUE, "-"), (4, ORANGE, "--"), (10, GREEN, "-."), (25, PURPLE, ":")]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.0))

    for N, col, ls in Ns:
        km2_vals = []
        norm_ratios = []
        R = free_R(N)
        idx = np.arange(1, N + 1, dtype=float)
        for t in ts:
            l1, l2, u, _ = path_eigs(t * idx)
            u_ext = np.concatenate(([0.0], u, [0.0]))
            K = float(np.sum(np.diff(u_ext) ** 2))
            M = float(np.sum(idx * (u ** 2)))
            km2_vals.append(K * (M ** 2))
            norm_ratios.append((l2 / l1) / R)
        ax1.semilogx(ts, km2_vals, color=col, ls=ls, lw=1.5, label=rf"$N={N}$")
        ax2.semilogx(ts, norm_ratios, color=col, ls=ls, lw=1.5, label=rf"$N={N}$")

    ax1.axhline(8.0 / 9.0, color="black", lw=1.0, ls="--")
    ax1.text(0.0014, 0.93, r"envelope bound $8/9$", fontsize=8.0)
    ax1.set_ylim(0.7, 3.2)
    ax1.set_xlabel(r"affine slope $t$ ($V_i = t i$)")
    ax1.set_ylabel(r"moment product $K M^2$")
    ax1.set_title(r"First-moment envelope $K M^2 \geq 8/9$", fontsize=9.5)
    ax1.legend(loc="upper right", fontsize=8.0)

    ax2.axhline(1.0, color="black", lw=1.0, ls="--")
    ax2.text(12.0, 1.02, r"sharp ratio $1$", fontsize=8.0)
    ax2.set_ylim(0.25, 1.10)
    ax2.set_xlabel(r"affine slope $t$ ($V_i = t i$)")
    ax2.set_ylabel(r"normalized ratio $(\lambda_2/\lambda_1) / R(N)$")
    ax2.set_title(r"Strict descent below $R(N)$ for $t > 0$", fontsize=9.5)
    ax2.legend(loc="upper right", bbox_to_anchor=(1.0, 0.90), fontsize=8.0)

    fig.tight_layout(w_pad=1.8)
    save(fig, "fig3_moment_and_subpath")


if __name__ == "__main__":
    fig1_cone_vs_counterexamples()
    fig2_wronskian_and_contact()
    fig3_moment_and_subpath()
    print("Generated 3 figures in", OUT)
