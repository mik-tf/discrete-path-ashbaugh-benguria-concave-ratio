#!/usr/bin/env python3
"""Independent 45-digit verification for W15-A6:
Sharp Discrete Ashbaugh-Benguria Eigenvalue Ratio Bound on the Path P_N
for Zero-Extended Discrete-Concave Potentials.

Zero scipy dependency (uses Python stdlib, numpy, and mpmath at dps=45).
Uses explicit runtime checks (never bare assert, so -O cannot elide checks).
"""
from fractions import Fraction as F
import math
import numpy as np
import mpmath as mp

mp.mp.dps = 45


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def path_laplacian(N):
    L = np.diag(np.full(N, 2.0))
    for i in range(N - 1):
        L[i, i + 1] = -1.0
        L[i + 1, i] = -1.0
    return L


def green_matrix_frac(N):
    return [
        [F(min(i + 1, j + 1) * (N + 1 - max(i + 1, j + 1)), N + 1) for j in range(N)]
        for i in range(N)
    ]


def green_matrix_float(N):
    G = np.zeros((N, N), dtype=float)
    for i in range(N):
        for j in range(N):
            G[i, j] = min(i + 1, j + 1) * (N + 1 - max(i + 1, j + 1)) / float(N + 1)
    return G


def free_R_mp(N):
    return mp.mpf(2) + mp.mpf(2) * mp.cos(mp.pi / (N + 1))


def low_two_eigs(V):
    N = len(V)
    H = path_laplacian(N) + np.diag(np.asarray(V, dtype=float))
    vals, vecs = np.linalg.eigh(H)
    u = vecs[:, 0].copy()
    v = vecs[:, 1].copy()
    if u[0] < 0:
        u = -u
    if v[0] < 0:
        v = -v
    return float(vals[0]), float(vals[1]), u, v


def low_two_eigs_mp(V_mp):
    N = len(V_mp)
    H = mp.zeros(N, N)
    for i in range(N):
        H[i, i] = mp.mpf(2) + V_mp[i]
        if i + 1 < N:
            H[i, i + 1] = mp.mpf(-1)
            H[i + 1, i] = mp.mpf(-1)
    vals, vecs = mp.eigsy(H)
    u = [vecs[i, 0] for i in range(N)]
    v = [vecs[i, 1] for i in range(N)]
    if u[0] < 0:
        u = [-x for x in u]
    if v[0] < 0:
        v = [-x for x in v]
    return vals[0], vals[1], u, v


print("=== Verification of Discrete Path Ashbaugh-Benguria Bound (45-digit + exact rational) ===")

# 1. Exact rational Green inverse L*G = I and free ratio identity
print("\n[1] Exact Rational Green Matrix L*G = I and Free Spectrum")
for N in [3, 4, 5, 8, 12]:
    G = green_matrix_frac(N)
    for i in range(N):
        for j in range(N):
            require(G[i][j] > 0, f"G[{i},{j}] <= 0")
            val = 2 * G[i][j] - (G[i - 1][j] if i > 0 else 0) - (G[i + 1][j] if i + 1 < N else 0)
            require(val == (1 if i == j else 0), f"(L*G)[{i},{j}] != delta")

for N in [3, 4, 5, 10, 25, 60]:
    lam1_mp = mp.mpf(4) * mp.sin(mp.pi / (2 * (N + 1))) ** 2
    lam2_mp = mp.mpf(4) * mp.sin(mp.pi / (N + 1)) ** 2
    r_free = lam2_mp / lam1_mp
    r_cos = free_R_mp(N)
    r_half = mp.mpf(4) * mp.cos(mp.pi / (2 * (N + 1))) ** 2
    require(abs(r_free - r_cos) < mp.mpf("1e-40"), "free ratio cos identity mismatch")
    require(abs(r_free - r_half) < mp.mpf("1e-40"), "free ratio half-angle identity mismatch")
    lam1_n, lam2_n, _, _ = low_two_eigs(np.zeros(N))
    require(abs(lam2_n / lam1_n - float(r_cos)) < 1e-12, "numpy free ratio mismatch")
    print(f"  N={N:2d}: R(N) = {mp.nstr(r_cos, 16)}")

require(free_R_mp(3) > 3, "R(3) <= 3")
require(free_R_mp(4) > mp.mpf(18) / 5, "R(4) <= 18/5")
require((mp.mpf(18) / 5) ** 3 > mp.mpf(9) * (mp.pi ** 2) / 2, "(18/5)^3 <= 9*pi^2/2")
require(mp.mpf(8) / 9 * (mp.mpf(18) / 5) ** 3 > 4 * (mp.pi ** 2), "(8/9)*(18/5)^3 <= 4*pi^2")
print("  [OK] Exact rational L*G = I and endpoint inequalities R(3) > 3, R(4) > 18/5, (18/5)^3 > 9*pi^2/2.")

# 2. N = 2 algebraic check and N = 3 symmetric non-cone ray V = (0, s, 0)
rng = np.random.default_rng(20261230)
max_r2 = 0.0
for _ in range(300):
    w = rng.exponential(scale=rng.choice([0.01, 1.0, 100.0]), size=2)
    V = green_matrix_float(2) @ w
    lam1, lam2, _, _ = low_two_eigs(V)
    max_r2 = max(max_r2, lam2 / lam1)
    require((4 + V[0] + V[1]) ** 2 <= (16.0 / 3.0) * ((2 + V[0]) * (2 + V[1]) - 1.0) + 1e-12, "N=2 quadratic bound")
require(max_r2 < 3.0, "N=2 ratio >= 3")
for s_val in [0.5, 5.0, 50.0]:
    l1_s, l2_s, _, _ = low_two_eigs([0.0, s_val, 0.0])
    require(l2_s / l1_s < float(free_R_mp(3)), "non-necessity ray V=(0,s,0)")
print(f"  [OK] N=2 supplementary check: max ratio over 300 cone draws = {max_r2:.8f} < R(2) = 3; non-necessity V=(0,s,0) confirmed.")

# 3. Step 1: Endpoint concavity bounds and escaping limsup <= 2 < R(N)
print("\n[2] Step 1: Endpoint Minimum Bound and Escaping Limsup <= 2")
max_escape_ratio = 0.0
for N in [3, 4, 5, 10, 25]:
    G = green_matrix_float(N)
    R = float(free_R_mp(N))
    lam1_L = 4.0 * math.sin(math.pi / (2.0 * (N + 1))) ** 2
    for k in range(N):
        V = 1.0e5 * G[:, k]
        m = float(np.min(V))
        require(abs(m - min(V[0], V[-1])) < 1e-9, "min not at endpoint")
        require(m >= float(np.max(V)) / N - 1e-9, "m < ||V||_inf / N")
        lam1, lam2, _, _ = low_two_eigs(V)
        require(lam1 >= m + lam1_L - 1e-9, "lam1 < m + lam1(L)")
        require(lam2 <= 2.0 * m + 3.0 + 1e-9, "lam2 > 2m + 3")
        max_escape_ratio = max(max_escape_ratio, lam2 / lam1)
        require(lam2 / lam1 < 2.0001 < R, "escape ratio >= 2.0001")
print(f"  [OK] Large-t escape rays (t=1e5): both bounds of (5) hold; max ratio = {max_escape_ratio:.8f} < 2.0001 < R(N).")

# 4. Step 2: Wronskian monotonicity (including zero-node free N=3) and 45-digit Hellmann-Feynman
print("\n[3] Step 2: Wronskian Monotonicity & 45-Digit Hellmann-Feynman")
l1_0, l2_0, u_0, v_0 = low_two_eigs_mp([mp.mpf(0), mp.mpf(0), mp.mpf(0)])
require(abs(v_0[1]) < mp.mpf("1e-40") and v_0[0] > 0 and v_0[2] < 0, "N=3 free zero node check")
for i in range(2):
    w0 = u_0[i] * v_0[i + 1] - v_0[i] * u_0[i + 1]
    require(w0 < 0, "N=3 free zero-node Wronskian >= 0")

max_hf_err = mp.mpf(0)
for N in [3, 4, 5, 8]:
    G_mp = [[mp.mpf(min(i + 1, j + 1) * (N + 1 - max(i + 1, j + 1))) / (N + 1) for j in range(N)] for i in range(N)]
    for t_val in [mp.mpf("0.1"), mp.mpf("1"), mp.mpf("5")]:
        V_mp = [t_val * (i + 1) for i in range(N)]
        lam1, lam2, u, v = low_two_eigs_mp(V_mp)
        rho = lam2 / lam1
        for i in range(N - 1):
            w_lhs = u[i] * v[i + 1] - v[i] * u[i + 1]
            w_rhs = -(lam2 - lam1) * sum(u[j] * v[j] for j in range(i + 1))
            require(abs(w_lhs - w_rhs) < mp.mpf("1e-38"), "Wronskian identity mismatch")
            require(w_lhs < 0, "Wronskian >= 0")
        h = mp.mpf("1e-12")
        d_vec = [v[j] ** 2 - rho * (u[j] ** 2) for j in range(N)]
        f_vec = [sum(G_mp[i][j] * d_vec[j] for j in range(N)) for i in range(N)]
        for k in range(N):
            Vp = [V_mp[j] + h * G_mp[j][k] for j in range(N)]
            Vm = [V_mp[j] - h * G_mp[j][k] for j in range(N)]
            l1p, l2p, _, _ = low_two_eigs_mp(Vp)
            l1m, l2m, _, _ = low_two_eigs_mp(Vm)
            num_d = (l2p / l1p - l2m / l1m) / (2 * h)
            err = abs(num_d - f_vec[k] / lam1)
            if err > max_hf_err:
                max_hf_err = err
            require(err < mp.mpf("1e-18"), "Hellmann-Feynman error >= 1e-18")
        if all(x <= 0 for x in f_vec):
            for k in range(1, N - 1):
                require(f_vec[k] < 0, "noInteriorContact violation")
print(f"  [OK] 45-digit Hellmann-Feynman max error = {mp.nstr(max_hf_err, 4)} (< 1e-18); free N=3 zero-node Wronskian < 0.")

# 5. Step 3: Affine rays, moment envelope, and shortPathStrict across N in {3,4,5,10,25,60}
print("\n[4] Step 3: Affine Rays, Moment Envelope (9*K*M^2 >= 8), and shortPathStrict")
min_km2 = 1e9
max_rho_gap = -1e9
affine_cases = 0
for N in [3, 4, 5, 10, 25, 60]:
    R = float(free_R_mp(N))
    idx = np.arange(1, N + 1, dtype=float)
    for t in [1e-4, 1e-2, 0.1, 1.0, 10.0, 100.0, 1e4]:
        V = t * idx
        lam1, lam2, u, v = low_two_eigs(V)
        rho = lam2 / lam1
        max_rho_gap = max(max_rho_gap, rho - R)
        require(rho < R, f"affine ray >= R at N={N}, t={t}")
        u_ext = np.concatenate([[0.0], u, [0.0]])
        K = float(np.sum(np.diff(u_ext) ** 2))
        M = float(np.sum(idx * (u ** 2)))
        require(abs(lam1 - (K + t * M)) < 1e-10, "lam1 != K + tM")
        km2 = K * (M ** 2)
        min_km2 = min(min_km2, km2)
        require(km2 >= 8.0 / 9.0 - 1e-12, "KM^2 < 8/9")
        for i in range(N):
            require(u[i] ** 2 <= (i + 1) * K + 1e-12, "u_i^2 > iK")
        for n in range(min(N + 2, 15)):
            require(M >= n - K * (n ** 3 - n) / 6.0 - 1e-12, "moment bound failed")
        l = min(N, int(math.floor(R * M)))
        require(l >= 3, "l < 3")
        b = 4.0 * math.sin(math.pi / (l + 1)) ** 2
        require(lam2 <= b + t * l + 1e-10, "first inequality of (10) failed")
        if l == N:
            lam1_L = 4.0 * math.sin(math.pi / (2.0 * (N + 1))) ** 2
            require(K > lam1_L + 1e-12, "K <= lam1(L) at l=N")
            require(b + t * N < R * (K + t * M) - 1e-12, "second inequality of (10) at l=N")
        else:
            require(b * (l + 1) ** 2 < 4.0 * (math.pi ** 2) < 40.0, "b(l+1)^2 >= 40")
            require(b + t * l < R * (K + t * M) - 1e-12, "second inequality of (10) at l<N")
        affine_cases += 1
print(f"  [OK] {affine_cases} affine cases: max(rho-R)={max_rho_gap:.3e} < 0, min(K*M^2)={min_km2:.6f} >= 8/9.")

# 6. Extreme rays + 200 random cone mixtures per N
print("\n[5] Cone Exhaustive Ray & Random Mixture Checks")
for N in [3, 4, 5, 10, 25, 60]:
    R = float(free_R_mp(N))
    G = green_matrix_float(N)
    max_r = 0.0
    for k in range(N):
        for t in [1e-6, 1e-3, 0.1, 1.0, 10.0, 1e3, 1e6]:
            V = t * G[:, k]
            lam1, lam2, _, _ = low_two_eigs(V)
            max_r = max(max_r, lam2 / lam1)
    for _ in range(200):
        w = rng.exponential(scale=rng.choice([1e-3, 1.0, 1e3]), size=N)
        V = G @ w
        lam1, lam2, _, _ = low_two_eigs(V)
        max_r = max(max_r, lam2 / lam1)
    require(max_r < R, f"cone mixture >= R at N={N}")
    print(f"  N={N:2d}: max(extreme rays + 200 mixtures) = {max_r:.8f} < R={R:.8f}")

# 7. Sharp counterexamples when zero-extended discrete concavity is relaxed
print("\n[6] Counterexamples Without Zero-Extended Concavity")
for N in [3, 4, 10]:
    R = float(free_R_mp(N))
    M_amp = 100.0
    V_ramp = np.array([M_amp * (N - 1 - i) / (N - 1) for i in range(N)])
    l1, l2, _, _ = low_two_eigs(V_ramp)
    require(l2 / l1 > R, "ramp did not violate R")
    V_strict_int = np.array([0.01 + M_amp * (N - 1 - i) / (N - 1) + 0.001 * (i + 1) * (N - i) for i in range(N)])
    for j in range(1, N - 1):
        require(2 * V_strict_int[j] - V_strict_int[j - 1] - V_strict_int[j + 1] > 0, "interior concavity failed")
    l1s, l2s, _, _ = low_two_eigs(V_strict_int)
    require(l2s / l1s > R, "strict interior ramp did not violate R")
    V_bar = np.full(N, M_amp)
    V_bar[-1] = 0.0
    l1b, l2b, _, _ = low_two_eigs(V_bar)
    require(l2b / l1b > R, "barrier did not violate R")
    print(f"  N={N:2d}: R={R:.4f}, ramp={l2/l1:.4f}, strict_int={l2s/l1s:.4f}, barrier={l2b/l1b:.4f}")

print("\nALL PASS")
