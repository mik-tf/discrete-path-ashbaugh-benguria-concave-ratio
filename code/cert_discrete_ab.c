/* Zero-libm C99 interval certifier for W15-A6:
 * Sharp Discrete Ashbaugh-Benguria Eigenvalue Ratio Bound on P_N
 * for Zero-Extended Discrete-Concave Potentials.
 *
 * Certifies with strict IEEE-754 binary64 outward rounding (no <math.h>,
 * no libm, -ffp-contract=off -mno-fma -fno-builtin):
 *   1. Machin rational enclosure for pi, 4*pi^2 < 40, and 9*pi^2/2 < 45.
 *   2. Exact threshold enclosures R(N) = 2 + 2*cos(pi/(N+1)) for N in {3,4,5,10,25,60}:
 *      - N=3: R(3) > 3 (forcing truncated subpath length l = N = 3 whenever M >= 1),
 *      - N>=4: R(4) > 18/5 and (18/5)^3 = 46.656 > 9*pi^2/2 (and > 45).
 *   3. Synthetic binary64 sample checks of the shortPathStrict inequality under
 *      interval-verified 9*K*M^2 >= 8 and strict floor enclosure l <= RM < l+1.
 *   4. Interval verification of the N=3 counterexample V = (10, 10, 0) given
 *      the analytic Cauchy interlacing lower bound (lambda_2/lambda_1 >= 11/2 > R(3)).
 *   5. Built-in --selftest (domain + ordering + 3 sabotage controls) and --sabotage=1|2|3.
 *
 * All interval endpoints are printed in exact IEEE-754 %a hexadecimal format
 * alongside approximate decimals so printed enclosures are never truncated inward.
 */
#include <errno.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    double lo;
    double hi;
} iv_t;

static double min2(double a, double b) {
    return a < b ? a : b;
}

static double max2(double a, double b) {
    return a > b ? a : b;
}

/* Bit-exact IEEE-754 binary64 ULP outward step (no <math.h> / nextafter). */
static double step_down(double x) {
    uint64_t u;
    if (x == 0.0) {
        return -1.0e-300;
    }
    memcpy(&u, &x, sizeof(u));
    if (x > 0.0) {
        u -= 1ULL;
    } else {
        u += 1ULL;
    }
    memcpy(&x, &u, sizeof(x));
    return x;
}

static double step_up(double x) {
    uint64_t u;
    if (x == 0.0) {
        return 1.0e-300;
    }
    memcpy(&u, &x, sizeof(u));
    if (x > 0.0) {
        u += 1ULL;
    } else {
        u -= 1ULL;
    }
    memcpy(&x, &u, sizeof(x));
    return x;
}

static iv_t iv_pt(double x) {
    iv_t r = {x, x};
    return r;
}

static iv_t iv_add(iv_t a, iv_t b) {
    iv_t r;
    r.lo = step_down(a.lo + b.lo);
    r.hi = step_up(a.hi + b.hi);
    return r;
}

static iv_t iv_sub(iv_t a, iv_t b) {
    iv_t r;
    r.lo = step_down(a.lo - b.hi);
    r.hi = step_up(a.hi - b.lo);
    return r;
}

static iv_t iv_mul(iv_t a, iv_t b) {
    double p1 = a.lo * b.lo;
    double p2 = a.lo * b.hi;
    double p3 = a.hi * b.lo;
    double p4 = a.hi * b.hi;
    iv_t r;
    r.lo = step_down(min2(min2(p1, p2), min2(p3, p4)));
    r.hi = step_up(max2(max2(p1, p2), max2(p3, p4)));
    return r;
}

static int iv_div(iv_t a, iv_t b, iv_t *out) {
    double q1, q2, q3, q4;
    if (b.lo <= 0.0 && b.hi >= 0.0) {
        return 1;
    }
    q1 = a.lo / b.lo;
    q2 = a.lo / b.hi;
    q3 = a.hi / b.lo;
    q4 = a.hi / b.hi;
    out->lo = step_down(min2(min2(q1, q2), min2(q3, q4)));
    out->hi = step_up(max2(max2(q1, q2), max2(q3, q4)));
    return 0;
}

/* Outward interval enclosure of atan(1/q) for integer q >= 5 via alternating series. */
static int iv_atan_inv_int(int q, int terms, iv_t *out) {
    iv_t sum = iv_pt(0.0);
    iv_t q2 = iv_pt((double)q * (double)q);
    iv_t inv_pow;
    iv_t rem;
    int k;
    if (iv_div(iv_pt(1.0), iv_pt((double)q), &inv_pow) != 0) {
        return 1;
    }
    for (k = 0; k < terms; ++k) {
        iv_t term;
        if (iv_div(inv_pow, iv_pt((double)(2 * k + 1)), &term) != 0) {
            return 1;
        }
        if ((k % 2) == 0) {
            sum = iv_add(sum, term);
        } else {
            sum = iv_sub(sum, term);
        }
        if (iv_div(inv_pow, q2, &inv_pow) != 0) {
            return 1;
        }
    }
    if (iv_div(inv_pow, iv_pt((double)(2 * terms + 1)), &rem) != 0) {
        return 1;
    }
    if ((terms % 2) == 0) {
        out->lo = sum.lo;
        out->hi = step_up(sum.hi + rem.hi);
    } else {
        out->lo = step_down(sum.lo - rem.hi);
        out->hi = sum.hi;
    }
    if (!(out->lo <= out->hi)) {
        return 1;
    }
    return 0;
}

/* Outward interval enclosure of sin(x) and cos(x) on the monotone quadrant [0, 1.0]
 * using alternating Taylor polynomials of degree 18 (cos) / 19 (sin).
 * Domain [0, 1.0] lies strictly inside [0, pi/2], ensuring monotonicity and valid
 * alternating remainder signs without any artificial lower/upper clamping.
 */
static int iv_sincos(iv_t x, iv_t *sin_out, iv_t *cos_out) {
    iv_t x2;
    iv_t s_sum = iv_pt(0.0);
    iv_t c_sum = iv_pt(0.0);
    iv_t s_term = x;
    iv_t c_term = iv_pt(1.0);
    iv_t s_rem, c_rem;
    int k;
    const int n_terms = 10;

    if (!(x.lo >= 0.0 && x.lo <= x.hi && x.hi <= 1.0)) {
        return 1;
    }
    x2 = iv_mul(x, x);
    for (k = 0; k < n_terms; ++k) {
        if ((k % 2) == 0) {
            s_sum = iv_add(s_sum, s_term);
            c_sum = iv_add(c_sum, c_term);
        } else {
            s_sum = iv_sub(s_sum, s_term);
            c_sum = iv_sub(c_sum, c_term);
        }
        {
            iv_t next_s, next_c;
            iv_t s_den = iv_pt((double)(2 * k + 2) * (double)(2 * k + 3));
            iv_t c_den = iv_pt((double)(2 * k + 1) * (double)(2 * k + 2));
            if (iv_div(iv_mul(s_term, x2), s_den, &next_s) != 0) {
                return 1;
            }
            if (iv_div(iv_mul(c_term, x2), c_den, &next_c) != 0) {
                return 1;
            }
            s_term = next_s;
            c_term = next_c;
        }
    }
    s_rem = s_term;
    c_rem = c_term;
    /* n_terms == 10 is even, so next term is nonnegative on [0, 1.0]. */
    sin_out->lo = s_sum.lo;
    sin_out->hi = step_up(s_sum.hi + s_rem.hi);
    cos_out->lo = c_sum.lo;
    cos_out->hi = step_up(c_sum.hi + c_rem.hi);
    if (!(sin_out->lo <= sin_out->hi && cos_out->lo <= cos_out->hi)) {
        return 1;
    }
    return 0;
}

static int run_cert(int sabotage) {
    iv_t a5, a239, pi_iv, pi2_iv, four_pi2, nine_pi2_half;
    static const int N_list[6] = {3, 4, 5, 10, 25, 60};
    iv_t R_iv[6];
    int idx;

    if (iv_atan_inv_int(5, 14, &a5) != 0 || iv_atan_inv_int(239, 5, &a239) != 0) {
        fprintf(stderr, "FAIL Machin arctan evaluation\n");
        return 1;
    }
    pi_iv = iv_mul(iv_pt(4.0), iv_sub(iv_mul(iv_pt(4.0), a5), a239));
    if (sabotage == 2) {
        pi_iv.lo = 3.17;
        pi_iv.hi = 3.18;
    }
    if (!(pi_iv.lo < pi_iv.hi && pi_iv.lo > 3.14159265 && pi_iv.hi < 3.14159266)) {
        fprintf(stderr, "FAIL pi Machin enclosure: [%a, %a]\n", pi_iv.lo, pi_iv.hi);
        return 1;
    }
    pi2_iv = iv_mul(pi_iv, pi_iv);
    four_pi2 = iv_mul(iv_pt(4.0), pi2_iv);
    if (iv_div(iv_mul(iv_pt(9.0), pi2_iv), iv_pt(2.0), &nine_pi2_half) != 0) {
        return 1;
    }
    printf("[1] Machin Pi & Threshold Constants (exact binary64 %%a enclosures)\n");
    printf("  pi       in [%a, %a] (~%.15f)\n", pi_iv.lo, pi_iv.hi, 0.5 * (pi_iv.lo + pi_iv.hi));
    printf("  4*pi^2   in [%a, %a] (< 40.0)\n", four_pi2.lo, four_pi2.hi);
    printf("  9*pi^2/2 in [%a, %a] (< 45.0)\n", nine_pi2_half.lo, nine_pi2_half.hi);
    if (!(four_pi2.hi < 40.0 && nine_pi2_half.hi < 45.0)) {
        fprintf(stderr, "FAIL pi^2 upper bounds\n");
        return 1;
    }

    printf("\n[2] Sharp Discrete Path Ratios R(N) = 2 + 2*cos(pi/(N+1))\n");
    for (idx = 0; idx < 6; ++idx) {
        int N = N_list[idx];
        iv_t theta, sn, cs, rn;
        if (iv_div(pi_iv, iv_pt((double)(N + 1)), &theta) != 0) {
            return 1;
        }
        if (iv_sincos(theta, &sn, &cs) != 0) {
            return 1;
        }
        rn = iv_add(iv_pt(2.0), iv_mul(iv_pt(2.0), cs));
        if (!(rn.lo <= rn.hi)) {
            return 1;
        }
        R_iv[idx] = rn;
        printf("  N=%2d: R(N) in [%a, %a] (~%.13f)\n", N, rn.lo, rn.hi, 0.5 * (rn.lo + rn.hi));
        if (N == 3 && !(rn.lo > 3.0)) {
            fprintf(stderr, "FAIL R(3) > 3 check\n");
            return 1;
        }
        if (N >= 4) {
            double req_lo = (sabotage == 1 && N == 4) ? 3.7 : 3.6;
            if (!(rn.lo > req_lo)) {
                fprintf(stderr, "FAIL R(%d) > %.2f check (lo=%a)\n", N, req_lo, rn.lo);
                return 1;
            }
        }
    }
    {
        iv_t r18_5;
        iv_t cube18_5;
        if (iv_div(iv_pt(18.0), iv_pt(5.0), &r18_5) != 0) {
            return 1;
        }
        cube18_5 = iv_mul(iv_mul(r18_5, r18_5), r18_5);
        printf("  (18/5)^3 in [%a, %a] > 9*pi^2/2\n", cube18_5.lo, cube18_5.hi);
        if (!(cube18_5.lo > 45.0 && cube18_5.lo > nine_pi2_half.hi)) {
            fprintf(stderr, "FAIL (18/5)^3 > 9*pi^2/2\n");
            return 1;
        }
    }

    printf("\n[3] Synthetic Binary64 Sample Checks of shortPathStrict (N >= 4)\n");
    {
        static const double K_grid[4] = {0.01, 0.05, 0.2, 0.8};
        static const double t_grid[3] = {0.01, 1.0, 100.0};
        int ki, ti;
        int checked = 0;
        for (idx = 1; idx < 6; ++idx) {
            int N = N_list[idx];
            iv_t rn = R_iv[idx];
            for (ki = 0; ki < 4; ++ki) {
                double K = K_grid[ki];
                double M_req = 1.0;
                double rhs_num = (sabotage == 3) ? 7.0 : 8.0;
                iv_t m_iv, k_iv, km2_iv, rm_iv;
                int l_val;
                /* Step M_req by 1e-3 until interval lower bound 9*K*M^2 >= 8 (or sabotaged 7). */
                for (;;) {
                    m_iv = iv_pt(M_req);
                    k_iv = iv_pt(K);
                    km2_iv = iv_mul(iv_pt(9.0), iv_mul(k_iv, iv_mul(m_iv, m_iv)));
                    if (km2_iv.lo >= rhs_num) {
                        break;
                    }
                    M_req += 1.0e-3;
                }
                if (sabotage != 3 && !(km2_iv.lo >= 8.0)) {
                    fprintf(stderr, "FAIL interval 9*K*M^2 >= 8\n");
                    return 1;
                }
                rm_iv = iv_mul(rn, m_iv);
                l_val = (int)rm_iv.lo;
                /* Require certified non-ambiguous floor enclosure l <= RM < l+1 and 3 <= l < N. */
                if (!(l_val >= 3 && l_val < N && (double)l_val <= rm_iv.lo && rm_iv.hi < (double)(l_val + 1))) {
                    continue;
                }
                {
                    iv_t ang, sn, cs, sin2, b_iv, rhs_kin, rm2_iv, cont_b_iv;
                    if (iv_div(pi_iv, iv_pt((double)(l_val + 1)), &ang) != 0) {
                        return 1;
                    }
                    if (iv_sincos(ang, &sn, &cs) != 0) {
                        return 1;
                    }
                    sin2 = iv_mul(sn, sn);
                    b_iv = iv_mul(iv_pt(4.0), sin2);
                    rhs_kin = iv_mul(rn, k_iv);
                    rm2_iv = iv_mul(rm_iv, rm_iv);
                    if (iv_div(four_pi2, rm2_iv, &cont_b_iv) != 0) {
                        return 1;
                    }
                    if (!(cont_b_iv.hi < rhs_kin.lo && b_iv.hi < rhs_kin.lo)) {
                        fprintf(stderr, "FAIL shortPathStrict kinetic bound N=%d l=%d K=%.3f M=%.4f\n",
                                N, l_val, K, M_req);
                        return 1;
                    }
                    for (ti = 0; ti < 3; ++ti) {
                        double t = t_grid[ti];
                        iv_t lhs = iv_add(b_iv, iv_mul(iv_pt(t), iv_pt((double)l_val)));
                        iv_t rhs = iv_mul(rn, iv_add(k_iv, iv_mul(iv_pt(t), m_iv)));
                        if (!(lhs.hi < rhs.lo)) {
                            fprintf(stderr, "FAIL shortPathStrict full inequality\n");
                            return 1;
                        }
                        ++checked;
                    }
                }
            }
        }
        printf("  Verified %d synthetic (N, K, M, t) subpath instances strictly < R(N)*(K + t*M).\n", checked);
        if (checked < 10) {
            fprintf(stderr, "FAIL insufficient subpath checks: %d\n", checked);
            return 1;
        }
    }

    printf("\n[4] N=3 Non-Zero-Extended Witness V = (10, 10, 0) (via analytic interlacing)\n");
    {
        iv_t lb_ratio;
        if (iv_div(iv_pt(11.0), iv_pt(2.0), &lb_ratio) != 0) {
            return 1;
        }
        printf("  11/2 in [%a, %a] > R(3) <= %a\n", lb_ratio.lo, lb_ratio.hi, R_iv[0].hi);
        if (!(lb_ratio.lo > R_iv[0].hi)) {
            fprintf(stderr, "FAIL counterexample lower bound\n");
            return 1;
        }
    }

    printf("\nALL C99 INTERVAL CHECKS PASSED.\n");
    return 0;
}

static int run_selftest(void) {
    iv_t s_bad, c_bad, s_ok, c_ok;
    iv_t straddle = {1.5, 1.6};
    iv_t rev = {0.5, 0.2};
    int m;
    /* Domain & ordering checks for iv_sincos: reject x > 1.0, straddling, and reversed intervals; accept [0, 1.0] ordered. */
    if (iv_sincos(iv_pt(1.6), &s_bad, &c_bad) == 0) {
        fprintf(stderr, "SELFTEST FAIL: iv_sincos accepted out-of-domain x=1.6\n");
        return 1;
    }
    if (iv_sincos(straddle, &s_bad, &c_bad) == 0) {
        fprintf(stderr, "SELFTEST FAIL: iv_sincos accepted straddling interval [1.5, 1.6]\n");
        return 1;
    }
    if (iv_sincos(rev, &s_bad, &c_bad) == 0) {
        fprintf(stderr, "SELFTEST FAIL: iv_sincos accepted reversed interval [0.5, 0.2]\n");
        return 1;
    }
    if (iv_sincos(iv_pt(1.0), &s_ok, &c_ok) != 0 || !(s_ok.lo <= s_ok.hi && c_ok.lo <= c_ok.hi && c_ok.lo > 0.54 && c_ok.hi < 0.541)) {
        fprintf(stderr, "SELFTEST FAIL: iv_sincos(1.0) ordering/value check failed\n");
        return 1;
    }
    if (run_cert(0) != 0) {
        fprintf(stderr, "SELFTEST FAIL: unsabotaged control failed\n");
        return 1;
    }
    for (m = 1; m <= 3; ++m) {
        if (run_cert(m) == 0) {
            fprintf(stderr, "SELFTEST FAIL: sabotage mutant %d unexpectedly passed\n", m);
            return 1;
        }
    }
    printf("SELFTEST PASS: domain/ordering guards + unsabotaged control passed; mutants 1, 2, 3 rejected.\n");
    return 0;
}

int main(int argc, char **argv) {
    int i;
    int sabotage = 0;
    int selftest = 0;

    for (i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--selftest") == 0) {
            selftest = 1;
        } else if (strncmp(argv[i], "--sabotage=", 11) == 0) {
            const char *arg = argv[i] + 11;
            char *endp = NULL;
            long val;
            if (*arg == '\0') {
                fprintf(stderr, "Empty sabotage index\n");
                return 2;
            }
            errno = 0;
            val = strtol(arg, &endp, 10);
            if (errno != 0 || endp == arg || *endp != '\0' || val < 1 || val > 3) {
                fprintf(stderr, "Invalid sabotage index: %s\n", arg);
                return 2;
            }
            sabotage = (int)val;
        } else {
            fprintf(stderr, "Unknown argument: %s\n", argv[i]);
            return 2;
        }
    }

    if (selftest && sabotage != 0) {
        fprintf(stderr, "Cannot combine --selftest with --sabotage\n");
        return 2;
    }
    if (selftest) {
        return run_selftest();
    }
    return run_cert(sabotage);
}
