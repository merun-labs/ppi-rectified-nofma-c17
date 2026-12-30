/*
 * ppi_bench.c — ZND-28 Reproducible ISO C17 Verification, Monte Carlo Coverage,
 * Numerical Pathology Stress Suite, and Dual-Silicon ABBA Benchmark Artifact.
 *
 * Two-TU build isolating Zero-FP library (`ppi_q16_tu.c`) from FP64 harness (`ppi_bench.c`):
 *   Windows MSVC : cl /O2 /std:c17 /W4 /WX ppi_bench.c ppi_q16_tu.c /Fe:ppi_bench.exe
 *   Linux GCC    : cc -O2 -std=c17 -Wall -Wextra -Werror -pthread ppi_bench.c ppi_q16_tu.c -o ppi_bench -lm
 */
#if defined(__linux__) && !defined(_GNU_SOURCE)
#define _GNU_SOURCE
#endif

#if defined(_MSC_VER)
#pragma fp_contract(off)
#elif defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ppi_q16.h"
#include "ppi_fp64.h"

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#define NOINLINE __declspec(noinline)
static double now_ns(void) {
    static LARGE_INTEGER freq;
    static int inited = 0;
    if (!inited) { QueryPerformanceFrequency(&freq); inited = 1; }
    LARGE_INTEGER c;
    QueryPerformanceCounter(&c);
    return (double)c.QuadPart * 1e9 / (double)freq.QuadPart;
}
static int pin_core(int core) {
    DWORD_PTR mask = (DWORD_PTR)1ULL << (unsigned)core;
    return SetThreadAffinityMask(GetCurrentThread(), mask) != 0 ? core : -1;
}
#else
#include <time.h>
#ifdef __linux__
#include <sched.h>
#endif
#define NOINLINE __attribute__((noinline))
static double now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}
static int pin_core(int core) {
#ifdef __linux__
    cpu_set_t set;
    CPU_ZERO(&set);
    CPU_SET(core, &set);
    return sched_setaffinity(0, sizeof(set), &set) == 0 ? core : -1;
#else
    (void)core;
    return -1;
#endif
}
#endif

static volatile uint64_t g_sink = 0;

/* ============================================================================
 * 1. Deterministic PRNG (xorshift64*) & Non-Parametric Statistics (ZND-01/33)
 * ============================================================================ */

static uint64_t xorshift64star(uint64_t *s) {
    uint64_t x = *s;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *s = x;
    return x * 2685821657736338717ULL;
}

static double rand_uniform_open(uint64_t *s) {
    uint64_t r = xorshift64star(s) >> 11;
    return ((double)r + 0.5) * (1.0 / 9007199254740992.0);
}

static double rand_normal(uint64_t *s) {
    double u1 = rand_uniform_open(s);
    double u2 = rand_uniform_open(s);
    return sqrt(-2.0 * log(u1)) * cos(6.283185307179586476925286766559 * u2);
}

/* Pure-integer Irwin-Hall normal approx in Q16.16 (mean 0, var 1, 0 libm calls). */
static int32_t rand_irwin_hall_q16(uint64_t *s) {
    int32_t acc = -6 * 65536;
    for (int k = 0; k < 12; ++k) {
        acc += (int32_t)((xorshift64star(s) >> 48) & 0xFFFFu);
    }
    return acc;
}

static int cmp_double(const void *a, const void *b) {
    double da = *(const double *)a;
    double db = *(const double *)b;
    return (da > db) - (da < db);
}

static double quantile_sorted(const double *v, size_t n, double p) {
    double idx = p * (double)(n - 1u);
    size_t lo = (size_t)idx;
    size_t hi = (lo + 1u < n) ? lo + 1u : lo;
    double f = idx - (double)lo;
    return v[lo] * (1.0 - f) + v[hi] * f;
}

static double exact_wilcoxon_p_log_ratios(const double *ratios, size_t n) {
    double d[32];
    size_t m = 0;
    for (size_t i = 0; i < n && i < 32u; ++i) {
        double v = log(ratios[i]);
        if (fabs(v) > 1e-15) d[m++] = v;
    }
    if (m == 0) return 1.0;
    double absd[32], ranks[32];
    for (size_t i = 0; i < m; ++i) absd[i] = fabs(d[i]);
    for (size_t i = 0; i < m; ++i) {
        size_t less = 0, eq = 0;
        for (size_t j = 0; j < m; ++j) {
            if (absd[j] < absd[i] - 1e-15) less++;
            else if (fabs(absd[j] - absd[i]) <= 1e-15) eq++;
        }
        ranks[i] = (double)less + 0.5 * (double)(eq + 1u);
    }
    double w_pos = 0.0, w_tot = 0.0;
    for (size_t i = 0; i < m; ++i) {
        w_tot += ranks[i];
        if (d[i] > 0.0) w_pos += ranks[i];
    }
    double w_obs = (w_pos < w_tot - w_pos) ? w_pos : (w_tot - w_pos);
    uint64_t total = 1ULL << m;
    uint64_t extreme = 0;
    for (uint64_t mask = 0; mask < total; ++mask) {
        double w = 0.0;
        for (size_t i = 0; i < m; ++i) {
            if ((mask >> i) & 1ULL) w += ranks[i];
        }
        if (w <= w_obs + 1e-12 || w >= (w_tot - w_obs) - 1e-12) {
            extreme++;
        }
    }
    double p = (double)extreme / (double)total;
    return p > 1.0 ? 1.0 : p;
}

static double cliffs_delta(const double *a, const double *b, size_t n) {
    int64_t gt = 0, lt = 0;
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            if (a[i] > b[j]) gt++;
            else if (a[i] < b[j]) lt++;
        }
    }
    return (double)(gt - lt) / (double)(n * n);
}

static void bootstrap_ci95(const double *ratios, size_t n, double *lo_out, double *hi_out) {
    enum { B = 4000 };
    static double boot[B];
    double tmp[32];
    uint64_t rng = 0x5050493238323032ULL;
    for (size_t b = 0; b < B; ++b) {
        for (size_t i = 0; i < n; ++i) {
            tmp[i] = ratios[xorshift64star(&rng) % n];
        }
        qsort(tmp, n, sizeof(double), cmp_double);
        boot[b] = quantile_sorted(tmp, n, 0.5);
    }
    qsort(boot, B, sizeof(double), cmp_double);
    *lo_out = quantile_sorted(boot, B, 0.025);
    *hi_out = quantile_sorted(boot, B, 0.975);
}

/* Evaluate exact FP64 CI at a fixed lambda (to verify conservative interval inclusion Theorem). */
static void exact_fp64_at_lambda(
    const double *y_lab, const double *f_lab, size_t n,
    const double *f_unlab, size_t N, double lam,
    double *theta_out, double *hw_out
) {
    double sy = 0.0, sf = 0.0, su = 0.0;
    for (size_t i = 0; i < n; ++i) { sy += y_lab[i]; sf += f_lab[i]; }
    for (size_t j = 0; j < N; ++j) { su += f_unlab[j]; }
    double my = sy / (double)n, mf = sf / (double)n, mu = su / (double)N;
    double ssr = 0.0, ssu = 0.0;
    for (size_t i = 0; i < n; ++i) {
        double dr = (y_lab[i] - my) - lam * (f_lab[i] - mf);
        ssr += dr * dr;
    }
    for (size_t j = 0; j < N; ++j) {
        double du = f_unlab[j] - mu;
        ssu += du * du;
    }
    double vr = ssr / (double)(n - 1u);
    double vu = ssu / (double)(N - 1u);
    *theta_out = my + lam * (mu - mf);
    *hw_out = PPI_Z975_FP64 * sqrt(vr / (double)n + (lam * lam * vu) / (double)N);
}

/* ============================================================================
 * 2. Layer 1: Unit Tests, Conservative Inclusion Check & Pure-Int Parity Vector
 * ============================================================================ */

static int run_unit_tests(void) {
    int ok = 1;

    /* (a) isqrt64_ceil boundary tests */
    if (ppi_isqrt64_ceil_api(0ULL) != 0ULL ||
        ppi_isqrt64_ceil_api(1ULL) != 1ULL ||
        ppi_isqrt64_ceil_api(2ULL) != 2ULL ||
        ppi_isqrt64_ceil_api(4ULL) != 2ULL ||
        ppi_isqrt64_ceil_api(5ULL) != 3ULL ||
        ppi_isqrt64_ceil_api(1000000000000ULL) != 1000000ULL ||
        ppi_isqrt64_ceil_api(1000000000001ULL) != 1000001ULL) {
        ok = 0;
        fprintf(stderr, "FAIL: isqrt64_ceil boundary check\n");
    }

    /* (b) Range guard rejects |x| > 4096.0 cleanly */
    int32_t bad_x[4] = { 0, PPI_Q16_MAX_ABS_X + 1, 0, 0 };
    int32_t ok_x[4]  = { 0, 65536, 131072, 196608 };
    ppi_q16_result_t r_bad = ppi_q16_estimate_api(bad_x, ok_x, 4u, ok_x, 4u);
    if (r_bad.status != PPI_ERR_RANGE) {
        ok = 0;
        fprintf(stderr, "FAIL: range guard returned %d\n", r_bad.status);
    }

    /* (c) Degenerate Var(f) == 0 falls back to lambda = 0 */
    int32_t const_f[8] = { 32768, 32768, 32768, 32768, 32768, 32768, 32768, 32768 };
    int32_t y_var[8]   = { 0, 65536, 131072, 65536, 0, 65536, 131072, 65536 };
    ppi_q16_result_t r_deg = ppi_q16_estimate_api(y_var, const_f, 8u, const_f, 8u);
    if (r_deg.status != PPI_OK || r_deg.lambda_q16 != 0u) {
        ok = 0;
        fprintf(stderr, "FAIL: degenerate Var(f)=0 status=%d lam=%u\n", r_deg.status, r_deg.lambda_q16);
    }

    /* (d) 2,000-problem Conservative CI Inclusion Check (at matched lambda)
     *     + Pure-integer Cross-OS Bit-Identity FNV-64 fingerprint (0 libm calls!) */
    uint64_t prng = 0x5A4E443238505552ULL;
    uint64_t pure_fnv = 14695981039346656037ULL;
    int inclusion_violations = 0;
    double max_pad = 0.0;
    static int32_t yq[64], fq[64], uq[256];
    static double  yd[64], fd[64], ud[256];

    for (int trial = 0; trial < 2000; ++trial) {
        for (int i = 0; i < 64; ++i) {
            int32_t sig = rand_irwin_hall_q16(&prng);
            int32_t eps = rand_irwin_hall_q16(&prng) / 3;
            yq[i] = sig + 131072; /* true mean +2.0 */
            fq[i] = sig + eps + 32768; /* biased surrogate +0.5 */
            yd[i] = (double)yq[i] / 65536.0;
            fd[i] = (double)fq[i] / 65536.0;
        }
        for (int j = 0; j < 256; ++j) {
            int32_t sig = rand_irwin_hall_q16(&prng);
            int32_t eps = rand_irwin_hall_q16(&prng) / 3;
            uq[j] = sig + eps + 32768;
            ud[j] = (double)uq[j] / 65536.0;
        }
        ppi_q16_result_t rq = ppi_q16_estimate_api(yq, fq, 64u, uq, 256u);
        if (rq.status != PPI_OK) { ok = 0; break; }

        double lam_eff = (double)rq.lambda_q16 / 65536.0;
        double th_ex = 0.0, hw_ex = 0.0;
        exact_fp64_at_lambda(yd, fd, 64u, ud, 256u, lam_eff, &th_ex, &hw_ex);
        double lo_q = (double)rq.lo_q16 / 65536.0;
        double hi_q = (double)rq.hi_q16 / 65536.0;
        if (lo_q > (th_ex - hw_ex) + 1e-12 || hi_q < (th_ex + hw_ex) - 1e-12) {
            inclusion_violations++;
        }
        double pad = ((double)rq.hw_q16 / 65536.0) - hw_ex;
        if (pad > max_pad) max_pad = pad;

        pure_fnv ^= (uint64_t)(uint32_t)rq.theta_q16;
        pure_fnv *= 1099511628211ULL;
        pure_fnv ^= (uint64_t)(uint32_t)rq.hw_q16;
        pure_fnv *= 1099511628211ULL;
        pure_fnv ^= (uint64_t)rq.lambda_q16;
        pure_fnv *= 1099511628211ULL;
    }

    /* (e) v1.1 Adversarial Opposite-Sign Truncation Regression Test (n=N=1000, lam=1.0):
     *     Constructs |theta_Q16 - theta_exact(1.0)| = 2.994 LSB > 2.0 LSB (which violated
     *     v1.0's +2 LSB cushion) and certifies 0 inclusion violations under v1.1's +4 LSB cushion. */
    {
        enum { N_ADV = 1000 };
        static int32_t ya[N_ADV], fa[N_ADV], ua[N_ADV];
        static double  yd_a[N_ADV], fd_a[N_ADV], ud_a[N_ADV];
        ya[0] = 32;  ya[1] = -32;
        fa[0] = 16;  fa[1] = -16;
        for (int i = 2; i < N_ADV; ++i) { ya[i] = 1; fa[i] = -1; }
        for (int j = 0; j < N_ADV - 2; ++j) { ua[j] = 1; }
        ua[N_ADV - 2] = 0; ua[N_ADV - 1] = 0;
        for (int i = 0; i < N_ADV; ++i) {
            yd_a[i] = (double)ya[i] / 65536.0;
            fd_a[i] = (double)fa[i] / 65536.0;
            ud_a[i] = (double)ua[i] / 65536.0;
        }
        ppi_q16_result_t ra = ppi_q16_estimate_api(ya, fa, N_ADV, ua, N_ADV);
        double lam_a = (double)ra.lambda_q16 / 65536.0;
        double th_a = 0.0, hw_a = 0.0;
        exact_fp64_at_lambda(yd_a, fd_a, N_ADV, ud_a, N_ADV, lam_a, &th_a, &hw_a);
        double lo_a = (double)ra.lo_q16 / 65536.0;
        double hi_a = (double)ra.hi_q16 / 65536.0;
        double err_lsb = fabs((double)ra.theta_q16 - th_a * 65536.0);
        int adv_viol = (ra.status != PPI_OK || ra.lambda_q16 != 65536u ||
                        lo_a > (th_a - hw_a) + 1e-12 || hi_a < (th_a + hw_a) - 1e-12) ? 1 : 0;
        if (adv_viol) {
            ok = 0;
            fprintf(stderr, "FAIL: adversarial opposite-sign test viol=%d lam=%u err_lsb=%.3f\n",
                    adv_viol, ra.lambda_q16, err_lsb);
        }
        printf("ADVERSARIAL_TRUNC_TEST: %s | lam_q16=%u | |theta_err|=%.4f LSB | v1.1_incl_viol=%d\n",
               adv_viol == 0 ? "PASS" : "FAIL", ra.lambda_q16, err_lsb, adv_viol);
    }

    if (inclusion_violations != 0) ok = 0;
    printf("UNIT_TESTS: %s | isqrt=OK | range_guard=%d | deg_lam=%u | incl_2000_viol=%d | max_hw_pad=%.6e\n",
           ok ? "PASS" : "FAIL", r_bad.status, r_deg.lambda_q16, inclusion_violations, max_pad);
    printf("PURE_INT_PARITY_2000: PURE_PPI_FNV64=0x%016llx\n", (unsigned long long)pure_fnv);
    return ok;
}

/* ============================================================================
 * 3. Layer 2: Monte Carlo Coverage & Efficiency Study (5,000 Trials x 5 Regimes)
 * ============================================================================ */

static void run_monte_carlo(void) {
    enum { N_TRIALS = 5000, NL = 200, NU = 2000 };
    static double  yd[NL], fd[NL], ud[NU];
    static int32_t yq[NL], fq[NL], uq[NU];

    typedef struct {
        const char *name;
        double r2;
        double bias;
        int    constant_f;
    } regime_t;

    const regime_t regimes[5] = {
        { "R2=0.00 (noise) ", 0.00, 0.00, 0 },
        { "R2=0.50 (b=+0.3)", 0.50, 0.30, 0 },
        { "R2=0.85 (b=+0.5)", 0.85, 0.50, 0 },
        { "R2=0.96 (b=+0.5)", 0.96, 0.50, 0 },
        { "Const f (Var=0) ", 0.00, 0.50, 1 },
    };

    const double theta_true = 2.0;

    printf("\n=== LAYER 2: MONTE CARLO COVERAGE & EFFICIENCY (trials=%d, n=%d, N=%d, theta*=%.1f, nominal=95.0%%) ===\n",
           N_TRIALS, NL, NU, theta_true);
    printf("Regime           | Impute Cov   | Gold Cov (W)     | PPI-FP64 Cov (W/Wg, ESSx) | PPI-Q16 Cov (W/Wg, ESSx)  | InclViol | Q16_FNV64\n");
    printf("-----------------+--------------+------------------+---------------------------+---------------------------+----------+------------------\n");

    for (int r_idx = 0; r_idx < 5; ++r_idx) {
        const regime_t rg = regimes[r_idx];
        double rho = sqrt(rg.r2);
        double noise_sd = sqrt(1.0 - rg.r2);
        uint64_t rng = 0xBEEF282800000001ULL + (uint64_t)r_idx * 0x9E3779B97F4A7C15ULL;

        int cov_imp = 0, cov_gold = 0, cov_f64 = 0, cov_q16 = 0;
        int incl_viol = 0;
        double sum_w_gold = 0.0, sum_w_f64 = 0.0, sum_w_q16 = 0.0, sum_lam = 0.0;
        uint64_t fnv = 14695981039346656037ULL;

        for (int tr = 0; tr < N_TRIALS; ++tr) {
            for (int i = 0; i < NL; ++i) {
                double z = rand_normal(&rng);
                double y = theta_true + z;
                double f = rg.constant_f ? (theta_true + rg.bias)
                                         : (theta_true + rg.bias + rho * z + noise_sd * rand_normal(&rng));
                yq[i] = (int32_t)floor(y * 65536.0 + 0.5);
                fq[i] = (int32_t)floor(f * 65536.0 + 0.5);
                yd[i] = (double)yq[i] / 65536.0;
                fd[i] = (double)fq[i] / 65536.0;
            }
            for (int j = 0; j < NU; ++j) {
                double z = rand_normal(&rng);
                double f = rg.constant_f ? (theta_true + rg.bias)
                                         : (theta_true + rg.bias + rho * z + noise_sd * rand_normal(&rng));
                uq[j] = (int32_t)floor(f * 65536.0 + 0.5);
                ud[j] = (double)uq[j] / 65536.0;
            }

            /* (1) Naive imputation CI on unlabeled predictions */
            double su = 0.0;
            for (int j = 0; j < NU; ++j) su += ud[j];
            double mu = su / (double)NU;
            double ssu = 0.0;
            for (int j = 0; j < NU; ++j) { double d = ud[j] - mu; ssu += d * d; }
            double hw_imp = PPI_Z975_FP64 * sqrt((ssu / (double)(NU - 1)) / (double)NU);
            if (theta_true >= mu - hw_imp && theta_true <= mu + hw_imp) cov_imp++;

            /* (2) Classical Gold-Only CI */
            double sy = 0.0;
            for (int i = 0; i < NL; ++i) sy += yd[i];
            double my = sy / (double)NL;
            double ssy = 0.0;
            for (int i = 0; i < NL; ++i) { double d = yd[i] - my; ssy += d * d; }
            double hw_gold = PPI_Z975_FP64 * sqrt((ssy / (double)(NL - 1)) / (double)NL);
            if (theta_true >= my - hw_gold && theta_true <= my + hw_gold) cov_gold++;
            sum_w_gold += 2.0 * hw_gold;

            /* (3) Safe FMA-Free FP64 PPI++ */
            ppi_fp64_result_t rf = ppi_fp64_safe(yd, fd, NL, ud, NU);
            if (rf.status == PPI_OK && theta_true >= rf.lo && theta_true <= rf.hi) cov_f64++;
            sum_w_f64 += 2.0 * rf.hw;

            /* (4) Zero-FP Q16.16 Conservative PPI++ */
            ppi_q16_result_t rq = ppi_q16_estimate_api(yq, fq, NL, uq, NU);
            double lo_q = (double)rq.lo_q16 / 65536.0;
            double hi_q = (double)rq.hi_q16 / 65536.0;
            double hw_q = (double)rq.hw_q16 / 65536.0;
            if (rq.status == PPI_OK && theta_true >= lo_q && theta_true <= hi_q) cov_q16++;
            sum_w_q16 += 2.0 * hw_q;
            sum_lam += (double)rq.lambda_q16 / 65536.0;

            /* Verify conservative interval inclusion at matched lambda */
            double th_ex = 0.0, hw_ex = 0.0;
            exact_fp64_at_lambda(yd, fd, NL, ud, NU, (double)rq.lambda_q16 / 65536.0, &th_ex, &hw_ex);
            if (lo_q > (th_ex - hw_ex) + 1e-12 || hi_q < (th_ex + hw_ex) - 1e-12) incl_viol++;

            fnv ^= (uint64_t)(uint32_t)rq.theta_q16;
            fnv *= 1099511628211ULL;
            fnv ^= (uint64_t)(uint32_t)rq.hw_q16;
            fnv *= 1099511628211ULL;
        }

        double wf_ratio = sum_w_f64 / sum_w_gold;
        double wq_ratio = sum_w_q16 / sum_w_gold;
        double ess_f = 1.0 / (wf_ratio * wf_ratio);
        double ess_q = 1.0 / (wq_ratio * wq_ratio);

        printf("%-16s | %5.2f%% (%4d) | %5.2f%% (%.4f)   | %5.2f%% (%.3fx, %5.2fx)    | %5.2f%% (%.3fx, %5.2fx)    | %8d | 0x%016llx\n",
               rg.name,
               100.0 * (double)cov_imp / (double)N_TRIALS, cov_imp,
               100.0 * (double)cov_gold / (double)N_TRIALS, sum_w_gold / (double)N_TRIALS,
               100.0 * (double)cov_f64 / (double)N_TRIALS, wf_ratio, ess_f,
               100.0 * (double)cov_q16 / (double)N_TRIALS, wq_ratio, ess_q,
               incl_viol, (unsigned long long)fnv);
        printf("  [raw_counts %s] cov: imp=%d gold=%d f64=%d q16=%d | mean_lam_q16=%.4f\n",
               rg.name, cov_imp, cov_gold, cov_f64, cov_q16, sum_lam / (double)N_TRIALS);
    }
}

/* ============================================================================
 * 4. Layer 3: Numerical Pathology & Fail-Closed Stress Suite
 * ============================================================================ */

static void run_pathology_suite(void) {
    enum { N_TRIALS = 1000, NL = 200, NU = 2000 };
    static double yd[NL], fd[NL], ud[NU];

    /* (A) Catastrophic cancellation at large baseline offset +1e8 (theta* = 1e8, sd = 1.0) */
    const double OFFSET = 1.0e8;
    uint64_t rng = 0x5A4E4432384F4646ULL;
    int naive_nan = 0, naive_cov = 0, safe_nan = 0, safe_cov = 0;

    for (int tr = 0; tr < N_TRIALS; ++tr) {
        for (int i = 0; i < NL; ++i) {
            double z = rand_normal(&rng);
            yd[i] = OFFSET + z;
            fd[i] = OFFSET + 0.5 + 0.92 * z + 0.3919183588453085 * rand_normal(&rng);
        }
        for (int j = 0; j < NU; ++j) {
            double z = rand_normal(&rng);
            ud[j] = OFFSET + 0.5 + 0.92 * z + 0.3919183588453085 * rand_normal(&rng);
        }
        ppi_fp64_result_t rn = ppi_fp64_naive_onepass(yd, fd, NL, ud, NU);
        if (!isfinite(rn.hw) || !isfinite(rn.theta)) {
            naive_nan++;
        } else if (OFFSET >= rn.lo && OFFSET <= rn.hi) {
            naive_cov++;
        }

        ppi_fp64_result_t rs = ppi_fp64_safe(yd, fd, NL, ud, NU);
        if (rs.status != PPI_OK || !isfinite(rs.hw) || !isfinite(rs.theta)) {
            safe_nan++;
        } else if (OFFSET >= rs.lo && OFFSET <= rs.hi) {
            safe_cov++;
        }
    }

    /* (B) Single NaN injection in unlabeled stream */
    ud[NU / 2] = strtod("NAN", NULL);
    ppi_fp64_result_t rn_nan = ppi_fp64_naive_onepass(yd, fd, NL, ud, NU);
    ppi_fp64_result_t rs_nan = ppi_fp64_safe(yd, fd, NL, ud, NU);

    /* (C) Single +Inf injection in labeled stream */
    ud[NU / 2] = OFFSET;
    yd[NL / 2] = strtod("INF", NULL);
    ppi_fp64_result_t rn_inf = ppi_fp64_naive_onepass(yd, fd, NL, ud, NU);
    ppi_fp64_result_t rs_inf = ppi_fp64_safe(yd, fd, NL, ud, NU);

    /* (D) Constant surrogate (Var(f) == 0) */
    for (int i = 0; i < NL; ++i) { yd[i] = 2.0 + (double)(i & 1); fd[i] = 5.0; }
    for (int j = 0; j < NU; ++j) { ud[j] = 5.0; }
    ppi_fp64_result_t rn_var0 = ppi_fp64_naive_onepass(yd, fd, NL, ud, NU);
    ppi_fp64_result_t rs_var0 = ppi_fp64_safe(yd, fd, NL, ud, NU);

    printf("\n=== LAYER 3: NUMERICAL PATHOLOGY & FAIL-CLOSED STRESS SUITE ===\n");
    printf("  OFFSET_1E8 (%d trials): naive_onepass NaN=%d cov=%d/%d (%.1f%%) | fp64_safe NaN=%d cov=%d/%d (%.1f%%)\n",
           N_TRIALS, naive_nan, naive_cov, N_TRIALS, 100.0 * naive_cov / N_TRIALS,
           safe_nan, safe_cov, N_TRIALS, 100.0 * safe_cov / N_TRIALS);
    printf("  POISON_NAN             : naive_status=%d isfinite=%d | safe_status=%d (expected %d)\n",
           rn_nan.status, (int)isfinite(rn_nan.theta), rs_nan.status, PPI_ERR_NONFINITE);
    printf("  POISON_INF             : naive_status=%d isfinite=%d | safe_status=%d (expected %d)\n",
           rn_inf.status, (int)isfinite(rn_inf.theta), rs_inf.status, PPI_ERR_NONFINITE);
    printf("  DEGENERATE_VAR0        : naive_isfinite=%d (lam=%g) | safe_status=%d lam=%.4f isfinite=%d\n",
           (int)isfinite(rn_var0.theta), rn_var0.lambda, rs_var0.status, rs_var0.lambda, (int)isfinite(rs_var0.theta));
}

/* ============================================================================
 * 5. Layer 4: ABBA Performance Benchmark (ppi_fp64_safe vs. ppi_q16_estimate_api)
 * ============================================================================ */

static NOINLINE ppi_fp64_result_t bench_fp64_wrapper(
    const double *y, const double *fl, size_t n, const double *fu, size_t N
) {
    return ppi_fp64_safe(y, fl, n, fu, N);
}

static void run_abba_perf_bench(void) {
    enum { NL = 512, NU = 65536, R = 15, INNER = 16 };
    static double  yd[NL], fd[NL], ud[NU];
    static int32_t yq[NL], fq[NL], uq[NU];

    /* 100% pure-integer Irwin-Hall dataset => bit-identical across Windows & Linux */
    uint64_t rng = 0x5A4E443238414242ULL;
    for (size_t i = 0; i < NL; ++i) {
        int32_t sig = rand_irwin_hall_q16(&rng);
        int32_t eps = rand_irwin_hall_q16(&rng) / 4;
        yq[i] = sig + 131072;
        fq[i] = sig + eps + 32768;
        yd[i] = (double)yq[i] / 65536.0;
        fd[i] = (double)fq[i] / 65536.0;
    }
    for (size_t j = 0; j < NU; ++j) {
        int32_t sig = rand_irwin_hall_q16(&rng);
        int32_t eps = rand_irwin_hall_q16(&rng) / 4;
        uq[j] = sig + eps + 32768;
        ud[j] = (double)uq[j] / 65536.0;
    }

    ppi_fp64_result_t rf = bench_fp64_wrapper(yd, fd, NL, ud, NU);
    ppi_q16_result_t  rq = ppi_q16_estimate_api(yq, fq, NL, uq, NU);

    /* Warmup */
    for (int w = 0; w < 3; ++w) {
        ppi_q16_result_t tq = ppi_q16_estimate_api(yq, fq, NL, uq, NU);
        ppi_fp64_result_t tf = bench_fp64_wrapper(yd, fd, NL, ud, NU);
        g_sink ^= (uint64_t)(uint32_t)tq.theta_q16 ^ (uint64_t)(int64_t)(tf.theta * 1000.0);
    }

    double base_ns[R], cand_ns[R], ratios[R];
    for (int r = 0; r < R; ++r) {
        double t0 = now_ns();
        for (int k = 0; k < INNER; ++k) {
            ppi_fp64_result_t tf = bench_fp64_wrapper(yd, fd, NL, ud, NU);
            g_sink ^= (uint64_t)(int64_t)(tf.theta * 65536.0);
        }
        double dtA1 = (now_ns() - t0) / (double)INNER;

        t0 = now_ns();
        for (int k = 0; k < INNER; ++k) {
            ppi_q16_result_t tq = ppi_q16_estimate_api(yq, fq, NL, uq, NU);
            g_sink ^= (uint64_t)(uint32_t)tq.theta_q16;
        }
        double dtB1 = (now_ns() - t0) / (double)INNER;

        t0 = now_ns();
        for (int k = 0; k < INNER; ++k) {
            ppi_q16_result_t tq = ppi_q16_estimate_api(yq, fq, NL, uq, NU);
            g_sink ^= (uint64_t)(uint32_t)tq.hw_q16;
        }
        double dtB2 = (now_ns() - t0) / (double)INNER;

        t0 = now_ns();
        for (int k = 0; k < INNER; ++k) {
            ppi_fp64_result_t tf = bench_fp64_wrapper(yd, fd, NL, ud, NU);
            g_sink ^= (uint64_t)(int64_t)(tf.hw * 65536.0);
        }
        double dtA2 = (now_ns() - t0) / (double)INNER;

        base_ns[r] = 0.5 * (dtA1 + dtA2);
        cand_ns[r] = 0.5 * (dtB1 + dtB2);
        ratios[r]  = (dtA1 + dtA2) / (dtB1 + dtB2);
    }

    double s_base[R], s_cand[R], s_rat[R];
    memcpy(s_base, base_ns, sizeof(base_ns));
    memcpy(s_cand, cand_ns, sizeof(cand_ns));
    memcpy(s_rat,  ratios,  sizeof(ratios));
    qsort(s_base, R, sizeof(double), cmp_double);
    qsort(s_cand, R, sizeof(double), cmp_double);
    qsort(s_rat,  R, sizeof(double), cmp_double);

    double med_base = quantile_sorted(s_base, R, 0.5);
    double med_cand = quantile_sorted(s_cand, R, 0.5);
    double med_rat  = quantile_sorted(s_rat,  R, 0.5);
    double riqr = 100.0 * (quantile_sorted(s_rat, R, 0.75) - quantile_sorted(s_rat, R, 0.25)) / med_rat;
    double ci_lo = 0.0, ci_hi = 0.0;
    bootstrap_ci95(ratios, R, &ci_lo, &ci_hi);
    double wp = exact_wilcoxon_p_log_ratios(ratios, R);
    double cd = cliffs_delta(base_ns, cand_ns, R);

    double tot_elems = (double)(2u * NL + NU); /* 66,560 elements scanned */
    printf("\n=== LAYER 4: ABBA PERFORMANCE BENCHMARK (n=%d, N=%d, r=%d, inner=%d, Core 2) ===\n",
           NL, NU, R, INNER);
    printf("  PARITY_BATCH : theta_FP64=%.6f theta_Q16=%.6f (diff=%.2e) | hw_FP64=%.6f hw_Q16=%.6f | lam_FP64=%.5f lam_Q16=%.5f\n",
           rf.theta, (double)rq.theta_q16 / 65536.0, fabs(rf.theta - (double)rq.theta_q16 / 65536.0),
           rf.hw, (double)rq.hw_q16 / 65536.0, rf.lambda, (double)rq.lambda_q16 / 65536.0);
    printf("  FP64_SAFE    : median=%.2f us (%.3f ns/elem | %.1f M elems/s)\n",
           med_base / 1e3, med_base / tot_elems, 1e3 * tot_elems / med_base);
    printf("  Q16_ZERO_FP  : median=%.2f us (%.3f ns/elem | %.1f M elems/s)\n",
           med_cand / 1e3, med_cand / tot_elems, 1e3 * tot_elems / med_cand);
    printf("  ABBA_RATIO   : %.3fx [%.3f, %.3f] | rIQR=%.2f%% [%s] | Wilcoxon_p=%.2e | Cliff_d=%+.2f\n",
           med_rat, ci_lo, ci_hi, riqr, (riqr <= 5.0) ? "PASS" : "NOISY", wp, cd);
}

int main(void) {
    int pinned = pin_core(2);
    printf("ZND-28 PPI++ NO-FMA & ZERO-FP Q16 BENCH v1.0 | pinned_core=%d\n", pinned);
    if (!run_unit_tests()) {
        return 1;
    }
    run_monte_carlo();
    run_pathology_suite();
    run_abba_perf_bench();
    printf("\nSINK=0x%016llx\n", (unsigned long long)g_sink);
    return 0;
}
