/*
 * ppi_q16_tu.c — Dedicated Zero-FP Translation Unit for ZND-28
 * Strictly zero <math.h>, zero floating-point types, zero FMA, zero EVEX.
 * All O(N) inner accumulation functions emit 0 FP / 0 FMA / 0 DIV / 0 CHK / 0 EVEX.
 */
#include "ppi_q16.h"

/* Portable signed floor-toward-zero shift by 4 bits (no negative right-shift UB). */
static inline int64_t shift_r4_trunc(int64_t d) {
    if (d >= 0) {
        return (int64_t)((uint64_t)d >> 4);
    }
    return -(int64_t)((uint64_t)(-d) >> 4);
}

/* Conservative ceiling magnitude >> 4: satisfies 16 * a >= |d| (Z3 Theorem 3). */
static inline uint64_t ceil_mag_r4(int64_t d) {
    uint64_t mag = (d >= 0) ? (uint64_t)d : (uint64_t)(-d);
    return (mag + 15ULL) >> 4;
}

/* Portable round-to-nearest-away-from-zero Q16 multiplication: round(a * lam / 65536). */
static inline int64_t mul_q16_round_i64(int64_t a, uint32_t lam_q16) {
    if (a >= 0) {
        return (int64_t)(((uint64_t)a * (uint64_t)lam_q16 + 32768ULL) >> PPI_Q16_SHIFT);
    }
    uint64_t mag = (uint64_t)(-a);
    return -(int64_t)((mag * (uint64_t)lam_q16 + 32768ULL) >> PPI_Q16_SHIFT);
}

/* Overflow-free ceiling(v * lam / 65536) for v <= 2^54, lam <= 65536 (Z3 Theorem 4b). */
static inline uint64_t mul_q16_ceil_u64(uint64_t v, uint32_t lam_q16) {
    uint64_t hi = v >> PPI_Q16_SHIFT;
    uint64_t lo = v & 0xFFFFULL;
    return hi * (uint64_t)lam_q16 + ((lo * (uint64_t)lam_q16 + 65535ULL) >> PPI_Q16_SHIFT);
}

/* Overflow-free ceiling(256 * ss / denom) for ss <= n * 2^44, denom = n*(n-1) (Z3 Theorem 4a). */
static inline uint64_t ceil_scale256_div_u64(uint64_t ss, uint64_t denom) {
    uint64_t q = ss / denom;
    uint64_t rem = ss % denom;
    return (q << 8) + ((rem << 8) + denom - 1ULL) / denom;
}

/* Exact bitwise ceiling integer square root (0 DIV, 0 FP, Z3 Theorem 5b). */
uint64_t ppi_isqrt64_ceil_api(uint64_t v) {
    if (v == 0ULL) {
        return 0ULL;
    }
    uint64_t rem = v;
    uint64_t root = 0ULL;
    uint64_t bit = 1ULL << 62;
    while (bit > rem) {
        bit >>= 2;
    }
    while (bit != 0ULL) {
        uint64_t trial = root + bit;
        if (rem >= trial) {
            rem -= trial;
            root = (root >> 1) + bit;
        } else {
            root >>= 1;
        }
        bit >>= 2;
    }
    return (root * root < v) ? (root + 1ULL) : root;
}

/* Pass 1 hot loop: range-checked exact int64 sum (0 FP / 0 DIV). */
int ppi_q16_sum_i64_api(const int32_t *x, size_t n, int64_t *sum_out) {
    int64_t acc = 0;
    for (size_t i = 0; i < n; ++i) {
        int32_t v = x[i];
        if (v > PPI_Q16_MAX_ABS_X || v < -PPI_Q16_MAX_ABS_X) {
            return PPI_ERR_RANGE;
        }
        acc += (int64_t)v;
    }
    *sum_out = acc;
    return PPI_OK;
}

/* Pass 2a hot loop: centered Q12.12 covariance and Var(f) for lambda* (0 FP / 0 DIV). */
int ppi_q16_moments_lab_api(
    const int32_t *y,
    const int32_t *f,
    size_t n,
    int32_t mean_y,
    int32_t mean_f,
    int64_t *cov_q24_out,
    uint64_t *varf_q24_out
) {
    int64_t cov = 0;
    uint64_t varf = 0;
    for (size_t i = 0; i < n; ++i) {
        int64_t dy = (int64_t)y[i] - (int64_t)mean_y;
        int64_t df = (int64_t)f[i] - (int64_t)mean_f;
        if (dy > PPI_Q16_MAX_DEV || dy < -PPI_Q16_MAX_DEV ||
            df > PPI_Q16_MAX_DEV || df < -PPI_Q16_MAX_DEV) {
            return PPI_ERR_RANGE;
        }
        int64_t sy = shift_r4_trunc(dy);
        int64_t sf = shift_r4_trunc(df);
        cov += sy * sf;
        varf += (uint64_t)(sf * sf);
    }
    *cov_q24_out = cov;
    *varf_q24_out = varf;
    return PPI_OK;
}

/* Pass 2b hot loop: conservative ceiling-magnitude sum of squares on unlabeled f (0 FP / 0 DIV). */
int ppi_q16_ss_hi_api(const int32_t *x, size_t n, int32_t mean_x, uint64_t *ss_q24_out) {
    uint64_t ss = 0;
    for (size_t i = 0; i < n; ++i) {
        int64_t d = (int64_t)x[i] - (int64_t)mean_x;
        if (d > PPI_Q16_MAX_DEV || d < -PPI_Q16_MAX_DEV) {
            return PPI_ERR_RANGE;
        }
        uint64_t a = ceil_mag_r4(d);
        ss += a * a;
    }
    *ss_q24_out = ss;
    return PPI_OK;
}

/* Pass 2c hot loop: conservative centered residual sum of squares (y-my) - lam*(f-mf) (0 FP / 0 DIV). */
int ppi_q16_resid_ss_hi_api(
    const int32_t *y,
    const int32_t *f,
    size_t n,
    int32_t mean_y,
    int32_t mean_f,
    uint32_t lam_q16,
    uint64_t *ss_q24_out
) {
    uint64_t ss = 0;
    for (size_t i = 0; i < n; ++i) {
        int64_t dy = (int64_t)y[i] - (int64_t)mean_y;
        int64_t df = (int64_t)f[i] - (int64_t)mean_f;
        int64_t dr = dy - mul_q16_round_i64(df, lam_q16);
        /* Add +1 LSB to |dr| to conservatively absorb the <= 0.5 LSB rounding in mul_q16_round_i64 */
        uint64_t mag = ((dr >= 0) ? (uint64_t)dr : (uint64_t)(-dr)) + 1ULL;
        if (mag > (uint64_t)PPI_Q16_MAX_DEV) {
            return PPI_ERR_RANGE;
        }
        uint64_t a = (mag + 15ULL) >> 4;
        ss += a * a;
    }
    *ss_q24_out = ss;
    return PPI_OK;
}

/* Safe overflow-free lambda_q16 in [0, 65536] for cov in Q24, varf in Q24. */
static uint32_t compute_lambda_q16(int64_t cov_q24, uint64_t varf_q24, size_t n, size_t N) {
    if (varf_q24 == 0ULL || cov_q24 <= 0) {
        return 0u;
    }
    uint64_t ucov = (uint64_t)cov_q24;
    uint64_t n_u = (uint64_t)n;
    uint64_t N_u = (uint64_t)N;
    /* Downshift simultaneously until (N+n)*varf and N*cov*65536 cannot overflow uint64_t */
    while (varf_q24 > (1ULL << 44) || ucov > (1ULL << 30)) {
        varf_q24 >>= 1;
        ucov >>= 1;
        if (varf_q24 == 0ULL || ucov == 0ULL) {
            return 0u;
        }
    }
    uint64_t num_unit = N_u * ucov;
    uint64_t den_unit = (N_u + n_u) * varf_q24;
    if (den_unit == 0ULL) {
        return 0u;
    }
    if (num_unit >= den_unit) {
        return (uint32_t)PPI_Q16_ONE;
    }
    /* Scale numerator by 2^16 cleanly (num_unit < den_unit <= 2^61) */
    while (num_unit > (1ULL << 46)) {
        num_unit >>= 1;
        den_unit >>= 1;
        if (den_unit == 0ULL) {
            return (uint32_t)PPI_Q16_ONE;
        }
    }
    uint64_t lam = (num_unit << PPI_Q16_SHIFT) / den_unit;
    if (lam > (uint64_t)PPI_Q16_ONE) {
        lam = (uint64_t)PPI_Q16_ONE;
    }
    return (uint32_t)lam;
}

ppi_q16_result_t ppi_q16_estimate_api(
    const int32_t *y_lab,
    const int32_t *f_lab,
    size_t n,
    const int32_t *f_unlab,
    size_t N
) {
    ppi_q16_result_t res;
    res.theta_q16 = 0;
    res.hw_q16 = 0;
    res.lo_q16 = 0;
    res.hi_q16 = 0;
    res.lambda_q16 = 0u;
    res.status = PPI_ERR_ARGS;

    if (!y_lab || !f_lab || !f_unlab || n < 2u || N < 2u ||
        n > PPI_Q16_MAX_N || N > PPI_Q16_MAX_N) {
        return res;
    }

    int64_t sum_y = 0, sum_fl = 0, sum_fu = 0;
    if (ppi_q16_sum_i64_api(y_lab, n, &sum_y) != PPI_OK ||
        ppi_q16_sum_i64_api(f_lab, n, &sum_fl) != PPI_OK ||
        ppi_q16_sum_i64_api(f_unlab, N, &sum_fu) != PPI_OK) {
        res.status = PPI_ERR_RANGE;
        return res;
    }

    int32_t mean_y  = (int32_t)(sum_y / (int64_t)n);
    int32_t mean_fl = (int32_t)(sum_fl / (int64_t)n);
    int32_t mean_fu = (int32_t)(sum_fu / (int64_t)N);

    int64_t cov_q24 = 0;
    uint64_t varf_q24 = 0;
    if (ppi_q16_moments_lab_api(y_lab, f_lab, n, mean_y, mean_fl, &cov_q24, &varf_q24) != PPI_OK) {
        res.status = PPI_ERR_RANGE;
        return res;
    }

    uint32_t lam_q16 = compute_lambda_q16(cov_q24, varf_q24, n, N);

    uint64_t ss_u_q24 = 0, ss_r_q24 = 0;
    if (ppi_q16_ss_hi_api(f_unlab, N, mean_fu, &ss_u_q24) != PPI_OK ||
        ppi_q16_resid_ss_hi_api(y_lab, f_lab, n, mean_y, mean_fl, lam_q16, &ss_r_q24) != PPI_OK) {
        res.status = PPI_ERR_RANGE;
        return res;
    }

    uint64_t denom_n = (uint64_t)n * (uint64_t)(n - 1u);
    uint64_t denom_N = (uint64_t)N * (uint64_t)(N - 1u);

    uint64_t v_r_q32 = ceil_scale256_div_u64(ss_r_q24, denom_n);
    uint64_t v_u_q32 = ceil_scale256_div_u64(ss_u_q24, denom_N);
    uint64_t v_u_lam2_q32 = mul_q16_ceil_u64(mul_q16_ceil_u64(v_u_q32, lam_q16), lam_q16);

    uint64_t v_tot_q32 = v_r_q32 + v_u_lam2_q32;
    uint64_t se_q16 = ppi_isqrt64_ceil_api(v_tot_q32);
    /* Conservative half-width (v1.1): ceil(z_0.975 * se_q16) + 4 LSB cushion
     * strictly dominates worst-case point-estimate truncation error (< 1 + 2*1 + 0.5 = 3.5 LSB,
     * Z3 PROOF_1C UNSAT; v1.0 used +2 LSB which was refuted on opposite-sign means by PROOF_1B). */
    uint64_t hw_u64 = ((se_q16 * PPI_Z975_CEIL_Q16 + 65535ULL) >> PPI_Q16_SHIFT) + 4ULL;

    int64_t delta_f = (int64_t)mean_fu - (int64_t)mean_fl;
    int64_t theta64 = (int64_t)mean_y + mul_q16_round_i64(delta_f, lam_q16);
    int64_t lo64 = theta64 - (int64_t)hw_u64;
    int64_t hi64 = theta64 + (int64_t)hw_u64;

    res.theta_q16  = (int32_t)theta64;
    res.hw_q16     = (int32_t)hw_u64;
    res.lo_q16     = (int32_t)lo64;
    res.hi_q16     = (int32_t)hi64;
    res.lambda_q16 = lam_q16;
    res.status     = PPI_OK;
    return res;
}
