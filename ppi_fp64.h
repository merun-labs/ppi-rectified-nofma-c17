/*
 * ppi_fp64.h — FMA-Free Two-Pass Centered FP64 PPI++ vs. Naive One-Pass Reference
 * Companion MIT artifact for ZND-28 (Merun Labs, R. Morbeck).
 */
#ifndef PPI_FP64_H
#define PPI_FP64_H

#include <math.h>
#include <stddef.h>
#include "ppi_q16.h"

/* Enforce IEEE 754 FMA contraction OFF (ZND-07 discipline):
 * MSVC: #pragma fp_contract(off) + /fp:precise
 * Clang: #pragma STDC FP_CONTRACT OFF
 * GCC: enforced via -ffp-contract=off in Makefile (GCC ignores STDC FP_CONTRACT). */
#if defined(_MSC_VER)
#pragma fp_contract(off)
#elif defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif

#define PPI_Z975_FP64 1.959963984540054

typedef struct {
    double theta;
    double hw;
    double lo;
    double hi;
    double lambda;
    int    status;
} ppi_fp64_result_t;

/* Safe FMA-free two-pass centered FP64 PPI++ with fail-closed isfinite & Var(f)=0 guards. */
static inline ppi_fp64_result_t ppi_fp64_safe(
    const double *y_lab,
    const double *f_lab,
    size_t n,
    const double *f_unlab,
    size_t N
) {
    ppi_fp64_result_t r = {0.0, 0.0, 0.0, 0.0, 0.0, PPI_ERR_ARGS};
    if (!y_lab || !f_lab || !f_unlab || n < 2u || N < 2u) {
        return r;
    }

    double sum_y = 0.0, sum_fl = 0.0, sum_fu = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (!isfinite(y_lab[i]) || !isfinite(f_lab[i])) {
            r.status = PPI_ERR_NONFINITE;
            return r;
        }
        sum_y  += y_lab[i];
        sum_fl += f_lab[i];
    }
    for (size_t j = 0; j < N; ++j) {
        if (!isfinite(f_unlab[j])) {
            r.status = PPI_ERR_NONFINITE;
            return r;
        }
        sum_fu += f_unlab[j];
    }

    double mean_y  = sum_y / (double)n;
    double mean_fl = sum_fl / (double)n;
    double mean_fu = sum_fu / (double)N;

    double cov_yf = 0.0, ss_fl = 0.0;
    for (size_t i = 0; i < n; ++i) {
        double dy = y_lab[i] - mean_y;
        double df = f_lab[i] - mean_fl;
        cov_yf += dy * df;
        ss_fl  += df * df;
    }

    double lam = 0.0;
    double var_fl = ss_fl / (double)(n - 1u);
    if (var_fl > 1e-30) {
        double cov_s = cov_yf / (double)(n - 1u);
        double denom = (1.0 + (double)n / (double)N) * var_fl;
        lam = cov_s / denom;
        if (lam < 0.0) lam = 0.0;
        if (lam > 1.0) lam = 1.0;
    }

    double ss_r = 0.0;
    for (size_t i = 0; i < n; ++i) {
        double dr = (y_lab[i] - mean_y) - lam * (f_lab[i] - mean_fl);
        ss_r += dr * dr;
    }

    double ss_fu = 0.0;
    for (size_t j = 0; j < N; ++j) {
        double df = f_unlab[j] - mean_fu;
        ss_fu += df * df;
    }

    double var_r  = ss_r / (double)(n - 1u);
    double var_fu = ss_fu / (double)(N - 1u);
    double v_tot  = var_r / (double)n + (lam * lam * var_fu) / (double)N;
    if (!isfinite(v_tot) || v_tot < 0.0) {
        r.status = PPI_ERR_NONFINITE;
        return r;
    }

    double theta = mean_y + lam * (mean_fu - mean_fl);
    double hw    = PPI_Z975_FP64 * sqrt(v_tot);
    r.theta  = theta;
    r.hw     = hw;
    r.lo     = theta - hw;
    r.hi     = theta + hw;
    r.lambda = lam;
    r.status = PPI_OK;
    return r;
}

/* Deliberately naive one-pass textbook FP64 PPI++ (no isfinite guard, catastrophic cancellation). */
static inline ppi_fp64_result_t ppi_fp64_naive_onepass(
    const double *y_lab,
    const double *f_lab,
    size_t n,
    const double *f_unlab,
    size_t N
) {
    ppi_fp64_result_t r = {0.0, 0.0, 0.0, 0.0, 0.0, PPI_OK};
    double sy = 0.0, sy2 = 0.0, sf = 0.0, sf2 = 0.0, syf = 0.0;
    for (size_t i = 0; i < n; ++i) {
        double y = y_lab[i], f = f_lab[i];
        sy  += y;
        sy2 += y * y;
        sf  += f;
        sf2 += f * f;
        syf += y * f;
    }
    double su = 0.0, su2 = 0.0;
    for (size_t j = 0; j < N; ++j) {
        double u = f_unlab[j];
        su  += u;
        su2 += u * u;
    }
    double dn = (double)n, dN = (double)N;
    double mean_y = sy / dn, mean_f = sf / dn, mean_u = su / dN;
    double var_y  = (sy2 - (sy * sy) / dn) / (dn - 1.0);
    double var_f  = (sf2 - (sf * sf) / dn) / (dn - 1.0);
    double cov_yf = (syf - (sy * sf) / dn) / (dn - 1.0);
    double var_u  = (su2 - (su * su) / dN) / (dN - 1.0);

    double lam = cov_yf / ((1.0 + dn / dN) * var_f);
    if (lam < 0.0) lam = 0.0;
    if (lam > 1.0) lam = 1.0;

    double var_r = var_y - 2.0 * lam * cov_yf + lam * lam * var_f;
    double v_tot = var_r / dn + (lam * lam * var_u) / dN;
    double theta = mean_y + lam * (mean_u - mean_f);
    double hw    = PPI_Z975_FP64 * sqrt(v_tot); /* yields NaN if v_tot < 0! */

    r.theta  = theta;
    r.hw     = hw;
    r.lo     = theta - hw;
    r.hi     = theta + hw;
    r.lambda = lam;
    return r;
}

#endif /* PPI_FP64_H */
