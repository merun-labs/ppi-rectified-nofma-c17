/*
 * ppi_q16.h — Zero-FP Fixed-Point (Q16.16 / int64_t) Conservative PPI++ Estimator
 * Companion MIT artifact for ZND-28 (Merun Labs, R. Morbeck).
 *
 * Guarantees (machine-checked by verify_ppi_z3.py + ISA Gate v1.2):
 *   - ZERO floating-point, FMA, or EVEX instructions across the entire TU.
 *   - ZERO DIV instructions in all O(N) hot-path accumulators; scalar division
 *     confined strictly to O(1) finalization.
 *   - Fail-closed range & size guards: rejects n < 2, N < 2, n > 65536, N > 65536,
 *     |x_i| > 4096.0 (2^28), or centered |x_i - mean| > 1024.0 (2^26).
 *   - Conservative CI inclusion: using Steiner-centered ceiling magnitudes,
 *     exact overflow-free ceiling scaling, exact ceiling isqrt64, and ceiling
 *     z_0.975 (128449/65536) + 2 LSB point-rounding margin guarantees:
 *       [theta_exact - hw_exact, theta_exact + hw_exact] subset [lo_q16, hi_q16].
 */
#ifndef PPI_Q16_H
#define PPI_Q16_H

#include <stddef.h>
#include <stdint.h>

#define PPI_Q16_SHIFT      16
#define PPI_Q16_ONE        65536
#define PPI_Q16_MAX_N      65536u
#define PPI_Q16_MAX_ABS_X  268435456   /* 4096.0 in Q16.16 (2^28) */
#define PPI_Q16_MAX_DEV    67108864    /* 1024.0 in Q16.16 (2^26) */
#define PPI_Z975_CEIL_Q16  128449ULL   /* ceil(1.959963984540054 * 65536) */

#define PPI_OK             0
#define PPI_ERR_ARGS      (-1)
#define PPI_ERR_NONFINITE (-2)
#define PPI_ERR_RANGE     (-3)

typedef struct {
    int32_t  theta_q16;    /* PPI++ rectified point estimate in Q16.16 */
    int32_t  hw_q16;       /* Conservative 95% CI half-width in Q16.16 */
    int32_t  lo_q16;       /* Lower 95% CI bound in Q16.16 */
    int32_t  hi_q16;       /* Upper 95% CI bound in Q16.16 */
    uint32_t lambda_q16;   /* Clipped power-tuning weight in [0, 65536] */
    int      status;       /* PPI_OK (0) or negative fail-closed error code */
} ppi_q16_result_t;

/* Hot-path O(N) accumulators (exported in ppi_q16_tu.c: 0 FP / 0 FMA / 0 DIV / 0 CHK / 0 EVEX) */
int      ppi_q16_sum_i64_api(const int32_t *x, size_t n, int64_t *sum_out);
int      ppi_q16_moments_lab_api(const int32_t *y, const int32_t *f, size_t n,
                                 int32_t mean_y, int32_t mean_f,
                                 int64_t *cov_q24_out, uint64_t *varf_q24_out);
int      ppi_q16_ss_hi_api(const int32_t *x, size_t n, int32_t mean_x, uint64_t *ss_q24_out);
int      ppi_q16_resid_ss_hi_api(const int32_t *y, const int32_t *f, size_t n,
                                 int32_t mean_y, int32_t mean_f, uint32_t lam_q16,
                                 uint64_t *ss_q24_out);

/* Full end-to-end Zero-FP PPI++ estimator (0 FP / 0 FMA / 0 CHK / 0 EVEX) */
ppi_q16_result_t ppi_q16_estimate_api(
    const int32_t *y_lab,
    const int32_t *f_lab,
    size_t n,
    const int32_t *f_unlab,
    size_t N
);

/* Exact ceiling integer square root (0 FP / 0 FMA / 0 DIV / 0 CHK / 0 EVEX) */
uint64_t ppi_isqrt64_ceil_api(uint64_t v);

#endif /* PPI_Q16_H */
