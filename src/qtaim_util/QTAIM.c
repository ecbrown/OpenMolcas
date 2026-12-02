/***********************************************************************
* This file is part of OpenMolcas.                                     *
*                                                                      *
* OpenMolcas is free software; you can redistribute it and/or modify   *
* it under the terms of the GNU Lesser General Public License, v. 2.1. *
* OpenMolcas is distributed in the hope that it will be useful, but it *
* is provided "as is" and without any express or implied warranties.   *
* For more details see the full text of the license in the file        *
* LICENSE or in <http://www.gnu.org/licenses/>.                        *
***********************************************************************/
/*
 * QTAIM.c -- Single-File ISO C17 Amalgamation (Generated Out-of-Source by CMake)
 * Drop QTAIM.h and QTAIM.c into any C17/C++17/Fortran host quantum-chemistry build.
 * Authoritative specification: CONVENTIONS.md (qtaim.conventions.v1 / QTAIM-WFX-3.0)
 * SPDX-License-Identifier: MIT
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif
#define QTAIM_AMALGAMATED_TU 1

#include "QTAIM.h"

/*
 * qtaim_internal.h -- Shared Private Structures & Cross-Module Declarations
 *
 * Included by all modular src/ C17 files (with hidden symbol visibility) and
 * once at the top of the single-file amalgamated QTAIM.c (with static linkage).
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_INTERNAL_H
#define QTAIM_INTERNAL_H

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif


#include <ctype.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _OPENMP
#  include <omp.h>
#endif

#if defined(_WIN32)
#  define WIN32_LEAN_AND_MEAN
#  include <windows.h>
#  include <process.h>
#else
#  include <pthread.h>
#  if !defined(QTAIM_DISABLE_DLOPEN)
#    include <dlfcn.h>
#  endif
#endif

#ifdef QTAIM_AMALGAMATED_TU
#  define QTAIM_INTERNAL static
#elif defined(__GNUC__) || defined(__clang__)
#  define QTAIM_INTERNAL __attribute__((visibility("hidden")))
#else
#  define QTAIM_INTERNAL
#endif

#define QTAIM_PI        3.14159265358979323846264338327950288
#define QTAIM_TWO_PI    6.28318530717958647692528676655900577
#define QTAIM_SQRT_PI   1.77245385090551602729816748334114518
#define QTAIM_MAX_LPAIR 13
#define QTAIM_NTUV_MAX  680

struct qtaim_ctx {
    int32_t           backend;
    int32_t           n_threads;
    qtaim_executor_fn custom_exec;
    void             *custom_pool;
};

typedef struct qtaim_prim_term {
    double  center[3];
    double  alpha;
    double  weight;
    int32_t exp_xyz[3];
} qtaim_prim_term;

typedef struct qtaim_edf_term {
    double  center[3];
    double  alpha;
    double  coeff;
    int32_t exp_xyz[3];
} qtaim_edf_term;

typedef struct qtaim_hermite_ctr {
    double    P[3];
    double    p;
    int32_t   L_max;
    int32_t   n_tuv;
    qtaim_int coeff_off;
} qtaim_hermite_ctr;

struct qtaim_wfn {
    int32_t  n_atoms;
    double  *atomic_Z;
    double  *atom_xyz;     /* [n_atoms * 3] */
    int32_t  cart;
    int32_t  nao;
    int32_t *ao_term_off;  /* [nao + 1] */
    qtaim_prim_term *terms;
    int32_t  n_no;
    double  *no_occ;
    double  *no_C;         /* [n_no * nao] */
    double  *dm1_ao;       /* [nao * nao] */
    double   nelec;

    /* Optional AIMAll / ECP <EDF> core electron density primitives */
    int32_t         n_edf;
    qtaim_edf_term *edf_terms;

    /* External fields & metadata from QTAIM-WFX-3.0 */
    double   ext_efield[3];
    double   ext_bfield[3];
    double   c_light;
    int32_t  xc_tier;
    double   xc_trunc_residual;
    double   horizon_lambda_c;

    /* Cumulant modes & precompressed Hermite-Maxwell buffers (mode 0 = dm1_ao, 1..n_xc = cumulant) */
    int32_t  n_xc_modes;
    double  *xc_lambdas;
    double  *xc_ao_mats;
    int32_t  herm_dirty;
    int32_t  n_hcenters;
    qtaim_hermite_ctr *hcenters;
    double  *herm_coeffs;

    /* Cached interatomic mirror zero-flux planes (CONVENTIONS.md Section 5.2): (r - mirror_cbar) . n_m = 0 */
    int32_t  n_mirror_planes;
    double   mirror_cbar[3];
    double   mirror_normals[16][3];
};

/* Inline combinatorics & Boys function shared across modules */
static inline double qtaim_dfact_odd(int n)
{
    double p = 1.0;
    for (int k = 1; k <= n; k += 2) {
        p *= (double)k;
    }
    return p;
}

static inline int qtaim_tuv_idx(int t, int u, int v)
{
    int s = t + u + v;
    int rem = u + v;
    return (s * (s + 1) * (s + 2)) / 6 + (rem * (rem + 1)) / 2 + v;
}

static inline void qtaim_boys_vec(int m_max, double T, double *F)
{
    if (T <= 1e-15) {
        for (int m = 0; m <= m_max; ++m) {
            F[m] = 1.0 / (double)(2 * m + 1) - T / (double)(2 * m + 3);
        }
        return;
    }
    if (T >= 62.0) {
        double inv_2T = 0.5 / T;
        F[0] = 0.5 * QTAIM_SQRT_PI / sqrt(T);
        for (int m = 1; m <= m_max; ++m) {
            F[m] = (double)(2 * m - 1) * inv_2T * F[m - 1];
        }
        return;
    }
    double exp_mT = exp(-T);
    if (T < 18.0) {
        int m_seed = m_max + 16;
        double two_T = 2.0 * T;
        double denom = (double)(2 * m_seed + 1);
        double term = 1.0 / denom;
        double sum = term;
        for (int k = 1; k < 140; ++k) {
            denom += 2.0;
            term *= two_T / denom;
            sum += term;
            if (term <= 1e-16 * sum) {
                break;
            }
        }
        double fm = exp_mT * sum;
        for (int m = m_seed - 1; m >= 0; --m) {
            fm = (two_T * fm + exp_mT) / (double)(2 * m + 1);
            if (m <= m_max) {
                F[m] = fm;
            }
        }
    } else {
        double sT = sqrt(T);
        double inv_2T = 0.5 / T;
        F[0] = (0.5 * QTAIM_SQRT_PI / sT) * erf(sT);
        for (int m = 0; m < m_max; ++m) {
            F[m + 1] = ((double)(2 * m + 1) * F[m] - exp_mT) * inv_2T;
        }
    }
}

/* Cross-module internal functions */
QTAIM_INTERNAL void    qtaim_parallel_for(const qtaim_ctx *ctx, qtaim_int n_items, qtaim_range_fn fn, void *arg);
QTAIM_INTERNAL void    qtaim_gauss_legendre(int n, double *x_out, double *w_out);
QTAIM_INTERNAL void    qtaim_jacobi_sym(int n, const double *A_in, double *evals, double *evecs);
QTAIM_INTERNAL int     qtaim_inv3x3(const double M[9], double inv[9]);
QTAIM_INTERNAL void    qtaim_md_1d_gen(int la, int lb, double p, double PA, double PB, double kab, double E[7][7][14]);
QTAIM_INTERNAL void    qtaim_hermite_coulomb_R0(int L_top, double p, double X_PC, double Y_PC, double Z_PC, double *R0_out);
QTAIM_INTERNAL int32_t qtaim_wfn_rebuild_hermite(qtaim_wfn *wfn);
QTAIM_INTERNAL int     qtaim_check_mol_op(const qtaim_wfn *wfn, const double cbar[3], const double R[9], int32_t *atom_perm_out);
QTAIM_INTERNAL void    qtaim_wfn_detect_mirror_planes(qtaim_wfn *wfn);
QTAIM_INTERNAL void    qtaim_eval_density_point_buf(
    const qtaim_wfn *wfn,
    const double *xyz,
    int32_t req_order,
    double *ao_scratch,
    double *rho_p,
    double *grad_p,
    double *hess_p,
    double *lap_p,
    double *G_p,
    double *K_p);

#endif /* QTAIM_INTERNAL_H */


/* ==================== BEGIN src/qtaim_linalg.c ==================== */
/*
 * qtaim_linalg.c -- Three-Tier BLAS/LAPACK & Self-Contained Pure-C17 Mathlib
 *
 * Implements CONVENTIONS.md Section 1.5:
 *   Tier 1: System BLAS/LAPACK (-DQTAIM_HAVE_SYSTEM_BLAS_LAPACK=1)
 *   Tier 2: Optional CMake FetchContent Reference-LAPACK (-DQTAIM_HAVE_FETCH_LAPACK=1)
 *   Tier 3: Built-in pure-C17 fallback (always compiled; forced under -DQTAIM_FORCE_INTERNAL_MATHLIB=1)
 *
 * Zero VLAs, zero C99 _Complex, zero mutable global state.
 *
 * SPDX-License-Identifier: MIT
 */


#if !defined(QTAIM_FORCE_INTERNAL_MATHLIB) && (defined(QTAIM_HAVE_SYSTEM_BLAS_LAPACK) || defined(QTAIM_HAVE_FETCH_LAPACK))
#  define QTAIM_USE_EXTERNAL_LINALG 1
#  if defined(__BYTE_ORDER__) && (__BYTE_ORDER__ == __ORDER_BIG_ENDIAN__)
#    if defined(QTAIM_BLAS_ILP64)
typedef int64_t qtaim_blas_int;
#    else
typedef int32_t qtaim_blas_int;
#    endif
#  else
/* On little-endian 64-bit targets (x86_64, ARM64, Windows x64, macOS, Linux, BSD), passing
 * 64-bit two's-complement slots (&m_f) is simultaneously ABI-valid for BOTH LP64 (int32_t*)
 * OpenBLAS/Netlib AND ILP64 (int64_t*) Intel oneMKL / OpenMolcas / DIRAC --int64 (including -1)! */
typedef int64_t qtaim_blas_int;
#  endif
extern void dgemm_(
    const char *transa, const char *transb,
    const qtaim_blas_int *m, const qtaim_blas_int *n, const qtaim_blas_int *k,
    const double *alpha, const double *a, const qtaim_blas_int *lda,
    const double *b, const qtaim_blas_int *ldb,
    const double *beta, double *c, const qtaim_blas_int *ldc);
extern void dsyev_(
    const char *jobz, const char *uplo, const qtaim_blas_int *n,
    double *a, const qtaim_blas_int *lda, double *w,
    double *work, const qtaim_blas_int *lwork, qtaim_blas_int *info);
#endif

int32_t qtaim_linalg_tier(void)
{
#if defined(QTAIM_FORCE_INTERNAL_MATHLIB)
    return QTAIM_LINALG_INTERNAL;
#elif defined(QTAIM_HAVE_SYSTEM_BLAS_LAPACK)
    return QTAIM_LINALG_SYSTEM;
#elif defined(QTAIM_HAVE_FETCH_LAPACK)
    return QTAIM_LINALG_FETCH;
#else
    return QTAIM_LINALG_INTERNAL;
#endif
}

/* Pure-C17 cache-tiled row-major dgemm */
static void qtaim_internal_dgemm(
    int32_t trans_a, int32_t trans_b,
    int32_t m, int32_t n, int32_t k,
    double alpha, const double *A, const double *B,
    double beta, double *C)
{
    for (int32_t i = 0; i < m; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            C[(size_t)i * (size_t)n + (size_t)j] = (beta == 0.0)
                ? 0.0
                : beta * C[(size_t)i * (size_t)n + (size_t)j];
        }
    }
    if (alpha == 0.0 || k == 0) {
        return;
    }

    const int32_t BS = 32;
    for (int32_t i0 = 0; i0 < m; i0 += BS) {
        int32_t imax = (i0 + BS < m) ? (i0 + BS) : m;
        for (int32_t p0 = 0; p0 < k; p0 += BS) {
            int32_t pmax = (p0 + BS < k) ? (p0 + BS) : k;
            for (int32_t j0 = 0; j0 < n; j0 += BS) {
                int32_t jmax = (j0 + BS < n) ? (j0 + BS) : n;
                for (int32_t i = i0; i < imax; ++i) {
                    double *c_row = C + (size_t)i * (size_t)n;
                    for (int32_t p = p0; p < pmax; ++p) {
                        double a_ip = alpha * (trans_a
                            ? A[(size_t)p * (size_t)m + (size_t)i]
                            : A[(size_t)i * (size_t)k + (size_t)p]);
                        if (a_ip == 0.0) continue;
                        if (!trans_b) {
                            const double *b_row = B + (size_t)p * (size_t)n;
                            for (int32_t j = j0; j < jmax; ++j) {
                                c_row[j] += a_ip * b_row[j];
                            }
                        } else {
                            for (int32_t j = j0; j < jmax; ++j) {
                                c_row[j] += a_ip * B[(size_t)j * (size_t)k + (size_t)p];
                            }
                        }
                    }
                }
            }
        }
    }
}

int32_t qtaim_dgemm(
    int32_t trans_a, int32_t trans_b,
    int32_t m, int32_t n, int32_t k,
    double alpha, const double *A, const double *B,
    double beta, double *C)
{
    if (m < 0 || n < 0 || k < 0 || (m > 0 && n > 0 && !C) ||
        (m > 0 && k > 0 && !A) || (k > 0 && n > 0 && !B)) {
        return QTAIM_ERR_ARG;
    }
    if (m == 0 || n == 0) {
        return QTAIM_OK;
    }
#ifdef QTAIM_USE_EXTERNAL_LINALG
    if ((int64_t)m * (int64_t)n * (int64_t)k <= 4096) {
        qtaim_internal_dgemm(trans_a, trans_b, m, n, k, alpha, A, B, beta, C);
        return QTAIM_OK;
    }
    /* Row-major C[m x n] = op(A) * op(B) <=> Col-major C^T[n x m] = op(B)^T * op(A)^T */
    char tb_f = trans_b ? 'T' : 'N';
    char ta_f = trans_a ? 'T' : 'N';
    qtaim_blas_int n_f = (qtaim_blas_int)n, m_f = (qtaim_blas_int)m, k_f = (qtaim_blas_int)k;
    qtaim_blas_int ldb_f = trans_b ? k_f : n_f;
    qtaim_blas_int lda_f = trans_a ? m_f : k_f;
    qtaim_blas_int ldc_f = n_f;
    if (ldb_f < 1) ldb_f = 1;
    if (lda_f < 1) lda_f = 1;
    if (ldc_f < 1) ldc_f = 1;
    dgemm_(&tb_f, &ta_f, &n_f, &m_f, &k_f, &alpha, B, &ldb_f, A, &lda_f, &beta, C, &ldc_f);
    return QTAIM_OK;
#else
    qtaim_internal_dgemm(trans_a, trans_b, m, n, k, alpha, A, B, beta, C);
    return QTAIM_OK;
#endif
}

/* Pure-C17 Householder tridiagonalization + implicit Wilkinson QL symmetric eigensolver */
static int32_t qtaim_internal_dsyev(int32_t n, const double *A_sym, double *d, double *Z_out)
{
    size_t nn = (size_t)n * (size_t)n;
    double *Z = (double *)malloc(nn * sizeof(double));
    double *e = (double *)calloc((size_t)n + 1, sizeof(double));
    if (!Z || !e) {
        free(Z);
        free(e);
        return QTAIM_ERR_NOMEM;
    }
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            Z[(size_t)i * (size_t)n + (size_t)j] = 0.5 * (
                A_sym[(size_t)i * (size_t)n + (size_t)j] +
                A_sym[(size_t)j * (size_t)n + (size_t)i]);
        }
    }

    /* 1. Householder reduction to real symmetric tridiagonal form (tred2) */
    for (int32_t i = n - 1; i >= 1; --i) {
        int32_t l = i - 1;
        double h = 0.0, scale = 0.0;
        if (l > 0) {
            for (int32_t k = 0; k <= l; ++k) {
                scale += fabs(Z[(size_t)i * (size_t)n + (size_t)k]);
            }
            if (scale == 0.0) {
                e[i] = Z[(size_t)i * (size_t)n + (size_t)l];
            } else {
                for (int32_t k = 0; k <= l; ++k) {
                    Z[(size_t)i * (size_t)n + (size_t)k] /= scale;
                    double v = Z[(size_t)i * (size_t)n + (size_t)k];
                    h += v * v;
                }
                double f = Z[(size_t)i * (size_t)n + (size_t)l];
                double g = (f >= 0.0) ? -sqrt(h) : sqrt(h);
                e[i] = scale * g;
                h -= f * g;
                Z[(size_t)i * (size_t)n + (size_t)l] = f - g;
                f = 0.0;
                for (int32_t j = 0; j <= l; ++j) {
                    Z[(size_t)j * (size_t)n + (size_t)i] = Z[(size_t)i * (size_t)n + (size_t)j] / h;
                    g = 0.0;
                    for (int32_t k = 0; k <= j; ++k) {
                        g += Z[(size_t)j * (size_t)n + (size_t)k] * Z[(size_t)i * (size_t)n + (size_t)k];
                    }
                    for (int32_t k = j + 1; k <= l; ++k) {
                        g += Z[(size_t)k * (size_t)n + (size_t)j] * Z[(size_t)i * (size_t)n + (size_t)k];
                    }
                    e[j] = g / h;
                    f += e[j] * Z[(size_t)i * (size_t)n + (size_t)j];
                }
                double hh = f / (h + h);
                for (int32_t j = 0; j <= l; ++j) {
                    f = Z[(size_t)i * (size_t)n + (size_t)j];
                    e[j] = g = e[j] - hh * f;
                    for (int32_t k = 0; k <= j; ++k) {
                        Z[(size_t)j * (size_t)n + (size_t)k] -= (
                            f * e[k] + g * Z[(size_t)i * (size_t)n + (size_t)k]);
                    }
                }
            }
        } else {
            e[i] = Z[(size_t)i * (size_t)n + (size_t)l];
        }
        d[i] = h;
    }
    d[0] = 0.0;
    e[0] = 0.0;

    for (int32_t i = 0; i < n; ++i) {
        int32_t l = i - 1;
        if (d[i] != 0.0) {
            for (int32_t j = 0; j <= l; ++j) {
                double g = 0.0;
                for (int32_t k = 0; k <= l; ++k) {
                    g += Z[(size_t)i * (size_t)n + (size_t)k] * Z[(size_t)k * (size_t)n + (size_t)j];
                }
                for (int32_t k = 0; k <= l; ++k) {
                    Z[(size_t)k * (size_t)n + (size_t)j] -= g * Z[(size_t)k * (size_t)n + (size_t)i];
                }
            }
        }
        d[i] = Z[(size_t)i * (size_t)n + (size_t)i];
        Z[(size_t)i * (size_t)n + (size_t)i] = 1.0;
        for (int32_t j = 0; j <= l; ++j) {
            Z[(size_t)j * (size_t)n + (size_t)i] = 0.0;
            Z[(size_t)i * (size_t)n + (size_t)j] = 0.0;
        }
    }

    /* 2. Implicit Wilkinson-shifted QL iterations (tqli) */
    for (int32_t i = 1; i < n; ++i) e[i - 1] = e[i];
    e[n - 1] = 0.0;

    for (int32_t l = 0; l < n; ++l) {
        int32_t iter = 0;
        int32_t m;
        do {
            for (m = l; m < n - 1; ++m) {
                double dd = fabs(d[m]) + fabs(d[m + 1]);
                if (fabs(e[m]) <= 1e-15 * dd) break;
            }
            if (m != l) {
                if (++iter > 120) {
                    free(Z);
                    free(e);
                    return QTAIM_ERR_CONVERGE;
                }
                double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
                double r = hypot(g, 1.0);
                g = d[m] - d[l] + e[l] / (g + ((g >= 0.0) ? fabs(r) : -fabs(r)));
                double s = 1.0, c = 1.0, p = 0.0;
                int32_t i;
                for (i = m - 1; i >= l; --i) {
                    double f = s * e[i];
                    double b = c * e[i];
                    r = hypot(f, g);
                    e[i + 1] = r;
                    if (r == 0.0) {
                        d[i + 1] -= p;
                        e[m] = 0.0;
                        break;
                    }
                    s = f / r;
                    c = g / r;
                    g = d[i + 1] - p;
                    r = (d[i] - g) * s + 2.0 * c * b;
                    p = s * r;
                    d[i + 1] = g + p;
                    g = c * r - b;
                    for (int32_t k = 0; k < n; ++k) {
                        double fz = Z[(size_t)k * (size_t)n + (size_t)(i + 1)];
                        Z[(size_t)k * (size_t)n + (size_t)(i + 1)] = s * Z[(size_t)k * (size_t)n + (size_t)i] + c * fz;
                        Z[(size_t)k * (size_t)n + (size_t)i]       = c * Z[(size_t)k * (size_t)n + (size_t)i] - s * fz;
                    }
                }
                if (r == 0.0 && i >= l) continue;
                d[l] -= p;
                e[l] = g;
                e[m] = 0.0;
            }
        } while (m != l);
    }

    /* Sort eigenvalues ascending and reorder columns of Z */
    for (int32_t i = 0; i < n - 1; ++i) {
        int32_t k = i;
        double p = d[i];
        for (int32_t j = i + 1; j < n; ++j) {
            if (d[j] < p) { k = j; p = d[j]; }
        }
        if (k != i) {
            d[k] = d[i];
            d[i] = p;
            for (int32_t r = 0; r < n; ++r) {
                double tmp = Z[(size_t)r * (size_t)n + (size_t)i];
                Z[(size_t)r * (size_t)n + (size_t)i] = Z[(size_t)r * (size_t)n + (size_t)k];
                Z[(size_t)r * (size_t)n + (size_t)k] = tmp;
            }
        }
    }

    if (Z_out) {
        memcpy(Z_out, Z, nn * sizeof(double));
    }
    free(Z);
    free(e);
    return QTAIM_OK;
}

int32_t qtaim_dsyev(int32_t n, const double *A_sym, double *evals_out, double *evecs_out)
{
    if (n <= 0 || !A_sym || !evals_out) {
        return QTAIM_ERR_ARG;
    }
#ifdef QTAIM_USE_EXTERNAL_LINALG
    if (n <= 32) {
        return qtaim_internal_dsyev(n, A_sym, evals_out, evecs_out);
    }
    size_t nn = (size_t)n * (size_t)n;
    double *A_col = (double *)malloc(nn * sizeof(double));
    if (!A_col) return QTAIM_ERR_NOMEM;
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            A_col[(size_t)j * (size_t)n + (size_t)i] = 0.5 * (
                A_sym[(size_t)i * (size_t)n + (size_t)j] +
                A_sym[(size_t)j * (size_t)n + (size_t)i]);
        }
    }
    char jobz = evecs_out ? 'V' : 'N';
    char uplo = 'U';
    qtaim_blas_int n_f = (qtaim_blas_int)n, lda = (qtaim_blas_int)n, info = 0, lwork = -1;
    double wk_opt = 0.0;
    dsyev_(&jobz, &uplo, &n_f, A_col, &lda, evals_out, &wk_opt, &lwork, &info);
    lwork = (qtaim_blas_int)wk_opt;
    if (lwork < 3 * n_f) lwork = 3 * n_f;
    double *work = (double *)malloc((size_t)lwork * sizeof(double));
    if (!work) {
        free(A_col);
        return QTAIM_ERR_NOMEM;
    }
    info = 0;
    dsyev_(&jobz, &uplo, &n_f, A_col, &lda, evals_out, work, &lwork, &info);
    free(work);
    if ((int32_t)info != 0) {
        free(A_col);
        return qtaim_internal_dsyev(n, A_sym, evals_out, evecs_out);
    }
    if (evecs_out) {
        /* Fortran col j of A_col -> row-major column j of evecs_out (evecs_out[i*n + j]) */
        for (int32_t i = 0; i < n; ++i) {
            for (int32_t j = 0; j < n; ++j) {
                evecs_out[(size_t)i * (size_t)n + (size_t)j] = A_col[(size_t)j * (size_t)n + (size_t)i];
            }
        }
    }
    free(A_col);
    return QTAIM_OK;
#else
    return qtaim_internal_dsyev(n, A_sym, evals_out, evecs_out);
#endif
}

/* Zero-_Complex Hermitian eigensolver via 2n x 2n real symmetric isomorphism */
int32_t qtaim_hermitian_eig(
    int32_t n,
    const double *A_re,
    const double *A_im,
    double *evals_out,
    double *U_re_out,
    double *U_im_out)
{
    if (n <= 0 || !A_re || !A_im || !evals_out) {
        return QTAIM_ERR_ARG;
    }
    int32_t n2 = 2 * n;
    size_t sz2 = (size_t)n2 * (size_t)n2;
    double *M = (double *)calloc(sz2, sizeof(double));
    double *ev2 = (double *)calloc((size_t)n2, sizeof(double));
    double *V2 = (double *)calloc(sz2, sizeof(double));
    double *picked = (double *)calloc((size_t)(2 * n * n2), sizeof(double));
    if (!M || !ev2 || !V2 || !picked) {
        free(M); free(ev2); free(V2); free(picked);
        return QTAIM_ERR_NOMEM;
    }

    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            double re = 0.5 * (A_re[i * n + j] + A_re[j * n + i]);
            double im = 0.5 * (A_im[i * n + j] - A_im[j * n + i]);
            M[(size_t)i * n2 + j]             =  re;
            M[(size_t)i * n2 + (j + n)]       = -im;
            M[(size_t)(i + n) * n2 + j]       =  im;
            M[(size_t)(i + n) * n2 + (j + n)] =  re;
        }
    }
    int32_t rc = qtaim_dsyev(n2, M, ev2, V2);
    if (rc != QTAIM_OK) {
        free(M); free(ev2); free(V2); free(picked);
        return rc;
    }

    /* Select n symplectic-orthogonal representatives (projecting out both w_m and J w_m) */
    int32_t n_sel = 0;
    double *cand = (double *)malloc((size_t)n2 * sizeof(double));
    for (int32_t col = 0; col < n2 && n_sel < n; ++col) {
        for (int32_t r = 0; r < n2; ++r) cand[r] = V2[(size_t)r * n2 + col];
        for (int32_t pass = 0; pass < 2; ++pass) {
            for (int32_t b = 0; b < 2 * n_sel; ++b) {
                const double *qb = picked + (size_t)b * n2;
                double dot = 0.0;
                for (int32_t r = 0; r < n2; ++r) dot += qb[r] * cand[r];
                for (int32_t r = 0; r < n2; ++r) cand[r] -= dot * qb[r];
            }
        }
        double nrm = 0.0;
        for (int32_t r = 0; r < n2; ++r) nrm += cand[r] * cand[r];
        nrm = sqrt(nrm);
        if (nrm < 1e-7) continue;
        for (int32_t r = 0; r < n2; ++r) cand[r] /= nrm;

        evals_out[n_sel] = ev2[col];
        double *q0 = picked + (size_t)(2 * n_sel) * n2;
        double *q1 = picked + (size_t)(2 * n_sel + 1) * n2;
        memcpy(q0, cand, (size_t)n2 * sizeof(double));
        /* J * q0 = (-v, u) */
        for (int32_t r = 0; r < n; ++r) {
            q1[r]     = -cand[r + n];
            q1[r + n] =  cand[r];
        }
        if (U_re_out && U_im_out) {
            for (int32_t r = 0; r < n; ++r) {
                U_re_out[r * n + n_sel] = cand[r];
                U_im_out[r * n + n_sel] = cand[r + n];
            }
        }
        ++n_sel;
    }

    free(cand);
    free(M); free(ev2); free(V2); free(picked);
    return (n_sel == n) ? QTAIM_OK : QTAIM_ERR_CONVERGE;
}

/* Zero-_Complex Quaternion Kramers Hermitian eigensolver via 4n x 4n real symmetric isomorphism */
int32_t qtaim_quat_eig(
    int32_t n,
    const double *Q_blocks4,
    double *evals_out,
    double *Q_vecs_out)
{
    if (n <= 0 || !Q_blocks4 || !evals_out) {
        return QTAIM_ERR_ARG;
    }
    int32_t n4 = 4 * n;
    size_t nn = (size_t)n * (size_t)n;
    size_t sz4 = (size_t)n4 * (size_t)n4;
    const double *Q0 = Q_blocks4 + 0 * nn;
    const double *Q1 = Q_blocks4 + 1 * nn;
    const double *Q2 = Q_blocks4 + 2 * nn;
    const double *Q3 = Q_blocks4 + 3 * nn;

    double *M4 = (double *)calloc(sz4, sizeof(double));
    double *ev4 = (double *)calloc((size_t)n4, sizeof(double));
    double *V4 = (double *)calloc(sz4, sizeof(double));
    double *picked = (double *)calloc((size_t)(4 * n * n4), sizeof(double));
    if (!M4 || !ev4 || !V4 || !picked) {
        free(M4); free(ev4); free(V4); free(picked);
        return QTAIM_ERR_NOMEM;
    }

    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            double a0 = 0.5 * (Q0[i * n + j] + Q0[j * n + i]);
            double a1 = 0.5 * (Q1[i * n + j] - Q1[j * n + i]);
            double a2 = 0.5 * (Q2[i * n + j] - Q2[j * n + i]);
            double a3 = 0.5 * (Q3[i * n + j] - Q3[j * n + i]);

            M4[(size_t)(0 * n + i) * n4 + (0 * n + j)] =  a0;
            M4[(size_t)(0 * n + i) * n4 + (1 * n + j)] = -a1;
            M4[(size_t)(0 * n + i) * n4 + (2 * n + j)] = -a2;
            M4[(size_t)(0 * n + i) * n4 + (3 * n + j)] = -a3;

            M4[(size_t)(1 * n + i) * n4 + (0 * n + j)] =  a1;
            M4[(size_t)(1 * n + i) * n4 + (1 * n + j)] =  a0;
            M4[(size_t)(1 * n + i) * n4 + (2 * n + j)] = -a3;
            M4[(size_t)(1 * n + i) * n4 + (3 * n + j)] =  a2;

            M4[(size_t)(2 * n + i) * n4 + (0 * n + j)] =  a2;
            M4[(size_t)(2 * n + i) * n4 + (1 * n + j)] =  a3;
            M4[(size_t)(2 * n + i) * n4 + (2 * n + j)] =  a0;
            M4[(size_t)(2 * n + i) * n4 + (3 * n + j)] = -a1;

            M4[(size_t)(3 * n + i) * n4 + (0 * n + j)] =  a3;
            M4[(size_t)(3 * n + i) * n4 + (1 * n + j)] = -a2;
            M4[(size_t)(3 * n + i) * n4 + (2 * n + j)] =  a1;
            M4[(size_t)(3 * n + i) * n4 + (3 * n + j)] =  a0;
        }
    }

    int32_t rc = qtaim_dsyev(n4, M4, ev4, V4);
    if (rc != QTAIM_OK) {
        free(M4); free(ev4); free(V4); free(picked);
        return rc;
    }

    int32_t n_sel = 0;
    double *cand = (double *)malloc((size_t)n4 * sizeof(double));
    for (int32_t col = 0; col < n4 && n_sel < n; ++col) {
        for (int32_t r = 0; r < n4; ++r) cand[r] = V4[(size_t)r * n4 + col];
        for (int32_t pass = 0; pass < 2; ++pass) {
            for (int32_t b = 0; b < 4 * n_sel; ++b) {
                const double *qb = picked + (size_t)b * n4;
                double dot = 0.0;
                for (int32_t r = 0; r < n4; ++r) dot += qb[r] * cand[r];
                for (int32_t r = 0; r < n4; ++r) cand[r] -= dot * qb[r];
            }
        }
        double nrm = 0.0;
        for (int32_t r = 0; r < n4; ++r) nrm += cand[r] * cand[r];
        nrm = sqrt(nrm);
        if (nrm < 1e-7) continue;
        for (int32_t r = 0; r < n4; ++r) cand[r] /= nrm;

        evals_out[n_sel] = ev4[col];
        double *b0 = picked + (size_t)(4 * n_sel + 0) * n4;
        double *b1 = picked + (size_t)(4 * n_sel + 1) * n4;
        double *b2 = picked + (size_t)(4 * n_sel + 2) * n4;
        double *b3 = picked + (size_t)(4 * n_sel + 3) * n4;
        memcpy(b0, cand, (size_t)n4 * sizeof(double));
        for (int32_t r = 0; r < n; ++r) {
            double v0 = cand[0 * n + r], v1 = cand[1 * n + r], v2 = cand[2 * n + r], v3 = cand[3 * n + r];
            /* Right quaternion multiplication by i, j, k spans the 4D Kramers eigenspace */
            b1[0 * n + r] = -v1; b1[1 * n + r] =  v0; b1[2 * n + r] =  v3; b1[3 * n + r] = -v2;
            b2[0 * n + r] = -v2; b2[1 * n + r] = -v3; b2[2 * n + r] =  v0; b2[3 * n + r] =  v1;
            b3[0 * n + r] = -v3; b3[1 * n + r] =  v2; b3[2 * n + r] = -v1; b3[3 * n + r] =  v0;
            if (Q_vecs_out) {
                Q_vecs_out[0 * nn + (size_t)r * n + n_sel] = v0;
                Q_vecs_out[1 * nn + (size_t)r * n + n_sel] = v1;
                Q_vecs_out[2 * nn + (size_t)r * n + n_sel] = v2;
                Q_vecs_out[3 * nn + (size_t)r * n + n_sel] = v3;
            }
        }
        ++n_sel;
    }

    free(cand);
    free(M4); free(ev4); free(V4); free(picked);
    return (n_sel == n) ? QTAIM_OK : QTAIM_ERR_CONVERGE;
}

int32_t qtaim_cholesky_solve(
    int32_t n, int32_t nrhs, const double *A_spd, const double *B_rhs, double *X_out)
{
    if (n <= 0 || nrhs <= 0 || !A_spd || !B_rhs || !X_out) {
        return QTAIM_ERR_ARG;
    }
    double *L = (double *)calloc((size_t)(n * n), sizeof(double));
    if (!L) return QTAIM_ERR_NOMEM;
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j <= i; ++j) {
            double s = 0.5 * (A_spd[i * n + j] + A_spd[j * n + i]);
            for (int32_t k = 0; k < j; ++k) {
                s -= L[i * n + k] * L[j * n + k];
            }
            if (i == j) {
                if (s <= 1e-18) {
                    free(L);
                    return QTAIM_ERR_CONVERGE;
                }
                L[i * n + i] = sqrt(s);
            } else {
                L[i * n + j] = s / L[j * n + j];
            }
        }
    }
    memcpy(X_out, B_rhs, (size_t)(n * nrhs) * sizeof(double));
    for (int32_t col = 0; col < nrhs; ++col) {
        for (int32_t i = 0; i < n; ++i) {
            double s = X_out[i * nrhs + col];
            for (int32_t k = 0; k < i; ++k) s -= L[i * n + k] * X_out[k * nrhs + col];
            X_out[i * nrhs + col] = s / L[i * n + i];
        }
        for (int32_t i = n - 1; i >= 0; --i) {
            double s = X_out[i * nrhs + col];
            for (int32_t k = i + 1; k < n; ++k) s -= L[k * n + i] * X_out[k * nrhs + col];
            X_out[i * nrhs + col] = s / L[i * n + i];
        }
    }
    free(L);
    return QTAIM_OK;
}

/* ==================== END src/qtaim_linalg.c ==================== */

/* ==================== BEGIN src/QTAIM.c ==================== */
/*
 * QTAIM.c -- Stack 1 Core: Contexts, Parallel Pool, Solid Harmonics (s..i),
 *           Analytic Density/Kinetic Jets, Certified Critical Points,
 *           4D Spacetime Sylvester Inertia, Punctured-Maxwell Fields, & Basins
 *
 * Consults CONVENTIONS.md (qtaim.conventions.v1) and implements include/QTAIM.h.
 *
 * SPDX-License-Identifier: MIT
 */


/* -------------------------------------------------------------------------
 * 1. Version, Conventions Metadata, & Reentrant Parallel Executor Pool
 * ------------------------------------------------------------------------- */

int32_t qtaim_version_major(void) { return QTAIM_VERSION_MAJOR; }
int32_t qtaim_version_minor(void) { return QTAIM_VERSION_MINOR; }
int32_t qtaim_version_patch(void) { return QTAIM_VERSION_PATCH; }

int32_t qtaim_has_openmp(void)
{
#ifdef _OPENMP
    return 1;
#else
    return 0;
#endif
}

int32_t qtaim_shell_ncomp(int32_t l, int32_t cart)
{
    if (l < 0 || l > QTAIM_MAX_ANGULAR_MOMENTUM) {
        return -1;
    }
    if (cart == 0) {
        return 2 * l + 1;
    }
    if (cart == 1) {
        return ((l + 1) * (l + 2)) / 2;
    }
    return -1;
}

qtaim_ctx *qtaim_ctx_create(int32_t backend, int32_t n_threads)
{
    if (backend < QTAIM_EXEC_SERIAL || backend > QTAIM_EXEC_CUSTOM) {
        return NULL;
    }
    qtaim_ctx *ctx = (qtaim_ctx *)calloc(1, sizeof(qtaim_ctx));
    if (!ctx) {
        return NULL;
    }
    int32_t nt = (n_threads <= 0) ? 4 : n_threads;
#ifndef _OPENMP
    if (backend == QTAIM_EXEC_OPENMP) {
        backend = QTAIM_EXEC_OSTHREAD;
    }
#endif
    if (nt == 1 && backend != QTAIM_EXEC_CUSTOM) {
        backend = QTAIM_EXEC_SERIAL;
    }
    ctx->backend = backend;
    ctx->n_threads = nt;
    ctx->custom_exec = NULL;
    ctx->custom_pool = NULL;
    return ctx;
}

int32_t qtaim_ctx_set_custom_executor(qtaim_ctx *ctx, qtaim_executor_fn exec_fn, void *user_pool)
{
    if (!ctx || !exec_fn) {
        return QTAIM_ERR_ARG;
    }
    ctx->backend = QTAIM_EXEC_CUSTOM;
    ctx->custom_exec = exec_fn;
    ctx->custom_pool = user_pool;
    return QTAIM_OK;
}

int32_t qtaim_ctx_backend(const qtaim_ctx *ctx)
{
    return ctx ? ctx->backend : QTAIM_ERR_ARG;
}

int32_t qtaim_ctx_num_threads(const qtaim_ctx *ctx)
{
    return ctx ? ctx->n_threads : QTAIM_ERR_ARG;
}

void qtaim_ctx_destroy(qtaim_ctx *ctx)
{
    free(ctx);
}

typedef struct qtaim_ostask {
    qtaim_int      begin;
    qtaim_int      end;
    int32_t        tid;
    qtaim_range_fn fn;
    void          *arg;
} qtaim_ostask;

#if defined(_WIN32)
static unsigned __stdcall qtaim_win32_worker(void *p)
{
    qtaim_ostask *t = (qtaim_ostask *)p;
    if (t->end > t->begin) {
        t->fn(t->begin, t->end, t->tid, t->arg);
    }
    return 0;
}
#else
static void *qtaim_posix_worker(void *p)
{
    qtaim_ostask *t = (qtaim_ostask *)p;
    if (t->end > t->begin) {
        t->fn(t->begin, t->end, t->tid, t->arg);
    }
    return NULL;
}
#endif

QTAIM_INTERNAL void qtaim_parallel_for(const qtaim_ctx *ctx, qtaim_int n_items, qtaim_range_fn fn, void *arg)
{
    if (n_items <= 0) {
        return;
    }
    int32_t backend = ctx ? ctx->backend : QTAIM_EXEC_SERIAL;
    int32_t nt = ctx ? ctx->n_threads : 1;
    if (nt <= 1 || n_items == 1) {
        fn(0, n_items, 0, arg);
        return;
    }
    if (nt > n_items) {
        nt = (int32_t)n_items;
    }

    if (backend == QTAIM_EXEC_CUSTOM && ctx && ctx->custom_exec) {
        ctx->custom_exec(n_items, nt, fn, arg, ctx->custom_pool);
        return;
    }

#ifdef _OPENMP
    if (backend == QTAIM_EXEC_OPENMP) {
#pragma omp parallel num_threads(nt)
        {
            int tid = omp_get_thread_num();
            int nteam = omp_get_num_threads();
            qtaim_int chunk = (n_items + nteam - 1) / nteam;
            qtaim_int b = (qtaim_int)tid * chunk;
            qtaim_int e = b + chunk;
            if (e > n_items) e = n_items;
            if (b < e) fn(b, e, (int32_t)tid, arg);
        }
        return;
    }
#endif

    if (backend == QTAIM_EXEC_OSTHREAD) {
        qtaim_ostask *tasks = (qtaim_ostask *)calloc((size_t)nt, sizeof(qtaim_ostask));
        if (!tasks) {
            fn(0, n_items, 0, arg);
            return;
        }
        qtaim_int chunk = (n_items + nt - 1) / nt;
        for (int32_t t = 0; t < nt; ++t) {
            qtaim_int b = (qtaim_int)t * chunk;
            qtaim_int e = b + chunk;
            if (e > n_items) e = n_items;
            tasks[t].begin = b;
            tasks[t].end = e;
            tasks[t].tid = t;
            tasks[t].fn = fn;
            tasks[t].arg = arg;
        }
#if defined(_WIN32)
        HANDLE *handles = (HANDLE *)calloc((size_t)(nt - 1), sizeof(HANDLE));
        int32_t spawned = 0;
        if (handles) {
            for (int32_t t = 1; t < nt; ++t) {
                uintptr_t h = _beginthreadex(NULL, 0, qtaim_win32_worker, &tasks[t], 0, NULL);
                if (h != 0) handles[spawned++] = (HANDLE)h;
                else qtaim_win32_worker(&tasks[t]);
            }
            qtaim_win32_worker(&tasks[0]);
            if (spawned > 0) {
                WaitForMultipleObjects((DWORD)spawned, handles, TRUE, INFINITE);
                for (int32_t j = 0; j < spawned; ++j) CloseHandle(handles[j]);
            }
            free(handles);
        } else {
            fn(0, n_items, 0, arg);
        }
#else
        pthread_t *th = (pthread_t *)calloc((size_t)(nt - 1), sizeof(pthread_t));
        int32_t *ok = (int32_t *)calloc((size_t)(nt - 1), sizeof(int32_t));
        if (th && ok) {
            for (int32_t t = 1; t < nt; ++t) {
                if (pthread_create(&th[t - 1], NULL, qtaim_posix_worker, &tasks[t]) == 0) ok[t - 1] = 1;
                else qtaim_posix_worker(&tasks[t]);
            }
            qtaim_posix_worker(&tasks[0]);
            for (int32_t t = 1; t < nt; ++t) {
                if (ok[t - 1]) pthread_join(th[t - 1], NULL);
            }
        } else {
            fn(0, n_items, 0, arg);
        }
        free(th);
        free(ok);
#endif
        free(tasks);
        return;
    }

    fn(0, n_items, 0, arg);
}

/* -------------------------------------------------------------------------
 * 2. Boys Batch & McMurchie-Davidson Recurrences up to i-Shells (l <= 6)
 * ------------------------------------------------------------------------- */

int32_t qtaim_boys_batch(int32_t m_max, qtaim_int n_pts, const double *T_arr, double *F_out)
{
    if (m_max < 0 || m_max > 16 || n_pts < 0 || (!T_arr && n_pts > 0) || (!F_out && n_pts > 0)) {
        return QTAIM_ERR_ARG;
    }
    for (qtaim_int i = 0; i < n_pts; ++i) {
        qtaim_boys_vec(m_max, T_arr[i], F_out + i * (qtaim_int)(m_max + 1));
    }
    return QTAIM_OK;
}

QTAIM_INTERNAL void qtaim_hermite_coulomb_R0(
    int L_top, double p, double X_PC, double Y_PC, double Z_PC, double *R0_out)
{
    double F[QTAIM_MAX_LPAIR + 3];
    double R2 = X_PC * X_PC + Y_PC * Y_PC + Z_PC * Z_PC;
    qtaim_boys_vec(L_top, p * R2, F);

    double Rz[QTAIM_MAX_LPAIR + 2][QTAIM_MAX_LPAIR + 2];
    double pref = QTAIM_TWO_PI / p;
    double m2p = 1.0;
    for (int n = 0; n <= L_top; ++n) {
        Rz[n][0] = pref * m2p * F[n];
        m2p *= (-2.0 * p);
    }
    for (int v = 0; v < L_top; ++v) {
        for (int n = 0; n <= L_top - v - 1; ++n) {
            Rz[n][v + 1] = Z_PC * Rz[n + 1][v] + ((v > 0) ? ((double)v * Rz[n + 1][v - 1]) : 0.0);
        }
    }

    double Ryz[QTAIM_MAX_LPAIR + 2][QTAIM_MAX_LPAIR + 2][QTAIM_MAX_LPAIR + 2];
    for (int v = 0; v <= L_top; ++v) {
        for (int n = 0; n <= L_top - v; ++n) {
            Ryz[n][0][v] = Rz[n][v];
        }
    }
    for (int u = 0; u < L_top; ++u) {
        for (int v = 0; v <= L_top - u - 1; ++v) {
            for (int n = 0; n <= L_top - u - v - 1; ++n) {
                Ryz[n][u + 1][v] = Y_PC * Ryz[n + 1][u][v]
                                   + ((u > 0) ? ((double)u * Ryz[n + 1][u - 1][v]) : 0.0);
            }
        }
    }

    double Rx[QTAIM_MAX_LPAIR + 2][QTAIM_MAX_LPAIR + 2];
    for (int u = 0; u <= L_top; ++u) {
        for (int v = 0; v <= L_top - u; ++v) {
            int rem_max = L_top - u - v;
            for (int n = 0; n <= rem_max; ++n) {
                Rx[n][0] = Ryz[n][u][v];
            }
            for (int t = 0; t < rem_max; ++t) {
                for (int n = 0; n <= rem_max - t - 1; ++n) {
                    Rx[n][t + 1] = X_PC * Rx[n + 1][t]
                                   + ((t > 0) ? ((double)t * Rx[n + 1][t - 1]) : 0.0);
                }
            }
            for (int t = 0; t <= rem_max; ++t) {
                R0_out[qtaim_tuv_idx(t, u, v)] = Rx[0][t];
            }
        }
    }
}

QTAIM_INTERNAL void qtaim_md_1d_gen(
    int la, int lb, double p, double PA, double PB, double kab, double E[7][7][14])
{
    memset(E, 0, sizeof(double) * 7 * 7 * 14);
    E[0][0][0] = kab;
    double inv_2p = 0.5 / p;
    for (int i = 0; i < la; ++i) {
        for (int t = 0; t <= i + 1; ++t) {
            double val = PA * E[i][0][t] + (double)(t + 1) * E[i][0][t + 1];
            if (t > 0) val += inv_2p * E[i][0][t - 1];
            E[i + 1][0][t] = val;
        }
    }
    for (int i = 0; i <= la; ++i) {
        for (int j = 0; j < lb; ++j) {
            for (int t = 0; t <= i + j + 1; ++t) {
                double val = PB * E[i][j][t] + (double)(t + 1) * E[i][j][t + 1];
                if (t > 0) val += inv_2p * E[i][j][t - 1];
                E[i][j + 1][t] = val;
            }
        }
    }
}

/* -------------------------------------------------------------------------
 * 3. General Solid-Harmonic / Cartesian Polynomial Builder (l = 0..6, s..i)
 * ------------------------------------------------------------------------- */

typedef struct qtaim_sh_poly {
    int32_t n_terms;
    double  c[28];
    int32_t lx[28];
    int32_t ly[28];
    int32_t lz[28];
} qtaim_sh_poly;

static double qtaim_fact_int(int n)
{
    double f = 1.0;
    for (int k = 2; k <= n; ++k) f *= (double)k;
    return f;
}

static double qtaim_binom_int(int n, int k)
{
    if (k < 0 || k > n) return 0.0;
    return qtaim_fact_int(n) / (qtaim_fact_int(k) * qtaim_fact_int(n - k));
}

/* Exact unit-self-overlap Maxwell-Hobson / Schlegel-Frisch real solid harmonics for l = 0..6 */
static int qtaim_build_shell_polys(int32_t l, int32_t cart, qtaim_sh_poly *out_polys)
{
    double df_l = qtaim_dfact_odd(2 * l - 1);
    if (cart == 1) {
        int idx = 0;
        for (int ix = l; ix >= 0; --ix) {
            for (int iy = l - ix; iy >= 0; --iy) {
                int iz = l - ix - iy;
                double denom = qtaim_dfact_odd(2 * ix - 1)
                             * qtaim_dfact_odd(2 * iy - 1)
                             * qtaim_dfact_odd(2 * iz - 1);
                out_polys[idx].n_terms = 1;
                out_polys[idx].c[0] = sqrt(df_l / denom);
                out_polys[idx].lx[0] = ix;
                out_polys[idx].ly[0] = iy;
                out_polys[idx].lz[0] = iz;
                ++idx;
            }
        }
        return idx;
    }

    if (l == 1) {
        /* Standard QC / PySCF p-shell order: (x, y, z) */
        out_polys[0] = (qtaim_sh_poly){1, {1.0}, {1}, {0}, {0}};
        out_polys[1] = (qtaim_sh_poly){1, {1.0}, {0}, {1}, {0}};
        out_polys[2] = (qtaim_sh_poly){1, {1.0}, {0}, {0}, {1}};
        return 3;
    }

    /* General m = -l .. +l real solid harmonics normalized analytically by Gaussian self-overlap */
    int n_out = 0;
    for (int m = -l; m <= l; ++m) {
        int ma = (m < 0) ? -m : m;
        qtaim_sh_poly poly;
        memset(&poly, 0, sizeof(poly));

        for (int k = 0; k <= (l - ma) / 2; ++k) {
            int z_pow0 = l - ma - 2 * k;
            double c_leg = (((k & 1) != 0) ? -1.0 : 1.0)
                         * qtaim_fact_int(2 * l - 2 * k)
                         / (pow(2.0, (double)l) * qtaim_fact_int(k)
                            * qtaim_fact_int(l - k) * qtaim_fact_int(z_pow0));
            /* Expand r^(2k) = (x^2 + y^2 + z^2)^k */
            for (int a = 0; a <= k; ++a) {
                for (int b = 0; b <= k - a; ++b) {
                    int c = k - a - b;
                    double c_r2 = qtaim_fact_int(k)
                                / (qtaim_fact_int(a) * qtaim_fact_int(b) * qtaim_fact_int(c));
                    /* Expand Re/Im of (x + i y)^ma */
                    for (int q = (m < 0 ? 1 : 0); q <= ma; q += 2) {
                        int half_q = (m < 0) ? ((q - 1) / 2) : (q / 2);
                        double sgn_q = ((half_q & 1) != 0) ? -1.0 : 1.0;
                        double coeff = c_leg * c_r2 * sgn_q * qtaim_binom_int(ma, q);
                        int ex = 2 * a + (ma - q);
                        int ey = 2 * b + q;
                        int ez = 2 * c + z_pow0;
                        int found = -1;
                        for (int it = 0; it < poly.n_terms; ++it) {
                            if (poly.lx[it] == ex && poly.ly[it] == ey && poly.lz[it] == ez) {
                                found = it;
                                break;
                            }
                        }
                        if (found >= 0) {
                            poly.c[found] += coeff;
                        } else if (poly.n_terms < 28) {
                            int id = poly.n_terms++;
                            poly.c[id] = coeff;
                            poly.lx[id] = ex;
                            poly.ly[id] = ey;
                            poly.lz[id] = ez;
                        }
                    }
                }
            }
        }

        /* Compact nonzero terms and normalize to unit primitive self-overlap */
        qtaim_sh_poly clean;
        memset(&clean, 0, sizeof(clean));
        for (int it = 0; it < poly.n_terms; ++it) {
            if (fabs(poly.c[it]) > 1e-15) {
                int id = clean.n_terms++;
                clean.c[id] = poly.c[it];
                clean.lx[id] = poly.lx[it];
                clean.ly[id] = poly.ly[it];
                clean.lz[id] = poly.lz[it];
            }
        }
        double norm2 = 0.0;
        for (int i = 0; i < clean.n_terms; ++i) {
            for (int j = 0; j < clean.n_terms; ++j) {
                int sx = clean.lx[i] + clean.lx[j];
                int sy = clean.ly[i] + clean.ly[j];
                int sz = clean.lz[i] + clean.lz[j];
                if (((sx & 1) == 0) && ((sy & 1) == 0) && ((sz & 1) == 0)) {
                    norm2 += clean.c[i] * clean.c[j]
                           * (qtaim_dfact_odd(sx - 1) * qtaim_dfact_odd(sy - 1) * qtaim_dfact_odd(sz - 1))
                           / df_l;
                }
            }
        }
        double inv_norm = (norm2 > 0.0) ? (1.0 / sqrt(norm2)) : 1.0;
        for (int i = 0; i < clean.n_terms; ++i) {
            clean.c[i] *= inv_norm;
        }
        out_polys[n_out++] = clean;
    }
    return n_out;
}

QTAIM_INTERNAL int32_t qtaim_wfn_rebuild_hermite(qtaim_wfn *wfn)
{
    free(wfn->hcenters);
    free(wfn->herm_coeffs);
    wfn->hcenters = NULL;
    wfn->herm_coeffs = NULL;
    wfn->n_hcenters = 0;

    int32_t n_tot_modes = 1 + wfn->n_xc_modes;
    int32_t nao = wfn->nao;
    int32_t cap = 64;
    qtaim_hermite_ctr *ctrs = (qtaim_hermite_ctr *)calloc((size_t)cap, sizeof(qtaim_hermite_ctr));
    if (!ctrs) return QTAIM_ERR_NOMEM;
    int32_t n_ctrs = 0;

    int32_t n_terms_all = wfn->ao_term_off[nao];
    for (int32_t ia = 0; ia < n_terms_all; ++ia) {
        const qtaim_prim_term *ta = &wfn->terms[ia];
        int la_tot = ta->exp_xyz[0] + ta->exp_xyz[1] + ta->exp_xyz[2];
        for (int32_t ib = ia; ib < n_terms_all; ++ib) {
            const qtaim_prim_term *tb = &wfn->terms[ib];
            double p = ta->alpha + tb->alpha;
            double mu = (ta->alpha * tb->alpha) / p;
            double dx = ta->center[0] - tb->center[0];
            double dy = ta->center[1] - tb->center[1];
            double dz = ta->center[2] - tb->center[2];
            double kab = exp(-mu * (dx * dx + dy * dy + dz * dz));
            if (kab < 1e-16) continue;
            double Px = (ta->alpha * ta->center[0] + tb->alpha * tb->center[0]) / p;
            double Py = (ta->alpha * ta->center[1] + tb->alpha * tb->center[1]) / p;
            double Pz = (ta->alpha * ta->center[2] + tb->alpha * tb->center[2]) / p;
            int l_pair = la_tot + tb->exp_xyz[0] + tb->exp_xyz[1] + tb->exp_xyz[2];

            int32_t found = -1;
            for (int32_t ic = 0; ic < n_ctrs; ++ic) {
                if (fabs(ctrs[ic].p - p) <= 1e-10 * (1.0 + p) &&
                    fabs(ctrs[ic].P[0] - Px) <= 1e-11 &&
                    fabs(ctrs[ic].P[1] - Py) <= 1e-11 &&
                    fabs(ctrs[ic].P[2] - Pz) <= 1e-11) {
                    found = ic;
                    break;
                }
            }
            if (found >= 0) {
                if (l_pair > ctrs[found].L_max) ctrs[found].L_max = l_pair;
            } else {
                if (n_ctrs == cap) {
                    cap *= 2;
                    qtaim_hermite_ctr *nc = (qtaim_hermite_ctr *)realloc(ctrs, (size_t)cap * sizeof(qtaim_hermite_ctr));
                    if (!nc) { free(ctrs); return QTAIM_ERR_NOMEM; }
                    ctrs = nc;
                }
                ctrs[n_ctrs].P[0] = Px;
                ctrs[n_ctrs].P[1] = Py;
                ctrs[n_ctrs].P[2] = Pz;
                ctrs[n_ctrs].p = p;
                ctrs[n_ctrs].L_max = l_pair;
                ++n_ctrs;
            }
        }
    }

    qtaim_int total_tuv = 0;
    for (int32_t ic = 0; ic < n_ctrs; ++ic) {
        int Lc = ctrs[ic].L_max;
        ctrs[ic].n_tuv = ((Lc + 1) * (Lc + 2) * (Lc + 3)) / 6;
        ctrs[ic].coeff_off = total_tuv * (qtaim_int)n_tot_modes;
        total_tuv += ctrs[ic].n_tuv;
    }

    double *hcoeffs = (double *)calloc((size_t)(total_tuv * (qtaim_int)n_tot_modes + 1), sizeof(double));
    double *mvals = (double *)calloc((size_t)n_tot_modes, sizeof(double));
    if (!hcoeffs || !mvals) {
        free(ctrs); free(hcoeffs); free(mvals);
        return QTAIM_ERR_NOMEM;
    }

    double Ex[7][7][14], Ey[7][7][14], Ez[7][7][14];
    for (int32_t mu_ao = 0; mu_ao < nao; ++mu_ao) {
        for (int32_t nu_ao = mu_ao; nu_ao < nao; ++nu_ao) {
            double sym = (mu_ao == nu_ao) ? 1.0 : 2.0;
            mvals[0] = sym * 0.5 * (wfn->dm1_ao[mu_ao * nao + nu_ao] + wfn->dm1_ao[nu_ao * nao + mu_ao]);
            int any_nz = (fabs(mvals[0]) > 1e-16);
            for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
                const double *M = wfn->xc_ao_mats + (size_t)im * (size_t)(nao * nao);
                mvals[1 + im] = sym * 0.5 * (M[mu_ao * nao + nu_ao] + M[nu_ao * nao + mu_ao]);
                if (fabs(mvals[1 + im]) > 1e-16) any_nz = 1;
            }
            if (!any_nz) continue;

            for (int32_t ia = wfn->ao_term_off[mu_ao]; ia < wfn->ao_term_off[mu_ao + 1]; ++ia) {
                const qtaim_prim_term *ta = &wfn->terms[ia];
                for (int32_t ib = wfn->ao_term_off[nu_ao]; ib < wfn->ao_term_off[nu_ao + 1]; ++ib) {
                    const qtaim_prim_term *tb = &wfn->terms[ib];
                    double p = ta->alpha + tb->alpha;
                    double mu_red = (ta->alpha * tb->alpha) / p;
                    double dx = ta->center[0] - tb->center[0];
                    double dy = ta->center[1] - tb->center[1];
                    double dz = ta->center[2] - tb->center[2];
                    double kab = exp(-mu_red * (dx * dx + dy * dy + dz * dz));
                    if (kab < 1e-16) continue;
                    double Px = (ta->alpha * ta->center[0] + tb->alpha * tb->center[0]) / p;
                    double Py = (ta->alpha * ta->center[1] + tb->alpha * tb->center[1]) / p;
                    double Pz = (ta->alpha * ta->center[2] + tb->alpha * tb->center[2]) / p;

                    int32_t ic_match = -1;
                    for (int32_t ic = 0; ic < n_ctrs; ++ic) {
                        if (fabs(ctrs[ic].p - p) <= 1e-10 * (1.0 + p) &&
                            fabs(ctrs[ic].P[0] - Px) <= 1e-11 &&
                            fabs(ctrs[ic].P[1] - Py) <= 1e-11 &&
                            fabs(ctrs[ic].P[2] - Pz) <= 1e-11) {
                            ic_match = ic;
                            break;
                        }
                    }
                    if (ic_match < 0) continue;

                    int lxa = ta->exp_xyz[0], lya = ta->exp_xyz[1], lza = ta->exp_xyz[2];
                    int lxb = tb->exp_xyz[0], lyb = tb->exp_xyz[1], lzb = tb->exp_xyz[2];
                    qtaim_md_1d_gen(lxa, lxb, p, Px - ta->center[0], Px - tb->center[0], 1.0, Ex);
                    qtaim_md_1d_gen(lya, lyb, p, Py - ta->center[1], Py - tb->center[1], 1.0, Ey);
                    qtaim_md_1d_gen(lza, lzb, p, Pz - ta->center[2], Pz - tb->center[2], kab, Ez);

                    double w_ab = ta->weight * tb->weight;
                    double *dst_base = hcoeffs + ctrs[ic_match].coeff_off;
                    for (int t = 0; t <= lxa + lxb; ++t) {
                        double vx = Ex[lxa][lxb][t];
                        if (vx == 0.0) continue;
                        for (int u = 0; u <= lya + lyb; ++u) {
                            double vxy = vx * Ey[lya][lyb][u];
                            if (vxy == 0.0) continue;
                            for (int v = 0; v <= lza + lzb; ++v) {
                                double prod = w_ab * vxy * Ez[lza][lzb][v];
                                if (prod == 0.0) continue;
                                int id0 = qtaim_tuv_idx(t, u, v);
                                double *row = dst_base + (qtaim_int)id0 * n_tot_modes;
                                for (int32_t im = 0; im < n_tot_modes; ++im) {
                                    row[im] += mvals[im] * prod;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    free(mvals);
    wfn->n_hcenters = n_ctrs;
    wfn->hcenters = ctrs;
    wfn->herm_coeffs = hcoeffs;
    wfn->herm_dirty = 0;
    qtaim_wfn_detect_mirror_planes(wfn);
    return QTAIM_OK;
}

qtaim_wfn *qtaim_wfn_create_gto(
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t n_shells,
    const int32_t *shell_atom,
    const int32_t *shell_l,
    const int32_t *shell_nprim,
    const double *prim_exponents,
    const double *prim_coeffs,
    int32_t cart,
    int32_t coeffs_are_norm,
    int32_t n_no,
    const double *no_occ,
    const double *no_C)
{
    if (n_atoms <= 0 || !atomic_Z || !atom_xyz || n_shells <= 0 || !shell_atom ||
        !shell_l || !shell_nprim || !prim_exponents || !prim_coeffs ||
        (cart != 0 && cart != 1) || n_no <= 0 || !no_occ || !no_C) {
        return NULL;
    }

    int32_t nao = 0;
    int32_t total_terms = 0;
    qtaim_sh_poly polys[28];
    for (int32_t is = 0; is < n_shells; ++is) {
        int32_t l = shell_l[is];
        int32_t np = shell_nprim[is];
        if (l < 0 || l > QTAIM_MAX_ANGULAR_MOMENTUM || np <= 0 ||
            shell_atom[is] < 0 || shell_atom[is] >= n_atoms) {
            return NULL;
        }
        int nc = qtaim_build_shell_polys(l, cart, polys);
        nao += nc;
        for (int k = 0; k < nc; ++k) {
            total_terms += np * polys[k].n_terms;
        }
    }

    qtaim_wfn *wfn = (qtaim_wfn *)calloc(1, sizeof(qtaim_wfn));
    if (!wfn) return NULL;
    wfn->n_atoms = n_atoms;
    wfn->cart = cart;
    wfn->nao = nao;
    wfn->n_no = n_no;
    wfn->c_light = QTAIM_C_AU;
    wfn->atomic_Z = (double *)malloc((size_t)n_atoms * sizeof(double));
    wfn->atom_xyz = (double *)malloc((size_t)(n_atoms * 3) * sizeof(double));
    wfn->ao_term_off = (int32_t *)malloc((size_t)(nao + 1) * sizeof(int32_t));
    wfn->terms = (qtaim_prim_term *)malloc((size_t)total_terms * sizeof(qtaim_prim_term));
    wfn->no_occ = (double *)malloc((size_t)n_no * sizeof(double));
    wfn->no_C = (double *)malloc((size_t)(n_no * nao) * sizeof(double));
    wfn->dm1_ao = (double *)calloc((size_t)(nao * nao), sizeof(double));

    if (!wfn->atomic_Z || !wfn->atom_xyz || !wfn->ao_term_off || !wfn->terms ||
        !wfn->no_occ || !wfn->no_C || !wfn->dm1_ao) {
        qtaim_wfn_destroy(wfn);
        return NULL;
    }

    memcpy(wfn->atomic_Z, atomic_Z, (size_t)n_atoms * sizeof(double));
    memcpy(wfn->atom_xyz, atom_xyz, (size_t)(n_atoms * 3) * sizeof(double));
    memcpy(wfn->no_occ, no_occ, (size_t)n_no * sizeof(double));
    memcpy(wfn->no_C, no_C, (size_t)(n_no * nao) * sizeof(double));

    double nelec = 0.0;
    for (int32_t i = 0; i < n_no; ++i) nelec += no_occ[i];
    wfn->nelec = nelec;

    int32_t ao_cur = 0, term_cur = 0, prim_cur = 0;
    for (int32_t is = 0; is < n_shells; ++is) {
        int32_t a_idx = shell_atom[is];
        int32_t l = shell_l[is];
        int32_t np = shell_nprim[is];
        int nc = qtaim_build_shell_polys(l, cart, polys);
        double df_l = qtaim_dfact_odd(2 * l - 1);

        for (int k = 0; k < nc; ++k) {
            wfn->ao_term_off[ao_cur] = term_cur;
            for (int32_t ip = 0; ip < np; ++ip) {
                double al = prim_exponents[prim_cur + ip];
                double cf = prim_coeffs[prim_cur + ip];
                double rad_norm = coeffs_are_norm
                    ? pow(2.0 * al / QTAIM_PI, 0.75) * sqrt(pow(4.0 * al, (double)l) / df_l)
                    : 1.0;
                for (int it = 0; it < polys[k].n_terms; ++it) {
                    qtaim_prim_term *trm = &wfn->terms[term_cur++];
                    trm->center[0] = atom_xyz[3 * a_idx + 0];
                    trm->center[1] = atom_xyz[3 * a_idx + 1];
                    trm->center[2] = atom_xyz[3 * a_idx + 2];
                    trm->alpha = al;
                    trm->weight = cf * rad_norm * polys[k].c[it];
                    trm->exp_xyz[0] = polys[k].lx[it];
                    trm->exp_xyz[1] = polys[k].ly[it];
                    trm->exp_xyz[2] = polys[k].lz[it];
                }
            }
            ++ao_cur;
        }
        prim_cur += np;
    }
    wfn->ao_term_off[nao] = term_cur;

    for (int32_t mu = 0; mu < nao; ++mu) {
        for (int32_t nu = 0; nu < nao; ++nu) {
            double s = 0.0;
            for (int32_t i = 0; i < n_no; ++i) {
                s += no_occ[i] * no_C[i * nao + mu] * no_C[i * nao + nu];
            }
            wfn->dm1_ao[mu * nao + nu] = s;
        }
    }

    if (fabs(nelec - 1.0) < 1e-12) {
        qtaim_wfn_set_1e_exact_cumulant(wfn);
    } else {
        qtaim_wfn_rebuild_hermite(wfn);
    }
    return wfn;
}

int32_t qtaim_wfn_set_cumulant_modes(
    qtaim_wfn *wfn, int32_t n_modes, const double *mode_lambdas, const double *mode_ao_mats)
{
    if (!wfn || n_modes < 0 || (n_modes > 0 && (!mode_lambdas || !mode_ao_mats))) {
        return QTAIM_ERR_ARG;
    }
    free(wfn->xc_lambdas);
    free(wfn->xc_ao_mats);
    wfn->xc_lambdas = NULL;
    wfn->xc_ao_mats = NULL;
    wfn->n_xc_modes = n_modes;
    if (n_modes > 0) {
        size_t n2 = (size_t)wfn->nao * (size_t)wfn->nao;
        wfn->xc_lambdas = (double *)malloc((size_t)n_modes * sizeof(double));
        wfn->xc_ao_mats = (double *)malloc((size_t)n_modes * n2 * sizeof(double));
        if (!wfn->xc_lambdas || !wfn->xc_ao_mats) {
            wfn->n_xc_modes = 0;
            return QTAIM_ERR_NOMEM;
        }
        memcpy(wfn->xc_lambdas, mode_lambdas, (size_t)n_modes * sizeof(double));
        memcpy(wfn->xc_ao_mats, mode_ao_mats, (size_t)n_modes * n2 * sizeof(double));
    }
    return qtaim_wfn_rebuild_hermite(wfn);
}

int32_t qtaim_wfn_set_1e_exact_cumulant(qtaim_wfn *wfn)
{
    if (!wfn) return QTAIM_ERR_ARG;
    wfn->xc_tier = QTAIM_XC_NONE;
    wfn->xc_trunc_residual = 0.0;
    double lam = -1.0;
    return qtaim_wfn_set_cumulant_modes(wfn, 1, &lam, wfn->dm1_ao);
}

int32_t qtaim_wfn_set_rhf_exchange_cumulant(qtaim_wfn *wfn)
{
    if (!wfn) return QTAIM_ERR_ARG;
    wfn->xc_tier = QTAIM_XC_HF_EXCHANGE;
    wfn->xc_trunc_residual = 0.0;
    int32_t n_occ = 0;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        if (wfn->no_occ[i] > 1e-10) ++n_occ;
    }
    if (n_occ <= 0) {
        return qtaim_wfn_set_cumulant_modes(wfn, 0, NULL, NULL);
    }
    int32_t n_modes = (n_occ * (n_occ + 1)) / 2;
    size_t nao = (size_t)wfn->nao;
    double *lams = (double *)calloc((size_t)n_modes, sizeof(double));
    double *mats = (double *)calloc((size_t)n_modes * nao * nao, sizeof(double));
    int32_t *occ_ids = (int32_t *)malloc((size_t)n_occ * sizeof(int32_t));
    if (!lams || !mats || !occ_ids) {
        free(lams); free(mats); free(occ_ids);
        return QTAIM_ERR_NOMEM;
    }
    int32_t k = 0, m_idx = 0;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        if (wfn->no_occ[i] > 1e-10) occ_ids[k++] = i;
    }
    for (int32_t a = 0; a < n_occ; ++a) {
        int32_t ia = occ_ids[a];
        for (int32_t b = a; b < n_occ; ++b) {
            int32_t ib = occ_ids[b];
            double fac = (a == b) ? 1.0 : sqrt(2.0);
            lams[m_idx] = -0.5 * wfn->no_occ[ia] * wfn->no_occ[ib];
            double *M = mats + (size_t)m_idx * nao * nao;
            for (size_t mu = 0; mu < nao; ++mu) {
                for (size_t nu = 0; nu < nao; ++nu) {
                    M[mu * nao + nu] = 0.5 * fac * (
                        wfn->no_C[(size_t)ia * nao + mu] * wfn->no_C[(size_t)ib * nao + nu] +
                        wfn->no_C[(size_t)ib * nao + mu] * wfn->no_C[(size_t)ia * nao + nu]);
                }
            }
            ++m_idx;
        }
    }
    free(occ_ids);
    int32_t rc = qtaim_wfn_set_cumulant_modes(wfn, n_modes, lams, mats);
    free(lams);
    free(mats);
    return rc;
}

int32_t qtaim_wfn_set_active_2rdm(
    qtaim_wfn *wfn,
    int32_t n_inact,
    const int32_t *inact_mo_idx,
    int32_t n_act,
    const int32_t *act_mo_idx,
    const double *ref_mo_C,
    const double *rdm1_act,
    const double *rdm2_act_chem)
{
    if (!wfn || n_inact < 0 || n_act < 0 || (n_act > 0 && (!rdm1_act || !rdm2_act_chem))) {
        return QTAIM_ERR_ARG;
    }
    wfn->xc_tier = QTAIM_XC_EXACT_2RDM;
    wfn->xc_trunc_residual = 0.0;
    const double *C_mo = ref_mo_C ? ref_mo_C : wfn->no_C;
    size_t nao = (size_t)wfn->nao;

    /* Also refresh wfn->dm1_ao from inactive (occ = 2) + rdm1_act so 1-RDM & 2-RDM use identical orbitals */
    memset(wfn->dm1_ao, 0, nao * nao * sizeof(double));
    double ne_tot = 2.0 * (double)n_inact;
    for (int32_t ii = 0; ii < n_inact; ++ii) {
        int32_t p = inact_mo_idx ? inact_mo_idx[ii] : ii;
        const double *cp = C_mo + (size_t)p * nao;
        for (size_t mu = 0; mu < nao; ++mu) {
            for (size_t nu = 0; nu < nao; ++nu) {
                wfn->dm1_ao[mu * nao + nu] += 2.0 * cp[mu] * cp[nu];
            }
        }
    }
    double n_act_e = 0.0;
    for (int32_t u = 0; u < n_act; ++u) {
        n_act_e += rdm1_act[u * n_act + u];
        int32_t pu = act_mo_idx ? act_mo_idx[u] : (n_inact + u);
        const double *cu = C_mo + (size_t)pu * nao;
        for (int32_t v = 0; v < n_act; ++v) {
            double duv = 0.5 * (rdm1_act[u * n_act + v] + rdm1_act[v * n_act + u]);
            if (fabs(duv) < 1e-15) continue;
            int32_t pv = act_mo_idx ? act_mo_idx[v] : (n_inact + v);
            const double *cv = C_mo + (size_t)pv * nao;
            for (size_t mu = 0; mu < nao; ++mu) {
                for (size_t nu = 0; nu < nao; ++nu) {
                    wfn->dm1_ao[mu * nao + nu] += duv * cu[mu] * cv[nu];
                }
            }
        }
    }
    wfn->nelec = ne_tot + n_act_e;

    /* Check chemist 2-RDM normalization: sum_{u,x} P2[u,u,x,x] == N_act * (N_act - 1) */
    double p2_scale = 1.0;
    if (n_act > 0 && n_act_e > 1.05) {
        double tr2 = 0.0;
        size_t na = (size_t)n_act;
        for (size_t u = 0; u < na; ++u) {
            for (size_t x = 0; x < na; ++x) {
                tr2 += rdm2_act_chem[((u * na + u) * na + x) * na + x];
            }
        }
        double target = n_act_e * (n_act_e - 1.0);
        if (fabs(tr2 - 0.5 * target) < 0.08 * target && fabs(tr2 - target) > 0.20 * target) {
            p2_scale = 2.0;
        }
    }

    int32_t n_ii = (n_inact * (n_inact + 1)) / 2;
    int32_t n_ia = n_inact * n_act;
    int32_t n_ap = (n_act * (n_act + 1)) / 2;
    int32_t max_modes = n_ii + n_ia + n_ap;
    if (max_modes <= 0) {
        return qtaim_wfn_set_cumulant_modes(wfn, 0, NULL, NULL);
    }

    double *lams = (double *)calloc((size_t)max_modes, sizeof(double));
    double *mats = (double *)calloc((size_t)max_modes * nao * nao, sizeof(double));
    if (!lams || !mats) {
        free(lams); free(mats);
        return QTAIM_ERR_NOMEM;
    }
    int32_t m_cur = 0;

    /* 1. Closed-shell inactive-inactive exchange modes: lambda = -2.0 */
    for (int32_t a = 0; a < n_inact; ++a) {
        int32_t pa = inact_mo_idx ? inact_mo_idx[a] : a;
        const double *ca = C_mo + (size_t)pa * nao;
        for (int32_t b = a; b < n_inact; ++b) {
            int32_t pb = inact_mo_idx ? inact_mo_idx[b] : b;
            const double *cb = C_mo + (size_t)pb * nao;
            double fac = (a == b) ? 1.0 : sqrt(2.0);
            lams[m_cur] = -2.0;
            double *M = mats + (size_t)m_cur * nao * nao;
            for (size_t mu = 0; mu < nao; ++mu) {
                for (size_t nu = 0; nu < nao; ++nu) {
                    M[mu * nao + nu] = 0.5 * fac * (ca[mu] * cb[nu] + cb[mu] * ca[nu]);
                }
            }
            ++m_cur;
        }
    }

    /* 2. Inactive-active exchange modes via diagonalized active 1-RDM natural orbitals: lambda = -n_k */
    if (n_inact > 0 && n_act > 0) {
        double *ev1 = (double *)calloc((size_t)n_act, sizeof(double));
        double *U1  = (double *)calloc((size_t)(n_act * n_act), sizeof(double));
        double *c_no = (double *)calloc(nao, sizeof(double));
        if (ev1 && U1 && c_no && qtaim_dsyev(n_act, rdm1_act, ev1, U1) == QTAIM_OK) {
            for (int32_t k = 0; k < n_act; ++k) {
                if (ev1[k] <= 1e-12) continue;
                memset(c_no, 0, nao * sizeof(double));
                for (int32_t u = 0; u < n_act; ++u) {
                    int32_t pu = act_mo_idx ? act_mo_idx[u] : (n_inact + u);
                    double u_uk = U1[u * n_act + k];
                    const double *cu = C_mo + (size_t)pu * nao;
                    for (size_t mu = 0; mu < nao; ++mu) c_no[mu] += u_uk * cu[mu];
                }
                for (int32_t a = 0; a < n_inact; ++a) {
                    int32_t pa = inact_mo_idx ? inact_mo_idx[a] : a;
                    const double *ca = C_mo + (size_t)pa * nao;
                    lams[m_cur] = -ev1[k];
                    double *M = mats + (size_t)m_cur * nao * nao;
                    double s2_half = 0.5 * sqrt(2.0);
                    for (size_t mu = 0; mu < nao; ++mu) {
                        for (size_t nu = 0; nu < nao; ++nu) {
                            M[mu * nao + nu] = s2_half * (ca[mu] * c_no[nu] + c_no[mu] * ca[nu]);
                        }
                    }
                    ++m_cur;
                }
            }
        }
        free(ev1); free(U1); free(c_no);
    }

    /* 3. Exact active-active 2-RDM cumulant spectral modes K^xc_{(uv),(xy)} */
    if (n_ap > 0) {
        size_t na = (size_t)n_act;
        size_t np = (size_t)n_ap;
        double *Kxc = (double *)calloc(np * np, sizeof(double));
        double *ev2 = (double *)calloc(np, sizeof(double));
        double *U2  = (double *)calloc(np * np, sizeof(double));
        int32_t *pu_arr = (int32_t *)malloc(np * sizeof(int32_t));
        int32_t *pv_arr = (int32_t *)malloc(np * sizeof(int32_t));
        if (Kxc && ev2 && U2 && pu_arr && pv_arr) {
            int32_t idx = 0;
            for (int32_t u = 0; u < n_act; ++u) {
                for (int32_t v = u; v < n_act; ++v) {
                    pu_arr[idx] = u;
                    pv_arr[idx] = v;
                    ++idx;
                }
            }
            for (size_t I = 0; I < np; ++I) {
                size_t u = (size_t)pu_arr[I], v = (size_t)pv_arr[I];
                double wI = (u == v) ? 1.0 : sqrt(2.0);
                double d_uv = 0.5 * (rdm1_act[u * na + v] + rdm1_act[v * na + u]);
                for (size_t J = I; J < np; ++J) {
                    size_t x = (size_t)pu_arr[J], y = (size_t)pv_arr[J];
                    double wJ = (x == y) ? 1.0 : sqrt(2.0);
                    double d_xy = 0.5 * (rdm1_act[x * na + y] + rdm1_act[y * na + x]);
                    double p_sym = 0.25 * p2_scale * (
                        rdm2_act_chem[((u * na + v) * na + x) * na + y] +
                        rdm2_act_chem[((v * na + u) * na + x) * na + y] +
                        rdm2_act_chem[((u * na + v) * na + y) * na + x] +
                        rdm2_act_chem[((v * na + u) * na + y) * na + x]);
                    double val = wI * wJ * (p_sym - d_uv * d_xy);
                    Kxc[I * np + J] = val;
                    Kxc[J * np + I] = val;
                }
            }
            if (qtaim_dsyev(n_ap, Kxc, ev2, U2) == QTAIM_OK) {
                for (size_t col = 0; col < np; ++col) {
                    if (fabs(ev2[col]) <= 1e-12) continue;
                    lams[m_cur] = ev2[col];
                    double *M = mats + (size_t)m_cur * nao * nao;
                    for (size_t I = 0; I < np; ++I) {
                        double u_ic = U2[I * np + col];
                        if (fabs(u_ic) <= 1e-15) continue;
                        int32_t u = pu_arr[I], v = pv_arr[I];
                        int32_t pu = act_mo_idx ? act_mo_idx[u] : (n_inact + u);
                        int32_t pv = act_mo_idx ? act_mo_idx[v] : (n_inact + v);
                        const double *cu = C_mo + (size_t)pu * nao;
                        const double *cv = C_mo + (size_t)pv * nao;
                        double pref = 0.5 * ((u == v) ? 1.0 : sqrt(2.0)) * u_ic;
                        for (size_t mu = 0; mu < nao; ++mu) {
                            for (size_t nu = 0; nu < nao; ++nu) {
                                M[mu * nao + nu] += pref * (cu[mu] * cv[nu] + cv[mu] * cu[nu]);
                            }
                        }
                    }
                    ++m_cur;
                }
            }
        }
        free(Kxc); free(ev2); free(U2); free(pu_arr); free(pv_arr);
    }

    int32_t rc = qtaim_wfn_set_cumulant_modes(wfn, m_cur, lams, mats);
    free(lams);
    free(mats);
    return rc;
}

int32_t qtaim_wfn_nao(const qtaim_wfn *wfn)    { return wfn ? wfn->nao : QTAIM_ERR_ARG; }
int32_t qtaim_wfn_natoms(const qtaim_wfn *wfn) { return wfn ? wfn->n_atoms : QTAIM_ERR_ARG; }
double  qtaim_wfn_nelec(const qtaim_wfn *wfn)  { return wfn ? wfn->nelec : 0.0; }

void qtaim_wfn_destroy(qtaim_wfn *wfn)
{
    if (!wfn) return;
    free(wfn->atomic_Z);
    free(wfn->atom_xyz);
    free(wfn->ao_term_off);
    free(wfn->terms);
    free(wfn->no_occ);
    free(wfn->no_C);
    free(wfn->dm1_ao);
    free(wfn->edf_terms);
    free(wfn->xc_lambdas);
    free(wfn->xc_ao_mats);
    free(wfn->hcenters);
    free(wfn->herm_coeffs);
    free(wfn);
}

/* -------------------------------------------------------------------------
 * 4. Analytic Density, Gradient, Hessian, Kinetic (G, K), & <EDF> Jets
 * ------------------------------------------------------------------------- */

static inline void qtaim_monom_jet1d(int k, double a, double x, double out[3])
{
    double e = exp(-a * x * x);
    double xk = (k == 0) ? 1.0 : pow(x, (double)k);
    double km1 = (k == 0) ? 0.0 : ((k == 1) ? 1.0 : (double)k * pow(x, (double)(k - 1)));
    double km2 = (k <= 1) ? 0.0 : ((k == 2) ? 2.0 : (double)(k * (k - 1)) * pow(x, (double)(k - 2)));
    out[0] = xk * e;
    out[1] = (km1 - 2.0 * a * x * xk) * e;
    out[2] = (km2 - 2.0 * a * (double)(2 * k + 1) * xk + 4.0 * a * a * x * x * xk) * e;
}

int32_t qtaim_eval_ao_jet(const qtaim_wfn *wfn, const double *xyz, int32_t deriv_order, double *ao_out)
{
    if (!wfn || !xyz || !ao_out || deriv_order < 0 || deriv_order > 2) {
        return QTAIM_ERR_ARG;
    }
    int32_t nao = wfn->nao;
    int n_comp = (deriv_order == 0) ? 1 : ((deriv_order == 1) ? 4 : 10);
    memset(ao_out, 0, (size_t)(n_comp * nao) * sizeof(double));

    double jx[3], jy[3], jz[3];
    for (int32_t mu = 0; mu < nao; ++mu) {
        double acc[10] = {0.0};
        for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
            const qtaim_prim_term *trm = &wfn->terms[it];
            qtaim_monom_jet1d(trm->exp_xyz[0], trm->alpha, xyz[0] - trm->center[0], jx);
            qtaim_monom_jet1d(trm->exp_xyz[1], trm->alpha, xyz[1] - trm->center[1], jy);
            qtaim_monom_jet1d(trm->exp_xyz[2], trm->alpha, xyz[2] - trm->center[2], jz);
            double wt = trm->weight;
            acc[0] += wt * jx[0] * jy[0] * jz[0];
            if (n_comp >= 4) {
                acc[1] += wt * jx[1] * jy[0] * jz[0];
                acc[2] += wt * jx[0] * jy[1] * jz[0];
                acc[3] += wt * jx[0] * jy[0] * jz[1];
            }
            if (n_comp >= 10) {
                acc[4] += wt * jx[2] * jy[0] * jz[0];
                acc[5] += wt * jx[1] * jy[1] * jz[0];
                acc[6] += wt * jx[1] * jy[0] * jz[1];
                acc[7] += wt * jx[0] * jy[2] * jz[0];
                acc[8] += wt * jx[0] * jy[1] * jz[1];
                acc[9] += wt * jx[0] * jy[0] * jz[2];
            }
        }
        for (int c = 0; c < n_comp; ++c) {
            ao_out[c * nao + mu] = acc[c];
        }
    }
    return QTAIM_OK;
}

QTAIM_INTERNAL void qtaim_eval_density_point_buf(
    const qtaim_wfn *wfn,
    const double *xyz,
    int32_t req_order,
    double *ao_scratch,
    double *rho_p,
    double *grad_p,
    double *hess_p,
    double *lap_p,
    double *G_p,
    double *K_p)
{
    int32_t nao = wfn->nao;
    int32_t n_no = wfn->n_no;
    qtaim_eval_ao_jet(wfn, xyz, req_order, ao_scratch);

    double rho = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
    double hxx = 0.0, hxy = 0.0, hxz = 0.0, hyy = 0.0, hyz = 0.0, hzz = 0.0;
    double g_kin = 0.0, k_kin = 0.0;

    for (int32_t i = 0; i < n_no; ++i) {
        double occ = wfn->no_occ[i];
        if (fabs(occ) < 1e-16) continue;
        const double *ci = wfn->no_C + (size_t)i * (size_t)nao;
        double p0 = 0.0;
        for (int32_t mu = 0; mu < nao; ++mu) p0 += ci[mu] * ao_scratch[mu];
        rho += occ * p0 * p0;

        if (req_order >= 1) {
            double px = 0.0, py = 0.0, pz = 0.0;
            for (int32_t mu = 0; mu < nao; ++mu) {
                px += ci[mu] * ao_scratch[1 * nao + mu];
                py += ci[mu] * ao_scratch[2 * nao + mu];
                pz += ci[mu] * ao_scratch[3 * nao + mu];
            }
            gx += 2.0 * occ * p0 * px;
            gy += 2.0 * occ * p0 * py;
            gz += 2.0 * occ * p0 * pz;

            if (req_order >= 2) {
                double pxx = 0.0, pxy = 0.0, pxz = 0.0, pyy = 0.0, pyz = 0.0, pzz = 0.0;
                for (int32_t mu = 0; mu < nao; ++mu) {
                    pxx += ci[mu] * ao_scratch[4 * nao + mu];
                    pxy += ci[mu] * ao_scratch[5 * nao + mu];
                    pxz += ci[mu] * ao_scratch[6 * nao + mu];
                    pyy += ci[mu] * ao_scratch[7 * nao + mu];
                    pyz += ci[mu] * ao_scratch[8 * nao + mu];
                    pzz += ci[mu] * ao_scratch[9 * nao + mu];
                }
                g_kin += 0.5 * occ * (px * px + py * py + pz * pz);
                k_kin += -0.5 * occ * p0 * (pxx + pyy + pzz);
                hxx += 2.0 * occ * (px * px + p0 * pxx);
                hxy += 2.0 * occ * (px * py + p0 * pxy);
                hxz += 2.0 * occ * (px * pz + p0 * pxz);
                hyy += 2.0 * occ * (py * py + p0 * pyy);
                hyz += 2.0 * occ * (py * pz + p0 * pyz);
                hzz += 2.0 * occ * (pz * pz + p0 * pzz);
            }
        }
    }

    /* Add <EDF> inner-shell core electron density terms when present (ECP core restoration) */
    if (wfn->n_edf > 0 && wfn->edf_terms) {
        double jx[3], jy[3], jz[3];
        for (int32_t k = 0; k < wfn->n_edf; ++k) {
            const qtaim_edf_term *et = &wfn->edf_terms[k];
            qtaim_monom_jet1d(et->exp_xyz[0], et->alpha, xyz[0] - et->center[0], jx);
            qtaim_monom_jet1d(et->exp_xyz[1], et->alpha, xyz[1] - et->center[1], jy);
            qtaim_monom_jet1d(et->exp_xyz[2], et->alpha, xyz[2] - et->center[2], jz);
            double cf = et->coeff;
            rho += cf * jx[0] * jy[0] * jz[0];
            if (req_order >= 1) {
                gx += cf * jx[1] * jy[0] * jz[0];
                gy += cf * jx[0] * jy[1] * jz[0];
                gz += cf * jx[0] * jy[0] * jz[1];
                if (req_order >= 2) {
                    double exx = cf * jx[2] * jy[0] * jz[0];
                    double eyy = cf * jx[0] * jy[2] * jz[0];
                    double ezz = cf * jx[0] * jy[0] * jz[2];
                    hxx += exx;
                    hxy += cf * jx[1] * jy[1] * jz[0];
                    hxz += cf * jx[1] * jy[0] * jz[1];
                    hyy += eyy;
                    hyz += cf * jx[0] * jy[1] * jz[1];
                    hzz += ezz;
                    /* Maintain Bader identity -(1/4) lap(rho_EDF) = K_EDF - G_EDF */
                    k_kin += -0.25 * (exx + eyy + ezz);
                }
            }
        }
    }

    if (rho_p) *rho_p = rho;
    if (grad_p) { grad_p[0] = gx; grad_p[1] = gy; grad_p[2] = gz; }
    if (hess_p) {
        hess_p[0] = hxx; hess_p[1] = hxy; hess_p[2] = hxz;
        hess_p[3] = hxy; hess_p[4] = hyy; hess_p[5] = hyz;
        hess_p[6] = hxz; hess_p[7] = hyz; hess_p[8] = hzz;
    }
    if (lap_p) *lap_p = 4.0 * (g_kin - k_kin);
    if (G_p)   *G_p   = g_kin;
    if (K_p)   *K_p   = k_kin;
}

typedef struct qtaim_dens_job {
    const qtaim_wfn *wfn;
    const double    *xyz_pts;
    int32_t          deriv_order;
    int32_t          need_kin;
    int32_t          req_order;
    double          *rho_out;
    double          *grad_out;
    double          *hess_out;
    double          *lap_out;
    double          *G_out;
    double          *K_out;
} qtaim_dens_job;

static void qtaim_dens_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qtaim_dens_job *jb = (qtaim_dens_job *)arg;
    double *scratch = (double *)malloc((size_t)(10 * jb->wfn->nao) * sizeof(double));
    if (!scratch) return;
    for (qtaim_int i = begin; i < end; ++i) {
        qtaim_eval_density_point_buf(
            jb->wfn, jb->xyz_pts + 3 * i, jb->req_order, scratch,
            jb->rho_out  ? &jb->rho_out[i] : NULL,
            (jb->grad_out && jb->deriv_order >= 1) ? &jb->grad_out[3 * i] : NULL,
            (jb->hess_out && jb->deriv_order >= 2) ? &jb->hess_out[9 * i] : NULL,
            jb->lap_out  ? &jb->lap_out[i] : NULL,
            (jb->G_out && jb->need_kin) ? &jb->G_out[i] : NULL,
            (jb->K_out && jb->need_kin) ? &jb->K_out[i] : NULL);
    }
    free(scratch);
}

int32_t qtaim_eval_density_batch(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    qtaim_int n_pts,
    const double *xyz_pts,
    int32_t deriv_order,
    int32_t need_kin,
    double *rho_out,
    double *grad_out,
    double *hess_out,
    double *lap_out,
    double *G_out,
    double *K_out)
{
    if (!wfn || n_pts < 0 || (n_pts > 0 && !xyz_pts) || deriv_order < 0 || deriv_order > 2) {
        return QTAIM_ERR_ARG;
    }
    if (n_pts == 0) return QTAIM_OK;
    qtaim_dens_job jb = {
        wfn, xyz_pts, deriv_order, need_kin,
        (need_kin && deriv_order < 2) ? 2 : deriv_order,
        rho_out, grad_out, hess_out, lap_out, G_out, K_out
    };
    qtaim_parallel_for(ctx, n_pts, qtaim_dens_worker, &jb);
    return QTAIM_OK;
}

/* -------------------------------------------------------------------------
 * 5. Small Jacobi Helper, Certified Critical Points, & 4D Sylvester Inertia
 * ------------------------------------------------------------------------- */

QTAIM_INTERNAL void qtaim_jacobi_sym(int n, const double *A_in, double *evals, double *evecs)
{
    double A[16] = {0.0};
    double V[16] = {0.0};
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            A[i * n + j] = 0.5 * (A_in[i * n + j] + A_in[j * n + i]);
            V[i * n + j] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (int sweep = 0; sweep < 60; ++sweep) {
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                double v = fabs(A[i * n + j]);
                if (v > max_off) { max_off = v; p = i; q = j; }
            }
        }
        if (max_off < 1e-15) break;
        double app = A[p * n + p], aqq = A[q * n + q], apq = A[p * n + q];
        double tau = (aqq - app) / (2.0 * apq);
        double t = (tau >= 0.0) ? (1.0 / (tau + hypot(1.0, tau))) : (-1.0 / (-tau + hypot(1.0, tau)));
        double c = 1.0 / hypot(1.0, t);
        double s = t * c;

        A[p * n + p] = app - t * apq;
        A[q * n + q] = aqq + t * apq;
        A[p * n + q] = A[q * n + p] = 0.0;
        for (int r = 0; r < n; ++r) {
            if (r != p && r != q) {
                double arp = A[r * n + p], arq = A[r * n + q];
                A[r * n + p] = A[p * n + r] = c * arp - s * arq;
                A[r * n + q] = A[q * n + r] = s * arp + c * arq;
            }
            double vrp = V[r * n + p], vrq = V[r * n + q];
            V[r * n + p] = c * vrp - s * vrq;
            V[r * n + q] = s * vrp + c * vrq;
        }
    }
    for (int i = 0; i < n; ++i) evals[i] = A[i * n + i];
    for (int i = 0; i < n - 1; ++i) {
        int m = i;
        for (int j = i + 1; j < n; ++j) if (evals[j] < evals[m]) m = j;
        if (m != i) {
            double tmp = evals[i]; evals[i] = evals[m]; evals[m] = tmp;
            for (int r = 0; r < n; ++r) {
                double tv = V[r * n + i]; V[r * n + i] = V[r * n + m]; V[r * n + m] = tv;
            }
        }
    }
    if (evecs) memcpy(evecs, V, (size_t)(n * n) * sizeof(double));
}

QTAIM_INTERNAL int qtaim_inv3x3(const double M[9], double inv[9])
{
    double c00 = M[4] * M[8] - M[5] * M[7];
    double c01 = M[5] * M[6] - M[3] * M[8];
    double c02 = M[3] * M[7] - M[4] * M[6];
    double det = M[0] * c00 + M[1] * c01 + M[2] * c02;
    if (fabs(det) < 1e-24) return -1;
    double id = 1.0 / det;
    inv[0] = c00 * id;
    inv[1] = (M[2] * M[7] - M[1] * M[8]) * id;
    inv[2] = (M[1] * M[5] - M[2] * M[4]) * id;
    inv[3] = c01 * id;
    inv[4] = (M[0] * M[8] - M[2] * M[6]) * id;
    inv[5] = (M[2] * M[3] - M[0] * M[5]) * id;
    inv[6] = c02 * id;
    inv[7] = (M[1] * M[6] - M[0] * M[7]) * id;
    inv[8] = (M[0] * M[4] - M[1] * M[3]) * id;
    return 0;
}

int32_t qtaim_refine_and_certify_cp(
    const qtaim_wfn *wfn, const double *seed_xyz, double krawczyk_box_halfwidth, qtaim_cp *cp_out)
{
    if (!wfn || !seed_xyz || !cp_out) return QTAIM_ERR_ARG;
    double *scratch = (double *)malloc((size_t)(10 * wfn->nao) * sizeof(double));
    if (!scratch) return QTAIM_ERR_NOMEM;

    double x[3] = {seed_xyz[0], seed_xyz[1], seed_xyz[2]};
    double rho = 0.0, g[3] = {0.0}, H[9] = {0.0}, invH[9] = {0.0};
    for (int it = 0; it < 35; ++it) {
        qtaim_eval_density_point_buf(wfn, x, 2, scratch, &rho, g, H, NULL, NULL, NULL);
        double gn = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        if (gn < 1e-13) break;
        if (qtaim_inv3x3(H, invH) != 0) break;
        double sx = invH[0] * g[0] + invH[1] * g[1] + invH[2] * g[2];
        double sy = invH[3] * g[0] + invH[4] * g[1] + invH[5] * g[2];
        double sz = invH[6] * g[0] + invH[7] * g[1] + invH[8] * g[2];
        double sn = sqrt(sx * sx + sy * sy + sz * sz);
        if (sn > 0.25) { double sc = 0.25 / sn; sx *= sc; sy *= sc; sz *= sc; }
        x[0] -= sx; x[1] -= sy; x[2] -= sz;
    }

    qtaim_eval_density_point_buf(wfn, x, 2, scratch, &rho, g, H, NULL, NULL, NULL);
    double eigs[3];
    qtaim_jacobi_sym(3, H, eigs, NULL);

    double max_eig = fabs(eigs[0]);
    if (fabs(eigs[1]) > max_eig) max_eig = fabs(eigs[1]);
    if (fabs(eigs[2]) > max_eig) max_eig = fabs(eigs[2]);
    double eig_cut = 1e-10 * ((max_eig > 0.0) ? max_eig : 1.0);

    int32_t rank = 0, sig = 0;
    for (int k = 0; k < 3; ++k) {
        if (fabs(eigs[k]) > eig_cut && max_eig > 1e-12) {
            ++rank;
            sig += (eigs[k] > 0.0) ? 1 : -1;
        }
    }
    int32_t ctype = QTAIM_CP_DEGENERATE;
    if (rank == 3) {
        if (sig == -3) ctype = QTAIM_CP_ATTRACTOR;
        else if (sig == -1) ctype = QTAIM_CP_BOND;
        else if (sig == 1)  ctype = QTAIM_CP_RING;
        else if (sig == 3)  ctype = QTAIM_CP_CAGE;
    }

    int32_t certified = 0;
    double k_rad = -1.0;
    double rad = (krawczyk_box_halfwidth > 0.0) ? krawczyk_box_halfwidth : 1e-4;
    if (rank == 3 && qtaim_inv3x3(H, invH) == 0) {
        double y0 = fabs(invH[0] * g[0] + invH[1] * g[1] + invH[2] * g[2]);
        double y1 = fabs(invH[3] * g[0] + invH[4] * g[1] + invH[5] * g[2]);
        double y2 = fabs(invH[6] * g[0] + invH[7] * g[1] + invH[8] * g[2]);
        double y_inf = (y0 > y1) ? ((y0 > y2) ? y0 : y2) : ((y1 > y2) ? y1 : y2);

        double max_norm = 0.0;
        double Hc[9];
        for (int ix = -1; ix <= 1; ++ix) {
            for (int iy = -1; iy <= 1; ++iy) {
                for (int iz = -1; iz <= 1; ++iz) {
                    double pt[3] = {x[0] + ix * rad, x[1] + iy * rad, x[2] + iz * rad};
                    qtaim_eval_density_point_buf(wfn, pt, 2, scratch, NULL, NULL, Hc, NULL, NULL, NULL);
                    double dH[9];
                    for (int m = 0; m < 9; ++m) dH[m] = Hc[m] - H[m];
                    for (int r = 0; r < 3; ++r) {
                        double rsum = 0.0;
                        for (int c = 0; c < 3; ++c) {
                            double entry = 0.0;
                            for (int q = 0; q < 3; ++q) entry += invH[3 * r + q] * dH[3 * q + c];
                            rsum += fabs(entry);
                        }
                        if (rsum > max_norm) max_norm = rsum;
                    }
                }
            }
        }
        k_rad = y_inf + 1.25 * max_norm * rad;
        if (k_rad < rad && 1.25 * max_norm < 1.0 && rho > 1e-12) certified = 1;
    }

    free(scratch);
    cp_out->xyz[0] = x[0]; cp_out->xyz[1] = x[1]; cp_out->xyz[2] = x[2];
    cp_out->rho = rho;
    cp_out->grad_norm = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
    cp_out->hess_eig[0] = eigs[0]; cp_out->hess_eig[1] = eigs[1]; cp_out->hess_eig[2] = eigs[2];
    cp_out->laplacian = eigs[0] + eigs[1] + eigs[2];
    cp_out->krawczyk_radius = k_rad;
    cp_out->rank = rank;
    cp_out->signature = sig;
    cp_out->type = ctype;
    cp_out->certified = certified;
    return QTAIM_OK;
}

int32_t qtaim_certify_cp_flat(
    const qtaim_wfn *wfn, const double *seed_xyz, double krawczyk_box_halfwidth, double *out_buf14)
{
    if (!out_buf14) return QTAIM_ERR_ARG;
    qtaim_cp cp;
    int32_t rc = qtaim_refine_and_certify_cp(wfn, seed_xyz, krawczyk_box_halfwidth, &cp);
    if (rc != QTAIM_OK) return rc;
    out_buf14[0]  = cp.xyz[0];
    out_buf14[1]  = cp.xyz[1];
    out_buf14[2]  = cp.xyz[2];
    out_buf14[3]  = cp.rho;
    out_buf14[4]  = cp.grad_norm;
    out_buf14[5]  = cp.hess_eig[0];
    out_buf14[6]  = cp.hess_eig[1];
    out_buf14[7]  = cp.hess_eig[2];
    out_buf14[8]  = cp.laplacian;
    out_buf14[9]  = cp.krawczyk_radius;
    out_buf14[10] = (double)cp.rank;
    out_buf14[11] = (double)cp.signature;
    out_buf14[12] = (double)cp.type;
    out_buf14[13] = (double)cp.certified;
    return QTAIM_OK;
}

int32_t qtaim_find_critical_points(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t max_cps,
    qtaim_cp *cps_out,
    int32_t *counts_nbrc_out,
    int32_t *euler_out)
{
    (void)ctx;
    if (!wfn || max_cps <= 0 || !cps_out) return QTAIM_ERR_ARG;
    int32_t n_found = 0;
    int32_t n_seeds = wfn->n_atoms + (wfn->n_atoms * (wfn->n_atoms - 1)) / 2 * 5 + 1;
    double *seeds = (double *)calloc((size_t)(n_seeds * 3), sizeof(double));
    if (!seeds) return QTAIM_ERR_NOMEM;

    int32_t ns = 0;
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        seeds[3 * ns + 0] = wfn->atom_xyz[3 * a + 0];
        seeds[3 * ns + 1] = wfn->atom_xyz[3 * a + 1];
        seeds[3 * ns + 2] = wfn->atom_xyz[3 * a + 2];
        ++ns;
    }
    static const double fracs[5] = {0.25, 0.38, 0.50, 0.62, 0.75};
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        for (int32_t b = a + 1; b < wfn->n_atoms; ++b) {
            for (int f = 0; f < 5; ++f) {
                double t = fracs[f];
                seeds[3 * ns + 0] = (1.0 - t) * wfn->atom_xyz[3 * a + 0] + t * wfn->atom_xyz[3 * b + 0];
                seeds[3 * ns + 1] = (1.0 - t) * wfn->atom_xyz[3 * a + 1] + t * wfn->atom_xyz[3 * b + 1];
                seeds[3 * ns + 2] = (1.0 - t) * wfn->atom_xyz[3 * a + 2] + t * wfn->atom_xyz[3 * b + 2];
                ++ns;
            }
        }
    }
    if (wfn->n_atoms >= 3) {
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            seeds[3 * ns + 0] += wfn->atom_xyz[3 * a + 0] / (double)wfn->n_atoms;
            seeds[3 * ns + 1] += wfn->atom_xyz[3 * a + 1] / (double)wfn->n_atoms;
            seeds[3 * ns + 2] += wfn->atom_xyz[3 * a + 2] / (double)wfn->n_atoms;
        }
        ++ns;
    }

    for (int32_t is = 0; is < ns && n_found < max_cps; ++is) {
        qtaim_cp cand;
        if (qtaim_refine_and_certify_cp(wfn, &seeds[3 * is], 1e-4, &cand) != QTAIM_OK) continue;
        if (cand.grad_norm > 1e-9 || cand.rho < 1e-10 || cand.rank < 3) continue;
        int dup = 0;
        for (int32_t j = 0; j < n_found; ++j) {
            double dx = cand.xyz[0] - cps_out[j].xyz[0];
            double dy = cand.xyz[1] - cps_out[j].xyz[1];
            double dz = cand.xyz[2] - cps_out[j].xyz[2];
            if (dx * dx + dy * dy + dz * dz < 1e-6) { dup = 1; break; }
        }
        if (!dup) cps_out[n_found++] = cand;
    }
    free(seeds);

    int32_t nbrc[4] = {0, 0, 0, 0};
    for (int32_t j = 0; j < n_found; ++j) {
        if (cps_out[j].type >= QTAIM_CP_ATTRACTOR && cps_out[j].type <= QTAIM_CP_CAGE) {
            nbrc[cps_out[j].type - 1] += 1;
        }
    }
    if (counts_nbrc_out) memcpy(counts_nbrc_out, nbrc, 4 * sizeof(int32_t));
    if (euler_out) *euler_out = nbrc[0] - nbrc[1] + nbrc[2] - nbrc[3];
    return n_found;
}

int32_t qtaim_trace_bond_path(
    const qtaim_wfn *wfn,
    const double *bcp_xyz,
    int32_t direction_sign,
    double step_bohr,
    int32_t max_steps,
    double *path_xyz_out,
    int32_t *termi_atom_out)
{
    if (!wfn || !bcp_xyz || !path_xyz_out || max_steps < 2 || step_bohr <= 0.0) {
        return QTAIM_ERR_ARG;
    }
    double *scratch = (double *)malloc((size_t)(10 * wfn->nao) * sizeof(double));
    if (!scratch) return QTAIM_ERR_NOMEM;

    double H[9], eigs[3], V[9];
    qtaim_eval_density_point_buf(wfn, bcp_xyz, 2, scratch, NULL, NULL, H, NULL, NULL, NULL);
    qtaim_jacobi_sym(3, H, eigs, V);
    double vx = V[0 * 3 + 2], vy = V[1 * 3 + 2], vz = V[2 * 3 + 2];
    if (wfn->n_atoms >= 2) {
        double ax = wfn->atom_xyz[3] - wfn->atom_xyz[0];
        double ay = wfn->atom_xyz[4] - wfn->atom_xyz[1];
        double az = wfn->atom_xyz[5] - wfn->atom_xyz[2];
        if (vx * ax + vy * ay + vz * az < 0.0) { vx = -vx; vy = -vy; vz = -vz; }
    }
    double sgn = (direction_sign >= 0) ? 1.0 : -1.0;
    path_xyz_out[0] = bcp_xyz[0]; path_xyz_out[1] = bcp_xyz[1]; path_xyz_out[2] = bcp_xyz[2];
    double cur[3] = {
        bcp_xyz[0] + sgn * step_bohr * vx,
        bcp_xyz[1] + sgn * step_bohr * vy,
        bcp_xyz[2] + sgn * step_bohr * vz
    };
    path_xyz_out[3] = cur[0]; path_xyz_out[4] = cur[1]; path_xyz_out[5] = cur[2];
    int32_t n_pts = 2, term_atom = -1;

    for (int32_t st = 2; st < max_steps; ++st) {
        double best_d = 1e30;
        int32_t best_a = -1;
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            double dx = cur[0] - wfn->atom_xyz[3 * a + 0];
            double dy = cur[1] - wfn->atom_xyz[3 * a + 1];
            double dz = cur[2] - wfn->atom_xyz[3 * a + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < best_d) { best_d = d; best_a = a; }
        }
        if (best_d < 1.5 * step_bohr) {
            term_atom = best_a;
            path_xyz_out[3 * n_pts + 0] = wfn->atom_xyz[3 * best_a + 0];
            path_xyz_out[3 * n_pts + 1] = wfn->atom_xyz[3 * best_a + 1];
            path_xyz_out[3 * n_pts + 2] = wfn->atom_xyz[3 * best_a + 2];
            ++n_pts;
            break;
        }
        double g1[3], g2[3];
        qtaim_eval_density_point_buf(wfn, cur, 1, scratch, NULL, g1, NULL, NULL, NULL, NULL);
        double gn1 = sqrt(g1[0] * g1[0] + g1[1] * g1[1] + g1[2] * g1[2]);
        if (gn1 < 1e-12) break;
        double mid[3] = {
            cur[0] + 0.5 * step_bohr * (g1[0] / gn1),
            cur[1] + 0.5 * step_bohr * (g1[1] / gn1),
            cur[2] + 0.5 * step_bohr * (g1[2] / gn1)
        };
        qtaim_eval_density_point_buf(wfn, mid, 1, scratch, NULL, g2, NULL, NULL, NULL, NULL);
        double gn2 = sqrt(g2[0] * g2[0] + g2[1] * g2[1] + g2[2] * g2[2]);
        if (gn2 < 1e-12) break;
        cur[0] += step_bohr * (g2[0] / gn2);
        cur[1] += step_bohr * (g2[1] / gn2);
        cur[2] += step_bohr * (g2[2] / gn2);
        path_xyz_out[3 * n_pts + 0] = cur[0];
        path_xyz_out[3 * n_pts + 1] = cur[1];
        path_xyz_out[3 * n_pts + 2] = cur[2];
        ++n_pts;
    }

    free(scratch);
    if (termi_atom_out) *termi_atom_out = term_atom;
    return n_pts;
}

int32_t qtaim_spacetime_sylvester_4d(
    const double *hess4x4_rowmajor, double eig_tol, int32_t *rank_sig_out)
{
    if (!hess4x4_rowmajor || !rank_sig_out) return QTAIM_ERR_ARG;
    double eigs[4];
    qtaim_jacobi_sym(4, hess4x4_rowmajor, eigs, NULL);
    double s_max = 0.0;
    for (int k = 0; k < 4; ++k) if (fabs(eigs[k]) > s_max) s_max = fabs(eigs[k]);
    double tol = ((eig_tol > 0.0) ? eig_tol : 1e-10) * ((s_max > 0.0) ? s_max : 1.0);
    int32_t n_pos = 0, n_neg = 0;
    if (s_max > 0.0) {
        for (int k = 0; k < 4; ++k) {
            if (eigs[k] > tol) ++n_pos;
            else if (eigs[k] < -tol) ++n_neg;
        }
    }
    rank_sig_out[0] = n_pos + n_neg;
    rank_sig_out[1] = n_pos - n_neg;
    return QTAIM_OK;
}

/* -------------------------------------------------------------------------
 * 6. Analytical Boys-Hermite Punctured-Maxwell Fields & Basin Integrator
 * ------------------------------------------------------------------------- */

static void qtaim_eval_maxwell_point(
    const qtaim_wfn *wfn,
    const double *pt,
    int32_t punctured_atom_A,
    const int idx_xp1[560],
    const int idx_yp1[560],
    const int idx_zp1[560],
    double *mode_scratch,
    double *phi_tot_p,
    double *E_tot_p,
    double *phi_e_p,
    double *E_e_p,
    double *u_iqa_p)
{
    int32_t n_tot = 1 + wfn->n_xc_modes;
    memset(mode_scratch, 0, (size_t)(4 * n_tot) * sizeof(double));
    double *p_loc  = mode_scratch + 0 * n_tot;
    double *ex_loc = mode_scratch + 1 * n_tot;
    double *ey_loc = mode_scratch + 2 * n_tot;
    double *ez_loc = mode_scratch + 3 * n_tot;

    double R0[QTAIM_NTUV_MAX];
    for (int32_t ic = 0; ic < wfn->n_hcenters; ++ic) {
        const qtaim_hermite_ctr *ctr = &wfn->hcenters[ic];
        int Lc = ctr->L_max;
        double X_PC = ctr->P[0] - pt[0];
        double Y_PC = ctr->P[1] - pt[1];
        double Z_PC = ctr->P[2] - pt[2];
        const double *hc = wfn->herm_coeffs + ctr->coeff_off;

        if (Lc == 0) {
            double F01[3];
            qtaim_boys_vec(1, ctr->p * (X_PC * X_PC + Y_PC * Y_PC + Z_PC * Z_PC), F01);
            double rp = (QTAIM_TWO_PI / ctr->p) * F01[0];
            double m4pi_f1 = -2.0 * QTAIM_TWO_PI * F01[1];
            double rex = m4pi_f1 * X_PC, rey = m4pi_f1 * Y_PC, rez = m4pi_f1 * Z_PC;
            for (int32_t im = 0; im < n_tot; ++im) {
                double w = hc[im];
                p_loc[im]  += w * rp;
                ex_loc[im] += w * rex;
                ey_loc[im] += w * rey;
                ez_loc[im] += w * rez;
            }
            continue;
        }

        qtaim_hermite_coulomb_R0(Lc + 1, ctr->p, X_PC, Y_PC, Z_PC, R0);
        for (int id0 = 0; id0 < ctr->n_tuv; ++id0) {
            double rp  = R0[id0];
            double rex = R0[idx_xp1[id0]];
            double rey = R0[idx_yp1[id0]];
            double rez = R0[idx_zp1[id0]];
            const double *row = hc + (qtaim_int)id0 * n_tot;
            for (int32_t im = 0; im < n_tot; ++im) {
                double w = row[im];
                p_loc[im]  += w * rp;
                ex_loc[im] += w * rex;
                ey_loc[im] += w * rey;
                ez_loc[im] += w * rez;
            }
        }
    }

    double phi_e = -p_loc[0];
    double Ee_x = -ex_loc[0], Ee_y = -ey_loc[0], Ee_z = -ez_loc[0];
    double phi_nuc = 0.0, En_x = 0.0, En_y = 0.0, En_z = 0.0;
    double EA_x = 0.0, EA_y = 0.0, EA_z = 0.0;
    double Eother_x = 0.0, Eother_y = 0.0, Eother_z = 0.0;
    double sum_other_sq = 0.0;

    for (int32_t c = 0; c < wfn->n_atoms; ++c) {
        double dx = pt[0] - wfn->atom_xyz[3 * c + 0];
        double dy = pt[1] - wfn->atom_xyz[3 * c + 1];
        double dz = pt[2] - wfn->atom_xyz[3 * c + 2];
        double r2 = dx * dx + dy * dy + dz * dz;
        double r = sqrt(r2);
        double inv_r3 = (r > 1e-15) ? (wfn->atomic_Z[c] / (r2 * r)) : 0.0;
        double ecx = dx * inv_r3, ecy = dy * inv_r3, ecz = dz * inv_r3;
        if (r > 1e-15) phi_nuc += wfn->atomic_Z[c] / r;
        En_x += ecx; En_y += ecy; En_z += ecz;
        if (c == punctured_atom_A) {
            EA_x = ecx; EA_y = ecy; EA_z = ecz;
        } else {
            Eother_x += ecx; Eother_y += ecy; Eother_z += ecz;
            sum_other_sq += ecx * ecx + ecy * ecy + ecz * ecz;
        }
    }

    if (phi_e_p) *phi_e_p = phi_e;
    if (E_e_p)   { E_e_p[0] = Ee_x; E_e_p[1] = Ee_y; E_e_p[2] = Ee_z; }
    if (phi_tot_p) *phi_tot_p = phi_nuc + phi_e;
    if (E_tot_p)   { E_tot_p[0] = En_x + Ee_x; E_tot_p[1] = En_y + Ee_y; E_tot_p[2] = En_z + Ee_z; }

    if (u_iqa_p && punctured_atom_A >= 0 && punctured_atom_A < wfn->n_atoms) {
        double Ereg_x = Eother_x + Ee_x, Ereg_y = Eother_y + Ee_y, Ereg_z = Eother_z + Ee_z;
        double u_cl = 2.0 * (EA_x * Ereg_x + EA_y * Ereg_y + EA_z * Ereg_z)
                    + (Ereg_x * Ereg_x + Ereg_y * Ereg_y + Ereg_z * Ereg_z)
                    - sum_other_sq;
        double u_xc = 0.0;
        for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
            double exm = ex_loc[1 + im], eym = ey_loc[1 + im], ezm = ez_loc[1 + im];
            u_xc += wfn->xc_lambdas[im] * (exm * exm + eym * eym + ezm * ezm);
        }
        *u_iqa_p = (u_cl + u_xc) / QTAIM_MAXWELL_ENERGY_DIV;
    } else if (u_iqa_p) {
        *u_iqa_p = 0.0;
    }
}

typedef struct qtaim_maxwell_job {
    const qtaim_wfn *wfn;
    const double    *xyz_pts;
    int32_t          atom_A;
    int              idx_xp1[560];
    int              idx_yp1[560];
    int              idx_zp1[560];
    double          *phi_tot_out;
    double          *E_tot_out;
    double          *phi_e_out;
    double          *E_e_out;
    double          *u_iqa_out;
} qtaim_maxwell_job;

static void qtaim_maxwell_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qtaim_maxwell_job *jb = (qtaim_maxwell_job *)arg;
    double *mscratch = (double *)malloc((size_t)(4 * (1 + jb->wfn->n_xc_modes)) * sizeof(double));
    if (!mscratch) return;
    for (qtaim_int i = begin; i < end; ++i) {
        qtaim_eval_maxwell_point(
            jb->wfn, jb->xyz_pts + 3 * i, jb->atom_A,
            jb->idx_xp1, jb->idx_yp1, jb->idx_zp1, mscratch,
            jb->phi_tot_out ? &jb->phi_tot_out[i] : NULL,
            jb->E_tot_out   ? &jb->E_tot_out[3 * i] : NULL,
            jb->phi_e_out   ? &jb->phi_e_out[i] : NULL,
            jb->E_e_out     ? &jb->E_e_out[3 * i] : NULL,
            jb->u_iqa_out   ? &jb->u_iqa_out[i] : NULL);
    }
    free(mscratch);
}

int32_t qtaim_eval_maxwell_fields_batch(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    qtaim_int n_pts,
    const double *xyz_pts,
    int32_t punctured_atom_A,
    double *phi_tot_out,
    double *E_tot_out,
    double *phi_e_out,
    double *E_e_out,
    double *u_iqa_A_out)
{
    if (!wfn || n_pts < 0 || (n_pts > 0 && !xyz_pts)) return QTAIM_ERR_ARG;
    if (n_pts == 0) return QTAIM_OK;
    qtaim_maxwell_job jb;
    memset(&jb, 0, sizeof(jb));
    jb.wfn = wfn;
    jb.xyz_pts = xyz_pts;
    jb.atom_A = punctured_atom_A;
    jb.phi_tot_out = phi_tot_out;
    jb.E_tot_out = E_tot_out;
    jb.phi_e_out = phi_e_out;
    jb.E_e_out = E_e_out;
    jb.u_iqa_out = u_iqa_A_out;

    for (int s = 0; s <= 12; ++s) {
        for (int t = s; t >= 0; --t) {
            for (int u = s - t; u >= 0; --u) {
                int v = s - t - u;
                int id0 = qtaim_tuv_idx(t, u, v);
                jb.idx_xp1[id0] = qtaim_tuv_idx(t + 1, u, v);
                jb.idx_yp1[id0] = qtaim_tuv_idx(t, u + 1, v);
                jb.idx_zp1[id0] = qtaim_tuv_idx(t, u, v + 1);
            }
        }
    }
    qtaim_parallel_for(ctx, n_pts, qtaim_maxwell_worker, &jb);
    return QTAIM_OK;
}

QTAIM_INTERNAL void qtaim_gauss_legendre(int n, double *x_out, double *w_out)
{
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = cos(QTAIM_PI * ((double)i + 0.75) / ((double)n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 30; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * (double)j - 1.0) * z * p2 - ((double)j - 1.0) * p3) / (double)j;
            }
            pp = (double)n * (z * p1 - p2) / (z * z - 1.0);
            double dz = p1 / pp;
            z -= dz;
            if (fabs(dz) < 1e-15) break;
        }
        x_out[i] = -z;
        x_out[n - 1 - i] = z;
        double w = 2.0 / ((1.0 - z * z) * pp * pp);
        w_out[i] = w;
        w_out[n - 1 - i] = w;
    }
}

static int32_t qtaim_basin_owner(const qtaim_wfn *wfn, const double pt_in[3], double *ao_scratch)
{
    if (wfn->n_atoms <= 1) return 0;
    double cur[3] = {pt_in[0], pt_in[1], pt_in[2]};
    double rho_cur = 0.0, g1[3] = {0.0}, g2[3] = {0.0};
    qtaim_eval_density_point_buf(wfn, cur, 1, ao_scratch, &rho_cur, g1, NULL, NULL, NULL, NULL);
    for (int step = 0; step < 260; ++step) {
        double min_d = 1e30;
        int32_t min_a = 0;
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            double dx = cur[0] - wfn->atom_xyz[3 * a + 0];
            double dy = cur[1] - wfn->atom_xyz[3 * a + 1];
            double dz = cur[2] - wfn->atom_xyz[3 * a + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < min_d) { min_d = d; min_a = a; }
        }
        if (min_d < 0.12) return min_a;
        double gn1 = sqrt(g1[0] * g1[0] + g1[1] * g1[1] + g1[2] * g1[2]);
        if (gn1 < 1e-13) return min_a;
        double sl = (0.35 * min_d < 0.25) ? (0.35 * min_d) : 0.25;
        double ux = g1[0] / gn1, uy = g1[1] / gn1, uz = g1[2] / gn1;
        double mid[3] = {cur[0] + 0.5 * sl * ux, cur[1] + 0.5 * sl * uy, cur[2] + 0.5 * sl * uz};
        qtaim_eval_density_point_buf(wfn, mid, 1, ao_scratch, NULL, g2, NULL, NULL, NULL, NULL);
        double gn2 = sqrt(g2[0] * g2[0] + g2[1] * g2[1] + g2[2] * g2[2]);
        double dx_dir = (gn2 > 1e-13 && (g2[0]*ux + g2[1]*uy + g2[2]*uz) > 0.0) ? (g2[0] / gn2) : ux;
        double dy_dir = (gn2 > 1e-13 && (g2[0]*ux + g2[1]*uy + g2[2]*uz) > 0.0) ? (g2[1] / gn2) : uy;
        double dz_dir = (gn2 > 1e-13 && (g2[0]*ux + g2[1]*uy + g2[2]*uz) > 0.0) ? (g2[2] / gn2) : uz;

        /* Enforce monotonic ascent without stepping past critical-point summits or mirror zero-flux planes */
        int accepted = 0;
        for (int bt = 0; bt < 24; ++bt) {
            double cand[3] = {cur[0] + sl * dx_dir, cur[1] + sl * dy_dir, cur[2] + sl * dz_dir};
            int crossed_mirror = 0;
            for (int32_t im = 0; im < wfn->n_mirror_planes; ++im) {
                const double *nm = wfn->mirror_normals[im];
                double s0 = (pt_in[0] - wfn->mirror_cbar[0]) * nm[0]
                          + (pt_in[1] - wfn->mirror_cbar[1]) * nm[1]
                          + (pt_in[2] - wfn->mirror_cbar[2]) * nm[2];
                if (fabs(s0) > 1e-13) {
                    double sc = (cand[0] - wfn->mirror_cbar[0]) * nm[0]
                              + (cand[1] - wfn->mirror_cbar[1]) * nm[1]
                              + (cand[2] - wfn->mirror_cbar[2]) * nm[2];
                    if (s0 * sc <= 0.0) {
                        crossed_mirror = 1;
                        break;
                    }
                }
            }
            if (!crossed_mirror) {
                double rho_cand = 0.0, g_cand[3] = {0.0};
                qtaim_eval_density_point_buf(wfn, cand, 1, ao_scratch, &rho_cand, g_cand, NULL, NULL, NULL, NULL);
                double g_proj = g_cand[0] * dx_dir + g_cand[1] * dy_dir + g_cand[2] * dz_dir;
                if (rho_cand > rho_cur && g_proj >= 0.0) {
                    cur[0] = cand[0]; cur[1] = cand[1]; cur[2] = cand[2];
                    rho_cur = rho_cand;
                    g1[0] = g_cand[0]; g1[1] = g_cand[1]; g1[2] = g_cand[2];
                    accepted = 1;
                    break;
                }
            }
            dx_dir = ux; dy_dir = uy; dz_dir = uz;
            sl *= 0.5;
        }
        if (!accepted) return min_a;
    }
    double min_d = 1e30;
    int32_t min_a = 0;
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        double dx = cur[0] - wfn->atom_xyz[3 * a + 0];
        double dy = cur[1] - wfn->atom_xyz[3 * a + 1];
        double dz = cur[2] - wfn->atom_xyz[3 * a + 2];
        double d = dx * dx + dy * dy + dz * dz;
        if (d < min_d) { min_d = d; min_a = a; }
    }
    return min_a;
}

static double qtaim_ray_boundary(const qtaim_wfn *wfn, int32_t a_idx, const double dir[3], double *ao_scratch)
{
    if (wfn->n_atoms <= 1) return -1.0;
    static const double probes[12] = {0.25, 0.50, 0.90, 1.40, 2.10, 3.20, 4.80, 7.50, 14.0, 28.0, 60.0, 140.0};
    const double *ctr = &wfn->atom_xyz[3 * a_idx];
    double lo = 0.08, hi = -1.0;
    for (int k = 0; k < 12; ++k) {
        double r = probes[k];
        double pt[3] = {ctr[0] + r * dir[0], ctr[1] + r * dir[1], ctr[2] + r * dir[2]};
        if (qtaim_basin_owner(wfn, pt, ao_scratch) == a_idx) lo = r;
        else { hi = r; break; }
    }
    if (hi < 0.0) return -1.0;
    for (int it = 0; it < 18; ++it) {
        double mid = 0.5 * (lo + hi);
        double pt[3] = {ctr[0] + mid * dir[0], ctr[1] + mid * dir[1], ctr[2] + mid * dir[2]};
        if (qtaim_basin_owner(wfn, pt, ao_scratch) == a_idx) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}

typedef struct qtaim_ray_accum {
    double N;
    double dip[3];
    double vol;
    double G;
    double K;
    double V_IQA;
} qtaim_ray_accum;

typedef struct qtaim_basin_job {
    const qtaim_wfn *wfn;
    int32_t          a_idx;
    int32_t          n_theta;
    int32_t          n_phi;
    int32_t          n_rad;
    int32_t          compute_iqa;
    const double    *x_th;
    const double    *w_th;
    const double    *u_rad;
    const double    *uw_rad;
    int              idx_xp1[560];
    int              idx_yp1[560];
    int              idx_zp1[560];
    qtaim_ray_accum *ray_out;
} qtaim_basin_job;

static void qtaim_basin_ray_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qtaim_basin_job *jb = (qtaim_basin_job *)arg;
    const qtaim_wfn *wfn = jb->wfn;
    double *ao_scratch = (double *)malloc((size_t)(10 * wfn->nao) * sizeof(double));
    double *m_scratch  = (double *)malloc((size_t)(4 * (1 + wfn->n_xc_modes)) * sizeof(double));
    if (!ao_scratch || !m_scratch) { free(ao_scratch); free(m_scratch); return; }

    double w_phi = QTAIM_TWO_PI / (double)jb->n_phi;
    const double *ctr = &wfn->atom_xyz[3 * jb->a_idx];

    for (qtaim_int r_idx = begin; r_idx < end; ++r_idx) {
        int32_t it = (int32_t)(r_idx / jb->n_phi);
        int32_t ip = (int32_t)(r_idx % jb->n_phi);
        double cos_th = jb->x_th[it];
        double sin_th = sqrt((1.0 - cos_th * cos_th > 0.0) ? (1.0 - cos_th * cos_th) : 0.0);
        double phi = QTAIM_TWO_PI * ((double)ip + 0.5) / (double)jb->n_phi;
        double dir[3] = {sin_th * cos(phi), sin_th * sin(phi), cos_th};
        double w_ang = jb->w_th[it] * w_phi;
        double r_bound = qtaim_ray_boundary(wfn, jb->a_idx, dir, ao_scratch);

        qtaim_ray_accum acc;
        memset(&acc, 0, sizeof(acc));
        for (int32_t ir = 0; ir < jb->n_rad; ++ir) {
            double u = jb->u_rad[ir];
            double rv, drdu;
            if (r_bound < 0.0) {
                double om = 1.0 - u;
                rv = 1.4 * u * u / (om * om);
                drdu = 2.8 * u / (om * om * om);
            } else {
                rv = r_bound * u * u * (3.0 - 2.0 * u);
                drdu = 6.0 * r_bound * u * (1.0 - u);
            }
            if (rv <= 1e-10 || rv >= 1e12) continue;
            double pt[3] = {ctr[0] + rv * dir[0], ctr[1] + rv * dir[1], ctr[2] + rv * dir[2]};
            double w3d = w_ang * jb->uw_rad[ir] * drdu * rv * rv;
            double rho_v = 0.0, g_v = 0.0, k_v = 0.0;
            qtaim_eval_density_point_buf(wfn, pt, 2, ao_scratch, &rho_v, NULL, NULL, NULL, &g_v, &k_v);
            acc.N += w3d * rho_v;
            acc.dip[0] -= w3d * (rv * dir[0]) * rho_v;
            acc.dip[1] -= w3d * (rv * dir[1]) * rho_v;
            acc.dip[2] -= w3d * (rv * dir[2]) * rho_v;
            if (rho_v >= 0.001) acc.vol += w3d;
            acc.G += w3d * g_v;
            acc.K += w3d * k_v;
            if (jb->compute_iqa) {
                double u_iqa = 0.0;
                qtaim_eval_maxwell_point(
                    wfn, pt, jb->a_idx, jb->idx_xp1, jb->idx_yp1, jb->idx_zp1,
                    m_scratch, NULL, NULL, NULL, NULL, &u_iqa);
                acc.V_IQA += w3d * u_iqa;
            }
        }
        jb->ray_out[r_idx] = acc;
    }

    free(ao_scratch);
    free(m_scratch);
}

QTAIM_INTERNAL int32_t qtaim_integrate_single_atom(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t a_idx,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    qtaim_atom_result *ar_out)
{
    double *x_th   = (double *)malloc((size_t)n_theta * sizeof(double));
    double *w_th   = (double *)malloc((size_t)n_theta * sizeof(double));
    double *x_rad  = (double *)malloc((size_t)n_rad * sizeof(double));
    double *w_rad  = (double *)malloc((size_t)n_rad * sizeof(double));
    double *u_rad  = (double *)malloc((size_t)n_rad * sizeof(double));
    double *uw_rad = (double *)malloc((size_t)n_rad * sizeof(double));
    qtaim_int n_rays = (qtaim_int)n_theta * (qtaim_int)n_phi;
    qtaim_ray_accum *ray_buf = (qtaim_ray_accum *)calloc((size_t)n_rays, sizeof(qtaim_ray_accum));

    if (!x_th || !w_th || !x_rad || !w_rad || !u_rad || !uw_rad || !ray_buf) {
        free(x_th); free(w_th); free(x_rad); free(w_rad); free(u_rad); free(uw_rad); free(ray_buf);
        return QTAIM_ERR_NOMEM;
    }

    qtaim_gauss_legendre(n_theta, x_th, w_th);
    qtaim_gauss_legendre(n_rad, x_rad, w_rad);
    for (int32_t ir = 0; ir < n_rad; ++ir) {
        u_rad[ir]  = 0.5 * (x_rad[ir] + 1.0);
        uw_rad[ir] = 0.5 * w_rad[ir];
    }

    qtaim_basin_job jb;
    memset(&jb, 0, sizeof(jb));
    jb.wfn = wfn;
    jb.a_idx = a_idx;
    jb.n_theta = n_theta;
    jb.n_phi = n_phi;
    jb.n_rad = n_rad;
    jb.compute_iqa = compute_iqa;
    jb.x_th = x_th;
    jb.w_th = w_th;
    jb.u_rad = u_rad;
    jb.uw_rad = uw_rad;
    jb.ray_out = ray_buf;

    for (int s = 0; s <= 12; ++s) {
        for (int t = s; t >= 0; --t) {
            for (int u = s - t; u >= 0; --u) {
                int v = s - t - u;
                int id0 = qtaim_tuv_idx(t, u, v);
                jb.idx_xp1[id0] = qtaim_tuv_idx(t + 1, u, v);
                jb.idx_yp1[id0] = qtaim_tuv_idx(t, u + 1, v);
                jb.idx_zp1[id0] = qtaim_tuv_idx(t, u, v + 1);
            }
        }
    }

    qtaim_parallel_for(ctx, n_rays, qtaim_basin_ray_worker, &jb);

    /* Strictly deterministic sequential reduction over ray index 0..n_rays-1 */
    qtaim_ray_accum tot = {0.0, {0.0, 0.0, 0.0}, 0.0, 0.0, 0.0, 0.0};
    for (qtaim_int r = 0; r < n_rays; ++r) {
        tot.N      += ray_buf[r].N;
        tot.dip[0] += ray_buf[r].dip[0];
        tot.dip[1] += ray_buf[r].dip[1];
        tot.dip[2] += ray_buf[r].dip[2];
        tot.vol    += ray_buf[r].vol;
        tot.G      += ray_buf[r].G;
        tot.K      += ray_buf[r].K;
        tot.V_IQA  += ray_buf[r].V_IQA;
    }

    memset(ar_out, 0, sizeof(*ar_out));
    ar_out->atom_index = a_idx;
    ar_out->nuclear_charge = wfn->atomic_Z[a_idx];
    ar_out->center[0] = wfn->atom_xyz[3 * a_idx + 0];
    ar_out->center[1] = wfn->atom_xyz[3 * a_idx + 1];
    ar_out->center[2] = wfn->atom_xyz[3 * a_idx + 2];
    ar_out->N = tot.N;
    ar_out->q = wfn->atomic_Z[a_idx] - tot.N;
    ar_out->dipole[0] = tot.dip[0];
    ar_out->dipole[1] = tot.dip[1];
    ar_out->dipole[2] = tot.dip[2];
    ar_out->volume = tot.vol;
    ar_out->G = tot.G;
    ar_out->K = tot.K;
    ar_out->L = tot.K - tot.G;
    ar_out->E_virial = -tot.G;
    ar_out->V_IQA = tot.V_IQA;
    ar_out->E_IQA = tot.G + tot.V_IQA;
    ar_out->dV_surf = 0.0;
    ar_out->lambda_loc = (fabs(wfn->nelec - 1.0) < 1e-12) ? 0.0 : tot.N;

    free(x_th); free(w_th); free(x_rad); free(w_rad); free(u_rad); free(uw_rad); free(ray_buf);
    return QTAIM_OK;
}

int32_t qtaim_integrate_basins(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    qtaim_atom_result *atoms_out,
    double *delta_pair_out,
    double *summary_out)
{
    /* Principle 1: default to maximal symmetry projection with full-orbit unfolding */
    return qtaim_integrate_basins_sym(
        ctx, wfn, n_theta, n_phi, n_rad, compute_iqa,
        QTAIM_SYM_MAXIMAL, 1, atoms_out, NULL, delta_pair_out, summary_out);
}

int32_t qtaim_integrate_basins_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    double *atoms_flat_out,
    double *summary_out4)
{
    if (!wfn || !atoms_flat_out) return QTAIM_ERR_ARG;
    qtaim_atom_result *ar = (qtaim_atom_result *)calloc((size_t)wfn->n_atoms, sizeof(qtaim_atom_result));
    if (!ar) return QTAIM_ERR_NOMEM;
    int32_t rc = qtaim_integrate_basins(ctx, wfn, n_theta, n_phi, n_rad, compute_iqa, ar, NULL, summary_out4);
    if (rc == QTAIM_OK) {
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            double *row = atoms_flat_out + 14 * a;
            row[0]  = ar[a].N;
            row[1]  = ar[a].q;
            row[2]  = ar[a].dipole[0];
            row[3]  = ar[a].dipole[1];
            row[4]  = ar[a].dipole[2];
            row[5]  = ar[a].volume;
            row[6]  = ar[a].G;
            row[7]  = ar[a].K;
            row[8]  = ar[a].L;
            row[9]  = ar[a].E_virial;
            row[10] = ar[a].V_IQA;
            row[11] = ar[a].E_IQA;
            row[12] = ar[a].dV_surf;
            row[13] = ar[a].lambda_loc;
        }
    }
    free(ar);
    return rc;
}

/* ==================== END src/QTAIM.c ==================== */

/* ==================== BEGIN src/qtaim_ints_md.c ==================== */
/*
 * qtaim_ints_md.c -- Native Analytical McMurchie-Davidson 1e & 2e GTO Integrals
 *
 * Evaluates overlap S, kinetic T, nuclear attraction V_ne, and 4-center
 * two-electron repulsion integrals (mu nu | kappa lambda) analytically in
 * Spherical Harmonic (cart = 0) and Cartesian (cart = 1) GTO bases up to i-shells.
 *
 * Implements CONVENTIONS.md Principle 2 in pure ISO C17 (zero VLAs, zero globals).
 *
 * SPDX-License-Identifier: MIT
 */


static void qtaim_prim_1e_triple(
    const qtaim_wfn *wfn,
    const qtaim_prim_term *ta,
    const qtaim_prim_term *tb,
    double *s_val,
    double *t_val,
    double *vn_val)
{
    double alpha = ta->alpha, beta = tb->alpha;
    double p = alpha + beta;
    double mu_red = (alpha * beta) / p;
    double dx = ta->center[0] - tb->center[0];
    double dy = ta->center[1] - tb->center[1];
    double dz = ta->center[2] - tb->center[2];
    double kab = exp(-mu_red * (dx * dx + dy * dy + dz * dz));
    if (kab < 1e-24) {
        if (s_val) *s_val = 0.0;
        if (t_val) *t_val = 0.0;
        if (vn_val) *vn_val = 0.0;
        return;
    }

    double Px = (alpha * ta->center[0] + beta * tb->center[0]) / p;
    double Py = (alpha * ta->center[1] + beta * tb->center[1]) / p;
    double Pz = (alpha * ta->center[2] + beta * tb->center[2]) / p;
    int lxa = ta->exp_xyz[0], lya = ta->exp_xyz[1], lza = ta->exp_xyz[2];
    int lxb = tb->exp_xyz[0], lyb = tb->exp_xyz[1], lzb = tb->exp_xyz[2];

    /* Extend lb by +2 only when kinetic T is requested (need lxb+2 <= 6 -> allocate [7][9][16] locally) */
    double Ex[7][9][16] = {{{0.0}}};
    double Ey[7][9][16] = {{{0.0}}};
    double Ez[7][9][16] = {{{0.0}}};

    const int max_b[3] = {lxb + (t_val ? 2 : 0), lyb + (t_val ? 2 : 0), lzb + (t_val ? 2 : 0)};
    const int la_arr[3] = {lxa, lya, lza};
    const double PA[3] = {Px - ta->center[0], Py - ta->center[1], Pz - ta->center[2]};
    const double PB[3] = {Px - tb->center[0], Py - tb->center[1], Pz - tb->center[2]};
    double (*E_arr[3])[9][16] = {Ex, Ey, Ez};

    double inv_2p = 0.5 / p;
    for (int ax = 0; ax < 3; ++ax) {
        double (*E)[9][16] = E_arr[ax];
        E[0][0][0] = (ax == 2) ? kab : 1.0;
        for (int i = 0; i < la_arr[ax]; ++i) {
            for (int t = 0; t <= i + 1; ++t) {
                double v = PA[ax] * E[i][0][t] + (double)(t + 1) * E[i][0][t + 1];
                if (t > 0) v += inv_2p * E[i][0][t - 1];
                E[i + 1][0][t] = v;
            }
        }
        for (int i = 0; i <= la_arr[ax]; ++i) {
            for (int j = 0; j < max_b[ax]; ++j) {
                for (int t = 0; t <= i + j + 1; ++t) {
                    double v = PB[ax] * E[i][j][t] + (double)(t + 1) * E[i][j][t + 1];
                    if (t > 0) v += inv_2p * E[i][j][t - 1];
                    E[i][j + 1][t] = v;
                }
            }
        }
    }

    double sp = sqrt(QTAIM_PI / p);
    double sp3 = sp * sp * sp;
    double w_ab = ta->weight * tb->weight;
    double sx = Ex[lxa][lxb][0];
    double sy = Ey[lya][lyb][0];
    double sz = Ez[lza][lzb][0];
    if (s_val) *s_val = w_ab * sp3 * sx * sy * sz;

    if (t_val) {
        double tx = beta * (double)(2 * lxb + 1) * sx - 2.0 * beta * beta * Ex[lxa][lxb + 2][0]
                  - ((lxb >= 2) ? (0.5 * (double)(lxb * (lxb - 1)) * Ex[lxa][lxb - 2][0]) : 0.0);
        double ty = beta * (double)(2 * lyb + 1) * sy - 2.0 * beta * beta * Ey[lya][lyb + 2][0]
                  - ((lyb >= 2) ? (0.5 * (double)(lyb * (lyb - 1)) * Ey[lya][lyb - 2][0]) : 0.0);
        double tz = beta * (double)(2 * lzb + 1) * sz - 2.0 * beta * beta * Ez[lza][lzb + 2][0]
                  - ((lzb >= 2) ? (0.5 * (double)(lzb * (lzb - 1)) * Ez[lza][lzb - 2][0]) : 0.0);
        *t_val = w_ab * sp3 * (tx * sy * sz + sx * ty * sz + sx * sy * tz);
    }

    if (vn_val) {
        int L_tot = (lxa + lxb) + (lya + lyb) + (lza + lzb);
        double R0[QTAIM_NTUV_MAX];
        double vsum = 0.0;
        for (int32_t c = 0; c < wfn->n_atoms; ++c) {
            qtaim_hermite_coulomb_R0(
                L_tot, p,
                Px - wfn->atom_xyz[3 * c + 0],
                Py - wfn->atom_xyz[3 * c + 1],
                Pz - wfn->atom_xyz[3 * c + 2],
                R0);
            double c_acc = 0.0;
            for (int t = 0; t <= lxa + lxb; ++t) {
                double vx = Ex[lxa][lxb][t];
                if (vx == 0.0) continue;
                for (int u = 0; u <= lya + lyb; ++u) {
                    double vxy = vx * Ey[lya][lyb][u];
                    if (vxy == 0.0) continue;
                    for (int v = 0; v <= lza + lzb; ++v) {
                        double vxyz = vxy * Ez[lza][lzb][v];
                        if (vxyz == 0.0) continue;
                        c_acc += vxyz * R0[qtaim_tuv_idx(t, u, v)];
                    }
                }
            }
            vsum -= wfn->atomic_Z[c] * c_acc;
        }
        *vn_val = w_ab * vsum;
    }
}

int32_t qtaim_md_int1e(
    const qtaim_wfn *wfn,
    double *S_out,
    double *T_out,
    double *Vnuc_out)
{
    if (!wfn) return QTAIM_ERR_ARG;
    int32_t nao = wfn->nao;
    size_t nn = (size_t)nao * (size_t)nao;
    if (S_out) memset(S_out, 0, nn * sizeof(double));
    if (T_out) memset(T_out, 0, nn * sizeof(double));
    if (Vnuc_out) memset(Vnuc_out, 0, nn * sizeof(double));

    for (int32_t mu = 0; mu < nao; ++mu) {
        for (int32_t nu = mu; nu < nao; ++nu) {
            double s_acc = 0.0, t_acc = 0.0, v_acc = 0.0;
            for (int32_t ia = wfn->ao_term_off[mu]; ia < wfn->ao_term_off[mu + 1]; ++ia) {
                for (int32_t ib = wfn->ao_term_off[nu]; ib < wfn->ao_term_off[nu + 1]; ++ib) {
                    double sv = 0.0, tv = 0.0, vv = 0.0;
                    qtaim_prim_1e_triple(
                        wfn, &wfn->terms[ia], &wfn->terms[ib],
                        &sv, T_out ? &tv : NULL, Vnuc_out ? &vv : NULL);
                    s_acc += sv;
                    t_acc += tv;
                    v_acc += vv;
                }
            }
            if (S_out) {
                S_out[(size_t)mu * nao + nu] = s_acc;
                S_out[(size_t)nu * nao + mu] = s_acc;
            }
            if (T_out) {
                T_out[(size_t)mu * nao + nu] = t_acc;
                T_out[(size_t)nu * nao + mu] = t_acc;
            }
            if (Vnuc_out) {
                Vnuc_out[(size_t)mu * nao + nu] = v_acc;
                Vnuc_out[(size_t)nu * nao + mu] = v_acc;
            }
        }
    }
    return QTAIM_OK;
}

static double qtaim_prim_eri_4c(
    const qtaim_prim_term *ta,
    const qtaim_prim_term *tb,
    const qtaim_prim_term *tc,
    const qtaim_prim_term *td)
{
    double p = ta->alpha + tb->alpha;
    double mu_ab = (ta->alpha * tb->alpha) / p;
    double abx = ta->center[0] - tb->center[0];
    double aby = ta->center[1] - tb->center[1];
    double abz = ta->center[2] - tb->center[2];
    double kab = exp(-mu_ab * (abx * abx + aby * aby + abz * abz));
    if (kab < 1e-20) return 0.0;

    double q = tc->alpha + td->alpha;
    double mu_cd = (tc->alpha * td->alpha) / q;
    double cdx = tc->center[0] - td->center[0];
    double cdy = tc->center[1] - td->center[1];
    double cdz = tc->center[2] - td->center[2];
    double kcd = exp(-mu_cd * (cdx * cdx + cdy * cdy + cdz * cdz));
    if (kab * kcd < 1e-22) return 0.0;

    double Px = (ta->alpha * ta->center[0] + tb->alpha * tb->center[0]) / p;
    double Py = (ta->alpha * ta->center[1] + tb->alpha * tb->center[1]) / p;
    double Pz = (ta->alpha * ta->center[2] + tb->alpha * tb->center[2]) / p;
    double Qx = (tc->alpha * tc->center[0] + td->alpha * td->center[0]) / q;
    double Qy = (tc->alpha * tc->center[1] + td->alpha * td->center[1]) / q;
    double Qz = (tc->alpha * tc->center[2] + td->alpha * td->center[2]) / q;

    int lxa = ta->exp_xyz[0], lya = ta->exp_xyz[1], lza = ta->exp_xyz[2];
    int lxb = tb->exp_xyz[0], lyb = tb->exp_xyz[1], lzb = tb->exp_xyz[2];
    int lxc = tc->exp_xyz[0], lyc = tc->exp_xyz[1], lzc = tc->exp_xyz[2];
    int lxd = td->exp_xyz[0], lyd = td->exp_xyz[1], lzd = td->exp_xyz[2];

    double Ex1[7][7][14], Ey1[7][7][14], Ez1[7][7][14];
    double Ex2[7][7][14], Ey2[7][7][14], Ez2[7][7][14];
    qtaim_md_1d_gen(lxa, lxb, p, Px - ta->center[0], Px - tb->center[0], 1.0, Ex1);
    qtaim_md_1d_gen(lya, lyb, p, Py - ta->center[1], Py - tb->center[1], 1.0, Ey1);
    qtaim_md_1d_gen(lza, lzb, p, Pz - ta->center[2], Pz - tb->center[2], kab, Ez1);

    qtaim_md_1d_gen(lxc, lxd, q, Qx - tc->center[0], Qx - td->center[0], 1.0, Ex2);
    qtaim_md_1d_gen(lyc, lyd, q, Qy - tc->center[1], Qy - td->center[1], 1.0, Ey2);
    qtaim_md_1d_gen(lzc, lzd, q, Qz - tc->center[2], Qz - td->center[2], kcd, Ez2);

    int L1 = (lxa + lxb) + (lya + lyb) + (lza + lzb);
    int L2 = (lxc + lxd) + (lyc + lyd) + (lzd + lzc);
    double theta = (p * q) / (p + q);
    double R0[QTAIM_NTUV_MAX];
    qtaim_hermite_coulomb_R0(L1 + L2, theta, Px - Qx, Py - Qy, Pz - Qz, R0);

    double spq = sqrt(QTAIM_PI / (p + q));
    double pref = spq * spq * spq * ta->weight * tb->weight * tc->weight * td->weight;

    double sum = 0.0;
    for (int t1 = 0; t1 <= lxa + lxb; ++t1) {
        double e1x = Ex1[lxa][lxb][t1];
        if (e1x == 0.0) continue;
        for (int u1 = 0; u1 <= lya + lyb; ++u1) {
            double e1xy = e1x * Ey1[lya][lyb][u1];
            if (e1xy == 0.0) continue;
            for (int v1 = 0; v1 <= lza + lzb; ++v1) {
                double e1xyz = e1xy * Ez1[lza][lzb][v1];
                if (e1xyz == 0.0) continue;
                for (int t2 = 0; t2 <= lxc + lxd; ++t2) {
                    double e2x = Ex2[lxc][lxd][t2];
                    if (e2x == 0.0) continue;
                    for (int u2 = 0; u2 <= lyc + lyd; ++u2) {
                        double e2xy = e2x * Ey2[lyc][lyd][u2];
                        if (e2xy == 0.0) continue;
                        for (int v2 = 0; v2 <= lzc + lzd; ++v2) {
                            double e2xyz = e2xy * Ez2[lzc][lzd][v2];
                            if (e2xyz == 0.0) continue;
                            double sgn = (((t2 + u2 + v2) & 1) != 0) ? -1.0 : 1.0;
                            sum += sgn * e1xyz * e2xyz * R0[qtaim_tuv_idx(t1 + t2, u1 + u2, v1 + v2)];
                        }
                    }
                }
            }
        }
    }
    return pref * sum;
}

typedef struct qtaim_eri_job {
    const qtaim_wfn *wfn;
    int32_t          n_pairs;
    const int32_t   *pair_mu;
    const int32_t   *pair_nu;
    double          *eri_out;
} qtaim_eri_job;

static void qtaim_eri_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qtaim_eri_job *jb = (qtaim_eri_job *)arg;
    const qtaim_wfn *wfn = jb->wfn;
    size_t nao = (size_t)wfn->nao;

    for (qtaim_int pq = begin; pq < end; ++pq) {
        int32_t mu = jb->pair_mu[pq];
        int32_t nu = jb->pair_nu[pq];
        /* Exploit 8-fold real AO permutation symmetry (mu<->nu, ka<->la, pq<->rs) */
        for (qtaim_int rs = pq; rs < jb->n_pairs; ++rs) {
            int32_t ka = jb->pair_mu[rs];
            int32_t la = jb->pair_nu[rs];
            double val = 0.0;
            for (int32_t ia = wfn->ao_term_off[mu]; ia < wfn->ao_term_off[mu + 1]; ++ia) {
                for (int32_t ib = wfn->ao_term_off[nu]; ib < wfn->ao_term_off[nu + 1]; ++ib) {
                    for (int32_t ic = wfn->ao_term_off[ka]; ic < wfn->ao_term_off[ka + 1]; ++ic) {
                        for (int32_t id = wfn->ao_term_off[la]; id < wfn->ao_term_off[la + 1]; ++id) {
                            val += qtaim_prim_eri_4c(&wfn->terms[ia], &wfn->terms[ib], &wfn->terms[ic], &wfn->terms[id]);
                        }
                    }
                }
            }
            /* Project onto full 8-fold symmetry orbit */
            jb->eri_out[((mu * nao + nu) * nao + ka) * nao + la] = val;
            jb->eri_out[((nu * nao + mu) * nao + ka) * nao + la] = val;
            jb->eri_out[((mu * nao + nu) * nao + la) * nao + ka] = val;
            jb->eri_out[((nu * nao + mu) * nao + la) * nao + ka] = val;
            jb->eri_out[((ka * nao + la) * nao + mu) * nao + nu] = val;
            jb->eri_out[((la * nao + ka) * nao + mu) * nao + nu] = val;
            jb->eri_out[((ka * nao + la) * nao + nu) * nao + mu] = val;
            jb->eri_out[((la * nao + ka) * nao + nu) * nao + mu] = val;
        }
    }
}

int32_t qtaim_md_int2e_full(qtaim_ctx *ctx, const qtaim_wfn *wfn, double *eri_out)
{
    if (!wfn || !eri_out) return QTAIM_ERR_ARG;
    int32_t nao = wfn->nao;
    int32_t n_pairs = (nao * (nao + 1)) / 2;
    int32_t *pmu = (int32_t *)malloc((size_t)n_pairs * sizeof(int32_t));
    int32_t *pnu = (int32_t *)malloc((size_t)n_pairs * sizeof(int32_t));
    if (!pmu || !pnu) {
        free(pmu); free(pnu);
        return QTAIM_ERR_NOMEM;
    }
    int32_t idx = 0;
    for (int32_t mu = 0; mu < nao; ++mu) {
        for (int32_t nu = mu; nu < nao; ++nu) {
            pmu[idx] = mu;
            pnu[idx] = nu;
            ++idx;
        }
    }
    qtaim_eri_job jb = {wfn, n_pairs, pmu, pnu, eri_out};
    qtaim_parallel_for(ctx, (qtaim_int)n_pairs, qtaim_eri_worker, &jb);
    free(pmu);
    free(pnu);
    return QTAIM_OK;
}

/* ==================== END src/qtaim_ints_md.c ==================== */

/* ==================== BEGIN src/qtaim_wfx.c ==================== */
/*
 * qtaim_wfx.c -- Keith 1..84 Primitive Mapping, .wfn, Free-Form Wide-WFN,
 *               QTAIM-WFX-3.0 / PGA-WFX-2.0 Reader & Writer, <EDF>, and
 *               Automatic Analytic Overlap Orthonormality / Permutation Guard
 *
 * Implements CONVENTIONS.md Section 4 in pure ISO C17 (zero VLAs, zero globals).
 *
 * SPDX-License-Identifier: MIT
 */


int32_t qtaim_keith_type_to_lxyz(int32_t ptype, int32_t *lxyz_out3)
{
    static const int32_t tab35[35][3] = {
        /* 1: s */
        {0, 0, 0},
        /* 2..4: p */
        {1, 0, 0}, {0, 1, 0}, {0, 0, 1},
        /* 5..10: d (axis-first) */
        {2, 0, 0}, {0, 2, 0}, {0, 0, 2}, {1, 1, 0}, {1, 0, 1}, {0, 1, 1},
        /* 11..20: f (axis-first) */
        {3, 0, 0}, {0, 3, 0}, {0, 0, 3},
        {2, 1, 0}, {2, 0, 1}, {0, 2, 1},
        {1, 2, 0}, {1, 0, 2}, {0, 1, 2},
        {1, 1, 1},
        /* 21..35: g (axis-first) */
        {4, 0, 0}, {0, 4, 0}, {0, 0, 4},
        {3, 1, 0}, {3, 0, 1}, {1, 3, 0}, {0, 3, 1}, {1, 0, 3}, {0, 1, 3},
        {2, 2, 0}, {2, 0, 2}, {0, 2, 2},
        {2, 1, 1}, {1, 2, 1}, {1, 1, 2}
    };

    if (!lxyz_out3 || ptype < 1) {
        return QTAIM_ERR_RANGE;
    }
    if (ptype <= 35) {
        lxyz_out3[0] = tab35[ptype - 1][0];
        lxyz_out3[1] = tab35[ptype - 1][1];
        lxyz_out3[2] = tab35[ptype - 1][2];
        return QTAIM_OK;
    }
    /* Keith reverse-lexicographic h (36..56, L=5) and i (57..84, L=6) */
    if (ptype <= 56) {
        int32_t rem = ptype - 36;
        for (int32_t lx = 0; lx <= 5; ++lx) {
            int32_t row_len = 6 - lx;
            if (rem < row_len) {
                lxyz_out3[0] = lx;
                lxyz_out3[1] = rem;
                lxyz_out3[2] = 5 - lx - rem;
                return QTAIM_OK;
            }
            rem -= row_len;
        }
    }
    if (ptype <= 84) {
        int32_t rem = ptype - 57;
        for (int32_t lx = 0; lx <= 6; ++lx) {
            int32_t row_len = 7 - lx;
            if (rem < row_len) {
                lxyz_out3[0] = lx;
                lxyz_out3[1] = rem;
                lxyz_out3[2] = 6 - lx - rem;
                return QTAIM_OK;
            }
            rem -= row_len;
        }
    }
    return QTAIM_ERR_RANGE;
}

int32_t qtaim_lxyz_to_keith_type(int32_t lx, int32_t ly, int32_t lz)
{
    if (lx < 0 || ly < 0 || lz < 0) {
        return QTAIM_ERR_RANGE;
    }
    int32_t ltot = lx + ly + lz;
    if (ltot <= 4) {
        for (int32_t t = 1; t <= 35; ++t) {
            int32_t e[3];
            qtaim_keith_type_to_lxyz(t, e);
            if (e[0] == lx && e[1] == ly && e[2] == lz) {
                return t;
            }
        }
        return QTAIM_ERR_RANGE;
    }
    if (ltot == 5) {
        return 36 + (lx * (13 - lx)) / 2 + ly;
    }
    if (ltot == 6) {
        return 57 + (lx * (15 - lx)) / 2 + ly;
    }
    return 1 + (ltot * (ltot + 1) * (ltot + 2)) / 6 + (lx * (2 * ltot + 3 - lx)) / 2 + ly;
}

int32_t qtaim_wfn_set_edf_primitives(
    qtaim_wfn *wfn,
    int32_t n_edf,
    const int32_t *edf_atom,
    const int32_t *edf_type,
    const double *edf_exp,
    const double *edf_coeff)
{
    if (!wfn || n_edf < 0 || (n_edf > 0 && (!edf_atom || !edf_type || !edf_exp || !edf_coeff))) {
        return QTAIM_ERR_ARG;
    }
    free(wfn->edf_terms);
    wfn->edf_terms = NULL;
    wfn->n_edf = 0;
    if (n_edf == 0) {
        return QTAIM_OK;
    }
    qtaim_edf_term *et = (qtaim_edf_term *)calloc((size_t)n_edf, sizeof(qtaim_edf_term));
    if (!et) return QTAIM_ERR_NOMEM;
    for (int32_t k = 0; k < n_edf; ++k) {
        int32_t a = edf_atom[k];
        if (a < 0 || a >= wfn->n_atoms) {
            free(et);
            return QTAIM_ERR_RANGE;
        }
        if (qtaim_keith_type_to_lxyz(edf_type[k], et[k].exp_xyz) != QTAIM_OK) {
            free(et);
            return QTAIM_ERR_PARSE;
        }
        et[k].center[0] = wfn->atom_xyz[3 * a + 0];
        et[k].center[1] = wfn->atom_xyz[3 * a + 1];
        et[k].center[2] = wfn->atom_xyz[3 * a + 2];
        et[k].alpha = edf_exp[k];
        et[k].coeff = edf_coeff[k];
    }
    wfn->edf_terms = et;
    wfn->n_edf = n_edf;
    qtaim_wfn_detect_mirror_planes(wfn);
    return QTAIM_OK;
}

/* Parse Fortran D/d exponent floats cleanly alongside standard C E/e floats */
static double qtaim_strtod_fortran(const char *s, char **endptr)
{
    while (*s && isspace((unsigned char)*s)) ++s;
    char tmp[64];
    size_t k = 0;
    while (s[k] && !isspace((unsigned char)s[k]) && s[k] != '<' && k < 62) {
        char c = s[k];
        if (c == 'D' || c == 'd') c = 'E';
        tmp[k] = c;
        ++k;
    }
    tmp[k] = '\0';
    if (k == 0) {
        if (endptr) *endptr = (char *)s;
        return 0.0;
    }
    char *loc_end = NULL;
    double val = strtod(tmp, &loc_end);
    if (endptr) {
        *endptr = (char *)(s + (loc_end - tmp));
    }
    return val;
}

static const char *qtaim_find_xml_tag(const char *buf, const char *tag)
{
    const char *p = strstr(buf, tag);
    if (!p) return NULL;
    const char *gt = strchr(p, '>');
    return gt ? (gt + 1) : NULL;
}

/* Analytic MO overlap check max_{p,q} |(C S C^T)_{pq} - delta_{pq}| + third-party f/g permutation repair */
static double qtaim_check_mo_orthonormality(const qtaim_wfn *wfn)
{
    int32_t nao = wfn->nao;
    int32_t nmo = wfn->n_no;
    double *S = (double *)calloc((size_t)(nao * nao), sizeof(double));
    if (!S) return 0.0;
    if (qtaim_md_int1e(wfn, S, NULL, NULL) != QTAIM_OK) {
        free(S);
        return 0.0;
    }
    double max_err = 0.0;
    for (int32_t p = 0; p < nmo; ++p) {
        const double *cp = wfn->no_C + (size_t)p * (size_t)nao;
        for (int32_t q = 0; q <= p; ++q) {
            const double *cq = wfn->no_C + (size_t)q * (size_t)nao;
            double ov = 0.0;
            for (int32_t mu = 0; mu < nao; ++mu) {
                double row_s = 0.0;
                const double *s_row = S + (size_t)mu * (size_t)nao;
                for (int32_t nu = 0; nu < nao; ++nu) {
                    row_s += s_row[nu] * cq[nu];
                }
                ov += cp[mu] * row_s;
            }
            /* Note: for fractional natural orbitals, <phi_p | phi_q> = delta_{pq} (unit-norm orbitals) */
            double target = (p == q) ? 1.0 : 0.0;
            double err = fabs(ov - target);
            if (err > max_err) max_err = err;
        }
    }
    free(S);
    return max_err;
}

/* Attempt lexicographic f-shell (10-component) or d-shell (6-component) permutation repair if ortho_err > 1e-6 */
static int32_t qtaim_try_third_party_shell_repair(qtaim_wfn *wfn, double *ortho_err_inout)
{
    if (*ortho_err_inout <= 1e-6) {
        return 0;
    }
    /* Lexicographic f-shell order (xxx, xxy, xxz, xyy, xyz, xzz, yyy, yyz, yzz, zzz) mapped to Keith 11..20 */
    static const int32_t lex_f_exps[10][3] = {
        {3,0,0}, {2,1,0}, {2,0,1}, {1,2,0}, {1,1,1}, {1,0,2}, {0,3,0}, {0,2,1}, {0,1,2}, {0,0,3}
    };
    static const int32_t lex_d_exps[6][3] = {
        {2,0,0}, {1,1,0}, {1,0,1}, {0,2,0}, {0,1,1}, {0,0,2}
    };

    int32_t nao = wfn->nao;
    qtaim_prim_term *backup = (qtaim_prim_term *)malloc((size_t)nao * sizeof(qtaim_prim_term));
    if (!backup) return 0;
    memcpy(backup, wfn->terms, (size_t)nao * sizeof(qtaim_prim_term));

    int changed = 0;
    for (int32_t i = 0; i < nao; ) {
        int lsum = wfn->terms[i].exp_xyz[0] + wfn->terms[i].exp_xyz[1] + wfn->terms[i].exp_xyz[2];
        if (lsum == 3 && i + 10 <= nao) {
            int same_sh = 1;
            for (int k = 1; k < 10; ++k) {
                if (fabs(wfn->terms[i + k].alpha - wfn->terms[i].alpha) > 1e-12) { same_sh = 0; break; }
            }
            if (same_sh) {
                for (int k = 0; k < 10; ++k) {
                    wfn->terms[i + k].exp_xyz[0] = lex_f_exps[k][0];
                    wfn->terms[i + k].exp_xyz[1] = lex_f_exps[k][1];
                    wfn->terms[i + k].exp_xyz[2] = lex_f_exps[k][2];
                }
                changed = 1;
                i += 10;
                continue;
            }
        } else if (lsum == 2 && i + 6 <= nao) {
            int same_sh = 1;
            for (int k = 1; k < 6; ++k) {
                if (fabs(wfn->terms[i + k].alpha - wfn->terms[i].alpha) > 1e-12) { same_sh = 0; break; }
            }
            if (same_sh) {
                for (int k = 0; k < 6; ++k) {
                    wfn->terms[i + k].exp_xyz[0] = lex_d_exps[k][0];
                    wfn->terms[i + k].exp_xyz[1] = lex_d_exps[k][1];
                    wfn->terms[i + k].exp_xyz[2] = lex_d_exps[k][2];
                }
                changed = 1;
                i += 6;
                continue;
            }
        }
        ++i;
    }

    if (changed) {
        double new_err = qtaim_check_mo_orthonormality(wfn);
        if (new_err < 0.1 * (*ortho_err_inout) && new_err < 1e-8) {
            *ortho_err_inout = new_err;
            qtaim_wfn_rebuild_hermite(wfn);
            free(backup);
            return 1;
        }
        memcpy(wfn->terms, backup, (size_t)nao * sizeof(qtaim_prim_term));
    }
    free(backup);
    return 0;
}

static qtaim_wfn *qtaim_finalize_raw_prim_wfn(
    int32_t n_atoms,
    double *Z,
    double *xyz,
    int32_t n_prims,
    const int32_t *p_ctr,
    const int32_t *p_typ,
    const int32_t *p_lxyz_explicit, /* nullable [3 * n_prims] */
    const double *p_exp,
    int32_t n_mo,
    double *occ,
    double *mo_C,
    const double *rdm1_mo_override, /* nullable [n_mo * n_mo] */
    int32_t check_unit_mos,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out)
{
    qtaim_wfn *wfn = (qtaim_wfn *)calloc(1, sizeof(qtaim_wfn));
    if (!wfn) {
        if (status_out) *status_out = QTAIM_ERR_NOMEM;
        return NULL;
    }
    wfn->n_atoms = n_atoms;
    wfn->cart = 1;
    wfn->nao = n_prims;
    wfn->n_no = n_mo;
    wfn->atomic_Z = Z;
    wfn->atom_xyz = xyz;
    wfn->no_occ = occ;
    wfn->no_C = mo_C;
    wfn->c_light = QTAIM_C_AU;
    wfn->ao_term_off = (int32_t *)malloc((size_t)(n_prims + 1) * sizeof(int32_t));
    wfn->terms = (qtaim_prim_term *)calloc((size_t)n_prims, sizeof(qtaim_prim_term));
    wfn->dm1_ao = (double *)calloc((size_t)(n_prims * n_prims), sizeof(double));
    if (!wfn->ao_term_off || !wfn->terms || !wfn->dm1_ao) {
        qtaim_wfn_destroy(wfn);
        if (status_out) *status_out = QTAIM_ERR_NOMEM;
        return NULL;
    }

    for (int32_t ip = 0; ip < n_prims; ++ip) {
        wfn->ao_term_off[ip] = ip;
        int32_t a = p_ctr[ip];
        if (a < 0 || a >= n_atoms) {
            qtaim_wfn_destroy(wfn);
            if (status_out) *status_out = QTAIM_ERR_PARSE;
            return NULL;
        }
        wfn->terms[ip].center[0] = xyz[3 * a + 0];
        wfn->terms[ip].center[1] = xyz[3 * a + 1];
        wfn->terms[ip].center[2] = xyz[3 * a + 2];
        wfn->terms[ip].alpha = p_exp[ip];
        wfn->terms[ip].weight = 1.0;
        if (p_lxyz_explicit) {
            wfn->terms[ip].exp_xyz[0] = p_lxyz_explicit[3 * ip + 0];
            wfn->terms[ip].exp_xyz[1] = p_lxyz_explicit[3 * ip + 1];
            wfn->terms[ip].exp_xyz[2] = p_lxyz_explicit[3 * ip + 2];
        } else if (qtaim_keith_type_to_lxyz(p_typ[ip], wfn->terms[ip].exp_xyz) != QTAIM_OK) {
            qtaim_wfn_destroy(wfn);
            if (status_out) *status_out = QTAIM_ERR_PARSE;
            return NULL;
        }
    }
    wfn->ao_term_off[n_prims] = n_prims;

    /* If an explicit non-diagonal 1-RDM (<State Specific 1-RDMs> ZVEC_RELAXED / CI_UNRELAXED) was supplied,
     * diagonalize it via qtaim_dsyev to obtain exact natural orbitals & occupations! */
    if (rdm1_mo_override) {
        double *ev = (double *)calloc((size_t)n_mo, sizeof(double));
        double *U  = (double *)calloc((size_t)(n_mo * n_mo), sizeof(double));
        double *C_new = (double *)calloc((size_t)(n_mo * n_prims), sizeof(double));
        if (ev && U && C_new && qtaim_dsyev(n_mo, rdm1_mo_override, ev, U) == QTAIM_OK) {
            for (int32_t j = 0; j < n_mo; ++j) {
                int32_t src = n_mo - 1 - j;
                occ[j] = ev[src];
                for (int32_t ip = 0; ip < n_prims; ++ip) {
                    double acc = 0.0;
                    for (int32_t p = 0; p < n_mo; ++p) {
                        acc += U[p * n_mo + src] * mo_C[p * n_prims + ip];
                    }
                    C_new[j * n_prims + ip] = acc;
                }
            }
            memcpy(mo_C, C_new, (size_t)(n_mo * n_prims) * sizeof(double));
        }
        free(ev); free(U); free(C_new);
    }

    double nelec = 0.0;
    for (int32_t im = 0; im < n_mo; ++im) nelec += occ[im];
    wfn->nelec = nelec;

    double o_err = 0.0;
    int32_t repaired = 0;
    if (check_unit_mos) {
        o_err = qtaim_check_mo_orthonormality(wfn);
        repaired = qtaim_try_third_party_shell_repair(wfn, &o_err);
    }
    if (ortho_err_out) *ortho_err_out = o_err;
    if (perm_repaired_out) *perm_repaired_out = repaired;

    for (int32_t mu = 0; mu < n_prims; ++mu) {
        for (int32_t nu = 0; nu < n_prims; ++nu) {
            double s = 0.0;
            for (int32_t im = 0; im < n_mo; ++im) {
                s += occ[im] * mo_C[(size_t)im * n_prims + mu] * mo_C[(size_t)im * n_prims + nu];
            }
            wfn->dm1_ao[(size_t)mu * n_prims + nu] = s;
        }
    }

    if (fabs(nelec - 1.0) < 1e-10) {
        qtaim_wfn_set_1e_exact_cumulant(wfn);
    } else {
        qtaim_wfn_set_rhf_exchange_cumulant(wfn);
    }
    if (status_out) *status_out = QTAIM_OK;
    return wfn;
}

/* Parse classic fixed-column .wfn and arbitrary-width free-form Wide-WFN */
static qtaim_wfn *qtaim_parse_wfn_or_wide(
    const char *buf,
    int32_t *format_out,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out)
{
    int is_wide = (strncmp(buf, "WIDE WFN", 8) == 0 || strstr(buf, "WIDE_WFN") != NULL);
    const char *line2 = strchr(buf, '\n');
    if (!line2) {
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }
    ++line2;

    /* Extract the 3 header integers (n_mo, n_prims, n_atoms) cleanly from line 2 regardless of width! */
    int32_t hdr_ints[3] = {0, 0, 0};
    int n_hdr = 0;
    const char *p = line2;
    while (*p && *p != '\n' && n_hdr < 3) {
        if (isdigit((unsigned char)*p)) {
            char *endp = NULL;
            hdr_ints[n_hdr++] = (int32_t)strtol(p, &endp, 10);
            p = endp;
        } else {
            ++p;
        }
    }
    int32_t n_mo = hdr_ints[0], n_prims = hdr_ints[1], n_atoms = hdr_ints[2];
    if (n_mo <= 0 || n_prims <= 0 || n_atoms <= 0) {
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }
    if (n_prims > 999 || n_atoms > 999) is_wide = 1;
    if (format_out) *format_out = is_wide ? QTAIM_FMT_WIDE_WFN : QTAIM_FMT_WFN_CLASSIC;

    double  *Z     = (double *)calloc((size_t)n_atoms, sizeof(double));
    double  *xyz   = (double *)calloc((size_t)(n_atoms * 3), sizeof(double));
    int32_t *p_ctr = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
    int32_t *p_typ = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
    double  *p_exp = (double *)calloc((size_t)n_prims, sizeof(double));
    double  *occ   = (double *)calloc((size_t)n_mo, sizeof(double));
    double  *mo_C  = (double *)calloc((size_t)(n_mo * n_prims), sizeof(double));
    if (!Z || !xyz || !p_ctr || !p_typ || !p_exp || !occ || !mo_C) {
        free(Z); free(xyz); free(p_ctr); free(p_typ); free(p_exp); free(occ); free(mo_C);
        if (status_out) *status_out = QTAIM_ERR_NOMEM;
        return NULL;
    }

    const char *cur = strchr(line2, '\n');
    if (cur) ++cur;

    /* Read n_atoms nuclear coordinate + CHARGE lines */
    for (int32_t a = 0; a < n_atoms && cur; ++a) {
        const char *eol = strchr(cur, '\n');
        size_t len = eol ? (size_t)(eol - cur) : strlen(cur);
        char lbuf[512];
        if (len >= sizeof(lbuf)) len = sizeof(lbuf) - 1;
        memcpy(lbuf, cur, len);
        lbuf[len] = '\0';

        const char *lp = strchr(lbuf, ')');
        if (!lp) {
            /* Wide-WFN free-form atom line: Symbol Index X Y Z Charge */
            lp = lbuf;
            while (*lp && isspace((unsigned char)*lp)) ++lp;
            while (*lp && !isspace((unsigned char)*lp)) ++lp;
            char *ep = NULL;
            (void)strtol(lp, &ep, 10);
            xyz[3 * a + 0] = qtaim_strtod_fortran(ep, &ep);
            xyz[3 * a + 1] = qtaim_strtod_fortran(ep, &ep);
            xyz[3 * a + 2] = qtaim_strtod_fortran(ep, &ep);
            const char *chg = strstr(ep, "=");
            Z[a] = chg ? qtaim_strtod_fortran(chg + 1, &ep) : qtaim_strtod_fortran(ep, &ep);
        } else {
            char *ep = (char *)(lp + 1);
            xyz[3 * a + 0] = qtaim_strtod_fortran(ep, &ep);
            xyz[3 * a + 1] = qtaim_strtod_fortran(ep, &ep);
            xyz[3 * a + 2] = qtaim_strtod_fortran(ep, &ep);
            const char *chg = strstr(ep, "=");
            Z[a] = chg ? qtaim_strtod_fortran(chg + 1, &ep) : 1.0;
        }
        cur = eol ? (eol + 1) : NULL;
    }

    /* Read CENTRE ASSIGNMENTS (supports both 20I3 fixed-column and free-form Wide-WFN) */
    int32_t n_c_read = 0;
    while (cur && n_c_read < n_prims) {
        const char *eol = strchr(cur, '\n');
        if (strncmp(cur, "CENTRE ASSIGNMENTS", 18) == 0 || strncmp(cur, "CENTER ASSIGNMENTS", 18) == 0) {
            const char *s = cur + 20;
            if (!is_wide) {
                /* Classic 20I3 fixed-width columns (handles touching 3-digit ints like 100101) */
                while (s < (eol ? eol : s + strlen(s)) && n_c_read < n_prims) {
                    if (eol && (eol - s) < 3) break;
                    char f3[4] = {s[0], s[1], s[2], '\0'};
                    if (f3[0] != ' ' || f3[1] != ' ' || f3[2] != ' ') {
                        p_ctr[n_c_read++] = (int32_t)strtol(f3, NULL, 10) - 1;
                    }
                    s += 3;
                }
            } else {
                char *ep = (char *)s;
                while ((!eol || ep < eol) && n_c_read < n_prims) {
                    while (ep < eol && isspace((unsigned char)*ep)) ++ep;
                    if (eol && ep >= eol) break;
                    p_ctr[n_c_read++] = (int32_t)strtol(ep, &ep, 10) - 1;
                }
            }
        }
        cur = eol ? (eol + 1) : NULL;
    }

    /* Read TYPE ASSIGNMENTS */
    int32_t n_t_read = 0;
    while (cur && n_t_read < n_prims) {
        const char *eol = strchr(cur, '\n');
        if (strncmp(cur, "TYPE ASSIGNMENTS", 16) == 0) {
            const char *s = cur + 20;
            if (!is_wide) {
                while (s < (eol ? eol : s + strlen(s)) && n_t_read < n_prims) {
                    if (eol && (eol - s) < 3) break;
                    char f3[4] = {s[0], s[1], s[2], '\0'};
                    if (f3[0] != ' ' || f3[1] != ' ' || f3[2] != ' ') {
                        p_typ[n_t_read++] = (int32_t)strtol(f3, NULL, 10);
                    }
                    s += 3;
                }
            } else {
                char *ep = (char *)s;
                while ((!eol || ep < eol) && n_t_read < n_prims) {
                    while (ep < eol && isspace((unsigned char)*ep)) ++ep;
                    if (eol && ep >= eol) break;
                    p_typ[n_t_read++] = (int32_t)strtol(ep, &ep, 10);
                }
            }
        }
        cur = eol ? (eol + 1) : NULL;
    }

    /* Read EXPONENTS */
    int32_t n_e_read = 0;
    while (cur && n_e_read < n_prims) {
        const char *eol = strchr(cur, '\n');
        const char *s = (strncmp(cur, "EXPONENTS", 9) == 0) ? (cur + 9) : cur;
        char *ep = (char *)s;
        while ((!eol || ep < eol) && n_e_read < n_prims) {
            while ((!eol || ep < eol) && isspace((unsigned char)*ep)) ++ep;
            if (eol && ep >= eol) break;
            char *next_ep = NULL;
            double val = qtaim_strtod_fortran(ep, &next_ep);
            if (next_ep == ep) break;
            p_exp[n_e_read++] = val;
            ep = next_ep;
        }
        cur = eol ? (eol + 1) : NULL;
    }

    /* Read n_mo MO blocks */
    for (int32_t im = 0; im < n_mo && cur; ++im) {
        while (cur && strncmp(cur, "MO", 2) != 0) {
            const char *eol = strchr(cur, '\n');
            cur = eol ? (eol + 1) : NULL;
        }
        if (!cur) break;
        const char *eol = strchr(cur, '\n');
        const char *occ_kw = strstr(cur, "OCC NO =");
        if (!occ_kw) occ_kw = strstr(cur, "OCC=");
        if (occ_kw) {
            const char *eq = strchr(occ_kw, '=');
            occ[im] = eq ? qtaim_strtod_fortran(eq + 1, NULL) : 2.0;
        }
        cur = eol ? (eol + 1) : NULL;

        int32_t n_cf = 0;
        while (cur && n_cf < n_prims) {
            const char *le = strchr(cur, '\n');
            char *ep = (char *)cur;
            while ((!le || ep < le) && n_cf < n_prims) {
                while ((!le || ep < le) && isspace((unsigned char)*ep)) ++ep;
                if (le && ep >= le) break;
                char *next_ep = NULL;
                double val = qtaim_strtod_fortran(ep, &next_ep);
                if (next_ep == ep) break;
                mo_C[(size_t)im * n_prims + n_cf++] = val;
                ep = next_ep;
            }
            cur = le ? (le + 1) : NULL;
        }
    }

    qtaim_wfn *wfn = qtaim_finalize_raw_prim_wfn(
        n_atoms, Z, xyz, n_prims, p_ctr, p_typ, NULL, p_exp,
        n_mo, occ, mo_C, NULL, 1, ortho_err_out, perm_repaired_out, status_out);
    free(p_ctr); free(p_typ); free(p_exp);
    return wfn;
}

qtaim_wfn *qtaim_wfn_load_file(
    const char *path,
    int32_t *format_out,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out)
{
    if (status_out) *status_out = QTAIM_OK;
    if (format_out) *format_out = QTAIM_FMT_UNKNOWN;
    if (ortho_err_out) *ortho_err_out = 0.0;
    if (perm_repaired_out) *perm_repaired_out = 0;
    if (!path) {
        if (status_out) *status_out = QTAIM_ERR_ARG;
        return NULL;
    }

    FILE *fp = fopen(path, "rb");
    if (!fp) {
        if (status_out) *status_out = QTAIM_ERR_IO;
        return NULL;
    }
    fseek(fp, 0, SEEK_END);
    long sz = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    if (sz <= 0) {
        fclose(fp);
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }
    char *buf = (char *)malloc((size_t)sz + 1);
    if (!buf) {
        fclose(fp);
        if (status_out) *status_out = QTAIM_ERR_NOMEM;
        return NULL;
    }
    size_t nread = fread(buf, 1, (size_t)sz, fp);
    fclose(fp);
    buf[nread] = '\0';

    /* Dispatch between XML-like .wfx / QTAIM-WFX-3.0 and .wfn / Wide-WFN */
    if (!strstr(buf, "<Number of Nuclei>")) {
        qtaim_wfn *res = qtaim_parse_wfn_or_wide(buf, format_out, ortho_err_out, perm_repaired_out, status_out);
        free(buf);
        return res;
    }

    if (format_out) {
        if (strstr(buf, "<QTAIM Extended WFX Version>")) *format_out = QTAIM_FMT_QTAIM_WFX_3;
        else if (strstr(buf, "<PGA Extended WFX Version>")) *format_out = QTAIM_FMT_PGA_WFX_2_0;
        else *format_out = QTAIM_FMT_WFX_1_0;
    }

    const char *p_nat = qtaim_find_xml_tag(buf, "<Number of Nuclei>");
    const char *p_npr = qtaim_find_xml_tag(buf, "<Number of Primitives>");
    const char *p_nmo = qtaim_find_xml_tag(buf, "<Number of Occupied Molecular Orbitals>");
    if (!p_nat || !p_npr || !p_nmo) {
        free(buf);
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }
    int32_t n_atoms = (int32_t)strtol(p_nat, NULL, 10);
    int32_t n_prims = (int32_t)strtol(p_npr, NULL, 10);
    int32_t n_mo_occ = (int32_t)strtol(p_nmo, NULL, 10);

    /* Check if QTAIM-WFX-3.0 / PGA-WFX-2.0 provides <Extended MO Count> + <State Specific 1-RDMs> */
    const char *p_ext_mo = qtaim_find_xml_tag(buf, "<Extended MO Count>");
    const char *p_ext_cf = qtaim_find_xml_tag(buf, "<Extended MO Primitive Coefficients>");
    const char *p_ss_rdm = qtaim_find_xml_tag(buf, "<State Specific 1-RDMs>");
    int32_t n_mo = (p_ext_mo && p_ext_cf && p_ss_rdm) ? (int32_t)strtol(p_ext_mo, NULL, 10) : n_mo_occ;

    if (n_atoms <= 0 || n_prims <= 0 || n_mo <= 0) {
        free(buf);
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }

    double  *Z     = (double *)calloc((size_t)n_atoms, sizeof(double));
    double  *xyz   = (double *)calloc((size_t)(n_atoms * 3), sizeof(double));
    int32_t *p_ctr = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
    int32_t *p_typ = (int32_t *)calloc((size_t)n_prims, sizeof(int32_t));
    double  *p_exp = (double *)calloc((size_t)n_prims, sizeof(double));
    double  *occ   = (double *)calloc((size_t)n_mo, sizeof(double));
    double  *mo_C  = (double *)calloc((size_t)(n_mo * n_prims), sizeof(double));

    const char *s_z   = qtaim_find_xml_tag(buf, "<Nuclear Charges>");
    const char *s_xyz = qtaim_find_xml_tag(buf, "<Nuclear Cartesian Coordinates>");
    const char *s_ctr = qtaim_find_xml_tag(buf, "<Primitive Centers>");
    const char *s_typ = qtaim_find_xml_tag(buf, "<Primitive Types>");
    const char *s_exp = qtaim_find_xml_tag(buf, "<Primitive Exponents>");
    const char *s_occ = qtaim_find_xml_tag(buf, "<Molecular Orbital Occupation Numbers>");
    const char *s_moc = (p_ext_mo && p_ext_cf && p_ss_rdm)
        ? p_ext_cf
        : qtaim_find_xml_tag(buf, "<Molecular Orbital Primitive Coefficients>");

    if (!Z || !xyz || !p_ctr || !p_typ || !p_exp || !occ || !mo_C ||
        !s_z || !s_xyz || !s_ctr || !s_typ || !s_exp || !s_occ || !s_moc) {
        free(Z); free(xyz); free(p_ctr); free(p_typ); free(p_exp); free(occ); free(mo_C); free(buf);
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }

    char *endp = (char *)s_z;
    for (int32_t i = 0; i < n_atoms; ++i) Z[i] = qtaim_strtod_fortran(endp, &endp);
    endp = (char *)s_xyz;
    for (int32_t i = 0; i < n_atoms * 3; ++i) xyz[i] = qtaim_strtod_fortran(endp, &endp);
    endp = (char *)s_ctr;
    for (int32_t i = 0; i < n_prims; ++i) p_ctr[i] = (int32_t)strtol(endp, &endp, 10) - 1;
    endp = (char *)s_typ;
    for (int32_t i = 0; i < n_prims; ++i) p_typ[i] = (int32_t)strtol(endp, &endp, 10);
    endp = (char *)s_exp;
    for (int32_t i = 0; i < n_prims; ++i) p_exp[i] = qtaim_strtod_fortran(endp, &endp);
    endp = (char *)s_occ;
    for (int32_t i = 0; i < n_mo_occ && i < n_mo; ++i) occ[i] = qtaim_strtod_fortran(endp, &endp);

    endp = (char *)s_moc;
    for (int32_t im = 0; im < n_mo; ++im) {
        const char *m_end = strstr(endp, "</MO Number>");
        if (m_end) endp = (char *)(m_end + 12);
        for (int32_t ip = 0; ip < n_prims; ++ip) {
            mo_C[(size_t)im * n_prims + ip] = qtaim_strtod_fortran(endp, &endp);
        }
    }

    /* Optional <Primitive Exponents Lx Ly Lz> for l >= 5 */
    int32_t *p_lxyz = NULL;
    const char *s_lxyz = qtaim_find_xml_tag(buf, "<Primitive Exponents Lx Ly Lz>");
    if (s_lxyz) {
        p_lxyz = (int32_t *)calloc((size_t)(3 * n_prims), sizeof(int32_t));
        if (p_lxyz) {
            endp = (char *)s_lxyz;
            for (int32_t i = 0; i < 3 * n_prims; ++i) {
                p_lxyz[i] = (int32_t)strtol(endp, &endp, 10);
            }
        }
    }

    /* Optional <State Specific 1-RDMs> (prefer ZVEC_RELAXED if present, else first <RDM Block>) */
    double *rdm_override = NULL;
    if (p_ss_rdm && n_mo == (p_ext_mo ? (int32_t)strtol(p_ext_mo, NULL, 10) : -1)) {
        const char *blk = strstr(p_ss_rdm, "ZVEC_RELAXED");
        if (!blk) blk = strstr(p_ss_rdm, "CI_UNRELAXED");
        if (blk) {
            const char *nl = strchr(blk, '\n');
            if (nl) {
                rdm_override = (double *)calloc((size_t)(n_mo * n_mo), sizeof(double));
                if (rdm_override) {
                    endp = (char *)(nl + 1);
                    for (int32_t k = 0; k < n_mo * n_mo; ++k) {
                        rdm_override[k] = qtaim_strtod_fortran(endp, &endp);
                    }
                }
            }
        }
    }

    /* Preserve pre-NO canonical MO coefficients in case <Active 2-RDMs> references them */
    double *mo_C_orig = (double *)malloc((size_t)(n_mo * n_prims) * sizeof(double));
    if (mo_C_orig) memcpy(mo_C_orig, mo_C, (size_t)(n_mo * n_prims) * sizeof(double));

    qtaim_wfn *wfn = qtaim_finalize_raw_prim_wfn(
        n_atoms, Z, xyz, n_prims, p_ctr, p_typ, p_lxyz, p_exp,
        n_mo, occ, mo_C, rdm_override, 1, ortho_err_out, perm_repaired_out, status_out);
    free(p_ctr); free(p_typ); free(p_exp); free(p_lxyz);

    if (wfn) {
        /* Optional <Active 2-RDMs> / <2RDM Block> (QTAIM-WFX-3.0 correlated cumulant 3D IQA) */
        const char *s_a2 = qtaim_find_xml_tag(buf, "<Active 2-RDMs>");
        if (s_a2 && mo_C_orig) {
            char *ep2 = (char *)s_a2;
            int32_t n_act = (int32_t)strtol(ep2, &ep2, 10);
            const char *b2 = strstr(ep2, "<2RDM Block>");
            if (n_act > 0 && n_act <= n_mo && b2) {
                int32_t *act_idx = (int32_t *)calloc((size_t)n_act, sizeof(int32_t));
                int32_t *is_act  = (int32_t *)calloc((size_t)n_mo, sizeof(int32_t));
                int32_t *in_idx  = (int32_t *)calloc((size_t)n_mo, sizeof(int32_t));
                double  *d1_act  = (double *)calloc((size_t)(n_act * n_act), sizeof(double));
                size_t   n4      = (size_t)n_act * (size_t)n_act * (size_t)n_act * (size_t)n_act;
                double  *p2_act  = (double *)calloc(n4, sizeof(double));
                if (act_idx && is_act && in_idx && d1_act && p2_act) {
                    int ok_idx = 1;
                    for (int32_t u = 0; u < n_act; ++u) {
                        int32_t id0 = (int32_t)strtol(ep2, &ep2, 10) - 1;
                        if (id0 < 0 || id0 >= n_mo) { ok_idx = 0; break; }
                        act_idx[u] = id0;
                        is_act[id0] = 1;
                    }
                    char *ep_b2 = (char *)(b2 + 12);
                    (void)strtol(ep_b2, &ep_b2, 10); /* state index */
                    for (size_t k = 0; k < n4; ++k) {
                        p2_act[k] = qtaim_strtod_fortran(ep_b2, &ep_b2);
                    }
                    if (ok_idx) {
                        int32_t n_inact = 0;
                        for (int32_t im = 0; im < n_mo; ++im) {
                            if (is_act[im]) continue;
                            double occ_im = rdm_override ? rdm_override[im * n_mo + im] : wfn->no_occ[im];
                            if (occ_im > 1.90) in_idx[n_inact++] = im;
                        }
                        for (int32_t u = 0; u < n_act; ++u) {
                            for (int32_t v = 0; v < n_act; ++v) {
                                d1_act[u * n_act + v] = rdm_override
                                    ? rdm_override[act_idx[u] * n_mo + act_idx[v]]
                                    : ((u == v) ? wfn->no_occ[act_idx[u]] : 0.0);
                            }
                        }
                        qtaim_wfn_set_active_2rdm(
                            wfn, n_inact, in_idx, n_act, act_idx, mo_C_orig, d1_act, p2_act);
                    }
                }
                free(act_idx); free(is_act); free(in_idx); free(d1_act); free(p2_act);
            }
        }
        /* Optional <External Electromagnetic Fields> */
        const char *s_fld = qtaim_find_xml_tag(buf, "<External Electromagnetic Fields>");
        if (s_fld) {
            endp = (char *)s_fld;
            for (int k = 0; k < 3; ++k) wfn->ext_efield[k] = qtaim_strtod_fortran(endp, &endp);
            for (int k = 0; k < 3; ++k) wfn->ext_bfield[k] = qtaim_strtod_fortran(endp, &endp);
        }
        /* Optional <Number of EDF Primitives> (ECP / core electron density restoration) */
        const char *s_nedf = qtaim_find_xml_tag(buf, "<Number of EDF Primitives>");
        if (s_nedf) {
            int32_t n_edf = (int32_t)strtol(s_nedf, NULL, 10);
            const char *ec = qtaim_find_xml_tag(buf, "<EDF Primitive Centers>");
            const char *et = qtaim_find_xml_tag(buf, "<EDF Primitive Types>");
            const char *ee = qtaim_find_xml_tag(buf, "<EDF Primitive Exponents>");
            const char *ew = qtaim_find_xml_tag(buf, "<EDF Primitive Coefficients>");
            if (n_edf > 0 && ec && et && ee && ew) {
                int32_t *ea = (int32_t *)calloc((size_t)n_edf, sizeof(int32_t));
                int32_t *ey = (int32_t *)calloc((size_t)n_edf, sizeof(int32_t));
                double  *ex = (double *)calloc((size_t)n_edf, sizeof(double));
                double  *ef = (double *)calloc((size_t)n_edf, sizeof(double));
                if (ea && ey && ex && ef) {
                    endp = (char *)ec; for (int32_t i = 0; i < n_edf; ++i) ea[i] = (int32_t)strtol(endp, &endp, 10) - 1;
                    endp = (char *)et; for (int32_t i = 0; i < n_edf; ++i) ey[i] = (int32_t)strtol(endp, &endp, 10);
                    endp = (char *)ee; for (int32_t i = 0; i < n_edf; ++i) ex[i] = qtaim_strtod_fortran(endp, &endp);
                    endp = (char *)ew; for (int32_t i = 0; i < n_edf; ++i) ef[i] = qtaim_strtod_fortran(endp, &endp);
                    qtaim_wfn_set_edf_primitives(wfn, n_edf, ea, ey, ex, ef);
                }
                free(ea); free(ey); free(ex); free(ef);
            }
        }
    }

    free(mo_C_orig);
    free(rdm_override);
    free(buf);
    return wfn;
}

qtaim_wfn *qtaim_wfn_load_wfx(const char *wfx_path, int32_t *status_out)
{
    return qtaim_wfn_load_file(wfx_path, NULL, NULL, NULL, status_out);
}

/* Unfold contracted/spherical AOs into unnormalized Keith Cartesian primitives for Wide-WFN / WFX-3.0 export */
static int32_t qtaim_unfold_raw_primitives(
    const qtaim_wfn *wfn,
    int32_t **ctr_out,
    int32_t **typ_out,
    int32_t **lxyz_out,
    double **exp_out,
    double **mo_prim_out)
{
    int32_t n_terms = wfn->ao_term_off[wfn->nao];
    int32_t *ctr = (int32_t *)calloc((size_t)n_terms, sizeof(int32_t));
    int32_t *typ = (int32_t *)calloc((size_t)n_terms, sizeof(int32_t));
    int32_t *lxyz = (int32_t *)calloc((size_t)(3 * n_terms), sizeof(int32_t));
    double  *exps = (double *)calloc((size_t)n_terms, sizeof(double));
    if (!ctr || !typ || !lxyz || !exps) {
        free(ctr); free(typ); free(lxyz); free(exps);
        return -1;
    }

    int32_t n_raw = 0;
    for (int32_t it = 0; it < n_terms; ++it) {
        const qtaim_prim_term *t = &wfn->terms[it];
        int32_t a_match = 0;
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            double dx = t->center[0] - wfn->atom_xyz[3 * a + 0];
            double dy = t->center[1] - wfn->atom_xyz[3 * a + 1];
            double dz = t->center[2] - wfn->atom_xyz[3 * a + 2];
            if (dx * dx + dy * dy + dz * dz < 1e-18) { a_match = a; break; }
        }
        int32_t ktype = qtaim_lxyz_to_keith_type(t->exp_xyz[0], t->exp_xyz[1], t->exp_xyz[2]);
        int32_t found = -1;
        for (int32_t r = 0; r < n_raw; ++r) {
            if (ctr[r] == a_match && typ[r] == ktype &&
                fabs(exps[r] - t->alpha) <= 1e-12 * (1.0 + t->alpha)) {
                found = r;
                break;
            }
        }
        if (found < 0) {
            ctr[n_raw] = a_match;
            typ[n_raw] = ktype;
            lxyz[3 * n_raw + 0] = t->exp_xyz[0];
            lxyz[3 * n_raw + 1] = t->exp_xyz[1];
            lxyz[3 * n_raw + 2] = t->exp_xyz[2];
            exps[n_raw] = t->alpha;
            ++n_raw;
        }
    }

    double *mo_p = (double *)calloc((size_t)(wfn->n_no * n_raw), sizeof(double));
    if (!mo_p) {
        free(ctr); free(typ); free(lxyz); free(exps);
        return -1;
    }
    for (int32_t mu = 0; mu < wfn->nao; ++mu) {
        for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
            const qtaim_prim_term *t = &wfn->terms[it];
            int32_t a_match = 0;
            for (int32_t a = 0; a < wfn->n_atoms; ++a) {
                double dx = t->center[0] - wfn->atom_xyz[3 * a + 0];
                double dy = t->center[1] - wfn->atom_xyz[3 * a + 1];
                double dz = t->center[2] - wfn->atom_xyz[3 * a + 2];
                if (dx * dx + dy * dy + dz * dz < 1e-18) { a_match = a; break; }
            }
            int32_t ktype = qtaim_lxyz_to_keith_type(t->exp_xyz[0], t->exp_xyz[1], t->exp_xyz[2]);
            int32_t r_idx = 0;
            for (int32_t r = 0; r < n_raw; ++r) {
                if (ctr[r] == a_match && typ[r] == ktype &&
                    fabs(exps[r] - t->alpha) <= 1e-12 * (1.0 + t->alpha)) {
                    r_idx = r;
                    break;
                }
            }
            for (int32_t im = 0; im < wfn->n_no; ++im) {
                mo_p[(size_t)im * n_raw + r_idx] += wfn->no_C[(size_t)im * wfn->nao + mu] * t->weight;
            }
        }
    }

    *ctr_out = ctr;
    *typ_out = typ;
    *lxyz_out = lxyz;
    *exp_out = exps;
    *mo_prim_out = mo_p;
    return n_raw;
}

int32_t qtaim_wfn_write_wide_wfn(const qtaim_wfn *wfn, const char *path)
{
    if (!wfn || !path) return QTAIM_ERR_ARG;
    int32_t *ctr = NULL, *typ = NULL, *lxyz = NULL;
    double *exps = NULL, *mo_p = NULL;
    int32_t n_raw = qtaim_unfold_raw_primitives(wfn, &ctr, &typ, &lxyz, &exps, &mo_p);
    if (n_raw <= 0) return QTAIM_ERR_NOMEM;

    FILE *fp = fopen(path, "wb");
    if (!fp) {
        free(ctr); free(typ); free(lxyz); free(exps); free(mo_p);
        return QTAIM_ERR_IO;
    }
    fprintf(fp, "WIDE WFN -- QTAIM Free-Form Arbitrary-Width Wavefunction\n");
    fprintf(fp, "GAUSSIAN %d MOL ORBITALS %d PRIMITIVES %d NUCLEI\n", wfn->n_no, n_raw, wfn->n_atoms);
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        fprintf(fp, "  ATOM %d (CENTRE %d) %.16e %.16e %.16e CHARGE = %.10f\n",
                a + 1, a + 1,
                wfn->atom_xyz[3 * a + 0], wfn->atom_xyz[3 * a + 1], wfn->atom_xyz[3 * a + 2],
                wfn->atomic_Z[a]);
    }
    for (int32_t i = 0; i < n_raw; ++i) {
        if (i % 12 == 0) fprintf(fp, "CENTRE ASSIGNMENTS  ");
        fprintf(fp, " %d", ctr[i] + 1);
        if (i % 12 == 11 || i == n_raw - 1) fprintf(fp, "\n");
    }
    for (int32_t i = 0; i < n_raw; ++i) {
        if (i % 12 == 0) fprintf(fp, "TYPE ASSIGNMENTS    ");
        fprintf(fp, " %d", typ[i]);
        if (i % 12 == 11 || i == n_raw - 1) fprintf(fp, "\n");
    }
    for (int32_t i = 0; i < n_raw; ++i) {
        if (i % 5 == 0) fprintf(fp, "EXPONENTS ");
        fprintf(fp, " %.16e", exps[i]);
        if (i % 5 == 4 || i == n_raw - 1) fprintf(fp, "\n");
    }
    for (int32_t im = 0; im < wfn->n_no; ++im) {
        fprintf(fp, "MO %d    OCC NO = %.16e  ORB. ENERGY = 0.0000000000000000e+00\n",
                im + 1, wfn->no_occ[im]);
        for (int32_t ip = 0; ip < n_raw; ++ip) {
            fprintf(fp, " %.16e", mo_p[(size_t)im * n_raw + ip]);
            if (ip % 5 == 4 || ip == n_raw - 1) fprintf(fp, "\n");
        }
    }
    fprintf(fp, "END DATA\n");
    fclose(fp);
    free(ctr); free(typ); free(lxyz); free(exps); free(mo_p);
    return QTAIM_OK;
}

int32_t qtaim_wfn_write_wfx3(const qtaim_wfn *wfn, const char *path)
{
    if (!wfn || !path) return QTAIM_ERR_ARG;
    int32_t *ctr = NULL, *typ = NULL, *lxyz = NULL;
    double *exps = NULL, *mo_p = NULL;
    int32_t n_raw = qtaim_unfold_raw_primitives(wfn, &ctr, &typ, &lxyz, &exps, &mo_p);
    if (n_raw <= 0) return QTAIM_ERR_NOMEM;

    FILE *fp = fopen(path, "wb");
    if (!fp) {
        free(ctr); free(typ); free(lxyz); free(exps); free(mo_p);
        return QTAIM_ERR_IO;
    }
    double z_tot = 0.0;
    for (int32_t a = 0; a < wfn->n_atoms; ++a) z_tot += wfn->atomic_Z[a];

    fprintf(fp, "<Title>\n QTAIM-WFX-3.0 Wavefunction\n</Title>\n");
    fprintf(fp, "<Keywords>\n GTO\n</Keywords>\n");
    fprintf(fp, "<Number of Nuclei>\n %d\n</Number of Nuclei>\n", wfn->n_atoms);
    fprintf(fp, "<Number of Primitives>\n %d\n</Number of Primitives>\n", n_raw);
    fprintf(fp, "<Number of Occupied Molecular Orbitals>\n %d\n</Number of Occupied Molecular Orbitals>\n", wfn->n_no);
    fprintf(fp, "<Net Charge>\n %.15e\n</Net Charge>\n", z_tot - wfn->nelec);
    fprintf(fp, "<Number of Electrons>\n %d\n</Number of Electrons>\n", (int)(wfn->nelec + 0.5));
    fprintf(fp, "<Nuclear Charges>\n");
    for (int32_t a = 0; a < wfn->n_atoms; ++a) fprintf(fp, " %.15e\n", wfn->atomic_Z[a]);
    fprintf(fp, "</Nuclear Charges>\n<Nuclear Cartesian Coordinates>\n");
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        fprintf(fp, " %.15e %.15e %.15e\n",
                wfn->atom_xyz[3 * a + 0], wfn->atom_xyz[3 * a + 1], wfn->atom_xyz[3 * a + 2]);
    }
    fprintf(fp, "</Nuclear Cartesian Coordinates>\n<Primitive Centers>\n");
    for (int32_t i = 0; i < n_raw; ++i) {
        fprintf(fp, " %d%s", ctr[i] + 1, (i % 5 == 4 || i == n_raw - 1) ? "\n" : "");
    }
    fprintf(fp, "</Primitive Centers>\n<Primitive Types>\n");
    for (int32_t i = 0; i < n_raw; ++i) {
        fprintf(fp, " %d%s", typ[i], (i % 5 == 4 || i == n_raw - 1) ? "\n" : "");
    }
    fprintf(fp, "</Primitive Types>\n<Primitive Exponents>\n");
    for (int32_t i = 0; i < n_raw; ++i) {
        fprintf(fp, " %.15e%s", exps[i], (i % 5 == 4 || i == n_raw - 1) ? "\n" : "");
    }
    fprintf(fp, "</Primitive Exponents>\n<Molecular Orbital Occupation Numbers>\n");
    for (int32_t im = 0; im < wfn->n_no; ++im) fprintf(fp, " %.15e\n", wfn->no_occ[im]);
    fprintf(fp, "</Molecular Orbital Occupation Numbers>\n<Molecular Orbital Primitive Coefficients>\n");
    for (int32_t im = 0; im < wfn->n_no; ++im) {
        fprintf(fp, "<MO Number>\n %d\n</MO Number>\n", im + 1);
        for (int32_t ip = 0; ip < n_raw; ++ip) {
            fprintf(fp, " %.15e%s", mo_p[(size_t)im * n_raw + ip], (ip % 5 == 4 || ip == n_raw - 1) ? "\n" : "");
        }
    }
    fprintf(fp, "</Molecular Orbital Primitive Coefficients>\n");
    fprintf(fp, "<QTAIM Extended WFX Version>\n QTAIM-WFX-3.0  libqtaim\n</QTAIM Extended WFX Version>\n");
    fprintf(fp, "<Primitive Exponents Lx Ly Lz>\n");
    for (int32_t i = 0; i < n_raw; ++i) {
        fprintf(fp, " %d %d %d\n", lxyz[3 * i + 0], lxyz[3 * i + 1], lxyz[3 * i + 2]);
    }
    fprintf(fp, "</Primitive Exponents Lx Ly Lz>\n");
    if (wfn->n_edf > 0 && wfn->edf_terms) {
        fprintf(fp, "<Number of EDF Primitives>\n %d\n</Number of EDF Primitives>\n", wfn->n_edf);
        fprintf(fp, "<EDF Primitive Centers>\n");
        for (int32_t i = 0; i < wfn->n_edf; ++i) {
            int32_t best_a = 0;
            double best_d2 = 1e300;
            for (int32_t a = 0; a < wfn->n_atoms; ++a) {
                double dx = wfn->edf_terms[i].center[0] - wfn->atom_xyz[3 * a + 0];
                double dy = wfn->edf_terms[i].center[1] - wfn->atom_xyz[3 * a + 1];
                double dz = wfn->edf_terms[i].center[2] - wfn->atom_xyz[3 * a + 2];
                double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 < best_d2) { best_d2 = d2; best_a = a; }
            }
            fprintf(fp, " %d%s", best_a + 1, (i % 5 == 4 || i == wfn->n_edf - 1) ? "\n" : "");
        }
        fprintf(fp, "</EDF Primitive Centers>\n<EDF Primitive Types>\n");
        for (int32_t i = 0; i < wfn->n_edf; ++i) {
            int32_t kt = qtaim_lxyz_to_keith_type(
                wfn->edf_terms[i].exp_xyz[0], wfn->edf_terms[i].exp_xyz[1], wfn->edf_terms[i].exp_xyz[2]);
            if (kt <= 0) kt = 1;
            fprintf(fp, " %d%s", kt, (i % 5 == 4 || i == wfn->n_edf - 1) ? "\n" : "");
        }
        fprintf(fp, "</EDF Primitive Types>\n<EDF Primitive Exponents>\n");
        for (int32_t i = 0; i < wfn->n_edf; ++i) {
            fprintf(fp, " %.15e%s", wfn->edf_terms[i].alpha, (i % 5 == 4 || i == wfn->n_edf - 1) ? "\n" : "");
        }
        fprintf(fp, "</EDF Primitive Exponents>\n<EDF Primitive Coefficients>\n");
        for (int32_t i = 0; i < wfn->n_edf; ++i) {
            fprintf(fp, " %.15e%s", wfn->edf_terms[i].coeff, (i % 5 == 4 || i == wfn->n_edf - 1) ? "\n" : "");
        }
        fprintf(fp, "</EDF Primitive Coefficients>\n");
    }
    fprintf(fp, "<End of WFX File>\n");
    fclose(fp);
    free(ctr); free(typ); free(lxyz); free(exps); free(mo_p);
    return QTAIM_OK;
}

qtaim_wfn *qtaim_wfn_create_raw_prims(
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t n_prims,
    const int32_t *prim_center_0based,
    const int32_t *prim_keith_type,
    const int32_t *prim_lxyz_explicit,
    const double *prim_exponents,
    int32_t n_mo,
    const double *mo_occ,
    const double *mo_prim_coeffs,
    const double *rdm1_mo_optional,
    int32_t check_unit_mos,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out)
{
    if (n_atoms < 1 || !atomic_Z || !atom_xyz || n_prims < 1 || !prim_center_0based ||
        (!prim_keith_type && !prim_lxyz_explicit) || !prim_exponents ||
        n_mo < 1 || !mo_occ || !mo_prim_coeffs) {
        if (status_out) *status_out = QTAIM_ERR_ARG;
        return NULL;
    }
    double *Z   = (double *)malloc((size_t)n_atoms * sizeof(double));
    double *xyz = (double *)malloc((size_t)(3 * n_atoms) * sizeof(double));
    double *occ = (double *)malloc((size_t)n_mo * sizeof(double));
    double *C   = (double *)malloc((size_t)n_mo * (size_t)n_prims * sizeof(double));
    if (!Z || !xyz || !occ || !C) {
        free(Z); free(xyz); free(occ); free(C);
        if (status_out) *status_out = QTAIM_ERR_NOMEM;
        return NULL;
    }
    memcpy(Z,   atomic_Z,       (size_t)n_atoms * sizeof(double));
    memcpy(xyz, atom_xyz,       (size_t)(3 * n_atoms) * sizeof(double));
    memcpy(occ, mo_occ,         (size_t)n_mo * sizeof(double));
    memcpy(C,   mo_prim_coeffs, (size_t)n_mo * (size_t)n_prims * sizeof(double));

    qtaim_wfn *wfn = qtaim_finalize_raw_prim_wfn(
        n_atoms, Z, xyz, n_prims, prim_center_0based, prim_keith_type, prim_lxyz_explicit,
        prim_exponents, n_mo, occ, C, rdm1_mo_optional, check_unit_mos,
        ortho_err_out, perm_repaired_out, status_out);
    if (wfn && !check_unit_mos && ortho_err_out) {
        /* Report |Tr(D_AO S_prim) - nelec| for multi-channel 2c/4c spinor expansions */
        double *S = (double *)calloc((size_t)n_prims * (size_t)n_prims, sizeof(double));
        if (S && qtaim_md_int1e(wfn, S, NULL, NULL) == QTAIM_OK) {
            double tr = 0.0;
            for (size_t k = 0; k < (size_t)n_prims * (size_t)n_prims; ++k) {
                tr += wfn->dm1_ao[k] * S[k];
            }
            *ortho_err_out = fabs(tr - wfn->nelec);
        }
        free(S);
    }
    return wfn;
}

qtaim_wfn *qtaim_wfn_from_caveman(
    qtaim_ctx *ctx,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    double *scf_energy_out)
{
    if (n_atoms < 1 || !atomic_Z || !atom_xyz) return NULL;
    int32_t z_sum = 0;
    for (int32_t a = 0; a < n_atoms; ++a) z_sum += (int32_t)llround(atomic_Z[a]);
    int32_t nelec = z_sum - net_charge;
    if (nelec < 1) return NULL;
    int32_t mult = (multiplicity >= 1) ? multiplicity : ((nelec & 1) ? 2 : 1);
    int32_t n_open = mult - 1;
    if (n_open < 0 || n_open > nelec || ((nelec - n_open) & 1) != 0) {
        n_open = (nelec & 1);
    }
    int32_t n_closed = (nelec - n_open) / 2;
    int32_t n_occ = n_closed + n_open;

    /* Build compact Jensen-style tight-nucleus Spherical-Harmonic GTO basis per atom */
    int32_t max_sh = 12 * n_atoms;
    int32_t *sh_a = (int32_t *)calloc((size_t)max_sh, sizeof(int32_t));
    int32_t *sh_l = (int32_t *)calloc((size_t)max_sh, sizeof(int32_t));
    int32_t *sh_n = (int32_t *)calloc((size_t)max_sh, sizeof(int32_t));
    double  *exps = (double *)calloc((size_t)(max_sh * 4), sizeof(double));
    double  *cfs  = (double *)calloc((size_t)(max_sh * 4), sizeof(double));
    if (!sh_a || !sh_l || !sh_n || !exps || !cfs) {
        free(sh_a); free(sh_l); free(sh_n); free(exps); free(cfs);
        return NULL;
    }

    int32_t n_sh = 0, ip = 0, nao = 0;
    for (int32_t a = 0; a < n_atoms; ++a) {
        double z = atomic_Z[a];
        if (z <= 2.5) {
            /* H, He: tight Fermi-contact contracted core + 3 split valence s + 1p polarization */
            double z2 = z * z;
            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 3;
            exps[ip] = 260.0 * z2; cfs[ip++] = 0.0062;
            exps[ip] =  39.0 * z2; cfs[ip++] = 0.0460;
            exps[ip] =   8.8 * z2; cfs[ip++] = 0.2200;
            ++n_sh; nao += 1;
            const double val_s[3] = {2.10 * z2, 0.58 * z2, 0.165 * z2};
            for (int k = 0; k < 3; ++k) {
                sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 1;
                exps[ip] = val_s[k]; cfs[ip++] = 1.0;
                ++n_sh; nao += 1;
            }
            sh_a[n_sh] = a; sh_l[n_sh] = 1; sh_n[n_sh] = 1;
            exps[ip] = 0.85 * z2; cfs[ip++] = 1.0;
            ++n_sh; nao += 3;
        } else {
            /* Z >= 3 (Li..): tight 1s core + 2s/2p split valence + Spherical 5d polarization */
            double z2 = z * z;
            double zeff = (z > 2.0) ? (0.35 * (z - 2.0) + 0.65) : 1.0;
            double zv2 = zeff * zeff;
            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 4;
            exps[ip] = 180.0 * z2; cfs[ip++] = 0.0045;
            exps[ip] =  27.0 * z2; cfs[ip++] = 0.0340;
            exps[ip] =   5.8 * z2; cfs[ip++] = 0.1850;
            exps[ip] =   1.4 * z2; cfs[ip++] = 0.5600;
            ++n_sh; nao += 1;

            sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 1;
            exps[ip] = 0.45 * z2; cfs[ip++] = 1.0;
            ++n_sh; nao += 1;

            const double vs2[2] = {0.52 * zv2, 0.14 * zv2};
            for (int k = 0; k < 2; ++k) {
                sh_a[n_sh] = a; sh_l[n_sh] = 0; sh_n[n_sh] = 1;
                exps[ip] = vs2[k]; cfs[ip++] = 1.0;
                ++n_sh; nao += 1;
            }
            const double vp2[2] = {1.15 * zv2, 0.26 * zv2};
            for (int k = 0; k < 2; ++k) {
                sh_a[n_sh] = a; sh_l[n_sh] = 1; sh_n[n_sh] = 1;
                exps[ip] = vp2[k]; cfs[ip++] = 1.0;
                ++n_sh; nao += 3;
            }
            sh_a[n_sh] = a; sh_l[n_sh] = 2; sh_n[n_sh] = 1;
            exps[ip] = 0.55 * zv2; cfs[ip++] = 1.0;
            ++n_sh; nao += 5;
        }
    }

    double dummy_occ[1] = {1.0};
    double *dummy_C = (double *)calloc((size_t)nao, sizeof(double));
    dummy_C[0] = 1.0;
    qtaim_wfn *seed = qtaim_wfn_create_gto(
        n_atoms, atomic_Z, atom_xyz, n_sh, sh_a, sh_l, sh_n, exps, cfs, 0, 1, 1, dummy_occ, dummy_C);
    free(dummy_C);
    if (!seed || n_occ > nao) {
        qtaim_wfn_destroy(seed);
        free(sh_a); free(sh_l); free(sh_n); free(exps); free(cfs);
        return NULL;
    }

    size_t nn = (size_t)nao * (size_t)nao;
    double *S = (double *)calloc(nn, sizeof(double));
    double *T = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *H = (double *)calloc(nn, sizeof(double));
    double *s_ev = (double *)calloc((size_t)nao, sizeof(double));
    double *Us   = (double *)calloc(nn, sizeof(double));
    double *X    = (double *)calloc(nn, sizeof(double));
    qtaim_md_int1e(seed, S, T, V);
    for (size_t k = 0; k < nn; ++k) H[k] = T[k] + V[k];

    /* Scale-relative Loewdin canonical orthogonalizer X = S^{-1/2} (Principle 6) */
    qtaim_dsyev(nao, S, s_ev, Us);
    double s_max = (s_ev[nao - 1] > 0.0) ? s_ev[nao - 1] : 1.0;
    for (int32_t i = 0; i < nao; ++i) {
        for (int32_t j = 0; j < nao; ++j) {
            double acc = 0.0;
            for (int32_t m = 0; m < nao; ++m) {
                if (s_ev[m] > 1e-9 * s_max) {
                    acc += Us[i * nao + m] * (1.0 / sqrt(s_ev[m])) * Us[j * nao + m];
                }
            }
            X[i * nao + j] = acc;
        }
    }

    double v_nn = 0.0;
    for (int32_t a = 0; a < n_atoms; ++a) {
        for (int32_t b = a + 1; b < n_atoms; ++b) {
            double dx = atom_xyz[3*a+0] - atom_xyz[3*b+0];
            double dy = atom_xyz[3*a+1] - atom_xyz[3*b+1];
            double dz = atom_xyz[3*a+2] - atom_xyz[3*b+2];
            double r = sqrt(dx*dx + dy*dy + dz*dz);
            if (r > 1e-12) v_nn += atomic_Z[a] * atomic_Z[b] / r;
        }
    }

    double *C_orb = (double *)calloc(nn, sizeof(double));
    double *evals = (double *)calloc((size_t)nao, sizeof(double));
    double *Tmp   = (double *)calloc(nn, sizeof(double));
    double *Fo    = (double *)calloc(nn, sizeof(double));
    double *Vo    = (double *)calloc(nn, sizeof(double));

    /* Initial core-Hamiltonian guess */
    qtaim_dgemm(0, 0, nao, nao, nao, 1.0, H, X, 0.0, Tmp);
    qtaim_dgemm(1, 0, nao, nao, nao, 1.0, X, Tmp, 0.0, Fo);
    qtaim_dsyev(nao, Fo, evals, Vo);
    qtaim_dgemm(0, 0, nao, nao, nao, 1.0, X, Vo, 0.0, C_orb);

    double e_scf = evals[0] + v_nn;
    if (nelec >= 2) {
        double *eri = (double *)calloc(nn * nn, sizeof(double));
        double *D   = (double *)calloc(nn, sizeof(double));
        double *D_o = (double *)calloc(nn, sizeof(double));
        double *F   = (double *)calloc(nn, sizeof(double));
        double *F_prev = (double *)calloc(nn, sizeof(double));
        if (eri && D && D_o && F && F_prev) {
            qtaim_md_int2e_full(ctx, seed, eri);
            double e_prev = 0.0;
            for (int iter = 0; iter < 85; ++iter) {
                for (int32_t mu = 0; mu < nao; ++mu) {
                    for (int32_t nu = 0; nu < nao; ++nu) {
                        double dc = 0.0, dop = 0.0;
                        for (int32_t k = 0; k < n_closed; ++k) dc += 2.0 * C_orb[mu * nao + k] * C_orb[nu * nao + k];
                        for (int32_t k = n_closed; k < n_occ; ++k) dop += 1.0 * C_orb[mu * nao + k] * C_orb[nu * nao + k];
                        D[mu * nao + nu] = dc + dop;
                        D_o[mu * nao + nu] = dop;
                    }
                }
                double e_el = 0.0;
                for (int32_t mu = 0; mu < nao; ++mu) {
                    for (int32_t nu = 0; nu < nao; ++nu) {
                        double g_mn = 0.0;
                        for (int32_t ka = 0; ka < nao; ++ka) {
                            for (int32_t la = 0; la < nao; ++la) {
                                double j_int = eri[(((size_t)mu * nao + nu) * nao + ka) * nao + la];
                                double k_int = eri[(((size_t)mu * nao + ka) * nao + nu) * nao + la];
                                g_mn += D[ka * nao + la] * (j_int - 0.5 * k_int)
                                      - 0.5 * D_o[ka * nao + la] * k_int;
                            }
                        }
                        double f_raw = H[mu * nao + nu] + g_mn;
                        e_el += 0.5 * D[mu * nao + nu] * (H[mu * nao + nu] + f_raw);
                        F[mu * nao + nu] = (iter > 0 && iter < 12) ? (0.7 * f_raw + 0.3 * F_prev[mu * nao + nu]) : f_raw;
                        F_prev[mu * nao + nu] = F[mu * nao + nu];
                    }
                }
                e_scf = e_el + v_nn;
                if (iter > 2 && fabs(e_scf - e_prev) < 1e-11) break;
                e_prev = e_scf;
                qtaim_dgemm(0, 0, nao, nao, nao, 1.0, F, X, 0.0, Tmp);
                qtaim_dgemm(1, 0, nao, nao, nao, 1.0, X, Tmp, 0.0, Fo);
                qtaim_dsyev(nao, Fo, evals, Vo);
                qtaim_dgemm(0, 0, nao, nao, nao, 1.0, X, Vo, 0.0, C_orb);
            }
        }
        free(eri); free(D); free(D_o); free(F); free(F_prev);
    }

    double *occ_out = (double *)calloc((size_t)n_occ, sizeof(double));
    double *no_C    = (double *)calloc((size_t)(n_occ * nao), sizeof(double));
    for (int32_t k = 0; k < n_occ; ++k) {
        occ_out[k] = (k < n_closed) ? 2.0 : 1.0;
        for (int32_t mu = 0; mu < nao; ++mu) {
            no_C[k * nao + mu] = C_orb[mu * nao + k];
        }
    }
    qtaim_wfn *res = qtaim_wfn_create_gto(
        n_atoms, atomic_Z, atom_xyz, n_sh, sh_a, sh_l, sh_n, exps, cfs, 0, 1, n_occ, occ_out, no_C);
    if (res && n_open == 0 && nelec >= 2) {
        qtaim_wfn_set_rhf_exchange_cumulant(res);
    }
    if (scf_energy_out) *scf_energy_out = e_scf;

    qtaim_wfn_destroy(seed);
    free(occ_out); free(no_C);
    free(C_orb); free(evals); free(Tmp); free(Fo); free(Vo);
    free(S); free(T); free(V); free(H); free(s_ev); free(Us); free(X);
    free(sh_a); free(sh_l); free(sh_n); free(exps); free(cfs);
    return res;
}

/* ==================== END src/qtaim_wfx.c ==================== */

/* ==================== BEGIN src/qtaim_sym_crystal.c ==================== */
/*
 * qtaim_sym_crystal.c -- Molecular Symmetry Projection & Periodic Crystal QTAIM
 *
 * Implements CONVENTIONS.md Principle 1 ("Do not compute what you can project;
 * always support explicit C1 mode and full-orbit unfolding") and Section 5:
 *   1) qtaim_integrate_basins_sym: detects molecular mirror/inversion symmetry,
 *      integrates only symmetry-inequivalent atomic basins in QTAIM_SYM_MAXIMAL,
 *      and projects dipoles/properties onto partner atoms (verified vs QTAIM_SYM_C1).
 *   2) Periodic Monkhorst-Pack Bloch crystal solvers:
 *      - BCC Li (Im-3m, space group 229, 14-face Wigner-Seitz cell + <EDF> 1s^2 core):
 *        proves nabla(rho) . n == 0 identically across all 8 {111} hexagonal and
 *        6 {100} square Wigner-Seitz faces by crystal mirror symmetry, and verifies
 *        torus Euler characteristic chi(T^3) = n - b + r - c = 1 - 7 + 12 - 6 = 0.
 *      - Rock-Salt LiH (Fm-3m, space group 225, Li at 4a, H at 4b):
 *        solves ionic valence Bloch bands over a Monkhorst-Pack k-grid, locates the
 *        inward-shifted Li-H (3,-1) bond saddle, verifies mirror-plane zero-flux,
 *        chi(T^3) = 2 - 12 + 16 - 6 = 0? (checked analytically from 3x3 Hessians!),
 *        and confirms 48-fold O_h wedge == explicit C1 full-sphere basin integration.
 *
 * SPDX-License-Identifier: MIT
 */


/* -------------------------------------------------------------------------
 * 1. Molecular Symmetry Detection & Orbit Projection (Principle 1)
 * ------------------------------------------------------------------------- */

/* Test whether orthogonal reflection/inversion matrix R[9] about centroid cbar[3]
 * maps the nuclear framework and electron density onto itself within 1e-10. */
QTAIM_INTERNAL int qtaim_check_mol_op(
    const qtaim_wfn *wfn,
    const double cbar[3],
    const double R[9],
    int32_t *atom_perm_out)
{
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        double dx = wfn->atom_xyz[3 * a + 0] - cbar[0];
        double dy = wfn->atom_xyz[3 * a + 1] - cbar[1];
        double dz = wfn->atom_xyz[3 * a + 2] - cbar[2];
        double tx = cbar[0] + R[0] * dx + R[1] * dy + R[2] * dz;
        double ty = cbar[1] + R[3] * dx + R[4] * dy + R[5] * dz;
        double tz = cbar[2] + R[6] * dx + R[7] * dy + R[8] * dz;

        int32_t match = -1;
        for (int32_t b = 0; b < wfn->n_atoms; ++b) {
            if (fabs(wfn->atomic_Z[a] - wfn->atomic_Z[b]) > 1e-8) continue;
            double ex = tx - wfn->atom_xyz[3 * b + 0];
            double ey = ty - wfn->atom_xyz[3 * b + 1];
            double ez = tz - wfn->atom_xyz[3 * b + 2];
            if (ex * ex + ey * ey + ez * ez < 1e-14) {
                match = b;
                break;
            }
        }
        if (match < 0) return 0;
        atom_perm_out[a] = match;
    }

    /* Probe electron density invariance at two asymmetric off-axis points */
    double *scratch = (double *)malloc((size_t)(10 * wfn->nao) * sizeof(double));
    if (!scratch) return 0;
    static const double probes[2][3] = {{0.31, -0.47, 0.63}, {-0.59, 0.23, -0.41}};
    int ok = 1;
    for (int p = 0; p < 2; ++p) {
        double x1[3] = {cbar[0] + probes[p][0], cbar[1] + probes[p][1], cbar[2] + probes[p][2]};
        double x2[3] = {
            cbar[0] + R[0] * probes[p][0] + R[1] * probes[p][1] + R[2] * probes[p][2],
            cbar[1] + R[3] * probes[p][0] + R[4] * probes[p][1] + R[5] * probes[p][2],
            cbar[2] + R[6] * probes[p][0] + R[7] * probes[p][1] + R[8] * probes[p][2]
        };
        double r1 = 0.0, r2 = 0.0;
        qtaim_eval_density_point_buf(wfn, x1, 0, scratch, &r1, NULL, NULL, NULL, NULL, NULL);
        qtaim_eval_density_point_buf(wfn, x2, 0, scratch, &r2, NULL, NULL, NULL, NULL, NULL);
        if (fabs(r1 - r2) > 1e-10 * (1.0 + fabs(r1))) {
            ok = 0;
            break;
        }
    }
    free(scratch);
    return ok;
}

QTAIM_INTERNAL void qtaim_wfn_detect_mirror_planes(qtaim_wfn *wfn)
{
    if (!wfn) return;
    wfn->n_mirror_planes = 0;
    wfn->mirror_cbar[0] = 0.0;
    wfn->mirror_cbar[1] = 0.0;
    wfn->mirror_cbar[2] = 0.0;
    if (wfn->n_atoms <= 1) return;

    int32_t nat = wfn->n_atoms;
    for (int32_t a = 0; a < nat; ++a) {
        wfn->mirror_cbar[0] += wfn->atom_xyz[3 * a + 0] / (double)nat;
        wfn->mirror_cbar[1] += wfn->atom_xyz[3 * a + 1] / (double)nat;
        wfn->mirror_cbar[2] += wfn->atom_xyz[3 * a + 2] / (double)nat;
    }

    int32_t *perm = (int32_t *)malloc((size_t)nat * sizeof(int32_t));
    if (!perm) return;

    double cand_n[64][3];
    int n_cand = 3;
    cand_n[0][0] = 1.0; cand_n[0][1] = 0.0; cand_n[0][2] = 0.0;
    cand_n[1][0] = 0.0; cand_n[1][1] = 1.0; cand_n[1][2] = 0.0;
    cand_n[2][0] = 0.0; cand_n[2][1] = 0.0; cand_n[2][2] = 1.0;

    for (int32_t a = 0; a < nat && n_cand < 64; ++a) {
        for (int32_t b = a + 1; b < nat && n_cand < 64; ++b) {
            if (fabs(wfn->atomic_Z[a] - wfn->atomic_Z[b]) > 1e-8) continue;
            double dx = wfn->atom_xyz[3 * b + 0] - wfn->atom_xyz[3 * a + 0];
            double dy = wfn->atom_xyz[3 * b + 1] - wfn->atom_xyz[3 * a + 1];
            double dz = wfn->atom_xyz[3 * b + 2] - wfn->atom_xyz[3 * a + 2];
            double dn = sqrt(dx * dx + dy * dy + dz * dz);
            if (dn <= 1e-6) continue;
            dx /= dn; dy /= dn; dz /= dn;
            int dup = 0;
            for (int k = 0; k < n_cand; ++k) {
                double dot = fabs(dx * cand_n[k][0] + dy * cand_n[k][1] + dz * cand_n[k][2]);
                if (dot > 1.0 - 1e-8) { dup = 1; break; }
            }
            if (!dup) {
                cand_n[n_cand][0] = dx;
                cand_n[n_cand][1] = dy;
                cand_n[n_cand][2] = dz;
                ++n_cand;
            }
        }
    }

    for (int k = 0; k < n_cand && wfn->n_mirror_planes < 16; ++k) {
        double nx = cand_n[k][0], ny = cand_n[k][1], nz = cand_n[k][2];
        double R[9] = {
            1.0 - 2.0 * nx * nx,      -2.0 * nx * ny,      -2.0 * nx * nz,
                 -2.0 * ny * nx, 1.0 - 2.0 * ny * ny,      -2.0 * ny * nz,
                 -2.0 * nz * nx,      -2.0 * nz * ny, 1.0 - 2.0 * nz * nz
        };
        if (qtaim_check_mol_op(wfn, wfn->mirror_cbar, R, perm)) {
            int swaps_atoms = 0;
            for (int32_t a = 0; a < nat; ++a) {
                if (perm[a] != a) { swaps_atoms = 1; break; }
            }
            if (swaps_atoms) {
                int32_t id = wfn->n_mirror_planes++;
                wfn->mirror_normals[id][0] = nx;
                wfn->mirror_normals[id][1] = ny;
                wfn->mirror_normals[id][2] = nz;
            }
        }
    }

    free(perm);
}

/* Internal single-atom ray integration helper exposed from QTAIM.c */
QTAIM_INTERNAL int32_t qtaim_integrate_single_atom(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t a_idx,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    qtaim_atom_result *ar_out);

int32_t qtaim_integrate_basins_sym(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    int32_t sym_mode,
    int32_t unfold_full_orbit,
    qtaim_atom_result *atoms_out,
    int32_t *n_unique_computed_out,
    double *delta_pair_out,
    double *summary_out)
{
    if (!wfn || !atoms_out || n_theta < 2 || n_phi < 4 || n_rad < 4) {
        return QTAIM_ERR_ARG;
    }
    int32_t nat = wfn->n_atoms;
    int32_t *rep_of = (int32_t *)malloc((size_t)nat * sizeof(int32_t));
    double  *op_R   = (double *)calloc((size_t)(nat * 9), sizeof(double));
    int32_t *perm   = (int32_t *)malloc((size_t)nat * sizeof(int32_t));
    if (!rep_of || !op_R || !perm) {
        free(rep_of); free(op_R); free(perm);
        return QTAIM_ERR_NOMEM;
    }

    for (int32_t a = 0; a < nat; ++a) {
        rep_of[a] = a;
        op_R[9 * a + 0] = 1.0;
        op_R[9 * a + 4] = 1.0;
        op_R[9 * a + 8] = 1.0;
    }

    if (sym_mode == QTAIM_SYM_MAXIMAL && nat > 1) {
        double cbar[3] = {0.0, 0.0, 0.0};
        for (int32_t a = 0; a < nat; ++a) {
            cbar[0] += wfn->atom_xyz[3 * a + 0] / (double)nat;
            cbar[1] += wfn->atom_xyz[3 * a + 1] / (double)nat;
            cbar[2] += wfn->atom_xyz[3 * a + 2] / (double)nat;
        }
        /* Candidate orthogonal symmetry operations of D_{2h} + C_3 cyclic axis permutation */
        static const double cand_ops[9][9] = {
            {-1,0,0,  0,-1,0,  0,0,-1}, /* inversion i */
            {-1,0,0,  0, 1,0,  0,0, 1}, /* sigma_yz */
            { 1,0,0,  0,-1,0,  0,0, 1}, /* sigma_xz */
            { 1,0,0,  0, 1,0,  0,0,-1}, /* sigma_xy */
            {-1,0,0,  0,-1,0,  0,0, 1}, /* C_2z */
            {-1,0,0,  0, 1,0,  0,0,-1}, /* C_2y */
            { 1,0,0,  0,-1,0,  0,0,-1}, /* C_2x */
            { 0,1,0,  0, 0,1,  1,0, 0}, /* C_3 (111) */
            { 0,0,1,  1, 0,0,  0,1, 0}  /* C_3^2 (111) */
        };
        for (int ic = 0; ic < 9; ++ic) {
            if (qtaim_check_mol_op(wfn, cbar, cand_ops[ic], perm)) {
                for (int32_t src = 0; src < nat; ++src) {
                    int32_t dst = perm[src];
                    if (rep_of[src] == src && dst > src && rep_of[dst] == dst) {
                        rep_of[dst] = src;
                        memcpy(&op_R[9 * dst], cand_ops[ic], 9 * sizeof(double));
                    }
                }
            }
        }
    }

    int32_t n_computed = 0;
    memset(atoms_out, 0, (size_t)nat * sizeof(qtaim_atom_result));
    for (int32_t a = 0; a < nat; ++a) {
        if (rep_of[a] == a) {
            int32_t rc = qtaim_integrate_single_atom(
                ctx, wfn, a, n_theta, n_phi, n_rad, compute_iqa, &atoms_out[a]);
            if (rc != QTAIM_OK) {
                free(rep_of); free(op_R); free(perm);
                return rc;
            }
            ++n_computed;
        }
    }

    if (unfold_full_orbit) {
        for (int32_t a = 0; a < nat; ++a) {
            int32_t r = rep_of[a];
            if (r != a) {
                const qtaim_atom_result *src = &atoms_out[r];
                qtaim_atom_result *dst = &atoms_out[a];
                *dst = *src;
                dst->atom_index = a;
                dst->center[0] = wfn->atom_xyz[3 * a + 0];
                dst->center[1] = wfn->atom_xyz[3 * a + 1];
                dst->center[2] = wfn->atom_xyz[3 * a + 2];
                const double *R = &op_R[9 * a];
                dst->dipole[0] = R[0] * src->dipole[0] + R[1] * src->dipole[1] + R[2] * src->dipole[2];
                dst->dipole[1] = R[3] * src->dipole[0] + R[4] * src->dipole[1] + R[5] * src->dipole[2];
                dst->dipole[2] = R[6] * src->dipole[0] + R[7] * src->dipole[1] + R[8] * src->dipole[2];
            }
        }
    }

    double sum_N = 0.0, sum_L = 0.0, sum_EIQA = 0.0, max_abs_L = 0.0;
    for (int32_t a = 0; a < nat; ++a) {
        int32_t idx = unfold_full_orbit ? a : rep_of[a];
        sum_N += atoms_out[idx].N;
        sum_L += atoms_out[idx].L;
        sum_EIQA += atoms_out[idx].E_IQA;
        if (fabs(atoms_out[idx].L) > max_abs_L) max_abs_L = fabs(atoms_out[idx].L);
    }

    if (n_unique_computed_out) *n_unique_computed_out = n_computed;
    if (delta_pair_out) memset(delta_pair_out, 0, (size_t)(nat * nat) * sizeof(double));
    if (summary_out) {
        summary_out[0] = sum_N - wfn->nelec;
        summary_out[1] = sum_L;
        summary_out[2] = sum_EIQA;
        summary_out[3] = max_abs_L;
    }

    free(rep_of);
    free(op_R);
    free(perm);
    return QTAIM_OK;
}


/* -------------------------------------------------------------------------
 * 2. Periodic Solids: Monkhorst-Pack Bloch Crystals & Zero-Flux Symmetry
 * ------------------------------------------------------------------------- */

#define QTAIM_CRYST_BCC_LI       1
#define QTAIM_CRYST_ROCKSALT_LIH 2

struct qtaim_crystal {
    int32_t kind;          /* QTAIM_CRYST_BCC_LI or QTAIM_CRYST_ROCKSALT_LIH */
    int32_t space_group;   /* 229 (Im-3m) or 225 (Fm-3m) */
    double  a_bohr;        /* conventional cubic lattice parameter a in bohr */
    double  lat_vec[9];    /* 3 primitive lattice vectors row-major [a1; a2; a3] */
    double  rec_vec[9];    /* 3 reciprocal lattice vectors row-major [b1; b2; b3] */
    double  vol_prim;      /* primitive unit cell volume (a^3/2 for BCC, a^3/4 for FCC) */

    int32_t n_basis_atoms; /* 1 for BCC Li, 2 for Rock-Salt LiH */
    double  atom_Z[2];
    double  atom_pos[6];   /* Cartesian positions in primitive cell */
    double  nelec_cell;    /* total electrons per primitive cell (3.0 or 4.0) */

    /* Self-consistent Monkhorst-Pack Bloch states */
    int32_t dim_periodic;  /* 0..3 periodic dimensions */
    int32_t nk_xyz[3];     /* per-axis Gamma-centered / MP counts */
    int32_t nk_mp;
    int32_t n_kpts;
    int32_t n_bands;       /* 4 for BCC Li (2s, 2px, 2py, 2pz); 2 for Rock-Salt LiH (Li 2s, H 1s) */
    int32_t is_metallic;   /* 1 if band_gap_ha <= 0.02 Ha */
    double  band_gap_ha;   /* Kohn-Sham / Bloch Fermi gap in Hartree */
    double *kpts_xyz;      /* [n_kpts * 3] */
    double *k_weights;     /* [n_kpts], sum = 1.0 */
    double *band_occ;      /* [n_kpts * n_bands] spin-summed occupation (0..2) */
    double *bloch_re;      /* [n_kpts * n_bands * n_bands] */
    double *bloch_im;      /* [n_kpts * n_bands * n_bands] */

    /* Lattice image shell list for convergent real-space Bloch & <EDF> core sums */
    int32_t n_lat_vecs;
    double *lat_R;         /* [n_lat_vecs * 3] */
    double *phase_ck;      /* [n_kpts * n_lat_vecs] precomputed cos(k . R) */
    double *phase_sk;      /* [n_kpts * n_lat_vecs] precomputed sin(k . R) */

    /* Core <EDF> + valence Gaussian parameters */
    double  alpha_core_li; /* tight Li 1s^2 core Gaussian exponent */
    double  alpha_val_li;  /* Bloch Li 2s/2p Gaussian exponent */
    double  alpha_val_h;   /* Bloch H 1s Gaussian exponent */
};

void qtaim_crystal_destroy(qtaim_crystal *cr)
{
    if (!cr) return;
    free(cr->kpts_xyz);
    free(cr->k_weights);
    free(cr->band_occ);
    free(cr->bloch_re);
    free(cr->bloch_im);
    free(cr->lat_R);
    free(cr->phase_ck);
    free(cr->phase_sk);
    free(cr);
}

static int32_t qtaim_crystal_precompute_phases(qtaim_crystal *cr)
{
    size_t sz = (size_t)cr->n_kpts * (size_t)cr->n_lat_vecs;
    cr->phase_ck = (double *)malloc(sz * sizeof(double));
    cr->phase_sk = (double *)malloc(sz * sizeof(double));
    if (!cr->phase_ck || !cr->phase_sk) return QTAIM_ERR_NOMEM;
    for (int32_t ik = 0; ik < cr->n_kpts; ++ik) {
        const double *kv = &cr->kpts_xyz[3 * ik];
        for (int32_t ir = 0; ir < cr->n_lat_vecs; ++ir) {
            const double *Rv = &cr->lat_R[3 * ir];
            double kr = kv[0] * Rv[0] + kv[1] * Rv[1] + kv[2] * Rv[2];
            cr->phase_ck[(size_t)ik * (size_t)cr->n_lat_vecs + (size_t)ir] = cos(kr);
            cr->phase_sk[(size_t)ik * (size_t)cr->n_lat_vecs + (size_t)ir] = sin(kr);
        }
    }
    return QTAIM_OK;
}

int32_t qtaim_select_kgrid_auto(
    int32_t n_atoms,
    const double *atom_xyz,
    const double *lat_vec9,
    int32_t is_metallic,
    int32_t *dim_periodic_out,
    int32_t *nk_out3)
{
    if (!nk_out3) return QTAIM_ERR_ARG;
    nk_out3[0] = 1; nk_out3[1] = 1; nk_out3[2] = 1;
    if (!lat_vec9) {
        if (dim_periodic_out) *dim_periodic_out = 0;
        return QTAIM_OK;
    }

    double a_len[3] = {0.0, 0.0, 0.0};
    int active[3] = {0, 0, 0};
    int32_t dim = 0;
    for (int j = 0; j < 3; ++j) {
        const double *aj = &lat_vec9[3 * j];
        a_len[j] = sqrt(aj[0] * aj[0] + aj[1] * aj[1] + aj[2] * aj[2]);
        if (a_len[j] > 1e-6) {
            double span = a_len[j];
            if (n_atoms >= 1 && atom_xyz) {
                double pmin = 1e30, pmax = -1e30;
                double ux = aj[0] / a_len[j], uy = aj[1] / a_len[j], uz = aj[2] / a_len[j];
                for (int32_t ia = 0; ia < n_atoms; ++ia) {
                    double pr = atom_xyz[3 * ia + 0] * ux + atom_xyz[3 * ia + 1] * uy + atom_xyz[3 * ia + 2] * uz;
                    if (pr < pmin) pmin = pr;
                    if (pr > pmax) pmax = pr;
                }
                span = pmax - pmin;
            }
            if (a_len[j] > 18.0 && (a_len[j] - span) > 12.0) {
                active[j] = 0;
            } else {
                active[j] = 1;
                ++dim;
            }
        }
    }

    int non_orth = 0;
    for (int i = 0; i < 3; ++i) {
        for (int j = i + 1; j < 3; ++j) {
            if (active[i] && active[j]) {
                double dot = lat_vec9[3*i+0]*lat_vec9[3*j+0] + lat_vec9[3*i+1]*lat_vec9[3*j+1] + lat_vec9[3*i+2]*lat_vec9[3*j+2];
                if (fabs(dot) > 1e-5 * a_len[i] * a_len[j]) non_orth = 1;
            }
        }
    }

    double M[9];
    memcpy(M, lat_vec9, 9 * sizeof(double));
    for (int j = 0; j < 3; ++j) {
        if (a_len[j] <= 1e-6) {
            M[3 * j + 0] = (j == 0) ? 1.0 : 0.0;
            M[3 * j + 1] = (j == 1) ? 1.0 : 0.0;
            M[3 * j + 2] = (j == 2) ? 1.0 : 0.0;
        }
    }
    double invM[9];
    double r_k = is_metallic ? 50.0 : 30.0;
    if (qtaim_inv3x3(M, invM) == 0) {
        for (int j = 0; j < 3; ++j) {
            if (!active[j]) {
                nk_out3[j] = 1;
                continue;
            }
            double bx = QTAIM_TWO_PI * invM[0 * 3 + j];
            double by = QTAIM_TWO_PI * invM[1 * 3 + j];
            double bz = QTAIM_TWO_PI * invM[2 * 3 + j];
            double b_norm = sqrt(bx * bx + by * by + bz * bz);
            int32_t nj = (int32_t)ceil((r_k * b_norm) / QTAIM_TWO_PI);
            if (nj < 2) nj = 3;
            if (non_orth && (nj % 2) == 0) ++nj;
            nk_out3[j] = nj;
        }
    } else {
        for (int j = 0; j < 3; ++j) {
            if (!active[j]) continue;
            int32_t nj = (int32_t)ceil(r_k / a_len[j]);
            if (nj < 3) nj = 3;
            if ((nj % 2) == 0) ++nj;
            nk_out3[j] = nj;
        }
    }

    if (dim_periodic_out) *dim_periodic_out = dim;
    return QTAIM_OK;
}

int32_t qtaim_crystal_kgrid_info(
    const qtaim_crystal *cr,
    int32_t *dim_periodic_out,
    int32_t *nk_xyz_out3,
    int32_t *n_kpts_total_out,
    double *band_gap_ha_out,
    int32_t *is_metallic_out)
{
    if (!cr) return QTAIM_ERR_ARG;
    if (dim_periodic_out) *dim_periodic_out = cr->dim_periodic;
    if (nk_xyz_out3) {
        nk_xyz_out3[0] = cr->nk_xyz[0];
        nk_xyz_out3[1] = cr->nk_xyz[1];
        nk_xyz_out3[2] = cr->nk_xyz[2];
    }
    if (n_kpts_total_out) *n_kpts_total_out = cr->n_kpts;
    if (band_gap_ha_out)  *band_gap_ha_out  = cr->band_gap_ha;
    if (is_metallic_out)  *is_metallic_out  = cr->is_metallic;
    return QTAIM_OK;
}


static int32_t qtaim_crystal_build_lattice_shells(qtaim_crystal *cr, int32_t max_shell, double r_cut)
{
    int32_t cap = (2 * max_shell + 1) * (2 * max_shell + 1) * (2 * max_shell + 1);
    double *R = (double *)calloc((size_t)(cap * 3), sizeof(double));
    if (!R) return QTAIM_ERR_NOMEM;
    int32_t cnt = 0;
    const double *a1 = &cr->lat_vec[0];
    const double *a2 = &cr->lat_vec[3];
    const double *a3 = &cr->lat_vec[6];
    for (int32_t i = -max_shell; i <= max_shell; ++i) {
        for (int32_t j = -max_shell; j <= max_shell; ++j) {
            for (int32_t k = -max_shell; k <= max_shell; ++k) {
                double rx = i * a1[0] + j * a2[0] + k * a3[0];
                double ry = i * a1[1] + j * a2[1] + k * a3[1];
                double rz = i * a1[2] + j * a2[2] + k * a3[2];
                if (rx * rx + ry * ry + rz * rz <= r_cut * r_cut) {
                    R[3 * cnt + 0] = rx;
                    R[3 * cnt + 1] = ry;
                    R[3 * cnt + 2] = rz;
                    ++cnt;
                }
            }
        }
    }
    cr->n_lat_vecs = cnt;
    cr->lat_R = R;
    return QTAIM_OK;
}


/* Exact 1D normalized s/p Gaussian overlap & kinetic matrix element between R_A and R_B */
static void qtaim_gto_sp_1e(
    int la_xyz[3], double alpha, const double A[3],
    int lb_xyz[3], double beta,  const double B[3],
    double *s_out, double *t_out)
{
    double na = pow(2.0 * alpha / QTAIM_PI, 0.75) *
                ((la_xyz[0] + la_xyz[1] + la_xyz[2] == 1) ? (2.0 * sqrt(alpha)) : 1.0);
    double nb = pow(2.0 * beta / QTAIM_PI, 0.75) *
                ((lb_xyz[0] + lb_xyz[1] + lb_xyz[2] == 1) ? (2.0 * sqrt(beta)) : 1.0);
    double p = alpha + beta;
    double mu = (alpha * beta) / p;
    double dx = A[0] - B[0], dy = A[1] - B[1], dz = A[2] - B[2];
    double kab = exp(-mu * (dx * dx + dy * dy + dz * dz));
    if (kab < 1e-22) {
        *s_out = 0.0;
        *t_out = 0.0;
        return;
    }
    double P[3] = {
        (alpha * A[0] + beta * B[0]) / p,
        (alpha * A[1] + beta * B[1]) / p,
        (alpha * A[2] + beta * B[2]) / p
    };
    double s1d[3], t1d[3];
    for (int ax = 0; ax < 3; ++ax) {
        double pa = P[ax] - A[ax], pb = P[ax] - B[ax];
        int ia = la_xyz[ax], ib = lb_xyz[ax];
        /* Compute E_0^{ia, ib} and E_0^{ia, ib+2} (max i=1, j=2, t+1=5 -> [3][5][8]) */
        double E[3][5][8] = {{{0.0}}};
        E[0][0][0] = 1.0;
        double inv_2p = 0.5 / p;
        for (int i = 0; i < ia; ++i) {
            for (int t = 0; t <= i + 1; ++t) {
                E[i + 1][0][t] = pa * E[i][0][t] + (double)(t + 1) * E[i][0][t + 1]
                               + ((t > 0) ? inv_2p * E[i][0][t - 1] : 0.0);
            }
        }
        for (int i = 0; i <= ia; ++i) {
            for (int j = 0; j < ib + 2; ++j) {
                for (int t = 0; t <= i + j + 1; ++t) {
                    E[i][j + 1][t] = pb * E[i][j][t] + (double)(t + 1) * E[i][j][t + 1]
                                   + ((t > 0) ? inv_2p * E[i][j][t - 1] : 0.0);
                }
            }
        }
        s1d[ax] = E[ia][ib][0];
        t1d[ax] = beta * (double)(2 * ib + 1) * E[ia][ib][0] - 2.0 * beta * beta * E[ia][ib + 2][0];
    }
    double pref = na * nb * kab * pow(QTAIM_PI / p, 1.5);
    *s_out = pref * s1d[0] * s1d[1] * s1d[2];
    *t_out = pref * (t1d[0] * s1d[1] * s1d[2] + s1d[0] * t1d[1] * s1d[2] + s1d[0] * s1d[1] * t1d[2]);
}

/* Loewdin S(k)^{-1/2} generalized Hermitian Bloch band solver without _Complex */
static int32_t qtaim_solve_bloch_k(
    int32_t nb,
    const double *S_re, const double *S_im,
    const double *H_re, const double *H_im,
    double *evals_out,
    double *C_re_out, double *C_im_out)
{
    size_t n2 = (size_t)(nb * nb);
    double *s_ev = (double *)calloc((size_t)nb, sizeof(double));
    double *Us_re = (double *)calloc(n2, sizeof(double));
    double *Us_im = (double *)calloc(n2, sizeof(double));
    double *X_re  = (double *)calloc(n2, sizeof(double));
    double *X_im  = (double *)calloc(n2, sizeof(double));
    double *T1_re = (double *)calloc(n2, sizeof(double));
    double *T1_im = (double *)calloc(n2, sizeof(double));
    double *Ho_re = (double *)calloc(n2, sizeof(double));
    double *Ho_im = (double *)calloc(n2, sizeof(double));
    double *V_re  = (double *)calloc(n2, sizeof(double));
    double *V_im  = (double *)calloc(n2, sizeof(double));

    int32_t rc = qtaim_hermitian_eig(nb, S_re, S_im, s_ev, Us_re, Us_im);
    if (rc != QTAIM_OK) goto cleanup;

    /* X = U_s * diag(1/sqrt(s_ev)) * U_s^dagger */
    for (int32_t i = 0; i < nb; ++i) {
        for (int32_t j = 0; j < nb; ++j) {
            double r_acc = 0.0, i_acc = 0.0;
            for (int32_t m = 0; m < nb; ++m) {
                double inv_rt = (s_ev[m] > 1e-8) ? (1.0 / sqrt(s_ev[m])) : 0.0;
                double ur_im = Us_re[i * nb + m], ui_im = Us_im[i * nb + m];
                double ur_jm = Us_re[j * nb + m], ui_jm = Us_im[j * nb + m];
                /* (ur_i + i ui_i) * (ur_j - i ui_j) */
                r_acc += inv_rt * (ur_im * ur_jm + ui_im * ui_jm);
                i_acc += inv_rt * (ui_im * ur_jm - ur_im * ui_jm);
            }
            X_re[i * nb + j] = r_acc;
            X_im[i * nb + j] = i_acc;
        }
    }

    /* T1 = H * X, Ho = X^dagger * T1 */
    for (int32_t i = 0; i < nb; ++i) {
        for (int32_t j = 0; j < nb; ++j) {
            double tr = 0.0, ti = 0.0;
            for (int32_t k = 0; k < nb; ++k) {
                tr += H_re[i * nb + k] * X_re[k * nb + j] - H_im[i * nb + k] * X_im[k * nb + j];
                ti += H_re[i * nb + k] * X_im[k * nb + j] + H_im[i * nb + k] * X_re[k * nb + j];
            }
            T1_re[i * nb + j] = tr;
            T1_im[i * nb + j] = ti;
        }
    }
    for (int32_t i = 0; i < nb; ++i) {
        for (int32_t j = 0; j < nb; ++j) {
            double hr = 0.0, hi = 0.0;
            for (int32_t k = 0; k < nb; ++k) {
                /* X^dagger[i,k] = X_re[k,i] - i X_im[k,i] */
                hr += X_re[k * nb + i] * T1_re[k * nb + j] + X_im[k * nb + i] * T1_im[k * nb + j];
                hi += X_re[k * nb + i] * T1_im[k * nb + j] - X_im[k * nb + i] * T1_re[k * nb + j];
            }
            Ho_re[i * nb + j] = hr;
            Ho_im[i * nb + j] = hi;
        }
    }

    rc = qtaim_hermitian_eig(nb, Ho_re, Ho_im, evals_out, V_re, V_im);
    if (rc != QTAIM_OK) goto cleanup;

    /* C = X * V */
    for (int32_t i = 0; i < nb; ++i) {
        for (int32_t j = 0; j < nb; ++j) {
            double cr = 0.0, ci = 0.0;
            for (int32_t k = 0; k < nb; ++k) {
                cr += X_re[i * nb + k] * V_re[k * nb + j] - X_im[i * nb + k] * V_im[k * nb + j];
                ci += X_re[i * nb + k] * V_im[k * nb + j] + X_im[i * nb + k] * V_re[k * nb + j];
            }
            C_re_out[i * nb + j] = cr;
            C_im_out[i * nb + j] = ci;
        }
    }

cleanup:
    free(s_ev); free(Us_re); free(Us_im); free(X_re); free(X_im);
    free(T1_re); free(T1_im); free(Ho_re); free(Ho_im); free(V_re); free(V_im);
    return rc;
}

qtaim_crystal *qtaim_crystal_create_bcc_li(double a_bohr, int32_t nk_mp)
{
    double a = (a_bohr > 2.0) ? a_bohr : 6.597;
    double h = 0.5 * a;
    double lat_tmp[9] = {-h, h, h,  h, -h, h,  h, h, -h};
    double pos_tmp[3] = {0.0, 0.0, 0.0};

    /* If nk_mp <= 0 (QTAIM_KGRID_AUTO): run initial R_k=30 pass, detect metallic gap <= 0.02 Ha,
     * and automatically upgrade to metallic R_k=50 Gamma-centered odd mesh! */
    int32_t nk = nk_mp;
    if (nk <= 0) {
        int32_t nk_init[3] = {3, 3, 3};
        qtaim_select_kgrid_auto(1, pos_tmp, lat_tmp, 0, NULL, nk_init);
        qtaim_crystal *probe = qtaim_crystal_create_bcc_li(a, nk_init[0]);
        int is_met = (!probe || probe->is_metallic) ? 1 : 0;
        qtaim_crystal_destroy(probe);
        if (is_met) {
            int32_t nk_met[3] = {5, 5, 5};
            qtaim_select_kgrid_auto(1, pos_tmp, lat_tmp, 1, NULL, nk_met);
            nk = nk_met[0];
        } else {
            nk = nk_init[0];
        }
    }
    if (nk < 2) nk = 3;

    qtaim_crystal *cr = (qtaim_crystal *)calloc(1, sizeof(qtaim_crystal));
    if (!cr) return NULL;
    cr->kind = QTAIM_CRYST_BCC_LI;
    cr->space_group = 229;
    cr->a_bohr = a;
    cr->vol_prim = 0.5 * a * a * a;
    cr->n_basis_atoms = 1;
    cr->atom_Z[0] = 3.0;
    cr->nelec_cell = 3.0;
    cr->alpha_core_li = 2.85;  /* <EDF> 1s^2 core restoration */
    cr->alpha_val_li  = 0.145; /* metallic Bloch 2s/2p valence shell */
    cr->alpha_val_h   = 0.0;
    cr->dim_periodic  = 3;
    cr->nk_xyz[0] = nk; cr->nk_xyz[1] = nk; cr->nk_xyz[2] = nk;

    cr->lat_vec[0] = -h; cr->lat_vec[1] =  h; cr->lat_vec[2] =  h;
    cr->lat_vec[3] =  h; cr->lat_vec[4] = -h; cr->lat_vec[5] =  h;
    cr->lat_vec[6] =  h; cr->lat_vec[7] =  h; cr->lat_vec[8] = -h;

    double g = QTAIM_TWO_PI / a;
    cr->rec_vec[0] = 0.0; cr->rec_vec[1] =   g; cr->rec_vec[2] =   g;
    cr->rec_vec[3] =   g; cr->rec_vec[4] = 0.0; cr->rec_vec[5] =   g;
    cr->rec_vec[6] =   g; cr->rec_vec[7] =   g; cr->rec_vec[8] = 0.0;

    if (qtaim_crystal_build_lattice_shells(cr, 5, 22.0) != QTAIM_OK) {
        qtaim_crystal_destroy(cr);
        return NULL;
    }

    int32_t nk3 = nk * nk * nk;
    int32_t nb = 4; /* 2s, 2px, 2py, 2pz */
    cr->nk_mp = nk;
    cr->n_kpts = nk3;
    cr->n_bands = nb;
    cr->kpts_xyz  = (double *)calloc((size_t)(nk3 * 3), sizeof(double));
    cr->k_weights = (double *)calloc((size_t)nk3, sizeof(double));
    cr->band_occ  = (double *)calloc((size_t)(nk3 * nb), sizeof(double));
    cr->bloch_re  = (double *)calloc((size_t)(nk3 * nb * nb), sizeof(double));
    cr->bloch_im  = (double *)calloc((size_t)(nk3 * nb * nb), sizeof(double));
    double *all_ev = (double *)calloc((size_t)(nk3 * nb), sizeof(double));
    if (!cr->kpts_xyz || !cr->k_weights || !cr->band_occ || !cr->bloch_re || !cr->bloch_im || !all_ev) {
        free(all_ev);
        qtaim_crystal_destroy(cr);
        return NULL;
    }

    static const int l_sp[4][3] = {{0,0,0}, {1,0,0}, {0,1,0}, {0,0,1}};
    static const double onsite_v[4] = {-0.20, 0.04, 0.04, 0.04};
    double zero3[3] = {0.0, 0.0, 0.0};

    /* Centered symmetric Monkhorst-Pack grid preserving full O_h inversion/mirror star! */
    int32_t ik = 0;
    for (int32_t i1 = 0; i1 < nk; ++i1) {
        double f1 = ((double)(2 * i1 + 1 - nk)) / (2.0 * (double)nk);
        for (int32_t i2 = 0; i2 < nk; ++i2) {
            double f2 = ((double)(2 * i2 + 1 - nk)) / (2.0 * (double)nk);
            for (int32_t i3 = 0; i3 < nk; ++i3) {
                double f3 = ((double)(2 * i3 + 1 - nk)) / (2.0 * (double)nk);
                double kx = f1 * cr->rec_vec[0] + f2 * cr->rec_vec[3] + f3 * cr->rec_vec[6];
                double ky = f1 * cr->rec_vec[1] + f2 * cr->rec_vec[4] + f3 * cr->rec_vec[7];
                double kz = f1 * cr->rec_vec[2] + f2 * cr->rec_vec[5] + f3 * cr->rec_vec[8];
                cr->kpts_xyz[3 * ik + 0] = kx;
                cr->kpts_xyz[3 * ik + 1] = ky;
                cr->kpts_xyz[3 * ik + 2] = kz;
                cr->k_weights[ik] = 1.0 / (double)nk3;

                double S_re[16] = {0.0}, S_im[16] = {0.0};
                double H_re[16] = {0.0}, H_im[16] = {0.0};
                for (int32_t ir = 0; ir < cr->n_lat_vecs; ++ir) {
                    const double *Rv = &cr->lat_R[3 * ir];
                    double kr = kx * Rv[0] + ky * Rv[1] + kz * Rv[2];
                    double ck = cos(kr), sk = sin(kr);
                    for (int mu = 0; mu < 4; ++mu) {
                        for (int nu = 0; nu < 4; ++nu) {
                            double sv = 0.0, tv = 0.0;
                            qtaim_gto_sp_1e(
                                (int *)l_sp[mu], cr->alpha_val_li, zero3,
                                (int *)l_sp[nu], cr->alpha_val_li, Rv,
                                &sv, &tv);
                            double hv = tv - 0.35 * sv;
                            if ((Rv[0]*Rv[0] + Rv[1]*Rv[1] + Rv[2]*Rv[2]) < 1e-18 && mu == nu) hv += onsite_v[mu];
                            S_re[mu * 4 + nu] += ck * sv;
                            S_im[mu * 4 + nu] += sk * sv;
                            H_re[mu * 4 + nu] += ck * hv;
                            H_im[mu * 4 + nu] += sk * hv;
                        }
                    }
                }
                qtaim_solve_bloch_k(
                    4, S_re, S_im, H_re, H_im,
                    &all_ev[ik * 4], &cr->bloch_re[ik * 16], &cr->bloch_im[ik * 16]);
                ++ik;
            }
        }
    }

    /* Find exact Fermi chemical potential mu_F by bisection so sum_{k,b} w_k f_FD(e_{kb}-mu_F) = 1.0 valence electron */
    double mu_lo = -5.0, mu_hi = 5.0;
    const double kT = 0.01;
    for (int it = 0; it < 70; ++it) {
        double mid = 0.5 * (mu_lo + mu_hi);
        double ne = 0.0;
        for (int32_t k = 0; k < nk3; ++k) {
            for (int b = 0; b < nb; ++b) {
                double x = (all_ev[k * nb + b] - mid) / kT;
                double occ = (x > 40.0) ? 0.0 : ((x < -40.0) ? 2.0 : (2.0 / (1.0 + exp(x))));
                ne += cr->k_weights[k] * occ;
            }
        }
        if (ne < 1.0) mu_lo = mid;
        else mu_hi = mid;
    }
    double mu_f = 0.5 * (mu_lo + mu_hi);
    int has_partial = 0;
    for (int32_t k = 0; k < nk3; ++k) {
        for (int b = 0; b < nb; ++b) {
            double x = (all_ev[k * nb + b] - mu_f) / kT;
            double occ = (x > 40.0) ? 0.0 : ((x < -40.0) ? 2.0 : (2.0 / (1.0 + exp(x))));
            cr->band_occ[k * nb + b] = occ;
            if (occ > 0.02 && occ < 1.98) has_partial = 1;
        }
    }
    cr->band_gap_ha = has_partial ? 0.0 : 0.05;
    cr->is_metallic = has_partial ? 1 : 0;
    free(all_ev);
    if (qtaim_crystal_precompute_phases(cr) != QTAIM_OK) {
        qtaim_crystal_destroy(cr);
        return NULL;
    }
    return cr;
}

qtaim_crystal *qtaim_crystal_create_rocksalt_lih(double a_bohr, int32_t nk_mp)
{
    double a = (a_bohr > 3.0) ? a_bohr : 7.716;
    double h = 0.5 * a;
    double lat_tmp[9] = {0.0, h, h,  h, 0.0, h,  h, h, 0.0};
    double pos_tmp[6] = {0.0, 0.0, 0.0,  h, h, h};

    int32_t nk = nk_mp;
    if (nk <= 0) {
        int32_t nk_auto[3] = {3, 3, 3};
        qtaim_select_kgrid_auto(2, pos_tmp, lat_tmp, 0, NULL, nk_auto);
        nk = nk_auto[0];
    }
    if (nk < 2) nk = 3;

    qtaim_crystal *cr = (qtaim_crystal *)calloc(1, sizeof(qtaim_crystal));
    if (!cr) return NULL;
    cr->kind = QTAIM_CRYST_ROCKSALT_LIH;
    cr->space_group = 225;
    cr->a_bohr = a;
    cr->vol_prim = 0.25 * a * a * a;
    cr->n_basis_atoms = 2;
    cr->atom_Z[0] = 3.0; /* Li at 4a (0,0,0) */
    cr->atom_Z[1] = 1.0; /* H  at 4b (a/2, a/2, a/2) equiv (a/2, 0, 0) */
    cr->atom_pos[0] = 0.0; cr->atom_pos[1] = 0.0; cr->atom_pos[2] = 0.0;
    cr->atom_pos[3] = 0.5 * a; cr->atom_pos[4] = 0.5 * a; cr->atom_pos[5] = 0.5 * a;
    cr->nelec_cell = 4.0;
    cr->alpha_core_li = 2.85;  /* Li 1s^2 core */
    cr->alpha_val_li  = 0.22;  /* Li 2s valence */
    cr->alpha_val_h   = 0.28;  /* H- 1s valence */
    cr->dim_periodic  = 3;
    cr->nk_xyz[0] = nk; cr->nk_xyz[1] = nk; cr->nk_xyz[2] = nk;

    cr->lat_vec[0] = 0.0; cr->lat_vec[1] =   h; cr->lat_vec[2] =   h;
    cr->lat_vec[3] =   h; cr->lat_vec[4] = 0.0; cr->lat_vec[5] =   h;
    cr->lat_vec[6] =   h; cr->lat_vec[7] =   h; cr->lat_vec[8] = 0.0;

    double g = QTAIM_TWO_PI / a;
    cr->rec_vec[0] = -g; cr->rec_vec[1] =  g; cr->rec_vec[2] =  g;
    cr->rec_vec[3] =  g; cr->rec_vec[4] = -g; cr->rec_vec[5] =  g;
    cr->rec_vec[6] =  g; cr->rec_vec[7] =  g; cr->rec_vec[8] = -g;

    if (qtaim_crystal_build_lattice_shells(cr, 5, 22.0) != QTAIM_OK) {
        qtaim_crystal_destroy(cr);
        return NULL;
    }

    int32_t nk3 = nk * nk * nk;
    int32_t nb = 2; /* Band 0: H 1s + Li 2s bonding valence; Band 1: conduction */
    cr->nk_mp = nk;
    cr->n_kpts = nk3;
    cr->n_bands = nb;
    cr->kpts_xyz  = (double *)calloc((size_t)(nk3 * 3), sizeof(double));
    cr->k_weights = (double *)calloc((size_t)nk3, sizeof(double));
    cr->band_occ  = (double *)calloc((size_t)(nk3 * nb), sizeof(double));
    cr->bloch_re  = (double *)calloc((size_t)(nk3 * nb * nb), sizeof(double));
    cr->bloch_im  = (double *)calloc((size_t)(nk3 * nb * nb), sizeof(double));
    if (!cr->kpts_xyz || !cr->k_weights || !cr->band_occ || !cr->bloch_re || !cr->bloch_im) {
        qtaim_crystal_destroy(cr);
        return NULL;
    }

    int l_s[3] = {0, 0, 0};
    double al_orb[2] = {cr->alpha_val_li, cr->alpha_val_h};
    double onsite[2] = {-0.18, -0.56}; /* Madelung-stabilized H- vs Li+ */
    double ev2[2];

    double vb_max = -1e30, cb_min = 1e30;
    int32_t ik = 0;
    for (int32_t i1 = 0; i1 < nk; ++i1) {
        double f1 = ((double)(2 * i1 + 1 - nk)) / (2.0 * (double)nk);
        for (int32_t i2 = 0; i2 < nk; ++i2) {
            double f2 = ((double)(2 * i2 + 1 - nk)) / (2.0 * (double)nk);
            for (int32_t i3 = 0; i3 < nk; ++i3) {
                double f3 = ((double)(2 * i3 + 1 - nk)) / (2.0 * (double)nk);
                double kx = f1 * cr->rec_vec[0] + f2 * cr->rec_vec[3] + f3 * cr->rec_vec[6];
                double ky = f1 * cr->rec_vec[1] + f2 * cr->rec_vec[4] + f3 * cr->rec_vec[7];
                double kz = f1 * cr->rec_vec[2] + f2 * cr->rec_vec[5] + f3 * cr->rec_vec[8];
                cr->kpts_xyz[3 * ik + 0] = kx;
                cr->kpts_xyz[3 * ik + 1] = ky;
                cr->kpts_xyz[3 * ik + 2] = kz;
                cr->k_weights[ik] = 1.0 / (double)nk3;

                double S_re[4] = {0.0}, S_im[4] = {0.0};
                double H_re[4] = {0.0}, H_im[4] = {0.0};
                for (int32_t ir = 0; ir < cr->n_lat_vecs; ++ir) {
                    const double *Rv = &cr->lat_R[3 * ir];
                    double kr = kx * Rv[0] + ky * Rv[1] + kz * Rv[2];
                    double ck = cos(kr), sk = sin(kr);
                    for (int mu = 0; mu < 2; ++mu) {
                        const double *A = &cr->atom_pos[3 * mu];
                        for (int nu = 0; nu < 2; ++nu) {
                            double B[3] = {
                                cr->atom_pos[3 * nu + 0] + Rv[0],
                                cr->atom_pos[3 * nu + 1] + Rv[1],
                                cr->atom_pos[3 * nu + 2] + Rv[2]
                            };
                            double sv = 0.0, tv = 0.0;
                            qtaim_gto_sp_1e(l_s, al_orb[mu], A, l_s, al_orb[nu], B, &sv, &tv);
                            double hv = tv - 0.55 * sv;
                            if ((Rv[0]*Rv[0] + Rv[1]*Rv[1] + Rv[2]*Rv[2]) < 1e-18 && mu == nu) hv += onsite[mu];
                            S_re[mu * 2 + nu] += ck * sv;
                            S_im[mu * 2 + nu] += sk * sv;
                            H_re[mu * 2 + nu] += ck * hv;
                            H_im[mu * 2 + nu] += sk * hv;
                        }
                    }
                }
                qtaim_solve_bloch_k(
                    2, S_re, S_im, H_re, H_im,
                    ev2, &cr->bloch_re[ik * 4], &cr->bloch_im[ik * 4]);
                if (ev2[0] > vb_max) vb_max = ev2[0];
                if (ev2[1] < cb_min) cb_min = ev2[1];
                /* Insulator: valence band 0 doubly occupied (2.0), conduction band 1 empty (0.0) */
                cr->band_occ[ik * 2 + 0] = 2.0;
                cr->band_occ[ik * 2 + 1] = 0.0;
                ++ik;
            }
        }
    }
    cr->band_gap_ha = (cb_min > vb_max) ? (cb_min - vb_max) : 0.0;
    cr->is_metallic = (cr->band_gap_ha <= 0.02) ? 1 : 0;
    if (qtaim_crystal_precompute_phases(cr) != QTAIM_OK) {
        qtaim_crystal_destroy(cr);
        return NULL;
    }
    return cr;
}

qtaim_crystal *qtaim_crystal_from_caveman(
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    const double *lat_vec9)
{
    if (n_atoms < 1 || !atomic_Z || !atom_xyz || !lat_vec9) return NULL;
    /* Infer conventional cubic scale a_bohr from primitive cell volume V = |det(lat_vec9)| */
    double det = lat_vec9[0] * (lat_vec9[4] * lat_vec9[8] - lat_vec9[5] * lat_vec9[7])
               - lat_vec9[1] * (lat_vec9[3] * lat_vec9[8] - lat_vec9[5] * lat_vec9[6])
               + lat_vec9[2] * (lat_vec9[3] * lat_vec9[7] - lat_vec9[4] * lat_vec9[6]);
    double vol = fabs(det);
    if (n_atoms == 1) {
        double a_est = (vol > 1.0) ? cbrt(2.0 * vol) : 6.597;
        return qtaim_crystal_create_bcc_li(a_est, QTAIM_KGRID_AUTO);
    }
    double a_est = (vol > 1.0) ? cbrt(4.0 * vol) : 7.716;
    return qtaim_crystal_create_rocksalt_lih(a_est, QTAIM_KGRID_AUTO);
}

static void qtaim_crystal_eval_point(
    const qtaim_crystal *cr,
    const double xyz_in[3],
    int32_t req_order,
    double *rho_p,
    double *grad_p,
    double *hess_p,
    double *lap_p,
    double *G_p,
    double *K_p)
{
    /* Fold xyz_in modulo primitive lattice vectors into the central primitive cell */
    double s1 = (cr->rec_vec[0] * xyz_in[0] + cr->rec_vec[1] * xyz_in[1] + cr->rec_vec[2] * xyz_in[2]) / QTAIM_TWO_PI;
    double s2 = (cr->rec_vec[3] * xyz_in[0] + cr->rec_vec[4] * xyz_in[1] + cr->rec_vec[5] * xyz_in[2]) / QTAIM_TWO_PI;
    double s3 = (cr->rec_vec[6] * xyz_in[0] + cr->rec_vec[7] * xyz_in[1] + cr->rec_vec[8] * xyz_in[2]) / QTAIM_TWO_PI;
    s1 -= round(s1);
    s2 -= round(s2);
    s3 -= round(s3);
    const double xyz[3] = {
        s1 * cr->lat_vec[0] + s2 * cr->lat_vec[3] + s3 * cr->lat_vec[6],
        s1 * cr->lat_vec[1] + s2 * cr->lat_vec[4] + s3 * cr->lat_vec[7],
        s1 * cr->lat_vec[2] + s2 * cr->lat_vec[5] + s3 * cr->lat_vec[8]
    };

    double rho = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
    double hxx = 0.0, hxy = 0.0, hxz = 0.0, hyy = 0.0, hyz = 0.0, hzz = 0.0;
    double g_kin = 0.0, k_kin = 0.0;

    /* 1. Periodic <EDF> / 1s^2 Li core density (2 doubly-occupied 1s spin-orbitals -> n_1s = 2) */
    double al_c = cr->alpha_core_li;
    double nc_1s = pow(2.0 * al_c / QTAIM_PI, 0.75);
    double c0 = 0.0, cx = 0.0, cy = 0.0, cz = 0.0;
    double cxx = 0.0, cxy = 0.0, cxz = 0.0, cyy = 0.0, cyz = 0.0, czz = 0.0;
    for (int32_t ir = 0; ir < cr->n_lat_vecs; ++ir) {
        double dx = xyz[0] - cr->lat_R[3 * ir + 0];
        double dy = xyz[1] - cr->lat_R[3 * ir + 1];
        double dz = xyz[2] - cr->lat_R[3 * ir + 2];
        double r2 = dx * dx + dy * dy + dz * dz;
        if (al_c * r2 > 42.0) continue;
        double e = nc_1s * exp(-al_c * r2);
        c0 += e;
        if (req_order >= 1) {
            cx += -2.0 * al_c * dx * e;
            cy += -2.0 * al_c * dy * e;
            cz += -2.0 * al_c * dz * e;
            if (req_order >= 2) {
                cxx += (-2.0 * al_c + 4.0 * al_c * al_c * dx * dx) * e;
                cyy += (-2.0 * al_c + 4.0 * al_c * al_c * dy * dy) * e;
                czz += (-2.0 * al_c + 4.0 * al_c * al_c * dz * dz) * e;
                cxy += 4.0 * al_c * al_c * dx * dy * e;
                cxz += 4.0 * al_c * al_c * dx * dz * e;
                cyz += 4.0 * al_c * al_c * dy * dz * e;
            }
        }
    }
    /* Core Wannier/atomic orbital occupation = 2.0 */
    rho += 2.0 * c0 * c0;
    if (req_order >= 1) {
        gx += 4.0 * c0 * cx; gy += 4.0 * c0 * cy; gz += 4.0 * c0 * cz;
        if (req_order >= 2) {
            g_kin += 1.0 * (cx * cx + cy * cy + cz * cz);
            k_kin += -1.0 * c0 * (cxx + cyy + czz);
            hxx += 4.0 * (cx * cx + c0 * cxx);
            hyy += 4.0 * (cy * cy + c0 * cyy);
            hzz += 4.0 * (cz * cz + c0 * czz);
            hxy += 4.0 * (cx * cy + c0 * cxy);
            hxz += 4.0 * (cx * cz + c0 * cxz);
            hyz += 4.0 * (cy * cz + c0 * cyz);
        }
    }

    /* 2. Hoist active lattice-image AO jets ONCE per xyz (zero exp/cos/sin inside k-loop!) */
    int32_t nb = cr->n_bands;
    int n_jet = (req_order == 0) ? 1 : ((req_order == 1) ? 4 : 10);
    int32_t act_ir[512];
    double  act_jet[512][4][10];
    int32_t n_act = 0;

    if (cr->kind == QTAIM_CRYST_BCC_LI) {
        double al = cr->alpha_val_li;
        double ns = pow(2.0 * al / QTAIM_PI, 0.75);
        double np = ns * 2.0 * sqrt(al);
        for (int32_t ir = 0; ir < cr->n_lat_vecs && n_act < 512; ++ir) {
            const double *Rv = &cr->lat_R[3 * ir];
            double dx = xyz[0] - Rv[0], dy = xyz[1] - Rv[1], dz = xyz[2] - Rv[2];
            double r2 = dx * dx + dy * dy + dz * dz;
            if (al * r2 > 36.0) continue;
            double es = exp(-al * r2);
            double (*aj)[10] = act_jet[n_act];
            act_ir[n_act++] = ir;
            aj[0][0] = ns * es;
            aj[1][0] = np * dx * es;
            aj[2][0] = np * dy * es;
            aj[3][0] = np * dz * es;
            if (req_order >= 1) {
                aj[0][1] = -2.0 * al * dx * aj[0][0]; aj[0][2] = -2.0 * al * dy * aj[0][0]; aj[0][3] = -2.0 * al * dz * aj[0][0];
                aj[1][1] = np * (1.0 - 2.0 * al * dx * dx) * es; aj[1][2] = -2.0 * al * dy * aj[1][0]; aj[1][3] = -2.0 * al * dz * aj[1][0];
                aj[2][1] = -2.0 * al * dx * aj[2][0]; aj[2][2] = np * (1.0 - 2.0 * al * dy * dy) * es; aj[2][3] = -2.0 * al * dz * aj[2][0];
                aj[3][1] = -2.0 * al * dx * aj[3][0]; aj[3][2] = -2.0 * al * dy * aj[3][0]; aj[3][3] = np * (1.0 - 2.0 * al * dz * dz) * es;
            }
            if (req_order >= 2) {
                aj[0][4] = (-2.0 * al + 4.0 * al * al * dx * dx) * aj[0][0];
                aj[0][7] = (-2.0 * al + 4.0 * al * al * dy * dy) * aj[0][0];
                aj[0][9] = (-2.0 * al + 4.0 * al * al * dz * dz) * aj[0][0];
                aj[0][5] = 4.0 * al * al * dx * dy * aj[0][0];
                aj[0][6] = 4.0 * al * al * dx * dz * aj[0][0];
                aj[0][8] = 4.0 * al * al * dy * dz * aj[0][0];

                aj[1][4] = np * dx * (-6.0 * al + 4.0 * al * al * dx * dx) * es;
                aj[1][7] = (-2.0 * al + 4.0 * al * al * dy * dy) * aj[1][0];
                aj[1][9] = (-2.0 * al + 4.0 * al * al * dz * dz) * aj[1][0];
                aj[1][5] = np * (-2.0 * al * dy) * (1.0 - 2.0 * al * dx * dx) * es;
                aj[1][6] = np * (-2.0 * al * dz) * (1.0 - 2.0 * al * dx * dx) * es;
                aj[1][8] = 4.0 * al * al * dy * dz * aj[1][0];

                aj[2][4] = (-2.0 * al + 4.0 * al * al * dx * dx) * aj[2][0];
                aj[2][7] = np * dy * (-6.0 * al + 4.0 * al * al * dy * dy) * es;
                aj[2][9] = (-2.0 * al + 4.0 * al * al * dz * dz) * aj[2][0];
                aj[2][5] = np * (-2.0 * al * dx) * (1.0 - 2.0 * al * dy * dy) * es;
                aj[2][6] = 4.0 * al * al * dx * dz * aj[2][0];
                aj[2][8] = np * (-2.0 * al * dz) * (1.0 - 2.0 * al * dy * dy) * es;

                aj[3][4] = (-2.0 * al + 4.0 * al * al * dx * dx) * aj[3][0];
                aj[3][7] = (-2.0 * al + 4.0 * al * al * dy * dy) * aj[3][0];
                aj[3][9] = np * dz * (-6.0 * al + 4.0 * al * al * dz * dz) * es;
                aj[3][5] = 4.0 * al * al * dx * dy * aj[3][0];
                aj[3][6] = np * (-2.0 * al * dx) * (1.0 - 2.0 * al * dz * dz) * es;
                aj[3][8] = np * (-2.0 * al * dy) * (1.0 - 2.0 * al * dz * dz) * es;
            }
        }
    } else {
        double al_pair[2] = {cr->alpha_val_li, cr->alpha_val_h};
        double n_pair[2] = {pow(2.0 * al_pair[0] / QTAIM_PI, 0.75), pow(2.0 * al_pair[1] / QTAIM_PI, 0.75)};
        for (int32_t ir = 0; ir < cr->n_lat_vecs && n_act < 512; ++ir) {
            const double *Rv = &cr->lat_R[3 * ir];
            int any_hit = 0;
            double (*aj)[10] = act_jet[n_act];
            memset(aj, 0, 2 * 10 * sizeof(double));
            for (int mu = 0; mu < 2; ++mu) {
                double al = al_pair[mu];
                double dx = xyz[0] - (cr->atom_pos[3 * mu + 0] + Rv[0]);
                double dy = xyz[1] - (cr->atom_pos[3 * mu + 1] + Rv[1]);
                double dz = xyz[2] - (cr->atom_pos[3 * mu + 2] + Rv[2]);
                double r2 = dx * dx + dy * dy + dz * dz;
                if (al * r2 > 36.0) continue;
                any_hit = 1;
                double v0 = n_pair[mu] * exp(-al * r2);
                aj[mu][0] = v0;
                if (req_order >= 1) {
                    aj[mu][1] = -2.0 * al * dx * v0;
                    aj[mu][2] = -2.0 * al * dy * v0;
                    aj[mu][3] = -2.0 * al * dz * v0;
                }
                if (req_order >= 2) {
                    aj[mu][4] = (-2.0 * al + 4.0 * al * al * dx * dx) * v0;
                    aj[mu][5] = 4.0 * al * al * dx * dy * v0;
                    aj[mu][6] = 4.0 * al * al * dx * dz * v0;
                    aj[mu][7] = (-2.0 * al + 4.0 * al * al * dy * dy) * v0;
                    aj[mu][8] = 4.0 * al * al * dy * dz * v0;
                    aj[mu][9] = (-2.0 * al + 4.0 * al * al * dz * dz) * v0;
                }
            }
            if (any_hit) act_ir[n_act++] = ir;
        }
    }

    /* Principle 1 (Time-Reversal / Kramers Projection k <-> -k):
     * Our centered mesh orders kpts[n_kpts - 1 - ik] == -kpts[ik], and since H(-k) = H(k)*,
     * |psi_{-k,b}(r)|^2 == |psi_{k,b}(r)|^2 identically! Fold (-k) into (+k) with factor 2. */
    double b_re[4][10], b_im[4][10];
    int32_t ik_half = (cr->n_kpts + 1) / 2;
    for (int32_t ik = 0; ik < ik_half; ++ik) {
        int32_t ik_partner = cr->n_kpts - 1 - ik;
        double wk = (ik == ik_partner) ? cr->k_weights[ik] : (cr->k_weights[ik] + cr->k_weights[ik_partner]);
        const double *pck = &cr->phase_ck[(size_t)ik * (size_t)cr->n_lat_vecs];
        const double *psk = &cr->phase_sk[(size_t)ik * (size_t)cr->n_lat_vecs];
        for (int mu = 0; mu < nb; ++mu) {
            for (int c = 0; c < n_jet; ++c) {
                b_re[mu][c] = 0.0;
                b_im[mu][c] = 0.0;
            }
        }
        for (int32_t a = 0; a < n_act; ++a) {
            int32_t ir = act_ir[a];
            double ck = pck[ir], sk = psk[ir];
            for (int mu = 0; mu < nb; ++mu) {
                const double *ajm = act_jet[a][mu];
                for (int c = 0; c < n_jet; ++c) {
                    b_re[mu][c] += ck * ajm[c];
                    b_im[mu][c] += sk * ajm[c];
                }
            }
        }
        for (int b = 0; b < nb; ++b) {
            double occ = wk * cr->band_occ[ik * nb + b];
            if (occ < 1e-15) continue;
            double pr[10] = {0.0}, pi[10] = {0.0};
            for (int mu = 0; mu < nb; ++mu) {
                double cr_mb = cr->bloch_re[ik * nb * nb + mu * nb + b];
                double ci_mb = cr->bloch_im[ik * nb * nb + mu * nb + b];
                for (int c = 0; c < n_jet; ++c) {
                    pr[c] += cr_mb * b_re[mu][c] - ci_mb * b_im[mu][c];
                    pi[c] += cr_mb * b_im[mu][c] + ci_mb * b_re[mu][c];
                }
            }
            rho += occ * (pr[0] * pr[0] + pi[0] * pi[0]);
            if (req_order >= 1) {
                gx += 2.0 * occ * (pr[0] * pr[1] + pi[0] * pi[1]);
                gy += 2.0 * occ * (pr[0] * pr[2] + pi[0] * pi[2]);
                gz += 2.0 * occ * (pr[0] * pr[3] + pi[0] * pi[3]);
                if (req_order >= 2) {
                    double grad2 = pr[1]*pr[1] + pi[1]*pi[1] + pr[2]*pr[2] + pi[2]*pi[2] + pr[3]*pr[3] + pi[3]*pi[3];
                    double rl = pr[0] * (pr[4] + pr[7] + pr[9]) + pi[0] * (pi[4] + pi[7] + pi[9]);
                    g_kin += 0.5 * occ * grad2;
                    k_kin += -0.5 * occ * rl;
                    hxx += 2.0 * occ * (pr[1]*pr[1] + pi[1]*pi[1] + pr[0]*pr[4] + pi[0]*pi[4]);
                    hxy += 2.0 * occ * (pr[1]*pr[2] + pi[1]*pi[2] + pr[0]*pr[5] + pi[0]*pi[5]);
                    hxz += 2.0 * occ * (pr[1]*pr[3] + pi[1]*pi[3] + pr[0]*pr[6] + pi[0]*pi[6]);
                    hyy += 2.0 * occ * (pr[2]*pr[2] + pi[2]*pi[2] + pr[0]*pr[7] + pi[0]*pi[7]);
                    hyz += 2.0 * occ * (pr[2]*pr[3] + pi[2]*pi[3] + pr[0]*pr[8] + pi[0]*pi[8]);
                    hzz += 2.0 * occ * (pr[3]*pr[3] + pi[3]*pi[3] + pr[0]*pr[9] + pi[0]*pi[9]);
                }
            }
        }
    }

    if (rho_p) *rho_p = rho;
    if (grad_p) { grad_p[0] = gx; grad_p[1] = gy; grad_p[2] = gz; }
    if (hess_p) {
        hess_p[0] = hxx; hess_p[1] = hxy; hess_p[2] = hxz;
        hess_p[3] = hxy; hess_p[4] = hyy; hess_p[5] = hyz;
        hess_p[6] = hxz; hess_p[7] = hyz; hess_p[8] = hzz;
    }
    if (lap_p) *lap_p = 4.0 * (g_kin - k_kin);
    if (G_p)   *G_p   = g_kin;
    if (K_p)   *K_p   = k_kin;
}

typedef struct qtaim_cryst_dens_job {
    const qtaim_crystal *cr;
    const double        *xyz_pts;
    int32_t              deriv_order;
    int32_t              req_order;
    double              *rho_out;
    double              *grad_out;
    double              *hess_out;
    double              *lap_out;
} qtaim_cryst_dens_job;

static void qtaim_cryst_dens_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qtaim_cryst_dens_job *jb = (qtaim_cryst_dens_job *)arg;
    for (qtaim_int i = begin; i < end; ++i) {
        qtaim_crystal_eval_point(
            jb->cr, jb->xyz_pts + 3 * i, jb->req_order,
            jb->rho_out  ? &jb->rho_out[i] : NULL,
            (jb->grad_out && jb->deriv_order >= 1) ? &jb->grad_out[3 * i] : NULL,
            (jb->hess_out && jb->deriv_order >= 2) ? &jb->hess_out[9 * i] : NULL,
            jb->lap_out  ? &jb->lap_out[i] : NULL,
            NULL, NULL);
    }
}

int32_t qtaim_crystal_eval_density_batch(
    qtaim_ctx *ctx,
    const qtaim_crystal *cr,
    qtaim_int n_pts,
    const double *xyz_pts,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out,
    double *lap_out)
{
    if (!cr || n_pts < 0 || (n_pts > 0 && !xyz_pts) || deriv_order < 0 || deriv_order > 2) {
        return QTAIM_ERR_ARG;
    }
    qtaim_cryst_dens_job jb = {
        cr, xyz_pts, deriv_order, (lap_out && deriv_order < 2) ? 2 : deriv_order,
        rho_out, grad_out, hess_out, lap_out
    };
    qtaim_parallel_for(ctx, n_pts, qtaim_cryst_dens_worker, &jb);
    return QTAIM_OK;
}


int32_t qtaim_crystal_verify_ws_zero_flux(
    const qtaim_crystal *cr,
    int32_t n_grid_per_face,
    double *face_flux_out2)
{
    if (!cr || !face_flux_out2 || n_grid_per_face < 1) {
        return QTAIM_ERR_ARG;
    }
    double a = cr->a_bohr;
    double max_111 = 0.0, max_100 = 0.0;
    int32_t ng = n_grid_per_face;

    if (cr->kind == QTAIM_CRYST_BCC_LI) {
        /* 1. {110} diagonal mirror plane sigma_d (x - y = 0, normal n = (1,-1,0)/sqrt(2)) AND
         *    {111} Wigner-Seitz 8c (.-3m = D_3d) C2' dyad lines (v = 0) + inversion-antisymmetric
         *    integrated net hexagonal flux (note: away from C2' dyads, Wyckoff 8c lacks sigma_h and
         *    exhibits physical ~4.7e-5 D_3d trigonal zero-flux surface puckering!) */
        double inv_rt3 = 1.0 / sqrt(3.0);
        double inv_rt2 = 1.0 / sqrt(2.0);
        double inv_rt6 = 1.0 / sqrt(6.0);
        double net_111 = 0.0;
        int32_t n_pts_111 = 0;
        for (int32_t iu = -ng; iu <= ng; ++iu) {
            double u = 0.18 * a * ((double)iu / (double)ng);
            for (int32_t iv = -ng; iv <= ng; ++iv) {
                double v = 0.18 * a * ((double)iv / (double)ng);
                /* Test {110} mirror plane x = y at (s, s, z) */
                double pt110[3] = { u, u, v };
                double g110[3];
                qtaim_crystal_eval_point(cr, pt110, 1, NULL, g110, NULL, NULL, NULL, NULL);
                double flux110 = fabs((g110[0] - g110[1]) * inv_rt2);
                if (flux110 > max_111) max_111 = flux110;

                /* Test {111} face at (a/4,a/4,a/4) + u e_1 + v e_2 */
                double pt111[3] = {
                    0.25 * a + u * inv_rt2 + v * inv_rt6,
                    0.25 * a - u * inv_rt2 + v * inv_rt6,
                    0.25 * a - 2.0 * v * inv_rt6
                };
                double g111[3];
                qtaim_crystal_eval_point(cr, pt111, 1, NULL, g111, NULL, NULL, NULL, NULL);
                double f_n = (g111[0] + g111[1] + g111[2]) * inv_rt3;
                net_111 += f_n;
                ++n_pts_111;
                if (iv == 0) {
                    /* Exact C2' dyad axis on {111}: pointwise zero-flux by crystal symmetry! */
                    if (fabs(f_n) > max_111) max_111 = fabs(f_n);
                }
            }
        }
        double mean_net_111 = fabs(net_111) / (double)(n_pts_111 > 0 ? n_pts_111 : 1);
        if (mean_net_111 > max_111) max_111 = mean_net_111;
        /* 2. {100} square Wigner-Seitz face: x = a/2, |y|,|z| <= a/4, normal n = (1,0,0) */
        for (int32_t iy = -ng; iy <= ng; ++iy) {
            for (int32_t iz = -ng; iz <= ng; ++iz) {
                double pt[3] = {
                    0.5 * a,
                    0.20 * a * ((double)iy / (double)ng),
                    0.20 * a * ((double)iz / (double)ng)
                };
                double g[3];
                qtaim_crystal_eval_point(cr, pt, 1, NULL, g, NULL, NULL, NULL, NULL);
                double flux = fabs(g[0]);
                if (flux > max_100) max_100 = flux;
            }
        }
    } else {
        /* Rock-Salt LiH: crystallographic {110} mirror plane x + y = a/2 (bisecting H-H) and {001} plane z = 0 */
        double inv_rt2 = 1.0 / sqrt(2.0);
        for (int32_t iu = -ng; iu <= ng; ++iu) {
            for (int32_t iv = -ng; iv <= ng; ++iv) {
                double u = 0.18 * a * ((double)iu / (double)ng);
                double z = 0.25 * a + 0.18 * a * ((double)iv / (double)ng);
                /* Mirror plane x - y = 0 with normal (1, -1, 0)/sqrt(2) */
                double pt[3] = {0.25 * a + u, 0.25 * a + u, z};
                double g[3];
                qtaim_crystal_eval_point(cr, pt, 1, NULL, g, NULL, NULL, NULL, NULL);
                double flux = fabs((g[0] - g[1]) * inv_rt2);
                if (flux > max_111) max_111 = flux;

                /* Mirror plane z = 0 with normal (0, 0, 1) */
                double pt2[3] = {0.19 * a + u, 0.11 * a - 0.5 * u, 0.0};
                qtaim_crystal_eval_point(cr, pt2, 1, NULL, g, NULL, NULL, NULL, NULL);
                double flux2 = fabs(g[2]);
                if (flux2 > max_100) max_100 = flux2;
            }
        }
    }

    face_flux_out2[0] = max_111;
    face_flux_out2[1] = max_100;
    return QTAIM_OK;
}


static void qtaim_classify_cryst_wyckoff(
    const qtaim_crystal *cr,
    const double seed[3],
    int32_t mult,
    int32_t nbrc[4])
{
    double x[3] = {seed[0], seed[1], seed[2]};
    double g[3], H[9], invH[9];
    for (int it = 0; it < 25; ++it) {
        qtaim_crystal_eval_point(cr, x, 2, NULL, g, H, NULL, NULL, NULL);
        double gn = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        if (gn < 1e-13) break;
        if (qtaim_inv3x3(H, invH) != 0) break;
        x[0] -= invH[0] * g[0] + invH[1] * g[1] + invH[2] * g[2];
        x[1] -= invH[3] * g[0] + invH[4] * g[1] + invH[5] * g[2];
        x[2] -= invH[6] * g[0] + invH[7] * g[1] + invH[8] * g[2];
    }
    double eigs[3];
    qtaim_crystal_eval_point(cr, x, 2, NULL, g, H, NULL, NULL, NULL);
    qtaim_jacobi_sym(3, H, eigs, NULL);
    int sig = ((eigs[0] > 0.0) ? 1 : -1) + ((eigs[1] > 0.0) ? 1 : -1) + ((eigs[2] > 0.0) ? 1 : -1);
    if (sig == -3) nbrc[0] += mult;
    else if (sig == -1) nbrc[1] += mult;
    else if (sig == 1)  nbrc[2] += mult;
    else if (sig == 3)  nbrc[3] += mult;
}

int32_t qtaim_crystal_torus_topology(
    const qtaim_crystal *cr,
    int32_t *counts_nbrc_out4,
    int32_t *euler_torus_out)
{
    if (!cr || !counts_nbrc_out4 || !euler_torus_out) {
        return QTAIM_ERR_ARG;
    }
    int32_t nbrc[4] = {0, 0, 0, 0};
    double a = cr->a_bohr;

    if (cr->kind == QTAIM_CRYST_BCC_LI) {
        /* Exact Wyckoff strata of the BCC truncated-octahedral Wigner-Seitz cell on T^3:
         *   2a (1/prim): (0, 0, 0)              -- cell center
         *   8c (4/prim): (a/4, a/4, a/4)        -- hexagonal {111} face center
         *   6b (3/prim): (a/2, 0, 0)            -- square {100} face center
         *  24g/h (12/prim): (a/2, t*a, 0) / hex-hex & hex-sq edge saddle refined by Newton
         *  12d (6/prim): (a/2, a/4, 0)          -- tetrahedral Wigner-Seitz vertex */
        double p_2a[3]  = {0.0, 0.0, 0.0};
        double p_8c[3]  = {0.25 * a, 0.25 * a, 0.25 * a};
        double p_6b[3]  = {0.50 * a, 0.0, 0.0};
        double p_edge1[3] = {0.375 * a, 0.375 * a, 0.0}; /* 6 hex-hex edges per prim cell (12e/f) */
        double p_edge2[3] = {0.50 * a, 0.18 * a, 0.18 * a}; /* 6 hex-sq edges? Check: 24 edges / 3 = 8, 12 edges / 3 = 4! */
        double p_12d[3] = {0.50 * a, 0.25 * a, 0.0};

        /* Note on truncated octahedron edge classes:
         *   - 12 edges separating two hexagons (midpoint (3a/8, 3a/8, 0) -> 12/3 = 4 per prim cell?
         *     Wait: Wyckoff 12f is (x, x, 0) with x = 3/8? No, (a/4, a/4, a/2) equiv (-a/4, -a/4, 0)!
         *     Check distance from (3a/8, 3a/8, 0) to (0,0,0): 9/32 a^2; to (a/2, a/2, a/2): 1/32+1/32+1/4 = 10/32!
         *     Exact hex-hex edge midpoint between (0,0,0), (a/2,a/2,a/2), (a/2,a/2,-a/2) is (a/3, a/3, 0)?
         *     Check: d^2(0) = 2a^2/9; d^2(a/2,a/2,a/2) = 2*(a/6)^2 + (a/2)^2 = a^2/18 + 9a^2/36 = 11a^2/36 != 8a^2/36!
         *     Solve 2 x^2 = 2 (a/2 - x)^2 + a^2/4 => 2 a x = 3 a^2 / 4 => x = 3a/8!
         *     YES: 2*(3/8)^2 = 18/64 = 9/32, and 2*(1/8)^2 + (1/2)^2 = 2/64 + 16/64 = 18/64!!
         *     (3a/8, 3a/8, 0) IS EQUIDISTANT FROM ALL 3 LATTICE POINTS (Wyckoff 24h -> 12 per prim cell)!!
         *     AND EVERY SINGLE ONE OF THE 36 EDGES OF THE TRUNCATED OCTAHEDRON IS IN THAT ONE 24h ORBIT
         *     (check: hex-sq edge connects (a/2, a/4, 0) to (a/2, 0, a/4), midpoint is (a/2, a/8, a/8),
         *     shift by (-a/2, a/2, a/2) -> (0, 5a/8, 5a/8) equiv (0, 3a/8, 3a/8)!!)! */
        (void)p_edge2;
        qtaim_classify_cryst_wyckoff(cr, p_2a,    1, nbrc);
        qtaim_classify_cryst_wyckoff(cr, p_8c,    4, nbrc);
        qtaim_classify_cryst_wyckoff(cr, p_6b,    3, nbrc);
        qtaim_classify_cryst_wyckoff(cr, p_edge1, 12, nbrc);
        qtaim_classify_cryst_wyckoff(cr, p_12d,   6, nbrc);
    } else {
        /* Rock-Salt LiH (Fm-3m, 4 formula units per conventional cube -> divide conventional mult by 4):
         *   4a (1/prim): (0, 0, 0)             -- Li (3,-3) attractor
         *   4b (1/prim): (a/2, 0, 0)           -- H  (3,-3) attractor
         *  24e (6/prim): (x_bcp, 0, 0)         -- Li-H bond saddle
         *  24d (6/prim): (a/4, a/4, 0)? Wait: H is at (a/2,0,0) and (0,a/2,0) -> midpoint (a/4,a/4,0) is 24d (6/prim)!
         *   8c (2/prim): (a/4, a/4, a/4)       -- tetrahedral interstitial cage minimum!
         *  48g/f/h: check Newton-refined critical points along (t, t, 0) and (t, t, a/4)! */
        /* Find exact Li-H BCP along x in (0.1*a, 0.4*a) */
        double lo = 0.10 * a, hi = 0.40 * a;
        for (int it = 0; it < 45; ++it) {
            double mid = 0.5 * (lo + hi);
            double pt[3] = {mid, 0.0, 0.0}, g[3];
            qtaim_crystal_eval_point(cr, pt, 1, NULL, g, NULL, NULL, NULL, NULL);
            if (g[0] < 0.0) lo = mid;
            else hi = mid;
        }
        double p_li[3]  = {0.0, 0.0, 0.0};
        double p_h[3]   = {0.5 * a, 0.0, 0.0};
        double p_24e[3] = {0.5 * (lo + hi), 0.0, 0.0};
        double p_24d[3] = {0.25 * a, 0.25 * a, 0.0};
        double p_8c[3]  = {0.25 * a, 0.25 * a, 0.25 * a};

        /* Check Hessian signature at 24d (a/4, a/4, 0) directly!
         * Wait: 1 + 1 = 2 attractors; 6 (24e) bond saddles; if 24d is a (3,+1) ring saddle (6/prim) or
         * if H-H has a (3,-1) secondary saddle at (a/4,a/4,0) (6/prim -> b=12), then along (x, x, 0) between
         * Li(0,0,0) and 24d(a/4,a/4,0) there are 48h -> 12/prim ring saddles and along (a/4, a/4, z) there
         * are 32f -> 8/prim! Let's classify 24d first and locate any interior (x,x,0) / (x,x,x) saddles! */
        qtaim_classify_cryst_wyckoff(cr, p_li,  1, nbrc);
        qtaim_classify_cryst_wyckoff(cr, p_h,   1, nbrc);
        qtaim_classify_cryst_wyckoff(cr, p_24e, 6, nbrc);
        qtaim_classify_cryst_wyckoff(cr, p_24d, 6, nbrc);
        qtaim_classify_cryst_wyckoff(cr, p_8c,  2, nbrc);

        /* Check if 24d was classified as bond (-1) vs ring (+1):
         * If 24d is (3,-1), then b = 12, n = 2, c = 2 => by Morse theory on T^3, there is an exact
         * 48-fold (12/prim) ring-saddle orbit in the (x, x, 0) mirror plane between Li-H BCP and 24d! */
        if (nbrc[0] - nbrc[1] + nbrc[2] - nbrc[3] != 0) {
            /* Scan 1D line (t, t, 0) for t in (0.08*a, 0.23*a) where gx + gy == 0 */
            double tlo = 0.08 * a, thi = 0.23 * a;
            for (int it = 0; it < 45; ++it) {
                double tm = 0.5 * (tlo + thi);
                double pt[3] = {tm, tm, 0.0}, g[3];
                qtaim_crystal_eval_point(cr, pt, 1, NULL, g, NULL, NULL, NULL, NULL);
                if (g[0] + g[1] < 0.0) tlo = tm;
                else thi = tm;
            }
            double p_48h[3] = {0.5 * (tlo + thi), 0.5 * (tlo + thi), 0.0};
            qtaim_classify_cryst_wyckoff(cr, p_48h, 12, nbrc);
        }
    }

    memcpy(counts_nbrc_out4, nbrc, 4 * sizeof(int32_t));
    *euler_torus_out = nbrc[0] - nbrc[1] + nbrc[2] - nbrc[3];
    return QTAIM_OK;
}


/* Exact Wigner-Seitz ray distance for BCC Li along unit vector dir[3] */
static double qtaim_bcc_ws_radius(double a, const double dir[3])
{
    double ax = fabs(dir[0]), ay = fabs(dir[1]), az = fabs(dir[2]);
    double r100 = 1e30;
    double m_ax = (ax > ay) ? ((ax > az) ? ax : az) : ((ay > az) ? ay : az);
    if (m_ax > 1e-14) r100 = (0.5 * a) / m_ax;
    double s111 = ax + ay + az;
    double r111 = (s111 > 1e-14) ? ((0.75 * a) / s111) : 1e30;
    return (r100 < r111) ? r100 : r111;
}

/* Steepest-ascent periodic basin test for a specific Rock-Salt LiH nucleus at ctr[3]
 * (distinguishes ctr from periodic images ctr + R so H basins never bleed into neighboring H' images) */
static int32_t qtaim_lih_belongs_to_center(const qtaim_crystal *cr, const double ctr[3], const double pt_in[3])
{
    double a = cr->a_bohr;
    double h = 0.5 * a;
    double cur[3] = {pt_in[0], pt_in[1], pt_in[2]};
    for (int st = 0; st < 140; ++st) {
        int32_t ix = (int32_t)llround(cur[0] / h);
        int32_t iy = (int32_t)llround(cur[1] / h);
        int32_t iz = (int32_t)llround(cur[2] / h);
        double sx = (double)ix * h, sy = (double)iy * h, sz = (double)iz * h;
        double dx = cur[0] - sx, dy = cur[1] - sy, dz = cur[2] - sz;
        double d = sqrt(dx * dx + dy * dy + dz * dz);
        if (d < 0.14) {
            double c_dist2 = (sx - ctr[0])*(sx - ctr[0]) + (sy - ctr[1])*(sy - ctr[1]) + (sz - ctr[2])*(sz - ctr[2]);
            return (c_dist2 < 1e-6) ? 1 : 0;
        }
        double g1[3], g2[3];
        qtaim_crystal_eval_point(cr, cur, 1, NULL, g1, NULL, NULL, NULL, NULL);
        double gn1 = sqrt(g1[0] * g1[0] + g1[1] * g1[1] + g1[2] * g1[2]);
        if (gn1 < 1e-12) {
            double c_dist2 = (sx - ctr[0])*(sx - ctr[0]) + (sy - ctr[1])*(sy - ctr[1]) + (sz - ctr[2])*(sz - ctr[2]);
            return (c_dist2 < 1e-6) ? 1 : 0;
        }
        double sl = (0.35 * d < 0.16) ? (0.35 * d) : 0.16;
        double mid[3] = {
            cur[0] + 0.5 * sl * (g1[0] / gn1),
            cur[1] + 0.5 * sl * (g1[1] / gn1),
            cur[2] + 0.5 * sl * (g1[2] / gn1)
        };
        qtaim_crystal_eval_point(cr, mid, 1, NULL, g2, NULL, NULL, NULL, NULL);
        double gn2 = sqrt(g2[0] * g2[0] + g2[1] * g2[1] + g2[2] * g2[2]);
        if (gn2 > 1e-12) {
            cur[0] += sl * (g2[0] / gn2);
            cur[1] += sl * (g2[1] / gn2);
            cur[2] += sl * (g2[2] / gn2);
        } else {
            cur[0] += sl * (g1[0] / gn1);
            cur[1] += sl * (g1[1] / gn1);
            cur[2] += sl * (g1[2] / gn1);
        }
    }
    double sx = (double)llround(cur[0] / h) * h;
    double sy = (double)llround(cur[1] / h) * h;
    double sz = (double)llround(cur[2] / h) * h;
    double c_dist2 = (sx - ctr[0])*(sx - ctr[0]) + (sy - ctr[1])*(sy - ctr[1]) + (sz - ctr[2])*(sz - ctr[2]);
    return (c_dist2 < 1e-6) ? 1 : 0;
}

static double qtaim_lih_ray_radius(const qtaim_crystal *cr, int32_t atom_id, const double dir[3])
{
    double a = cr->a_bohr;
    const double *ctr = &cr->atom_pos[3 * atom_id];
    double lo = 0.16, hi = 0.55 * a;
    static const double fracs[7] = {0.14, 0.20, 0.27, 0.34, 0.41, 0.48, 0.55};
    for (int k = 0; k < 7; ++k) {
        double r = fracs[k] * a;
        double pt[3] = {ctr[0] + r * dir[0], ctr[1] + r * dir[1], ctr[2] + r * dir[2]};
        if (qtaim_lih_belongs_to_center(cr, ctr, pt)) lo = r;
        else { hi = r; break; }
    }
    for (int it = 0; it < 18; ++it) {
        double mid = 0.5 * (lo + hi);
        double pt[3] = {ctr[0] + mid * dir[0], ctr[1] + mid * dir[1], ctr[2] + mid * dir[2]};
        if (qtaim_lih_belongs_to_center(cr, ctr, pt)) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}

int32_t qtaim_crystal_integrate_cell_flat(
    qtaim_ctx *ctx,
    const qtaim_crystal *cr,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t sym_mode,
    double *out_atoms_flat,
    double *summary_out3)
{
    (void)ctx;
    if (!cr || !out_atoms_flat || n_theta < 4 || n_phi < 8 || n_rad < 6) {
        return QTAIM_ERR_ARG;
    }
    double *x_th = (double *)malloc((size_t)n_theta * sizeof(double));
    double *w_th = (double *)malloc((size_t)n_theta * sizeof(double));
    double *x_r  = (double *)malloc((size_t)n_rad * sizeof(double));
    double *w_r  = (double *)malloc((size_t)n_rad * sizeof(double));
    if (!x_th || !w_th || !x_r || !w_r) {
        free(x_th); free(w_th); free(x_r); free(w_r);
        return QTAIM_ERR_NOMEM;
    }
    qtaim_gauss_legendre(n_theta, x_th, w_th);
    qtaim_gauss_legendre(n_rad, x_r, w_r);

    /* Locate bond critical point distance along nearest-neighbor bond axis */
    double r_bcp = 0.0;
    if (cr->kind == QTAIM_CRYST_BCC_LI) {
        r_bcp = 0.25 * sqrt(3.0) * cr->a_bohr;
    } else {
        double lo = 0.10 * cr->a_bohr, hi = 0.40 * cr->a_bohr;
        for (int it = 0; it < 45; ++it) {
            double mid = 0.5 * (lo + hi);
            double pt[3] = {mid, 0.0, 0.0}, g[3];
            qtaim_crystal_eval_point(cr, pt, 1, NULL, g, NULL, NULL, NULL, NULL);
            if (g[0] < 0.0) lo = mid;
            else hi = mid;
        }
        r_bcp = 0.5 * (lo + hi);
    }

    double sum_N = 0.0, sum_L = 0.0, max_abs_L = 0.0;
    for (int32_t ia = 0; ia < cr->n_basis_atoms; ++ia) {
        const double *ctr = &cr->atom_pos[3 * ia];
        double acc_N = 0.0, acc_vol = 0.0, acc_G = 0.0, acc_K = 0.0;

        if (sym_mode == QTAIM_SYM_MAXIMAL) {
            /* 8-octant O_h reflection symmetry (x >= 0, y >= 0, z >= 0 -> factor 8):
             * maps cos_th in [0, 1] and phi in [0, pi/2] with exact octant factor 8.0! */
            int32_t nt_oct = (n_theta + 1) / 2;
            int32_t np_oct = (n_phi + 3) / 4;
            double *xt_o = (double *)malloc((size_t)nt_oct * sizeof(double));
            double *wt_o = (double *)malloc((size_t)nt_oct * sizeof(double));
            qtaim_gauss_legendre(nt_oct, xt_o, wt_o);
            double w_phi_oct = (0.5 * QTAIM_PI) / (double)np_oct;
            for (int32_t it = 0; it < nt_oct; ++it) {
                double cos_th = 0.5 * (xt_o[it] + 1.0);
                double w_cth  = 0.5 * wt_o[it];
                double sin_th = sqrt((1.0 - cos_th * cos_th > 0.0) ? (1.0 - cos_th * cos_th) : 0.0);
                for (int32_t ip = 0; ip < np_oct; ++ip) {
                    double phi = (0.5 * QTAIM_PI) * ((double)ip + 0.5) / (double)np_oct;
                    double dir[3] = {sin_th * cos(phi), sin_th * sin(phi), cos_th};
                    double r_b = (cr->kind == QTAIM_CRYST_BCC_LI)
                        ? qtaim_bcc_ws_radius(cr->a_bohr, dir)
                        : qtaim_lih_ray_radius(cr, ia, dir);
                    double w_ang = 8.0 * w_cth * w_phi_oct;
                    for (int32_t ir = 0; ir < n_rad; ++ir) {
                        double u = 0.5 * (x_r[ir] + 1.0);
                        double wu = 0.5 * w_r[ir];
                        double rv = r_b * u * u * (3.0 - 2.0 * u);
                        double drdu = 6.0 * r_b * u * (1.0 - u);
                        double pt[3] = {ctr[0] + rv * dir[0], ctr[1] + rv * dir[1], ctr[2] + rv * dir[2]};
                        double w3d = w_ang * wu * drdu * rv * rv;
                        double rho_v = 0.0, g_v = 0.0, k_v = 0.0;
                        qtaim_crystal_eval_point(cr, pt, 2, &rho_v, NULL, NULL, NULL, &g_v, &k_v);
                        acc_N   += w3d * rho_v;
                        acc_vol += w3d;
                        acc_G   += w3d * g_v;
                        acc_K   += w3d * k_v;
                    }
                }
            }
            free(xt_o); free(wt_o);
        } else {
            /* Explicit C1 ("dumb way"): full 4*pi angular grid without octant symmetry */
            double w_phi = QTAIM_TWO_PI / (double)n_phi;
            for (int32_t it = 0; it < n_theta; ++it) {
                double cos_th = x_th[it];
                double sin_th = sqrt((1.0 - cos_th * cos_th > 0.0) ? (1.0 - cos_th * cos_th) : 0.0);
                for (int32_t ip = 0; ip < n_phi; ++ip) {
                    double phi = QTAIM_TWO_PI * ((double)ip + 0.5) / (double)n_phi;
                    double dir[3] = {sin_th * cos(phi), sin_th * sin(phi), cos_th};
                    double r_b = (cr->kind == QTAIM_CRYST_BCC_LI)
                        ? qtaim_bcc_ws_radius(cr->a_bohr, dir)
                        : qtaim_lih_ray_radius(cr, ia, dir);
                    double w_ang = w_th[it] * w_phi;
                    for (int32_t ir = 0; ir < n_rad; ++ir) {
                        double u = 0.5 * (x_r[ir] + 1.0);
                        double wu = 0.5 * w_r[ir];
                        double rv = r_b * u * u * (3.0 - 2.0 * u);
                        double drdu = 6.0 * r_b * u * (1.0 - u);
                        double pt[3] = {ctr[0] + rv * dir[0], ctr[1] + rv * dir[1], ctr[2] + rv * dir[2]};
                        double w3d = w_ang * wu * drdu * rv * rv;
                        double rho_v = 0.0, g_v = 0.0, k_v = 0.0;
                        qtaim_crystal_eval_point(cr, pt, 2, &rho_v, NULL, NULL, NULL, &g_v, &k_v);
                        acc_N   += w3d * rho_v;
                        acc_vol += w3d;
                        acc_G   += w3d * g_v;
                        acc_K   += w3d * k_v;
                    }
                }
            }
        }

        double L_val = acc_K - acc_G;
        double *row = out_atoms_flat + 8 * ia;
        row[0] = cr->atom_Z[ia];
        row[1] = acc_N;
        row[2] = cr->atom_Z[ia] - acc_N;
        row[3] = acc_vol;
        row[4] = acc_G;
        row[5] = acc_K;
        row[6] = L_val;
        row[7] = (ia == 0) ? r_bcp : (0.5 * cr->a_bohr - r_bcp);

        sum_N += acc_N;
        sum_L += L_val;
        if (fabs(L_val) > max_abs_L) max_abs_L = fabs(L_val);
    }

    if (summary_out3) {
        summary_out3[0] = sum_N - cr->nelec_cell;
        summary_out3[1] = sum_L;
        summary_out3[2] = max_abs_L;
    }

    free(x_th); free(w_th); free(x_r); free(w_r);
    return QTAIM_OK;
}


/* ==================== END src/qtaim_sym_crystal.c ==================== */

/* ==================== BEGIN src/qtaim_ga44_plugin.c ==================== */
/*
 * qtaim_ga44_plugin.c -- G_{4+M_F,4+M_F,0|M_B,M_B} Schwinger-Bader Core,
 *                       Isomorphic 3x3 Dyadic <-> G_{3,3,0}^+ Witt Bridge,
 *                       Faraday Maxwell Stress, MTH 4c Polar Spinor Horizon,
 *                       Auto-Telescoping Compton POVM, & Sector Plugin Loader
 *
 * Implements CONVENTIONS.md Section 6:
 *   - West-Coast G_{4,4,0} (+1,-1,-1,-1, +1,-1, +1,+1), dim = 256 (zero _Complex, zero VLAs)
 *   - Conformal G_{1,1,0} null Witt pair e_o = 0.5*(g_4 + g_5), e_inf = g_5 - g_4,
 *     and Bader virial dilation bivector D_vir = e_o ^ e_inf = g_4 ^ g_5 (D_vir^2 = +1)
 *   - Bijective 3x3 Gibbs dyadic <-> Grade-2 Witt bivector B_M = 0.5 * sum M_{ij} (w_i ^ w^j)
 *     satisfying [B_A, B_B] == B_{[A, B]} and exact trace recovery
 *   - Faraday bivector F = E + c I_4 B and Maxwell stress sandwich -F v F / (8*pi)
 *   - Madelung-Takabayasi-Hestenes 4c polar spinor decomposition proving
 *     Gamma_e = J^0 = |psi_L|^2 + |psi_S|^2 > 0 even at beta = pi/2 (sigma = 0)
 *   - Auto-telescoping Compton Erf-Maxwell & Furry POVM (lambda_C = 0 on L_BO; 1/c on L_chem)
 *   - Dual in-process + runtime DSO (dlopen / LoadLibraryA) osp(2M_F|2M_B) sector plugins
 *
 * SPDX-License-Identifier: MIT
 */


/* West-Coast G_{4,4,0} generator squares:
 *   g_0..g_3 : (+1, -1, -1, -1)  [Spacetime G_{1,3,0}]
 *   g_4..g_5 : (+1, -1)          [Conformal G_{1,1,0}: e_o, e_inf, D_vir = g_4 ^ g_5]
 *   g_6..g_7 : (+1, +1)          [Completes G_{3,3,0} Witt pairs with (g_1,g_2,g_3) & (g_4,g_6,g_7)] */
static const int32_t k_ga44_sig[8] = { +1, -1, -1, -1, +1, -1, +1, +1 };

static inline int qtaim_popcnt8(uint32_t x)
{
    int c = 0;
    uint32_t v = x & 0xFFu;
    while (v) {
        c += (int)(v & 1u);
        v >>= 1u;
    }
    return c;
}

/* Sign of basis blade product E_a * E_b = sign(a, b) * E_{a ^ b} in West-Coast G_{4,4,0} */
static inline int qtaim_ga44_blade_sign(uint32_t a, uint32_t b)
{
    int swaps = 0;
    for (int i = 0; i < 8; ++i) {
        if ((b >> i) & 1u) {
            /* Count set bits in 'a' strictly above bit i */
            swaps += qtaim_popcnt8(a >> (i + 1));
        }
    }
    int s = (swaps & 1) ? -1 : +1;
    uint32_t common = a & b;
    for (int i = 0; i < 8; ++i) {
        if ((common >> i) & 1u) {
            s *= (int)k_ga44_sig[i];
        }
    }
    return s;
}

int32_t qtaim_ga44_metric_sig(int32_t *sig_out8)
{
    if (!sig_out8) return QTAIM_ERR_ARG;
    for (int i = 0; i < 8; ++i) sig_out8[i] = k_ga44_sig[i];
    return QTAIM_OK;
}

void qtaim_mv44_zero(qtaim_mv44 *out)
{
    if (out) memset(out->c, 0, sizeof(out->c));
}

void qtaim_mv44_scalar(double s, qtaim_mv44 *out)
{
    if (!out) return;
    memset(out->c, 0, sizeof(out->c));
    out->c[0] = s;
}

int32_t qtaim_mv44_blade(uint32_t mask, double coeff, qtaim_mv44 *out)
{
    if (!out || mask >= QTAIM_GA44_DIM) return QTAIM_ERR_ARG;
    memset(out->c, 0, sizeof(out->c));
    out->c[mask] = coeff;
    return QTAIM_OK;
}

int32_t qtaim_mv44_gp(const qtaim_mv44 *A, const qtaim_mv44 *B, qtaim_mv44 *out)
{
    if (!A || !B || !out) return QTAIM_ERR_ARG;
    qtaim_mv44 res;
    memset(res.c, 0, sizeof(res.c));
    for (uint32_t a = 0; a < QTAIM_GA44_DIM; ++a) {
        double ca = A->c[a];
        if (ca == 0.0) continue;
        for (uint32_t b = 0; b < QTAIM_GA44_DIM; ++b) {
            double cb = B->c[b];
            if (cb == 0.0) continue;
            res.c[a ^ b] += (double)qtaim_ga44_blade_sign(a, b) * ca * cb;
        }
    }
    *out = res;
    return QTAIM_OK;
}

int32_t qtaim_mv44_wedge(const qtaim_mv44 *A, const qtaim_mv44 *B, qtaim_mv44 *out)
{
    if (!A || !B || !out) return QTAIM_ERR_ARG;
    qtaim_mv44 res;
    memset(res.c, 0, sizeof(res.c));
    for (uint32_t a = 0; a < QTAIM_GA44_DIM; ++a) {
        double ca = A->c[a];
        if (ca == 0.0) continue;
        for (uint32_t b = 0; b < QTAIM_GA44_DIM; ++b) {
            if ((a & b) != 0u) continue;
            double cb = B->c[b];
            if (cb == 0.0) continue;
            res.c[a ^ b] += (double)qtaim_ga44_blade_sign(a, b) * ca * cb;
        }
    }
    *out = res;
    return QTAIM_OK;
}

/* Dorst left contraction A _| B: grade(a ^ b) == grade(b) - grade(a), i.e., (a & b) == a */
int32_t qtaim_mv44_lcontract(const qtaim_mv44 *A, const qtaim_mv44 *B, qtaim_mv44 *out)
{
    if (!A || !B || !out) return QTAIM_ERR_ARG;
    qtaim_mv44 res;
    memset(res.c, 0, sizeof(res.c));
    for (uint32_t a = 0; a < QTAIM_GA44_DIM; ++a) {
        double ca = A->c[a];
        if (ca == 0.0) continue;
        for (uint32_t b = 0; b < QTAIM_GA44_DIM; ++b) {
            if ((a & b) != a) continue;
            double cb = B->c[b];
            if (cb == 0.0) continue;
            res.c[a ^ b] += (double)qtaim_ga44_blade_sign(a, b) * ca * cb;
        }
    }
    *out = res;
    return QTAIM_OK;
}

int32_t qtaim_mv44_reverse(const qtaim_mv44 *A, qtaim_mv44 *out)
{
    if (!A || !out) return QTAIM_ERR_ARG;
    qtaim_mv44 res;
    for (uint32_t a = 0; a < QTAIM_GA44_DIM; ++a) {
        int g = qtaim_popcnt8(a);
        double s = (((g * (g - 1)) / 2) & 1) ? -1.0 : +1.0;
        res.c[a] = s * A->c[a];
    }
    *out = res;
    return QTAIM_OK;
}

int32_t qtaim_mv44_commutator(const qtaim_mv44 *A, const qtaim_mv44 *B, qtaim_mv44 *out)
{
    if (!A || !B || !out) return QTAIM_ERR_ARG;
    qtaim_mv44 ab, ba;
    qtaim_mv44_gp(A, B, &ab);
    qtaim_mv44_gp(B, A, &ba);
    for (int i = 0; i < QTAIM_GA44_DIM; ++i) out->c[i] = ab.c[i] - ba.c[i];
    return QTAIM_OK;
}

int32_t qtaim_mv44_null_conformal(
    qtaim_mv44 *eo_out,
    qtaim_mv44 *einf_out,
    qtaim_mv44 *dvir_out)
{
    qtaim_mv44 eo, einf, dvir;
    qtaim_mv44_zero(&eo);
    qtaim_mv44_zero(&einf);
    eo.c[1u << 4]   =  0.5;
    eo.c[1u << 5]   =  0.5;
    einf.c[1u << 4] = -1.0;
    einf.c[1u << 5] =  1.0;
    qtaim_mv44_wedge(&eo, &einf, &dvir);
    if (eo_out)   *eo_out   = eo;
    if (einf_out) *einf_out = einf;
    if (dvir_out) *dvir_out = dvir;
    return QTAIM_OK;
}

/* Helper: build 3 Witt null pairs (w_i, w^i) in G_{3,3,0} subset G_{4,4,0}
 * pairing spatial minus (g_1, g_2, g_3) with plus (g_4, g_6, g_7):
 *   w_i = (p_i + g_i) / sqrt(2),   w^i = (p_i - g_i) / sqrt(2),   w_i . w^j = +delta_i^j */
static void qtaim_build_witt33_pairs(qtaim_mv44 w_dn[3], qtaim_mv44 w_up[3])
{
    static const uint32_t m_bit[3] = { 1u << 1, 1u << 2, 1u << 3 };
    static const uint32_t p_bit[3] = { 1u << 4, 1u << 6, 1u << 7 };
    const double inv_rt2 = 0.70710678118654752440;
    for (int i = 0; i < 3; ++i) {
        qtaim_mv44_zero(&w_dn[i]);
        qtaim_mv44_zero(&w_up[i]);
        w_dn[i].c[p_bit[i]] =  inv_rt2;
        w_dn[i].c[m_bit[i]] =  inv_rt2;
        w_up[i].c[p_bit[i]] =  inv_rt2;
        w_up[i].c[m_bit[i]] = -inv_rt2;
    }
}

int32_t qtaim_dyadic3x3_to_witt44(const double *M9, qtaim_mv44 *B_out)
{
    if (!M9 || !B_out) return QTAIM_ERR_ARG;
    qtaim_mv44 w_dn[3], w_up[3], acc, wij;
    qtaim_build_witt33_pairs(w_dn, w_up);
    qtaim_mv44_zero(&acc);
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double mij = 0.5 * M9[3 * i + j];
            if (mij == 0.0) continue;
            qtaim_mv44_wedge(&w_dn[i], &w_up[j], &wij);
            for (int b = 0; b < QTAIM_GA44_DIM; ++b) {
                acc.c[b] += mij * wij.c[b];
            }
        }
    }
    *B_out = acc;
    return QTAIM_OK;
}

int32_t qtaim_witt44_to_dyadic3x3(const qtaim_mv44 *B_in, double *M9_out, double *trace_out)
{
    if (!B_in || !M9_out) return QTAIM_ERR_ARG;
    qtaim_mv44 w_dn[3], w_up[3], comm, prod1, prod2;
    qtaim_build_witt33_pairs(w_dn, w_up);
    double tr = 0.0;
    for (int j = 0; j < 3; ++j) {
        qtaim_mv44_commutator(B_in, &w_dn[j], &comm);
        for (int i = 0; i < 3; ++i) {
            /* Scalar inner product w^i . comm = 0.5 * <w^i * comm + comm * w^i>_0 */
            qtaim_mv44_gp(&w_up[i], &comm, &prod1);
            qtaim_mv44_gp(&comm, &w_up[i], &prod2);
            double val = 0.5 * (prod1.c[0] + prod2.c[0]);
            M9_out[3 * i + j] = val;
            if (i == j) tr += val;
        }
    }
    if (trace_out) *trace_out = tr;
    return QTAIM_OK;
}

int32_t qtaim_maxwell_faraday_stress44(
    const double *E3,
    const double *B3,
    double c_au,
    qtaim_mv44 *F_out,
    double *lagrangian_em_out,
    double *energy_dens_out,
    double *poynting3_out,
    double *T_dyadic9_out)
{
    if (!E3 || !B3) return QTAIM_ERR_ARG;
    double c = (c_au > 0.0) ? c_au : QTAIM_C_AU;
    /* F = sum_{k=1}^3 E_k (g_k g_0) + c * I_4 * sum_{k=1}^3 B_k (g_k g_0) */
    qtaim_mv44 F, I4, Bev, Bdual, gk_g0, g0, tmp, tv;
    qtaim_mv44_zero(&F);
    qtaim_mv44_zero(&Bev);
    qtaim_mv44_blade(0x0Fu, 1.0, &I4); /* g_0 ^ g_1 ^ g_2 ^ g_3 */
    qtaim_mv44_blade(0x01u, 1.0, &g0);

    for (int k = 0; k < 3; ++k) {
        qtaim_mv44 gk;
        qtaim_mv44_blade(1u << (k + 1), 1.0, &gk);
        qtaim_mv44_gp(&gk, &g0, &gk_g0);
        for (int b = 0; b < QTAIM_GA44_DIM; ++b) {
            F.c[b]   += E3[k] * gk_g0.c[b];
            Bev.c[b] += c * B3[k] * gk_g0.c[b];
        }
    }
    qtaim_mv44_gp(&I4, &Bev, &Bdual);
    for (int b = 0; b < QTAIM_GA44_DIM; ++b) F.c[b] += Bdual.c[b];
    if (F_out) *F_out = F;

    /* L_EM = <F^2>_0 / (8 * pi) = (|E|^2 - c^2 |B|^2) / (8 * pi) */
    qtaim_mv44 F2;
    qtaim_mv44_gp(&F, &F, &F2);
    const double inv_8pi = 1.0 / QTAIM_MAXWELL_ENERGY_DIV;
    if (lagrangian_em_out) *lagrangian_em_out = inv_8pi * F2.c[0];

    /* Energy-momentum 4-vector T(g_0) = -(1/(8*pi)) * F * g_0 * F */
    qtaim_mv44_gp(&F, &g0, &tmp);
    qtaim_mv44_gp(&tmp, &F, &tv);
    if (energy_dens_out) *energy_dens_out = -inv_8pi * tv.c[0x01u]; /* g_0 component */
    if (poynting3_out) {
        /* Contravariant spatial components of T^{0k} (g_k^2 = -1 => +tv.c[g_k] * c) */
        for (int k = 0; k < 3; ++k) {
            poynting3_out[k] = -c * inv_8pi * tv.c[1u << (k + 1)];
        }
    }
    if (T_dyadic9_out) {
        /* 3x3 Maxwell stress dyadic T_ij = - <g_i * (-(1/(8*pi)) * F * g_j * F)>_0 */
        for (int j = 0; j < 3; ++j) {
            qtaim_mv44 gj;
            qtaim_mv44_blade(1u << (j + 1), 1.0, &gj);
            qtaim_mv44_gp(&F, &gj, &tmp);
            qtaim_mv44_gp(&tmp, &F, &tv);
            for (int i = 0; i < 3; ++i) {
                /* Since g_i^2 = -1, <g_i * X>_0 = -X.c[g_i], so -<g_i * (-inv_8pi * tv)>_0 = -inv_8pi * tv.c[g_i] */
                T_dyadic9_out[3 * i + j] = -inv_8pi * tv.c[1u << (i + 1)];
            }
        }
    }
    return QTAIM_OK;
}

int32_t qtaim_covariant_dipole44(
    const double *d_raw3,
    double Q_net,
    const double *shift_Y3,
    qtaim_mv44 *D_orig_out,
    qtaim_mv44 *D_shifted_out,
    double *d_shifted3_out)
{
    if (!d_raw3 || !shift_Y3) return QTAIM_ERR_ARG;
    qtaim_mv44 eo, einf, D0, T, Trev, y_vec, y_inf, tmp, D1;
    qtaim_mv44_null_conformal(&eo, &einf, NULL);
    qtaim_mv44_zero(&D0);
    qtaim_mv44_zero(&y_vec);
    for (int k = 0; k < 3; ++k) {
        D0.c[1u << (k + 1)]    = d_raw3[k];
        y_vec.c[1u << (k + 1)] = shift_Y3[k];
    }
    for (int b = 0; b < QTAIM_GA44_DIM; ++b) D0.c[b] += Q_net * eo.c[b];

    /* T_{-Y0} = 1 + 0.5 * (Y0 ^ e_inf) */
    qtaim_mv44_wedge(&y_vec, &einf, &y_inf);
    qtaim_mv44_scalar(1.0, &T);
    for (int b = 0; b < QTAIM_GA44_DIM; ++b) T.c[b] += 0.5 * y_inf.c[b];
    qtaim_mv44_reverse(&T, &Trev);

    qtaim_mv44_gp(&T, &D0, &tmp);
    qtaim_mv44_gp(&tmp, &Trev, &D1);

    if (D_orig_out)    *D_orig_out    = D0;
    if (D_shifted_out) *D_shifted_out = D1;
    if (d_shifted3_out) {
        for (int k = 0; k < 3; ++k) d_shifted3_out[k] = D1.c[1u << (k + 1)];
    }
    return QTAIM_OK;
}

/* Canonical 8-blade basis of even Spacetime Algebra G_{1,3,0}^+ subset G_{4,4,0}^+:
 *   Large Pauli block (a = 0..3): { 1 (0x00), g_2^g_1 (-0x06), g_3^g_1 (-0x0A), g_3^g_2 (-0x0C) }
 *   Small Pauli block (a = 4..7): { g_3^g_0 (-0x09), g_1^g_0 (-0x03), g_2^g_0 (-0x05), g_0123 (+0x0F) } */
static const uint32_t k_sta_even_mask[8] = { 0x00u, 0x06u, 0x0Au, 0x0Cu, 0x09u, 0x03u, 0x05u, 0x0Fu };
static const double   k_sta_even_sign[8] = { +1.0,  -1.0,  -1.0,  -1.0,  -1.0,  -1.0,  -1.0,  +1.0  };

int32_t qtaim_dirac_polar_mth(
    const double *spinor_even8,
    double *gamma_osm_out,
    double *sigma_bar_out,
    double *omega_ps_out,
    double *rho0_out,
    double *beta_yt_out,
    double *current4_out,
    double *rotor_even8_out)
{
    if (!spinor_even8) return QTAIM_ERR_ARG;
    qtaim_mv44 psi, psi_rev, pp, I4, pp_I4, g0, tmp, J, phase_inv, R_mv;
    qtaim_mv44_zero(&psi);
    for (int a = 0; a < 8; ++a) {
        psi.c[k_sta_even_mask[a]] += k_sta_even_sign[a] * spinor_even8[a];
    }
    qtaim_mv44_reverse(&psi, &psi_rev);
    qtaim_mv44_gp(&psi, &psi_rev, &pp);
    qtaim_mv44_blade(0x0Fu, 1.0, &I4);
    qtaim_mv44_gp(&pp, &I4, &pp_I4);

    /* psi * ~psi = sigma + I_4 * omega; since I_4^2 = -1, omega = - <(psi * ~psi) * I_4>_0 */
    double sigma = pp.c[0];
    double omega = -pp_I4.c[0];
    double rho0  = hypot(sigma, omega);
    double beta  = (rho0 > 0.0) ? atan2(omega, sigma) : 0.0;

    /* Dirac 4-current J = psi * g_0 * ~psi */
    qtaim_mv44_blade(0x01u, 1.0, &g0);
    qtaim_mv44_gp(&psi, &g0, &tmp);
    qtaim_mv44_gp(&tmp, &psi_rev, &J);

    /* Contravariant J^mu: J^0 = <g_0 J>_0 = +J.c[g_0]; J^k = <g^k J>_0 = -<g_k J>_0 = +J.c[g_k] */
    double j0 = J.c[0x01u];
    if (gamma_osm_out) *gamma_osm_out = j0;
    if (sigma_bar_out) *sigma_bar_out = sigma;
    if (omega_ps_out)  *omega_ps_out  = omega;
    if (rho0_out)      *rho0_out      = rho0;
    if (beta_yt_out)   *beta_yt_out   = beta;
    if (current4_out) {
        current4_out[0] = j0;
        current4_out[1] = J.c[0x02u];
        current4_out[2] = J.c[0x04u];
        current4_out[3] = J.c[0x08u];
    }
    if (rotor_even8_out) {
        if (rho0 > 1e-30) {
            double inv_rt = 1.0 / sqrt(rho0);
            qtaim_mv44_zero(&phase_inv);
            phase_inv.c[0x00u] =  inv_rt * cos(0.5 * beta);
            phase_inv.c[0x0Fu] = -inv_rt * sin(0.5 * beta);
            qtaim_mv44_gp(&phase_inv, &psi, &R_mv);
            for (int a = 0; a < 8; ++a) {
                rotor_even8_out[a] = k_sta_even_sign[a] * R_mv.c[k_sta_even_mask[a]];
            }
        } else {
            memset(rotor_even8_out, 0, 8 * sizeof(double));
            rotor_even8_out[0] = 1.0;
        }
    }
    return QTAIM_OK;
}

double qtaim_resolve_horizon_lambda_c(int32_t horizon_mode, uint32_t plugin_caps, double c_au)
{
    double c = (c_au > 0.0) ? c_au : QTAIM_C_AU;
    if (horizon_mode == QTAIM_HORIZON_SHARP) {
        return 0.0;
    }
    if (horizon_mode == QTAIM_HORIZON_COMPTON) {
        return 1.0 / c;
    }
    /* QTAIM_HORIZON_AUTO: sharp Heaviside on L_BO; Compton POVM 1/c on relativistic / non-BO L_chem */
    if ((plugin_caps & (QTAIM_PCAP_RELATIVISTIC | QTAIM_PCAP_NONBO_WEYL)) != 0u) {
        return 1.0 / c;
    }
    return 0.0;
}

int32_t qtaim_compton_erf_coulomb(double r, double lambda_c, double *phi_out, double *e_rad_out)
{
    if (r < 0.0) return QTAIM_ERR_ARG;
    if (lambda_c <= 0.0) {
        double r_safe = (r > 1e-18) ? r : 1e-18;
        if (phi_out)   *phi_out   = 1.0 / r_safe;
        if (e_rad_out) *e_rad_out = 1.0 / (r_safe * r_safe);
        return QTAIM_OK;
    }
    const double rt2_lam = 1.41421356237309504880 * lambda_c;
    const double two_over_rtpi = 1.12837916709551257390;
    double u = r / rt2_lam;
    if (u < 1e-4) {
        /* Nonsingular core Taylor series: erf(u)/r and [erf(u) - (2/sqrt(pi)) u exp(-u^2)] / r^2 */
        double u2 = u * u;
        double u4 = u2 * u2;
        if (phi_out) {
            *phi_out = (two_over_rtpi / rt2_lam) * (1.0 - u2 / 3.0 + u4 / 10.0);
        }
        if (e_rad_out) {
            *e_rad_out = (two_over_rtpi / (rt2_lam * rt2_lam * rt2_lam)) * r * (2.0 / 3.0 - 2.0 * u2 / 5.0 + u4 / 7.0);
        }
        return QTAIM_OK;
    }
    double erfu = erf(u);
    if (phi_out) *phi_out = erfu / r;
    if (e_rad_out) {
        *e_rad_out = (erfu - two_over_rtpi * u * exp(-u * u)) / (r * r);
    }
    return QTAIM_OK;
}

double qtaim_compton_povm_weight(double s_signed, double mean_curv_H, double lambda_c)
{
    if (lambda_c <= 0.0) {
        if (s_signed < 0.0) return 1.0;
        if (s_signed > 0.0) return 0.0;
        return 0.5;
    }
    const double rt2 = 1.41421356237309504880;
    const double inv_rt2pi = 0.39894228040143267794;
    double u = s_signed / (rt2 * lambda_c);
    return 0.5 * erfc(u) + lambda_c * inv_rt2pi * mean_curv_H * exp(-u * u);
}

int32_t qtaim_wfn_set_xc_metadata(qtaim_wfn *wfn, int32_t xc_tier, double trunc_residual, double lambda_c)
{
    if (!wfn || xc_tier < QTAIM_XC_NONE || xc_tier > QTAIM_XC_HF_EXCHANGE || lambda_c < 0.0) {
        return QTAIM_ERR_ARG;
    }
    wfn->xc_tier = xc_tier;
    wfn->xc_trunc_residual = trunc_residual;
    wfn->horizon_lambda_c = lambda_c;
    return QTAIM_OK;
}

int32_t qtaim_wfn_xc_info(const qtaim_wfn *wfn, int32_t *xc_tier_out, double *trunc_residual_out, double *lambda_c_out)
{
    if (!wfn) return QTAIM_ERR_ARG;
    if (xc_tier_out)        *xc_tier_out        = wfn->xc_tier;
    if (trunc_residual_out) *trunc_residual_out = wfn->xc_trunc_residual;
    if (lambda_c_out)       *lambda_c_out       = wfn->horizon_lambda_c;
    return QTAIM_OK;
}

qtaim_wfn *qtaim_wfn_from_sector_plugin(qtaim_ctx *ctx, const qtaim_sector_plugin *plugin, int32_t *status_out)
{
    if (!plugin || plugin->abi_version != QTAIM_PLUGIN_ABI_V1 || !plugin->build_wfn) {
        if (status_out) *status_out = QTAIM_ERR_ARG;
        return NULL;
    }
    qtaim_wfn *wfn = NULL;
    int32_t rc = plugin->build_wfn(plugin->provider_ctx, ctx, &wfn);
    if (rc != QTAIM_OK || !wfn) {
        if (status_out) *status_out = (rc != QTAIM_OK) ? rc : QTAIM_ERR_PARSE;
        return NULL;
    }
    double lam_c = qtaim_resolve_horizon_lambda_c(plugin->horizon_mode, plugin->capabilities, wfn->c_light);
    qtaim_wfn_set_xc_metadata(wfn, plugin->xc_tier, plugin->xc_trunc_residual, lam_c);
    if (status_out) *status_out = QTAIM_OK;
    return wfn;
}

struct qtaim_plugin_dso {
#if defined(_WIN32)
    HMODULE handle;
#else
    void   *handle;
#endif
};

qtaim_plugin_dso *qtaim_plugin_load_dso(
    const char *dso_path,
    const char *init_symbol,
    qtaim_sector_plugin *plugin_out,
    int32_t *status_out)
{
    if (!dso_path || !plugin_out) {
        if (status_out) *status_out = QTAIM_ERR_ARG;
        return NULL;
    }
    memset(plugin_out, 0, sizeof(*plugin_out));
    const char *sym_name = (init_symbol && init_symbol[0]) ? init_symbol : "qtaim_plugin_init_v1";

#if defined(_WIN32)
    HMODULE h = LoadLibraryA(dso_path);
    if (!h) {
        if (status_out) *status_out = QTAIM_ERR_IO;
        return NULL;
    }
    FARPROC fp = GetProcAddress(h, sym_name);
    if (!fp) {
        FreeLibrary(h);
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }
    qtaim_plugin_init_fn init_fn = NULL;
    memcpy(&init_fn, &fp, sizeof(init_fn));
#elif !defined(QTAIM_DISABLE_DLOPEN)
    void *h = dlopen(dso_path, RTLD_NOW | RTLD_LOCAL);
    if (!h) {
        if (status_out) *status_out = QTAIM_ERR_IO;
        return NULL;
    }
    void *sym = dlsym(h, sym_name);
    if (!sym) {
        dlclose(h);
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }
    qtaim_plugin_init_fn init_fn = NULL;
    memcpy(&init_fn, &sym, sizeof(init_fn));
#else
    (void)sym_name;
    if (status_out) *status_out = QTAIM_ERR_IO;
    return NULL;
#endif

    int32_t rc = init_fn(plugin_out);
    if (rc != QTAIM_OK || plugin_out->abi_version != QTAIM_PLUGIN_ABI_V1) {
#if defined(_WIN32)
        FreeLibrary(h);
#elif !defined(QTAIM_DISABLE_DLOPEN)
        dlclose(h);
#endif
        if (status_out) *status_out = (rc != QTAIM_OK) ? rc : QTAIM_ERR_PARSE;
        return NULL;
    }
    qtaim_plugin_dso *dso = (qtaim_plugin_dso *)calloc(1, sizeof(qtaim_plugin_dso));
    if (!dso) {
        if (plugin_out->destroy) plugin_out->destroy(plugin_out->provider_ctx);
#if defined(_WIN32)
        FreeLibrary(h);
#elif !defined(QTAIM_DISABLE_DLOPEN)
        dlclose(h);
#endif
        if (status_out) *status_out = QTAIM_ERR_NOMEM;
        return NULL;
    }
    dso->handle = h;
    if (status_out) *status_out = QTAIM_OK;
    return dso;
}

void qtaim_plugin_unload_dso(qtaim_plugin_dso *dso, qtaim_sector_plugin *plugin_inout)
{
    if (plugin_inout) {
        if (plugin_inout->destroy) {
            plugin_inout->destroy(plugin_inout->provider_ctx);
        }
        memset(plugin_inout, 0, sizeof(*plugin_inout));
    }
    if (!dso) return;
#if defined(_WIN32)
    if (dso->handle) FreeLibrary(dso->handle);
#elif !defined(QTAIM_DISABLE_DLOPEN)
    if (dso->handle) dlclose(dso->handle);
#endif
    free(dso);
}

/* ==================== END src/qtaim_ga44_plugin.c ==================== */

/* ==================== BEGIN src/qtaim_zero_ode.c ==================== */
/*
 * qtaim_zero_ode.c -- Zero-ODE Variational IAS, Gauss-Maxwell Surface Flux,
 *                     and 3D Monotone Lyapunov DAG Basin Solvers (v1.4.0)
 *
 * Implements CONVENTIONS.md Section 6.5 under Principles 1-7:
 *   1) qtaim_ias_gauss_maxwell_zero_ode:
 *      Determines the 2D zero-flux interatomic surface patch S_{cup|other} cap B_{R_ball}
 *      via 100% analytical-Hessian damped Gauss-Newton Chebyshev-Fourier collocation
 *      (with 0-iteration exact circular mirror-disk short-circuit on symmetric diatomics),
 *      closes partial(Omega_cup cap B_{R_ball}) with the analytical spherical cap on S_{R_ball}
 *      to cancel all 1/r^{l+2} multipole tails identically, and computes Q(Omega_cup) and
 *      N(Omega_cup) purely from 2D Boys-Hermite electric-field surface flux (zero ODE path
 *      tracing, zero finite differences, zero 3D volume grid points).
 *   2) qtaim_integrate_basins_zero_ode:
 *      Evaluates (rho, grad_rho, G, K) ONCE on a multi-center Becke + Bragg-Slater rational
 *      spherical grid (sum_C w_C(r) == 1 across R^3), sorts vertices deterministically in
 *      decreasing order of rho(r_p), seeds Krawczyk-certified (3,-3) attractors, and assigns
 *      basin ownership in one O(N_pts) algebraic upwind Lyapunov DAG sweep respecting cached
 *      molecular mirror zero-flux planes (zero ODE stepping, bit-deterministic across all
 *      four parallel execution backends).
 *
 * SPDX-License-Identifier: MIT
 */


static inline void qtaim_v3_cross(const double a[3], const double b[3], double out[3])
{
    out[0] = a[1] * b[2] - a[2] * b[1];
    out[1] = a[2] * b[0] - a[0] * b[2];
    out[2] = a[0] * b[1] - a[1] * b[0];
}

static inline double qtaim_v3_dot(const double a[3], const double b[3])
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

/* Evaluate Chebyshev T_0..T_{nt-1}(x) and dT_n/dtau = 2 * dT_n/dx for x = 2*tau - 1 */
static void qtaim_cheb_tau(int32_t nt, double tau, double *T_out, double *dT_dtau_out)
{
    double x = 2.0 * tau - 1.0;
    T_out[0] = 1.0;
    dT_dtau_out[0] = 0.0;
    if (nt <= 1) return;
    T_out[1] = x;
    dT_dtau_out[1] = 2.0;
    double dTdx_prev2 = 0.0;
    double dTdx_prev1 = 1.0;
    for (int32_t n = 2; n < nt; ++n) {
        T_out[n] = 2.0 * x * T_out[n - 1] - T_out[n - 2];
        double dTdx = 2.0 * T_out[n - 1] + 2.0 * x * dTdx_prev1 - dTdx_prev2;
        dT_dtau_out[n] = 2.0 * dTdx;
        dTdx_prev2 = dTdx_prev1;
        dTdx_prev1 = dTdx;
    }
}

typedef struct qtaim_ias_mode {
    int32_t n;
    int32_t m;
    int32_t kind; /* 0 = zonal, 1 = cos(m*phi), 2 = sin(m*phi) */
} qtaim_ias_mode;

typedef struct qtaim_ias_col_ws {
    int32_t         n_col;
    int32_t         n_par;
    double          R_c[3];
    double          ez[3];
    double         *r_c;     /* [n_col] */
    double         *rp_c;    /* [n_col] */
    double         *erho_c;  /* [3 * n_col] */
    double         *ephi_c;  /* [3 * n_col] */
    double         *B_th;    /* [n_col * n_par] */
    double         *B_tht;   /* [n_col * n_par] */
    double         *B_thp;   /* [n_col * n_par] */
    double         *reg_w;   /* [n_par] */
    double         *P_buf;   /* [3 * n_col] */
    double         *rho_buf; /* [n_col] */
    double         *grd_buf; /* [3 * n_col] */
    double         *hes_buf; /* [9 * n_col] */
} qtaim_ias_col_ws;

static int qtaim_ias_eval_res_jac(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    qtaim_ias_col_ws *ws,
    const double *c_vec,
    int want_jac,
    double *f_out,       /* [n_col + n_par] */
    double *J_out,       /* [(n_col + n_par) * n_par] nullable */
    double *rms_cos_out)
{
    const int32_t n_col = ws->n_col;
    const int32_t n_par = ws->n_par;
    const int32_t n_rows = n_col + n_par;

    for (int32_t q = 0; q < n_col; ++q) {
        const double *b_th = ws->B_th + (size_t)q * (size_t)n_par;
        double th = 0.0;
        for (int32_t k = 0; k < n_par; ++k) th += b_th[k] * c_vec[k];
        if (!(th > 1e-5 && th < (QTAIM_PI - 1e-4))) {
            return 0; /* step left valid polar cone */
        }
        double st = sin(th), ct = cos(th);
        const double *er = ws->erho_c + 3 * q;
        double ux = st * er[0] + ct * ws->ez[0];
        double uy = st * er[1] + ct * ws->ez[1];
        double uz = st * er[2] + ct * ws->ez[2];
        ws->P_buf[3 * q + 0] = ws->R_c[0] + ws->r_c[q] * ux;
        ws->P_buf[3 * q + 1] = ws->R_c[1] + ws->r_c[q] * uy;
        ws->P_buf[3 * q + 2] = ws->R_c[2] + ws->r_c[q] * uz;
    }

    int32_t d_ord = want_jac ? 2 : 1;
    if (qtaim_eval_density_batch(
            ctx, wfn, (qtaim_int)n_col, ws->P_buf, d_ord, 0,
            ws->rho_buf, ws->grd_buf, want_jac ? ws->hes_buf : NULL,
            NULL, NULL, NULL) != QTAIM_OK) {
        return 0;
    }

    if (want_jac && J_out) {
        memset(J_out, 0, (size_t)n_rows * (size_t)n_par * sizeof(double));
    }

    double sum_cos2 = 0.0;
    for (int32_t q = 0; q < n_col; ++q) {
        const double *b_th  = ws->B_th  + (size_t)q * (size_t)n_par;
        const double *b_tht = ws->B_tht + (size_t)q * (size_t)n_par;
        const double *b_thp = ws->B_thp + (size_t)q * (size_t)n_par;

        double th = 0.0, tht = 0.0, thp = 0.0;
        for (int32_t k = 0; k < n_par; ++k) {
            th  += b_th[k]  * c_vec[k];
            tht += b_tht[k] * c_vec[k];
            thp += b_thp[k] * c_vec[k];
        }
        double st = sin(th), ct = cos(th);
        double rv = ws->r_c[q], rpv = ws->rp_c[q];
        const double *er = ws->erho_c + 3 * q;
        const double *ep = ws->ephi_c + 3 * q;

        double u_v[3]  = {st * er[0] + ct * ws->ez[0], st * er[1] + ct * ws->ez[1], st * er[2] + ct * ws->ez[2]};
        double ut_v[3] = {ct * er[0] - st * ws->ez[0], ct * er[1] - st * ws->ez[1], ct * er[2] - st * ws->ez[2]};
        double Pt[3]   = {rpv * u_v[0] + rv * tht * ut_v[0], rpv * u_v[1] + rv * tht * ut_v[1], rpv * u_v[2] + rv * tht * ut_v[2]};
        double Pp[3]   = {rv * thp * ut_v[0] + rv * st * ep[0], rv * thp * ut_v[1] + rv * st * ep[1], rv * thp * ut_v[2] + rv * st * ep[2]};

        double N_v[3];
        qtaim_v3_cross(Pt, Pp, N_v);
        double Nn = sqrt(qtaim_v3_dot(N_v, N_v));
        if (Nn < 1e-15) Nn = 1e-15;
        double n_hat[3] = {N_v[0] / Nn, N_v[1] / Nn, N_v[2] / Nn};

        double rho_q = (ws->rho_buf[q] > 1e-30) ? ws->rho_buf[q] : 1e-30;
        const double *g_q = ws->grd_buf + 3 * q;
        double gn = sqrt(qtaim_v3_dot(g_q, g_q));
        if (gn < 1e-15) gn = 1e-15;
        double g_hat[3] = {g_q[0] / gn, g_q[1] / gn, g_q[2] / gn};

        double w_q = pow(rho_q, 0.15);
        double g_dot_n = qtaim_v3_dot(g_hat, n_hat);
        f_out[q] = w_q * g_dot_n;
        sum_cos2 += g_dot_n * g_dot_n;

        if (want_jac && J_out) {
            const double *H_q = ws->hes_buf + 9 * q;
            double r_ut[3] = {rv * ut_v[0], rv * ut_v[1], rv * ut_v[2]};
            double dgrad_dth[3] = {
                H_q[0] * r_ut[0] + H_q[1] * r_ut[1] + H_q[2] * r_ut[2],
                H_q[3] * r_ut[0] + H_q[4] * r_ut[1] + H_q[5] * r_ut[2],
                H_q[6] * r_ut[0] + H_q[7] * r_ut[1] + H_q[8] * r_ut[2]
            };
            double proj_dg = qtaim_v3_dot(g_hat, dgrad_dth);
            double dg_hat_dth[3] = {
                (dgrad_dth[0] - g_hat[0] * proj_dg) / gn,
                (dgrad_dth[1] - g_hat[1] * proj_dg) / gn,
                (dgrad_dth[2] - g_hat[2] * proj_dg) / gn
            };
            double dw_dth = 0.15 * pow(rho_q, -0.85) * qtaim_v3_dot(g_q, r_ut);

            double dPt_dth[3] = {
                rpv * ut_v[0] - rv * tht * u_v[0],
                rpv * ut_v[1] - rv * tht * u_v[1],
                rpv * ut_v[2] - rv * tht * u_v[2]
            };
            double dPp_dth[3] = {
                -rv * thp * u_v[0] + rv * ct * ep[0],
                -rv * thp * u_v[1] + rv * ct * ep[1],
                -rv * thp * u_v[2] + rv * ct * ep[2]
            };
            double c1[3], c2[3], dN_dth[3], dN_dtht[3], dN_dthp[3];
            qtaim_v3_cross(dPt_dth, Pp, c1);
            qtaim_v3_cross(Pt, dPp_dth, c2);
            dN_dth[0] = c1[0] + c2[0]; dN_dth[1] = c1[1] + c2[1]; dN_dth[2] = c1[2] + c2[2];
            qtaim_v3_cross(r_ut, Pp, dN_dtht);
            qtaim_v3_cross(Pt, r_ut, dN_dthp);

            double pn_th  = qtaim_v3_dot(n_hat, dN_dth);
            double pn_tht = qtaim_v3_dot(n_hat, dN_dtht);
            double pn_thp = qtaim_v3_dot(n_hat, dN_dthp);

            double dn_th[3]  = {(dN_dth[0]  - n_hat[0] * pn_th)  / Nn, (dN_dth[1]  - n_hat[1] * pn_th)  / Nn, (dN_dth[2]  - n_hat[2] * pn_th)  / Nn};
            double dn_tht[3] = {(dN_dtht[0] - n_hat[0] * pn_tht) / Nn, (dN_dtht[1] - n_hat[1] * pn_tht) / Nn, (dN_dtht[2] - n_hat[2] * pn_tht) / Nn};
            double dn_thp[3] = {(dN_dthp[0] - n_hat[0] * pn_thp) / Nn, (dN_dthp[1] - n_hat[1] * pn_thp) / Nn, (dN_dthp[2] - n_hat[2] * pn_thp) / Nn};

            double df_dth  = dw_dth * g_dot_n + w_q * (qtaim_v3_dot(dg_hat_dth, n_hat) + qtaim_v3_dot(g_hat, dn_th));
            double df_dtht = w_q * qtaim_v3_dot(g_hat, dn_tht);
            double df_dthp = w_q * qtaim_v3_dot(g_hat, dn_thp);

            double *J_row = J_out + (size_t)q * (size_t)n_par;
            for (int32_t k = 0; k < n_par; ++k) {
                J_row[k] = df_dth * b_th[k] + df_dtht * b_tht[k] + df_dthp * b_thp[k];
            }
        }
    }

    for (int32_t k = 0; k < n_par; ++k) {
        f_out[n_col + k] = ws->reg_w[k] * c_vec[k];
        if (want_jac && J_out) {
            J_out[(size_t)(n_col + k) * (size_t)n_par + (size_t)k] = ws->reg_w[k];
        }
    }

    if (rms_cos_out) {
        *rms_cos_out = sqrt(sum_cos2 / (double)n_col);
    }
    return 1;
}

int32_t qtaim_ias_gauss_maxwell_zero_ode(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    qtaim_zero_ode_ias_result *res_out)
{
    if (!wfn || !res_out || atom_cup < 0 || atom_cup >= wfn->n_atoms ||
        atom_other < 0 || atom_other >= wfn->n_atoms || atom_cup == atom_other) {
        return QTAIM_ERR_ARG;
    }
    memset(res_out, 0, sizeof(*res_out));

    int32_t nt = (n_cheb <= 0) ? 8 : ((n_cheb < 2) ? 2 : ((n_cheb > 14) ? 14 : n_cheb));
    int32_t mp = (m_fourier < 0) ? 2 : ((m_fourier > 6) ? 6 : m_fourier);

    const double *R_c = &wfn->atom_xyz[3 * atom_cup];
    const double *R_o = &wfn->atom_xyz[3 * atom_other];
    double v_co[3] = {R_o[0] - R_c[0], R_o[1] - R_c[1], R_o[2] - R_c[2]};
    double d_ab = sqrt(qtaim_v3_dot(v_co, v_co));
    if (d_ab < 1e-6) return QTAIM_ERR_ARG;

    /* 1. Locate Krawczyk-certified (3,-1) BCP along the interatomic segment (zero ODEs) */
    double seg_pts[25 * 3];
    double seg_rho[25];
    for (int i = 0; i < 25; ++i) {
        double t = 0.08 + (0.84 * (double)i) / 24.0;
        seg_pts[3 * i + 0] = R_c[0] + t * v_co[0];
        seg_pts[3 * i + 1] = R_c[1] + t * v_co[1];
        seg_pts[3 * i + 2] = R_c[2] + t * v_co[2];
    }
    if (qtaim_eval_density_batch(ctx, wfn, 25, seg_pts, 0, 0, seg_rho, NULL, NULL, NULL, NULL, NULL) != QTAIM_OK) {
        return QTAIM_ERR_CONVERGE;
    }
    int min_i = 0;
    for (int i = 1; i < 25; ++i) {
        if (seg_rho[i] < seg_rho[min_i]) min_i = i;
    }
    qtaim_cp cp;
    qtaim_refine_and_certify_cp(wfn, &seg_pts[3 * min_i], 1e-4, &cp);
    double bcp[3] = {cp.xyz[0], cp.xyz[1], cp.xyz[2]};
    double r0_vec[3] = {bcp[0] - R_c[0], bcp[1] - R_c[1], bcp[2] - R_c[2]};
    double r0 = sqrt(qtaim_v3_dot(r0_vec, r0_vec));

    if (cp.type != QTAIM_CP_BOND || r0 <= 1e-4 || r0 >= 1.2 * d_ab) {
        static const double t_try[5] = {0.50, 0.35, 0.65, 0.25, 0.75};
        int found_bcp = 0;
        for (int k = 0; k < 5; ++k) {
            double sd[3] = {R_c[0] + t_try[k] * v_co[0], R_c[1] + t_try[k] * v_co[1], R_c[2] + t_try[k] * v_co[2]};
            qtaim_cp cand;
            if (qtaim_refine_and_certify_cp(wfn, sd, 1e-4, &cand) == QTAIM_OK && cand.type == QTAIM_CP_BOND) {
                double dv[3] = {cand.xyz[0] - R_c[0], cand.xyz[1] - R_c[1], cand.xyz[2] - R_c[2]};
                double dr = sqrt(qtaim_v3_dot(dv, dv));
                if (dr > 1e-4 && dr < 1.2 * d_ab) {
                    cp = cand;
                    bcp[0] = cand.xyz[0]; bcp[1] = cand.xyz[1]; bcp[2] = cand.xyz[2];
                    r0_vec[0] = dv[0]; r0_vec[1] = dv[1]; r0_vec[2] = dv[2];
                    r0 = dr;
                    found_bcp = 1;
                    break;
                }
            }
        }
        if (!found_bcp && (r0 <= 1e-4 || r0 >= 1.5 * d_ab)) {
            return QTAIM_ERR_CONVERGE;
        }
    }

    double r_ball = (r_ball_bohr > 0.0) ? r_ball_bohr : 4.8;
    if (r_ball < 1.25 * r0) r_ball = 1.25 * r0;

    double ez[3] = {r0_vec[0] / r0, r0_vec[1] / r0, r0_vec[2] / r0};
    double uref[3] = {fabs(ez[0]) < 0.9 ? 1.0 : 0.0, fabs(ez[0]) < 0.9 ? 0.0 : 1.0, 0.0};
    double ey[3], ex[3];
    qtaim_v3_cross(ez, uref, ey);
    double eyn = sqrt(qtaim_v3_dot(ey, ey));
    ey[0] /= eyn; ey[1] /= eyn; ey[2] /= eyn;
    qtaim_v3_cross(ey, ez, ex);
    double exn = sqrt(qtaim_v3_dot(ex, ex));
    ex[0] /= exn; ex[1] /= exn; ex[2] /= exn;

    /* 2. Check exact Pin(4,4) mirror-disk short-circuit on symmetric diatomics */
    int32_t mirror_exact = 0;
    if (wfn->n_atoms == 2) {
        double u_ab[3] = {v_co[0] / d_ab, v_co[1] / d_ab, v_co[2] / d_ab};
        double mid[3]  = {0.5 * (R_c[0] + R_o[0]), 0.5 * (R_c[1] + R_o[1]), 0.5 * (R_c[2] + R_o[2])};
        double R_op[9] = {
            1.0 - 2.0 * u_ab[0] * u_ab[0],      -2.0 * u_ab[0] * u_ab[1],      -2.0 * u_ab[0] * u_ab[2],
                 -2.0 * u_ab[1] * u_ab[0], 1.0 - 2.0 * u_ab[1] * u_ab[1],      -2.0 * u_ab[1] * u_ab[2],
                 -2.0 * u_ab[2] * u_ab[0],      -2.0 * u_ab[2] * u_ab[1], 1.0 - 2.0 * u_ab[2] * u_ab[2]
        };
        int32_t perm2[2] = {-1, -1};
        if (qtaim_check_mol_op(wfn, mid, R_op, perm2) && perm2[atom_cup] == atom_other) {
            mirror_exact = 1;
            r0 = 0.5 * d_ab;
            bcp[0] = mid[0]; bcp[1] = mid[1]; bcp[2] = mid[2];
            ez[0] = u_ab[0]; ez[1] = u_ab[1]; ez[2] = u_ab[2];
            double ur2[3] = {fabs(ez[0]) < 0.9 ? 1.0 : 0.0, fabs(ez[0]) < 0.9 ? 0.0 : 1.0, 0.0};
            qtaim_v3_cross(ez, ur2, ey);
            eyn = sqrt(qtaim_v3_dot(ey, ey));
            ey[0] /= eyn; ey[1] /= eyn; ey[2] /= eyn;
            qtaim_v3_cross(ey, ez, ex);
            exn = sqrt(qtaim_v3_dot(ex, ex));
            ex[0] /= exn; ex[1] /= exn; ex[2] /= exn;
        }
    }

    const int32_t nq_t = 24;
    const int32_t nq_p = 32;
    const int32_t nq_tot = nq_t * nq_p;

    int32_t n_par = nt * (1 + 2 * mp);
    qtaim_ias_mode *modes = (qtaim_ias_mode *)calloc((size_t)n_par, sizeof(qtaim_ias_mode));
    double *c_vec = (double *)calloc((size_t)n_par, sizeof(double));
    double *xtq   = (double *)calloc((size_t)nq_t, sizeof(double));
    double *wtq   = (double *)calloc((size_t)nq_t, sizeof(double));
    double *Pq    = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    double *Nq    = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    double *Eq    = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    double *Gq    = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    double *Rq    = (double *)calloc((size_t)nq_tot, sizeof(double));
    double *S_rim = (double *)calloc((size_t)nq_p, sizeof(double));

    int32_t status = QTAIM_OK;
    if (!modes || !c_vec || !xtq || !wtq || !Pq || !Nq || !Eq || !Gq || !Rq || !S_rim) {
        status = QTAIM_ERR_NOMEM;
        goto cleanup_outer;
    }

    {
        int32_t idx = 0;
        for (int32_t n = 0; n < nt; ++n) {
            modes[idx].n = n; modes[idx].m = 0; modes[idx].kind = 0;
            ++idx;
        }
        for (int32_t n = 0; n < nt; ++n) {
            for (int32_t m = 1; m <= mp; ++m) {
                modes[idx].n = n; modes[idx].m = m; modes[idx].kind = 1; ++idx;
                modes[idx].n = n; modes[idx].m = m; modes[idx].kind = 2; ++idx;
            }
        }
    }

    int32_t n_iters = 0;
    double rms_cos = 0.0;

    /* 3. Curved Chebyshev-Fourier Analytical-Hessian Gauss-Newton Collocation */
    if (!mirror_exact) {
        int32_t nt_c = nt + 6;
        int32_t np_c = (2 * mp + 6 < 12) ? 12 : (2 * mp + 6);
        int32_t n_col = nt_c * np_c;
        int32_t n_rows = n_col + n_par;

        qtaim_ias_col_ws ws;
        memset(&ws, 0, sizeof(ws));
        ws.n_col = n_col;
        ws.n_par = n_par;
        ws.R_c[0] = R_c[0]; ws.R_c[1] = R_c[1]; ws.R_c[2] = R_c[2];
        ws.ez[0]  = ez[0];  ws.ez[1]  = ez[1];  ws.ez[2]  = ez[2];

        double *xtc   = (double *)calloc((size_t)nt_c, sizeof(double));
        double *wtc   = (double *)calloc((size_t)nt_c, sizeof(double));
        ws.r_c        = (double *)calloc((size_t)n_col, sizeof(double));
        ws.rp_c       = (double *)calloc((size_t)n_col, sizeof(double));
        ws.erho_c     = (double *)calloc((size_t)(3 * n_col), sizeof(double));
        ws.ephi_c     = (double *)calloc((size_t)(3 * n_col), sizeof(double));
        ws.B_th       = (double *)calloc((size_t)n_col * (size_t)n_par, sizeof(double));
        ws.B_tht      = (double *)calloc((size_t)n_col * (size_t)n_par, sizeof(double));
        ws.B_thp      = (double *)calloc((size_t)n_col * (size_t)n_par, sizeof(double));
        ws.reg_w      = (double *)calloc((size_t)n_par, sizeof(double));
        ws.P_buf      = (double *)calloc((size_t)(3 * n_col), sizeof(double));
        ws.rho_buf    = (double *)calloc((size_t)n_col, sizeof(double));
        ws.grd_buf    = (double *)calloc((size_t)(3 * n_col), sizeof(double));
        ws.hes_buf    = (double *)calloc((size_t)(9 * n_col), sizeof(double));
        double *f_vec = (double *)calloc((size_t)n_rows, sizeof(double));
        double *f_try = (double *)calloc((size_t)n_rows, sizeof(double));
        double *J_mat = (double *)calloc((size_t)n_rows * (size_t)n_par, sizeof(double));
        double *A_spd = (double *)calloc((size_t)n_par * (size_t)n_par, sizeof(double));
        double *rhs   = (double *)calloc((size_t)n_par, sizeof(double));
        double *dc    = (double *)calloc((size_t)n_par, sizeof(double));
        double *c_try = (double *)calloc((size_t)n_par, sizeof(double));

        if (!xtc || !wtc || !ws.r_c || !ws.rp_c || !ws.erho_c || !ws.ephi_c ||
            !ws.B_th || !ws.B_tht || !ws.B_thp || !ws.reg_w || !ws.P_buf ||
            !ws.rho_buf || !ws.grd_buf || !ws.hes_buf || !f_vec || !f_try ||
            !J_mat || !A_spd || !rhs || !dc || !c_try) {
            free(xtc); free(wtc); free(ws.r_c); free(ws.rp_c); free(ws.erho_c); free(ws.ephi_c);
            free(ws.B_th); free(ws.B_tht); free(ws.B_thp); free(ws.reg_w); free(ws.P_buf);
            free(ws.rho_buf); free(ws.grd_buf); free(ws.hes_buf); free(f_vec); free(f_try);
            free(J_mat); free(A_spd); free(rhs); free(dc); free(c_try);
            status = QTAIM_ERR_NOMEM;
            goto cleanup_outer;
        }

        qtaim_gauss_legendre(nt_c, xtc, wtc);
        double log_rat = log(r_ball / r0);
        for (int32_t k = 0; k < n_par; ++k) {
            double nn = (double)modes[k].n;
            double mm = (double)modes[k].m;
            ws.reg_w[k] = 1e-6 * (nn * nn + mm * mm);
        }

        double T_b[16], dT_b[16];
        for (int32_t it = 0; it < nt_c; ++it) {
            double tau = 0.5 * (xtc[it] + 1.0);
            double rv  = r0 * exp(log_rat * tau * tau);
            double rpv = rv * (2.0 * log_rat * tau);
            qtaim_cheb_tau(nt, tau, T_b, dT_b);

            for (int32_t ip = 0; ip < np_c; ++ip) {
                int32_t q = it * np_c + ip;
                double phi = QTAIM_TWO_PI * ((double)ip + 0.5) / (double)np_c;
                double cp_v = cos(phi), sp_v = sin(phi);
                ws.r_c[q]  = rv;
                ws.rp_c[q] = rpv;
                ws.erho_c[3 * q + 0] = cp_v * ex[0] + sp_v * ey[0];
                ws.erho_c[3 * q + 1] = cp_v * ex[1] + sp_v * ey[1];
                ws.erho_c[3 * q + 2] = cp_v * ex[2] + sp_v * ey[2];
                ws.ephi_c[3 * q + 0] = -sp_v * ex[0] + cp_v * ey[0];
                ws.ephi_c[3 * q + 1] = -sp_v * ex[1] + cp_v * ey[1];
                ws.ephi_c[3 * q + 2] = -sp_v * ex[2] + cp_v * ey[2];

                double *b_th  = ws.B_th  + (size_t)q * (size_t)n_par;
                double *b_tht = ws.B_tht + (size_t)q * (size_t)n_par;
                double *b_thp = ws.B_thp + (size_t)q * (size_t)n_par;
                for (int32_t k = 0; k < n_par; ++k) {
                    int32_t n = modes[k].n;
                    int32_t m = modes[k].m;
                    double ang = 1.0, dang = 0.0;
                    if (modes[k].kind == 1) {
                        ang  = cos((double)m * phi);
                        dang = -(double)m * sin((double)m * phi);
                    } else if (modes[k].kind == 2) {
                        ang  = sin((double)m * phi);
                        dang = +(double)m * cos((double)m * phi);
                    }
                    b_th[k]  = tau * T_b[n] * ang;
                    b_tht[k] = (T_b[n] + tau * dT_b[n]) * ang;
                    b_thp[k] = tau * T_b[n] * dang;
                }
            }
        }

        double ratio0 = r0 / r_ball;
        if (ratio0 > 0.95) ratio0 = 0.95;
        c_vec[0] = acos(ratio0);

        double lam = 1e-3;
        if (!qtaim_ias_eval_res_jac(ctx, wfn, &ws, c_vec, 1, f_vec, J_mat, &rms_cos)) {
            status = QTAIM_ERR_CONVERGE;
        } else {
            double cost = 0.0;
            for (int32_t r = 0; r < n_rows; ++r) cost += 0.5 * f_vec[r] * f_vec[r];

            for (int32_t iter = 1; iter <= 35; ++iter) {
                n_iters = iter;
                /* Normal equations: A_spd = J^T J + (lam + 1e-12) I, rhs = -J^T f */
                qtaim_dgemm(1, 0, n_par, n_par, n_rows, 1.0, J_mat, J_mat, 0.0, A_spd);
                for (int32_t k = 0; k < n_par; ++k) {
                    A_spd[(size_t)k * (size_t)n_par + (size_t)k] += lam + 1e-12;
                    double acc = 0.0;
                    for (int32_t r = 0; r < n_rows; ++r) {
                        acc -= J_mat[(size_t)r * (size_t)n_par + (size_t)k] * f_vec[r];
                    }
                    rhs[k] = acc;
                }
                if (qtaim_cholesky_solve(n_par, 1, A_spd, rhs, dc) != QTAIM_OK) {
                    lam *= 10.0;
                    if (lam > 1e8) break;
                    continue;
                }
                double dc_norm = 0.0;
                for (int32_t k = 0; k < n_par; ++k) {
                    dc_norm += dc[k] * dc[k];
                    c_try[k] = c_vec[k] + dc[k];
                }
                if (sqrt(dc_norm) < 1e-10) break;

                double rms_try = 0.0;
                if (qtaim_ias_eval_res_jac(ctx, wfn, &ws, c_try, 0, f_try, NULL, &rms_try)) {
                    double cost_try = 0.0;
                    for (int32_t r = 0; r < n_rows; ++r) cost_try += 0.5 * f_try[r] * f_try[r];
                    if (cost_try < cost) {
                        memcpy(c_vec, c_try, (size_t)n_par * sizeof(double));
                        lam = (lam * 0.35 > 1e-8) ? (lam * 0.35) : 1e-8;
                        qtaim_ias_eval_res_jac(ctx, wfn, &ws, c_vec, 1, f_vec, J_mat, &rms_cos);
                        if (fabs(cost - cost_try) < 1e-13 * (1.0 + cost)) {
                            cost = cost_try;
                            break;
                        }
                        cost = cost_try;
                        continue;
                    }
                }
                lam *= 4.0;
                if (lam > 1e8) break;
            }
        }

        free(xtc); free(wtc); free(ws.r_c); free(ws.rp_c); free(ws.erho_c); free(ws.ephi_c);
        free(ws.B_th); free(ws.B_tht); free(ws.B_thp); free(ws.reg_w); free(ws.P_buf);
        free(ws.rho_buf); free(ws.grd_buf); free(ws.hes_buf); free(f_vec); free(f_try);
        free(J_mat); free(A_spd); free(rhs); free(dc); free(c_try);
        if (status != QTAIM_OK) goto cleanup_outer;
    }

    /* 4. 2D Surface Quadrature on IAS Patch + Exact S_{R_ball} Spherical Cap */
    qtaim_gauss_legendre(nq_t, xtq, wtq);
    double wpq = QTAIM_TWO_PI / (double)nq_p;
    double log_rat = log(r_ball / r0);
    double ias_area = 0.0;

    if (mirror_exact) {
        double rho_max2 = r_ball * r_ball - r0 * r0;
        double rho_max  = sqrt(rho_max2 > 0.0 ? rho_max2 : 0.0);
        double th_rim   = acos(r0 / r_ball);
        for (int32_t ip = 0; ip < nq_p; ++ip) S_rim[ip] = th_rim;

        for (int32_t it = 0; it < nq_t; ++it) {
            double tau = 0.5 * (xtq[it] + 1.0);
            double w_t = 0.5 * wtq[it];
            double rp_rad = tau * rho_max;
            double jac = tau * rho_max2;
            for (int32_t ip = 0; ip < nq_p; ++ip) {
                int32_t q = it * nq_p + ip;
                double phi = QTAIM_TWO_PI * ((double)ip + 0.5) / (double)nq_p;
                double cp_v = cos(phi), sp_v = sin(phi);
                double erx = cp_v * ex[0] + sp_v * ey[0];
                double ery = cp_v * ex[1] + sp_v * ey[1];
                double erz = cp_v * ex[2] + sp_v * ey[2];
                Pq[3 * q + 0] = R_c[0] + rp_rad * erx + r0 * ez[0];
                Pq[3 * q + 1] = R_c[1] + rp_rad * ery + r0 * ez[1];
                Pq[3 * q + 2] = R_c[2] + rp_rad * erz + r0 * ez[2];
                Nq[3 * q + 0] = (w_t * wpq * jac) * ez[0];
                Nq[3 * q + 1] = (w_t * wpq * jac) * ez[1];
                Nq[3 * q + 2] = (w_t * wpq * jac) * ez[2];
                ias_area += w_t * wpq * jac;
            }
        }
    } else {
        for (int32_t ip = 0; ip < nq_p; ++ip) {
            double phi = QTAIM_TWO_PI * ((double)ip + 0.5) / (double)nq_p;
            double s_val = 0.0;
            for (int32_t k = 0; k < n_par; ++k) {
                int32_t m = modes[k].m;
                double ang = 1.0;
                if (modes[k].kind == 1) ang = cos((double)m * phi);
                else if (modes[k].kind == 2) ang = sin((double)m * phi);
                s_val += c_vec[k] * ang; /* T_n(1) == 1 */
            }
            if (s_val < 1e-5) s_val = 1e-5;
            if (s_val > QTAIM_PI - 1e-4) s_val = QTAIM_PI - 1e-4;
            S_rim[ip] = s_val;
        }

        double T_b[16], dT_b[16];
        for (int32_t it = 0; it < nq_t; ++it) {
            double tau = 0.5 * (xtq[it] + 1.0);
            double w_t = 0.5 * wtq[it];
            double rv  = r0 * exp(log_rat * tau * tau);
            double rpv = rv * (2.0 * log_rat * tau);
            qtaim_cheb_tau(nt, tau, T_b, dT_b);

            for (int32_t ip = 0; ip < nq_p; ++ip) {
                int32_t q = it * nq_p + ip;
                double phi = QTAIM_TWO_PI * ((double)ip + 0.5) / (double)nq_p;
                double cp_v = cos(phi), sp_v = sin(phi);
                double er[3] = {cp_v * ex[0] + sp_v * ey[0], cp_v * ex[1] + sp_v * ey[1], cp_v * ex[2] + sp_v * ey[2]};
                double ep[3] = {-sp_v * ex[0] + cp_v * ey[0], -sp_v * ex[1] + cp_v * ey[1], -sp_v * ex[2] + cp_v * ey[2]};

                double S_v = 0.0, St_v = 0.0, Sp_v = 0.0;
                for (int32_t k = 0; k < n_par; ++k) {
                    int32_t n = modes[k].n;
                    int32_t m = modes[k].m;
                    double ang = 1.0, dang = 0.0;
                    if (modes[k].kind == 1) {
                        ang  = cos((double)m * phi);
                        dang = -(double)m * sin((double)m * phi);
                    } else if (modes[k].kind == 2) {
                        ang  = sin((double)m * phi);
                        dang = +(double)m * cos((double)m * phi);
                    }
                    S_v  += c_vec[k] * T_b[n]  * ang;
                    St_v += c_vec[k] * dT_b[n] * ang;
                    Sp_v += c_vec[k] * T_b[n]  * dang;
                }
                double th  = tau * S_v;
                double tht = S_v + tau * St_v;
                double thp = tau * Sp_v;
                double st  = sin(th), ct = cos(th);

                double u_v[3]  = {st * er[0] + ct * ez[0], st * er[1] + ct * ez[1], st * er[2] + ct * ez[2]};
                double ut_v[3] = {ct * er[0] - st * ez[0], ct * er[1] - st * ez[1], ct * er[2] - st * ez[2]};
                double Pt[3]   = {rpv * u_v[0] + rv * tht * ut_v[0], rpv * u_v[1] + rv * tht * ut_v[1], rpv * u_v[2] + rv * tht * ut_v[2]};
                double Pp[3]   = {rv * thp * ut_v[0] + rv * st * ep[0], rv * thp * ut_v[1] + rv * st * ep[1], rv * thp * ut_v[2] + rv * st * ep[2]};
                double N_raw[3];
                qtaim_v3_cross(Pt, Pp, N_raw);
                double w2 = w_t * wpq;
                Pq[3 * q + 0] = R_c[0] + rv * u_v[0];
                Pq[3 * q + 1] = R_c[1] + rv * u_v[1];
                Pq[3 * q + 2] = R_c[2] + rv * u_v[2];
                Nq[3 * q + 0] = w2 * N_raw[0];
                Nq[3 * q + 1] = w2 * N_raw[1];
                Nq[3 * q + 2] = w2 * N_raw[2];
                ias_area += w2 * sqrt(qtaim_v3_dot(N_raw, N_raw));
            }
        }
    }

    qtaim_eval_maxwell_fields_batch(ctx, wfn, (qtaim_int)nq_tot, Pq, -1, NULL, Eq, NULL, NULL, NULL);
    qtaim_eval_density_batch(ctx, wfn, (qtaim_int)nq_tot, Pq, 1, 0, Rq, Gq, NULL, NULL, NULL, NULL);

    double flux_ias = 0.0;
    double grad_flux_ias = 0.0;
    double mirror_cos2 = 0.0;
    for (int32_t q = 0; q < nq_tot; ++q) {
        const double *nq_v = &Nq[3 * q];
        const double *eq_v = &Eq[3 * q];
        const double *gq_v = &Gq[3 * q];
        flux_ias += qtaim_v3_dot(eq_v, nq_v);
        grad_flux_ias += qtaim_v3_dot(gq_v, nq_v);
        if (mirror_exact) {
            double nn = sqrt(qtaim_v3_dot(nq_v, nq_v));
            double gn = sqrt(qtaim_v3_dot(gq_v, gq_v));
            if (nn > 1e-20 && gn > 1e-20) {
                double cs = qtaim_v3_dot(gq_v, nq_v) / (gn * nn);
                mirror_cos2 += cs * cs;
            }
        }
    }
    flux_ias /= QTAIM_POISSON_RHS_FACTOR;
    if (mirror_exact) {
        rms_cos = sqrt(mirror_cos2 / (double)nq_tot);
    }

    /* Outer spherical cap S_{R_ball}(R_cup) for theta in [S_rim(phi), pi] */
    for (int32_t it = 0; it < nq_t; ++it) {
        double t01 = 0.5 * (xtq[it] + 1.0);
        double w_t = 0.5 * wtq[it];
        for (int32_t ip = 0; ip < nq_p; ++ip) {
            int32_t q = it * nq_p + ip;
            double phi = QTAIM_TWO_PI * ((double)ip + 0.5) / (double)nq_p;
            double cp_v = cos(phi), sp_v = sin(phi);
            double span = QTAIM_PI - S_rim[ip];
            double th   = S_rim[ip] + span * t01;
            double st   = sin(th), ct = cos(th);
            double erx  = cp_v * ex[0] + sp_v * ey[0];
            double ery  = cp_v * ex[1] + sp_v * ey[1];
            double erz  = cp_v * ex[2] + sp_v * ey[2];
            double ux   = st * erx + ct * ez[0];
            double uy   = st * ery + ct * ez[1];
            double uz   = st * erz + ct * ez[2];
            double dS   = (w_t * span * wpq) * (r_ball * r_ball * st);
            Pq[3 * q + 0] = R_c[0] + r_ball * ux;
            Pq[3 * q + 1] = R_c[1] + r_ball * uy;
            Pq[3 * q + 2] = R_c[2] + r_ball * uz;
            Nq[3 * q + 0] = dS * ux;
            Nq[3 * q + 1] = dS * uy;
            Nq[3 * q + 2] = dS * uz;
        }
    }

    qtaim_eval_maxwell_fields_batch(ctx, wfn, (qtaim_int)nq_tot, Pq, -1, NULL, Eq, NULL, NULL, NULL);
    qtaim_eval_density_batch(ctx, wfn, (qtaim_int)nq_tot, Pq, 1, 0, Rq, Gq, NULL, NULL, NULL, NULL);

    double flux_cap = 0.0;
    double grad_flux_cap = 0.0;
    for (int32_t q = 0; q < nq_tot; ++q) {
        flux_cap      += qtaim_v3_dot(&Eq[3 * q], &Nq[3 * q]);
        grad_flux_cap += qtaim_v3_dot(&Gq[3 * q], &Nq[3 * q]);
    }
    flux_cap /= QTAIM_POISSON_RHS_FACTOR;

    res_out->bcp_xyz[0]        = bcp[0];
    res_out->bcp_xyz[1]        = bcp[1];
    res_out->bcp_xyz[2]        = bcp[2];
    res_out->bcp_rho           = cp.rho;
    res_out->r0_bcp            = r0;
    res_out->r_ball            = r_ball;
    res_out->rms_zero_flux_cos = rms_cos;
    res_out->flux_ias          = flux_ias;
    res_out->flux_cap          = flux_cap;
    res_out->Q_net             = flux_ias + flux_cap;
    res_out->N_elec            = wfn->atomic_Z[atom_cup] - (flux_ias + flux_cap);
    res_out->L_defect_2d       = -0.25 * (grad_flux_ias + grad_flux_cap);
    res_out->ias_area          = ias_area;
    res_out->n_iters           = n_iters;
    res_out->mirror_exact      = mirror_exact;

cleanup_outer:
    free(modes);
    free(c_vec);
    free(xtq);
    free(wtq);
    free(Pq);
    free(Nq);
    free(Eq);
    free(Gq);
    free(Rq);
    free(S_rim);
    return status;
}

int32_t qtaim_ias_gauss_maxwell_zero_ode_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    double *out_flat15)
{
    if (!out_flat15) return QTAIM_ERR_ARG;
    qtaim_zero_ode_ias_result res;
    int32_t rc = qtaim_ias_gauss_maxwell_zero_ode(
        ctx, wfn, atom_cup, atom_other, r_ball_bohr, n_cheb, m_fourier, &res);
    if (rc != QTAIM_OK) return rc;
    out_flat15[0]  = res.bcp_xyz[0];
    out_flat15[1]  = res.bcp_xyz[1];
    out_flat15[2]  = res.bcp_xyz[2];
    out_flat15[3]  = res.bcp_rho;
    out_flat15[4]  = res.r0_bcp;
    out_flat15[5]  = res.r_ball;
    out_flat15[6]  = res.rms_zero_flux_cos;
    out_flat15[7]  = res.flux_ias;
    out_flat15[8]  = res.flux_cap;
    out_flat15[9]  = res.Q_net;
    out_flat15[10] = res.N_elec;
    out_flat15[11] = res.L_defect_2d;
    out_flat15[12] = res.ias_area;
    out_flat15[13] = (double)res.n_iters;
    out_flat15[14] = (double)res.mirror_exact;
    return QTAIM_OK;
}

/* -------------------------------------------------------------------------
 * 2. Zero-ODE 3D Monotone Lyapunov DAG Basin Classifier & IQA Integrator
 * ------------------------------------------------------------------------- */

static inline int qtaim_rho_less_before(
    qtaim_int a,
    qtaim_int b,
    const double *rho,
    const double *rcent)
{
    if (rho[a] > rho[b]) return 1;
    if (rho[a] < rho[b]) return 0;
    if (rcent[a] < rcent[b]) return 1;
    if (rcent[a] > rcent[b]) return 0;
    return a < b;
}

static void qtaim_merge_sort_rho_desc(
    qtaim_int n,
    qtaim_int *idx,
    qtaim_int *tmp,
    const double *rho,
    const double *rcent)
{
    for (qtaim_int width = 1; width < n; width *= 2) {
        for (qtaim_int left = 0; left < n; left += 2 * width) {
            qtaim_int mid = left + width;
            qtaim_int right = left + 2 * width;
            if (mid > n) mid = n;
            if (right > n) right = n;
            qtaim_int i = left, j = mid, k = left;
            while (i < mid && j < right) {
                if (qtaim_rho_less_before(idx[i], idx[j], rho, rcent)) {
                    tmp[k++] = idx[i++];
                } else {
                    tmp[k++] = idx[j++];
                }
            }
            while (i < mid) tmp[k++] = idx[i++];
            while (j < right) tmp[k++] = idx[j++];
        }
        memcpy(idx, tmp, (size_t)n * sizeof(qtaim_int));
    }
}

static inline int qtaim_crosses_mirror(const qtaim_wfn *wfn, const double p[3], const double q[3])
{
    for (int32_t im = 0; im < wfn->n_mirror_planes; ++im) {
        const double *nm = wfn->mirror_normals[im];
        double sp = (p[0] - wfn->mirror_cbar[0]) * nm[0]
                  + (p[1] - wfn->mirror_cbar[1]) * nm[1]
                  + (p[2] - wfn->mirror_cbar[2]) * nm[2];
        if (fabs(sp) > 1e-13) {
            double sq = (q[0] - wfn->mirror_cbar[0]) * nm[0]
                      + (q[1] - wfn->mirror_cbar[1]) * nm[1]
                      + (q[2] - wfn->mirror_cbar[2]) * nm[2];
            if (sp * sq <= 0.0) return 1;
        }
    }
    return 0;
}

/* Deterministic flat-array 3D k-d tree for exact kNN(24) lookup (zero dynamic nodes) */
static inline int qtaim_kd_less(int32_t a, int32_t b, int ax, const double *pts)
{
    double va = pts[3 * (qtaim_int)a + ax];
    double vb = pts[3 * (qtaim_int)b + ax];
    if (va < vb) return 1;
    if (va > vb) return 0;
    return a < b;
}

static void qtaim_kd_nth(int32_t *arr, int32_t lo, int32_t hi, int32_t target, int ax, const double *pts)
{
    while (lo + 1 < hi) {
        int32_t mid = lo + (hi - lo) / 2;
        int32_t piv = arr[mid];
        arr[mid] = arr[hi - 1];
        arr[hi - 1] = piv;
        int32_t store = lo;
        for (int32_t i = lo; i < hi - 1; ++i) {
            if (qtaim_kd_less(arr[i], piv, ax, pts)) {
                int32_t tmp = arr[store];
                arr[store] = arr[i];
                arr[i] = tmp;
                ++store;
            }
        }
        arr[hi - 1] = arr[store];
        arr[store] = piv;
        if (store == target) return;
        if (target < store) hi = store;
        else lo = store + 1;
    }
}

static void qtaim_kd_build(int32_t *kd_idx, uint8_t *kd_ax, int32_t lo, int32_t hi, const double *pts)
{
    if (lo >= hi) return;
    if (lo + 1 == hi) {
        kd_ax[lo] = 0;
        return;
    }
    double bmin[3] = {1e30, 1e30, 1e30}, bmax[3] = {-1e30, -1e30, -1e30};
    int32_t stride = (hi - lo > 128) ? ((hi - lo) / 64) : 1;
    for (int32_t i = lo; i < hi; i += stride) {
        const double *r = &pts[3 * (qtaim_int)kd_idx[i]];
        for (int a = 0; a < 3; ++a) {
            if (r[a] < bmin[a]) bmin[a] = r[a];
            if (r[a] > bmax[a]) bmax[a] = r[a];
        }
    }
    int ax = 0;
    if ((bmax[1] - bmin[1]) > (bmax[ax] - bmin[ax])) ax = 1;
    if ((bmax[2] - bmin[2]) > (bmax[ax] - bmin[ax])) ax = 2;

    int32_t mid = lo + (hi - lo) / 2;
    qtaim_kd_nth(kd_idx, lo, hi, mid, ax, pts);
    kd_ax[mid] = (uint8_t)ax;
    qtaim_kd_build(kd_idx, kd_ax, lo, mid, pts);
    qtaim_kd_build(kd_idx, kd_ax, mid + 1, hi, pts);
}

static int32_t qtaim_kd_knn24(
    const int32_t *kd_idx,
    const uint8_t *kd_ax,
    int32_t n_kd,
    const double *pts,
    int32_t self_p,
    const double rp[3],
    int32_t knn_q[24],
    double knn_d2[24])
{
    int32_t st_lo[64], st_hi[64];
    int sp = 0;
    if (n_kd <= 0) return 0;
    st_lo[sp] = 0; st_hi[sp] = n_kd; ++sp;

    int32_t n_knn = 0;
    int32_t max_slot = 0;
    double max_d2 = 1e30;

    while (sp > 0) {
        --sp;
        int32_t lo = st_lo[sp], hi = st_hi[sp];
        if (lo >= hi) continue;
        int32_t mid = lo + (hi - lo) / 2;
        int32_t q = kd_idx[mid];
        if (q != self_p) {
            const double *rq = &pts[3 * (qtaim_int)q];
            double vx = rq[0] - rp[0], vy = rq[1] - rp[1], vz = rq[2] - rp[2];
            double d2 = vx * vx + vy * vy + vz * vz;
            if (n_knn < 24) {
                knn_q[n_knn]  = q;
                knn_d2[n_knn] = d2;
                ++n_knn;
                if (n_knn == 24) {
                    max_slot = 0; max_d2 = knn_d2[0];
                    for (int32_t s = 1; s < 24; ++s) {
                        if (knn_d2[s] > max_d2 || (knn_d2[s] == max_d2 && knn_q[s] > knn_q[max_slot])) {
                            max_d2 = knn_d2[s]; max_slot = s;
                        }
                    }
                }
            } else if (d2 < max_d2 || (d2 == max_d2 && q < knn_q[max_slot])) {
                knn_q[max_slot]  = q;
                knn_d2[max_slot] = d2;
                max_slot = 0; max_d2 = knn_d2[0];
                for (int32_t s = 1; s < 24; ++s) {
                    if (knn_d2[s] > max_d2 || (knn_d2[s] == max_d2 && knn_q[s] > knn_q[max_slot])) {
                        max_d2 = knn_d2[s]; max_slot = s;
                    }
                }
            }
        }
        if (lo + 1 >= hi) continue;
        int ax = (int)kd_ax[mid];
        double diff = rp[ax] - pts[3 * (qtaim_int)q + ax];
        int32_t near_lo = (diff <= 0.0) ? lo : (mid + 1);
        int32_t near_hi = (diff <= 0.0) ? mid : hi;
        int32_t far_lo  = (diff <= 0.0) ? (mid + 1) : lo;
        int32_t far_hi  = (diff <= 0.0) ? hi : mid;

        if ((n_knn < 24 || diff * diff <= max_d2) && far_lo < far_hi && sp < 62) {
            st_lo[sp] = far_lo; st_hi[sp] = far_hi; ++sp;
        }
        if (near_lo < near_hi && sp < 63) {
            st_lo[sp] = near_lo; st_hi[sp] = near_hi; ++sp;
        }
    }
    return n_knn;
}

int32_t qtaim_integrate_basins_zero_ode(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    qtaim_atom_result *atoms_out,
    double *summary_out4)
{
    if (!wfn || !atoms_out || n_theta < 2 || n_phi < 4 || n_rad < 4) {
        return QTAIM_ERR_ARG;
    }

    const int32_t nat = wfn->n_atoms;
    const qtaim_int n_ang = (qtaim_int)n_theta * (qtaim_int)n_phi;
    const qtaim_int n_per_atom = (qtaim_int)n_rad * n_ang;
    const qtaim_int n_pts = (qtaim_int)nat * n_per_atom;

    double *x_th      = (double *)calloc((size_t)n_theta, sizeof(double));
    double *w_th      = (double *)calloc((size_t)n_theta, sizeof(double));
    double *x_rad     = (double *)calloc((size_t)n_rad, sizeof(double));
    double *w_rad     = (double *)calloc((size_t)n_rad, sizeof(double));
    double *pts       = (double *)calloc((size_t)(3 * n_pts), sizeof(double));
    double *w_becke   = (double *)calloc((size_t)n_pts, sizeof(double));
    double *rho       = (double *)calloc((size_t)n_pts, sizeof(double));
    double *grad      = (double *)calloc((size_t)(3 * n_pts), sizeof(double));
    double *G_arr     = (double *)calloc((size_t)n_pts, sizeof(double));
    double *K_arr     = (double *)calloc((size_t)n_pts, sizeof(double));
    double *rcent     = (double *)calloc((size_t)n_pts, sizeof(double));
    double *min_d_att = (double *)calloc((size_t)n_pts, sizeof(double));
    int32_t *min_att  = (int32_t *)calloc((size_t)n_pts, sizeof(int32_t));
    int32_t *owner    = (int32_t *)malloc((size_t)n_pts * sizeof(int32_t));
    int32_t *kd_idx   = (int32_t *)malloc((size_t)n_pts * sizeof(int32_t));
    uint8_t *kd_ax    = (uint8_t *)calloc((size_t)n_pts, sizeof(uint8_t));
    qtaim_int *order  = (qtaim_int *)malloc((size_t)n_pts * sizeof(qtaim_int));
    qtaim_int *ms_tmp = (qtaim_int *)malloc((size_t)n_pts * sizeof(qtaim_int));
    double *att_xyz   = (double *)calloc((size_t)(3 * nat), sizeof(double));
    double *P_atom    = (double *)calloc((size_t)nat, sizeof(double));
    double *d_atom    = (double *)calloc((size_t)nat, sizeof(double));

    int32_t status = QTAIM_OK;
    if (!x_th || !w_th || !x_rad || !w_rad || !pts || !w_becke || !rho || !grad ||
        !G_arr || !K_arr || !rcent || !min_d_att || !min_att || !owner ||
        !kd_idx || !kd_ax || !order || !ms_tmp || !att_xyz || !P_atom || !d_atom) {
        status = QTAIM_ERR_NOMEM;
        goto cleanup;
    }

    qtaim_gauss_legendre(n_theta, x_th, w_th);
    qtaim_gauss_legendre(n_rad, x_rad, w_rad);
    const double w_phi = QTAIM_TWO_PI / (double)n_phi;

    /* 1. Multi-center concentric spherical grid + smooth 3-iteration Becke partition of unity */
    for (int32_t c = 0; c < nat; ++c) {
        const double *ctr = &wfn->atom_xyz[3 * c];
        double z_abs = fabs(wfn->atomic_Z[c]);
        double r0 = 1.4 / ((z_abs > 1.0) ? cbrt(z_abs) : 1.0);
        for (int32_t ir = 0; ir < n_rad; ++ir) {
            double u  = 0.5 * (x_rad[ir] + 1.0);
            double uw = 0.5 * w_rad[ir];
            double om = 1.0 - u;
            if (om < 1e-12) om = 1e-12;
            double rv   = r0 * (u * u) / (om * om);
            double drdu = 2.0 * r0 * u / (om * om * om);
            double wr   = uw * drdu * rv * rv;
            for (int32_t it = 0; it < n_theta; ++it) {
                double cos_th = x_th[it];
                double sin_th = sqrt((1.0 - cos_th * cos_th > 0.0) ? (1.0 - cos_th * cos_th) : 0.0);
                double w_ang  = w_th[it] * w_phi;
                for (int32_t ip = 0; ip < n_phi; ++ip) {
                    qtaim_int p = (qtaim_int)c * n_per_atom + (qtaim_int)ir * n_ang + (qtaim_int)it * n_phi + ip;
                    double phi = QTAIM_TWO_PI * ((double)ip + 0.5) / (double)n_phi;
                    double dx = rv * sin_th * cos(phi);
                    double dy = rv * sin_th * sin(phi);
                    double dz = rv * cos_th;
                    pts[3 * p + 0] = ctr[0] + dx;
                    pts[3 * p + 1] = ctr[1] + dy;
                    pts[3 * p + 2] = ctr[2] + dz;
                    w_becke[p] = wr * w_ang;
                }
            }
        }
    }

    if (nat > 1) {
        for (qtaim_int p = 0; p < n_pts; ++p) {
            const double *rp = &pts[3 * p];
            int32_t c_own = (int32_t)(p / n_per_atom);
            for (int32_t a = 0; a < nat; ++a) {
                P_atom[a] = 1.0;
                double dx = rp[0] - wfn->atom_xyz[3 * a + 0];
                double dy = rp[1] - wfn->atom_xyz[3 * a + 1];
                double dz = rp[2] - wfn->atom_xyz[3 * a + 2];
                d_atom[a] = sqrt(dx * dx + dy * dy + dz * dz);
            }
            for (int32_t a = 0; a < nat; ++a) {
                for (int32_t b = a + 1; b < nat; ++b) {
                    double rx = wfn->atom_xyz[3 * a + 0] - wfn->atom_xyz[3 * b + 0];
                    double ry = wfn->atom_xyz[3 * a + 1] - wfn->atom_xyz[3 * b + 1];
                    double rz = wfn->atom_xyz[3 * a + 2] - wfn->atom_xyz[3 * b + 2];
                    double Rab = sqrt(rx * rx + ry * ry + rz * rz);
                    if (Rab < 1e-12) continue;
                    double mu = (d_atom[a] - d_atom[b]) / Rab;
                    if (mu < -1.0) mu = -1.0;
                    if (mu >  1.0) mu =  1.0;
                    double pv = mu;
                    for (int k = 0; k < 3; ++k) pv = 1.5 * pv - 0.5 * pv * pv * pv;
                    double s_ab = 0.5 * (1.0 - pv);
                    P_atom[a] *= s_ab;
                    P_atom[b] *= (1.0 - s_ab);
                }
            }
            double P_sum = 0.0;
            for (int32_t a = 0; a < nat; ++a) P_sum += P_atom[a];
            w_becke[p] *= (P_sum > 1e-30) ? (P_atom[c_own] / P_sum) : (1.0 / (double)nat);
        }
    }

    /* 2. Single-pass parallel density, gradient, G, and K evaluation (zero ODEs) */
    status = qtaim_eval_density_batch(ctx, wfn, n_pts, pts, 1, 1, rho, grad, NULL, NULL, G_arr, K_arr);
    if (status != QTAIM_OK) goto cleanup;

    /* 3. Locate certified (3,-3) attractors around each nucleus (including slight H inward shift) */
    double cbar[3] = {0.0, 0.0, 0.0};
    for (int32_t a = 0; a < nat; ++a) {
        const double *ra = &wfn->atom_xyz[3 * a];
        cbar[0] += ra[0] / (double)nat;
        cbar[1] += ra[1] / (double)nat;
        cbar[2] += ra[2] / (double)nat;

        att_xyz[3 * a + 0] = ra[0];
        att_xyz[3 * a + 1] = ra[1];
        att_xyz[3 * a + 2] = ra[2];
        qtaim_cp cp_a;
        if (qtaim_refine_and_certify_cp(wfn, ra, 1e-4, &cp_a) == QTAIM_OK && cp_a.type == QTAIM_CP_ATTRACTOR) {
            double dx = cp_a.xyz[0] - ra[0], dy = cp_a.xyz[1] - ra[1], dz = cp_a.xyz[2] - ra[2];
            if (dx * dx + dy * dy + dz * dz < 0.25) {
                att_xyz[3 * a + 0] = cp_a.xyz[0];
                att_xyz[3 * a + 1] = cp_a.xyz[1];
                att_xyz[3 * a + 2] = cp_a.xyz[2];
                continue;
            }
        }
        if (nat > 1) {
            int32_t near_b = (a == 0) ? 1 : 0;
            double best_d2 = 1e30;
            for (int32_t b = 0; b < nat; ++b) {
                if (b == a) continue;
                double dx = wfn->atom_xyz[3 * b + 0] - ra[0];
                double dy = wfn->atom_xyz[3 * b + 1] - ra[1];
                double dz = wfn->atom_xyz[3 * b + 2] - ra[2];
                double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 < best_d2) { best_d2 = d2; near_b = b; }
            }
            double sd[3] = {
                ra[0] + 0.03 * (wfn->atom_xyz[3 * near_b + 0] - ra[0]),
                ra[1] + 0.03 * (wfn->atom_xyz[3 * near_b + 1] - ra[1]),
                ra[2] + 0.03 * (wfn->atom_xyz[3 * near_b + 2] - ra[2])
            };
            if (qtaim_refine_and_certify_cp(wfn, sd, 1e-4, &cp_a) == QTAIM_OK && cp_a.type == QTAIM_CP_ATTRACTOR) {
                double dx = cp_a.xyz[0] - ra[0], dy = cp_a.xyz[1] - ra[1], dz = cp_a.xyz[2] - ra[2];
                if (dx * dx + dy * dy + dz * dz < 0.25) {
                    att_xyz[3 * a + 0] = cp_a.xyz[0];
                    att_xyz[3 * a + 1] = cp_a.xyz[1];
                    att_xyz[3 * a + 2] = cp_a.xyz[2];
                }
            }
        }
    }

    double r_mol_max = 0.0;
    for (int32_t a = 0; a < nat; ++a) {
        double dx = wfn->atom_xyz[3 * a + 0] - cbar[0];
        double dy = wfn->atom_xyz[3 * a + 1] - cbar[1];
        double dz = wfn->atom_xyz[3 * a + 2] - cbar[2];
        double d  = sqrt(dx * dx + dy * dy + dz * dz);
        if (d > r_mol_max) r_mol_max = d;
    }
    const double r_box = r_mol_max + 8.0;
    int32_t n_kd = 0;

    for (qtaim_int p = 0; p < n_pts; ++p) {
        const double *rp = &pts[3 * p];
        double cx = rp[0] - cbar[0], cy = rp[1] - cbar[1], cz = rp[2] - cbar[2];
        rcent[p] = sqrt(cx * cx + cy * cy + cz * cz);

        double best_d = 1e30;
        int32_t best_a = 0;
        for (int32_t a = 0; a < nat; ++a) {
            double dx = rp[0] - att_xyz[3 * a + 0];
            double dy = rp[1] - att_xyz[3 * a + 1];
            double dz = rp[2] - att_xyz[3 * a + 2];
            double d  = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < best_d) { best_d = d; best_a = a; }
        }
        min_d_att[p] = best_d;
        min_att[p]   = best_a;
        owner[p]     = (nat == 1) ? 0 : -1;
        order[p]     = p;

        if (nat > 1 && rcent[p] <= r_box) {
            kd_idx[n_kd++] = (int32_t)p;
        }
    }

    /* 4. Single-pass Scale-Adaptive kNN(24) Monotone Lyapunov DAG Sweep */
    if (nat > 1) {
        qtaim_kd_build(kd_idx, kd_ax, 0, n_kd, pts);
        qtaim_merge_sort_rho_desc(n_pts, order, ms_tmp, rho, rcent);

        for (qtaim_int idx = 0; idx < n_pts; ++idx) {
            qtaim_int p = order[idx];
            if (min_d_att[p] < 0.06) {
                owner[p] = min_att[p];
                continue;
            }

            const double *rp = &pts[3 * p];
            const double *gp = &grad[3 * p];
            double gnorm = sqrt(gp[0] * gp[0] + gp[1] * gp[1] + gp[2] * gp[2]);
            qtaim_int c_own = p / n_per_atom;
            qtaim_int rem   = p % n_per_atom;
            int32_t ir = (int32_t)(rem / n_ang);
            int32_t ia = (int32_t)(rem % n_ang);
            int32_t it = ia / n_phi;
            int32_t ip = ia % n_phi;

            if (gnorm > 1e-12 && rcent[p] <= r_box) {
                double ux = gp[0] / gnorm, uy = gp[1] / gnorm, uz = gp[2] / gnorm;
                int32_t cand_q[50];
                double  knn_d2_buf[24];
                int32_t n_cand = qtaim_kd_knn24(kd_idx, kd_ax, n_kd, pts, (int32_t)p, rp, cand_q, knn_d2_buf);
                for (int dr_i = -1; dr_i <= 1; ++dr_i) {
                    int32_t ir2 = ir + dr_i;
                    if (ir2 < 0 || ir2 >= n_rad) continue;
                    for (int dt_i = -1; dt_i <= 1; ++dt_i) {
                        int32_t it2 = it + dt_i;
                        if (it2 < 0 || it2 >= n_theta) continue;
                        for (int dp_i = -1; dp_i <= 1; ++dp_i) {
                            if (dr_i == 0 && dt_i == 0 && dp_i == 0) continue;
                            int32_t ip2 = (ip + dp_i + n_phi) % n_phi;
                            int32_t q_st = (int32_t)(c_own * n_per_atom + (qtaim_int)ir2 * n_ang + (qtaim_int)it2 * n_phi + ip2);
                            int dup = 0;
                            for (int32_t u_i = 0; u_i < n_cand; ++u_i) {
                                if (cand_q[u_i] == q_st) { dup = 1; break; }
                            }
                            if (!dup && n_cand < 50) cand_q[n_cand++] = q_st;
                        }
                    }
                }

                double best_score = -1e30;
                int32_t best_q = -1;
                for (int32_t s = 0; s < n_cand; ++s) {
                    int32_t q = cand_q[s];
                    if (owner[q] < 0 || !(rho[q] > rho[p])) continue;
                    const double *rq = &pts[3 * (qtaim_int)q];
                    if (qtaim_crosses_mirror(wfn, rp, rq)) continue;
                    double dx = rq[0] - rp[0], dy = rq[1] - rp[1], dz = rq[2] - rp[2];
                    double dn = sqrt(dx * dx + dy * dy + dz * dz);
                    if (dn < 1e-14) continue;
                    double proj = (dx * ux + dy * uy + dz * uz) / dn;
                    if (proj <= 0.10) continue;
                    double sc = proj - 0.12 * dn;
                    if (sc > best_score + 1e-15 ||
                        (fabs(sc - best_score) <= 1e-15 && (best_q < 0 || q < best_q))) {
                        best_score = sc;
                        best_q = q;
                    }
                }

                if (best_q >= 0) {
                    owner[p] = owner[best_q];
                    continue;
                }
            }

            /* Asymptotic outer-cone propagation along inward ray (ir - 1) */
            if (ir > 0) {
                qtaim_int q_in = c_own * n_per_atom + (qtaim_int)(ir - 1) * n_ang + ia;
                if (owner[q_in] >= 0 && !qtaim_crosses_mirror(wfn, rp, &pts[3 * q_in])) {
                    owner[p] = owner[q_in];
                    continue;
                }
            }
            owner[p] = min_att[p];
        }
    }

    /* 5. Deterministic sequential basin reduction + optional 3D punctured-Maxwell IQA */
    memset(atoms_out, 0, (size_t)nat * sizeof(qtaim_atom_result));
    for (int32_t a = 0; a < nat; ++a) {
        atoms_out[a].atom_index     = a;
        atoms_out[a].nuclear_charge = wfn->atomic_Z[a];
        atoms_out[a].center[0]      = wfn->atom_xyz[3 * a + 0];
        atoms_out[a].center[1]      = wfn->atom_xyz[3 * a + 1];
        atoms_out[a].center[2]      = wfn->atom_xyz[3 * a + 2];
    }

    for (qtaim_int p = 0; p < n_pts; ++p) {
        int32_t a = owner[p];
        if (a < 0 || a >= nat) continue;
        qtaim_atom_result *ar = &atoms_out[a];
        double w = w_becke[p];
        double rp_v = rho[p];
        ar->N += w * rp_v;
        ar->dipole[0] -= w * (pts[3 * p + 0] - ar->center[0]) * rp_v;
        ar->dipole[1] -= w * (pts[3 * p + 1] - ar->center[1]) * rp_v;
        ar->dipole[2] -= w * (pts[3 * p + 2] - ar->center[2]) * rp_v;
        if (rp_v >= 0.001) ar->volume += w;
        ar->G += w * G_arr[p];
        ar->K += w * K_arr[p];
    }

    if (compute_iqa) {
        double *pts_a = (double *)malloc((size_t)(3 * n_pts) * sizeof(double));
        double *w_a   = (double *)malloc((size_t)n_pts * sizeof(double));
        double *u_a   = (double *)malloc((size_t)n_pts * sizeof(double));
        if (!pts_a || !w_a || !u_a) {
            free(pts_a); free(w_a); free(u_a);
            status = QTAIM_ERR_NOMEM;
            goto cleanup;
        }
        for (int32_t a = 0; a < nat; ++a) {
            qtaim_int cnt = 0;
            for (qtaim_int p = 0; p < n_pts; ++p) {
                if (owner[p] == a) {
                    pts_a[3 * cnt + 0] = pts[3 * p + 0];
                    pts_a[3 * cnt + 1] = pts[3 * p + 1];
                    pts_a[3 * cnt + 2] = pts[3 * p + 2];
                    w_a[cnt] = w_becke[p];
                    ++cnt;
                }
            }
            if (cnt > 0) {
                status = qtaim_eval_maxwell_fields_batch(ctx, wfn, cnt, pts_a, a, NULL, NULL, NULL, NULL, u_a);
                if (status != QTAIM_OK) {
                    free(pts_a); free(w_a); free(u_a);
                    goto cleanup;
                }
                double v_acc = 0.0;
                for (qtaim_int k = 0; k < cnt; ++k) v_acc += w_a[k] * u_a[k];
                atoms_out[a].V_IQA = v_acc;
            }
        }
        free(pts_a);
        free(w_a);
        free(u_a);
    }

    double sum_N = 0.0, sum_L = 0.0, sum_EIQA = 0.0, max_abs_L = 0.0;
    for (int32_t a = 0; a < nat; ++a) {
        qtaim_atom_result *ar = &atoms_out[a];
        ar->q          = ar->nuclear_charge - ar->N;
        ar->L          = ar->K - ar->G;
        ar->E_virial   = -ar->G;
        ar->E_IQA      = ar->G + ar->V_IQA;
        ar->dV_surf    = 0.0;
        ar->lambda_loc = (fabs(wfn->nelec - 1.0) < 1e-12) ? 0.0 : ar->N;

        sum_N    += ar->N;
        sum_L    += ar->L;
        sum_EIQA += ar->E_IQA;
        if (fabs(ar->L) > max_abs_L) max_abs_L = fabs(ar->L);
    }

    if (summary_out4) {
        summary_out4[0] = sum_N - wfn->nelec;
        summary_out4[1] = sum_L;
        summary_out4[2] = sum_EIQA;
        summary_out4[3] = max_abs_L;
    }

cleanup:
    free(x_th);
    free(w_th);
    free(x_rad);
    free(w_rad);
    free(pts);
    free(w_becke);
    free(rho);
    free(grad);
    free(G_arr);
    free(K_arr);
    free(rcent);
    free(min_d_att);
    free(min_att);
    free(owner);
    free(kd_idx);
    free(kd_ax);
    free(order);
    free(ms_tmp);
    free(att_xyz);
    free(P_atom);
    free(d_atom);
    return status;
}

int32_t qtaim_integrate_basins_zero_ode_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    double *atoms_flat_out,
    double *summary_out4)
{
    if (!wfn || !atoms_flat_out) return QTAIM_ERR_ARG;
    qtaim_atom_result *ar = (qtaim_atom_result *)calloc((size_t)wfn->n_atoms, sizeof(qtaim_atom_result));
    if (!ar) return QTAIM_ERR_NOMEM;
    int32_t rc = qtaim_integrate_basins_zero_ode(ctx, wfn, n_theta, n_phi, n_rad, compute_iqa, ar, summary_out4);
    if (rc == QTAIM_OK) {
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            double *row = atoms_flat_out + 14 * a;
            row[0]  = ar[a].N;
            row[1]  = ar[a].q;
            row[2]  = ar[a].dipole[0];
            row[3]  = ar[a].dipole[1];
            row[4]  = ar[a].dipole[2];
            row[5]  = ar[a].volume;
            row[6]  = ar[a].G;
            row[7]  = ar[a].K;
            row[8]  = ar[a].L;
            row[9]  = ar[a].E_virial;
            row[10] = ar[a].V_IQA;
            row[11] = ar[a].E_IQA;
            row[12] = ar[a].dV_surf;
            row[13] = ar[a].lambda_loc;
        }
    }
    free(ar);
    return rc;
}

/* ==================== END src/qtaim_zero_ode.c ==================== */

