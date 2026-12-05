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
#elif (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32) && !defined(__CYGWIN__) /* PE has no visibility */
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

#define QTAIM_NELEC_TOL      1e-3 /* electrons: two statements of one electron count */
#define QTAIM_INACTIVE_TOL   1e-5 /* occupation of an orbital outside the active space against 0 or 2 */
#define QTAIM_RDM2_TRACE_TOL 1e-6 /* relative; exported 2-RDMs meet N (N - 1) to 1e-10 or better */
#define QTAIM_SPIN_ANY    0 /* no spin label: both spins when doubly occupied */
#define QTAIM_SPIN_ALPHA  1
#define QTAIM_SPIN_BETA   2
#define QTAIM_OCC_TOL     1e-6 /* occupations this close to 0, 1 or 2 are integers (.wfn prints 7 decimals; DIRAC
                                  * natural orbitals carry 3e-7 of projection noise) */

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
    int32_t  pair_unavailable; /* 1: the data do not determine the pair density (QTAIM_XC_UNAVAILABLE) */
    uint8_t *no_spin;          /* nullable [n_no]: QTAIM_SPIN_ANY, _ALPHA or _BETA */
    int32_t  no_exchange;      /* 1: the occupations do not describe a determinant here, whatever they are */

    /* Cumulant modes & precompressed Hermite-Maxwell buffers (mode 0 = dm1_ao, 1..n_xc = cumulant) */
    int32_t  n_xc_modes;
    double  *xc_lambdas;
    double  *xc_ao_mats;
    int32_t  herm_dirty;
    int32_t  n_hcenters;
    qtaim_hermite_ctr *hcenters;
    double  *herm_coeffs;

    /* Interatomic mirror planes (r - mirror_cbar) . n_m = 0; none are recorded in 1.7.1 (n_mirror_planes = 0) */
    int32_t  n_mirror_planes;
    double   mirror_cbar[3];
    double   mirror_normals[16][3];
};

/* Angular momentum bounds of a primitive, lx + ly + lz. The density code (Hermite expansion of qtaim_md_1d_gen,
 * the R^0_{tuv} tables and the fields built on them) holds pairs up to total 12, so a primitive that carries density
 * is limited to QTAIM_MAX_ANGULAR_MOMENTUM in total, not merely in each of lx, ly, lz. The integral engine goes to
 * QTAIM_MAX_PRIM_L; raw primitives above the first bound may exist for it as long as no orbital or matrix of the
 * density touches them. */
#define QTAIM_MAX_PRIM_L 8

/* Gaussian exponents that the constructors accept: finite, positive and within a range that keeps pair sums, products
 * and the prefactors built from them finite. A NaN or negative exponent led out of bounds in the integral tables. */
#define QTAIM_MAX_SQUARE 46340 /* largest count whose square is a 32-bit integer */

#define QTAIM_ALPHA_MIN 1e-30
#define QTAIM_ALPHA_MAX 1e30

static inline int qtaim_alpha_ok(double alpha) { return alpha >= QTAIM_ALPHA_MIN && alpha <= QTAIM_ALPHA_MAX; }

static inline int qtaim_alphas_ok(const double *alpha, size_t n)
{
    for (size_t k = 0; k < n; ++k) {
        if (!qtaim_alpha_ok(alpha[k])) return 0;
    }
    return 1;
}

/* nuclear coordinates: finite and within this many bohr of the origin; the searches and rays do not return far beyond */
#define QTAIM_COORD_MAX 1e6

static inline int qtaim_coords_ok(const double *x, size_t n)
{
    for (size_t k = 0; k < n; ++k) {
        if (!(fabs(x[k]) <= QTAIM_COORD_MAX)) return 0;
    }
    return 1;
}

static inline int qtaim_all_finite(const double *v, size_t n)
{
    for (size_t k = 0; k < n; ++k) {
        if (!isfinite(v[k])) return 0;
    }
    return 1;
}

static inline int qtaim_ao_above_density_l(const qtaim_wfn *wfn, int32_t mu)
{
    for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
        const int32_t *l = wfn->terms[it].exp_xyz;
        if (l[0] + l[1] + l[2] > QTAIM_MAX_ANGULAR_MOMENTUM) return 1;
    }
    return 0;
}

/* an AO coefficient vector with weight on such a function */
static inline int qtaim_vector_above_density_l(const qtaim_wfn *wfn, const double *c)
{
    for (int32_t mu = 0; mu < wfn->nao; ++mu) {
        if (c[mu] != 0.0 && qtaim_ao_above_density_l(wfn, mu)) return 1;
    }
    return 0;
}

/* an AO matrix [nao * nao] with an element in the row or column of such a function */
static inline int qtaim_matrix_above_density_l(const qtaim_wfn *wfn, const double *m)
{
    size_t n = (size_t)wfn->nao;
    for (size_t mu = 0; mu < n; ++mu) {
        if (!qtaim_ao_above_density_l(wfn, (int32_t)mu)) continue;
        for (size_t nu = 0; nu < n; ++nu) {
            if (m[mu * n + nu] != 0.0 || m[nu * n + mu] != 0.0) return 1;
        }
    }
    return 0;
}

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
    /* the asymptotic form drops exp(-T) terms, which stays below 1e-13 relative from T = 62 only for m <= 13 */
    if (T >= ((m_max > 13) ? 120.0 : 62.0)) {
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
QTAIM_INTERNAL void    qtaim_wfn_mark_pair_unavailable(qtaim_wfn *wfn);
QTAIM_INTERNAL void    qtaim_parallel_for(const qtaim_ctx *ctx, qtaim_int n_items, qtaim_range_fn fn, void *arg);
QTAIM_INTERNAL void    qtaim_gauss_legendre(int n, double *x_out, double *w_out);

/* (3,-3) attractors near the nuclei and their capture radii: att_xyz[3 nat], att_cap[nat]; symmetrised only over the
 * mirror planes of the wavefunction, of which 1.7.1 records none */
QTAIM_INTERNAL void    qtaim_find_basin_attractors(const qtaim_wfn *wfn, double *att_xyz, double *att_cap);
/* ---- integration over one atomic basin (src/qtaim_basin.c) ----
 * The density enters only through the callbacks, so any real density with a gradient can use it. The callbacks run
 * concurrently, each caller with its own scratch of n_scratch doubles, and must be deterministic. The attractors are
 * a list of its own, of any length: the maxima of the density, nuclear or not. An ascent that reaches none of them
 * is assigned to the nearest. */
typedef struct qtaim_basin_field {
    const void    *user;
    qtaim_int      n_scratch;
    /* ln(rho) and grad(rho)/rho */
    void         (*log_density)(const void *user, const double x[3], double *scratch, double *ln_rho, double g[3]);
    double       (*density)(const void *user, const double x[3], double *scratch);
    /* out4 = {rho, G, K, V_IQA (0 without compute_iqa)} */
    void         (*sample)(const void *user, const double x[3], double *scratch, double out4[4]);
    int32_t        n_attr;
    int32_t        target;        /* the attractor whose basin is integrated */
    const double  *attr_xyz;      /* [3 * n_attr] */
    const double  *attr_cap;      /* [n_attr]: capture radius, bohr */
    const double  *attr_weight;   /* [n_attr] or NULL: preference in the choice of the polar axis */
    double         origin[3];     /* the rays start here, inside the target basin: its nucleus or attractor */
    double         origin_Z;      /* nuclear charge there, for the radial break points; 0 where there is none */
    int32_t        compute_iqa;
    int32_t        n_center;      /* further centres of the density (nuclei, basis centres); may be 0 */
    const double  *center_xyz;    /* [3 * n_center] */
    int32_t        n_mirror;      /* symmetry planes (r - mirror_point) . n = 0 that no ascent crosses */
    const double  *mirror_normals; /* [3 * n_mirror] */
    const double  *mirror_point;   /* [3] */
} qtaim_basin_field;

typedef struct qtaim_ray_tol {
    double N; /* electrons per basin */
    double L; /* hartree, for int (K - G) */
    double E; /* hartree, for G + V_IQA */
} qtaim_ray_tol;

typedef struct qtaim_ray_accum {
    double N;
    double dip[3]; /* - int (r - origin) rho */
    double vol;    /* where rho >= 0.001 */
    double G;
    double K;
    double V_IQA;
    double err_N;      /* radial error estimates: sum of |Kronrod - Gauss| over accepted panels */
    double err_L;
    double err_V;
    int64_t n_points;
    int32_t n_unconverged;
} qtaim_ray_accum; /* sums over rays */

typedef struct qtaim_crossing {
    double  r;
    int32_t neighbor; /* the other basin */
} qtaim_crossing;

#define QTAIM_RAY_NSEG 16

/* attractor reached by adaptive steepest ascent from pt. gmin_out (may be NULL) receives the smallest
 * |grad ln rho| met on the way, which vanishes on an interatomic surface. An ascent that ends on a maximum of
 * density 1e-8 or more further than 0.5 bohr from every listed attractor gives pt to the listed attractor nearest to
 * pt, whether or not unlisted_out is given; unlisted_out (may be NULL) is then set to 1, and left alone otherwise. */
QTAIM_INTERNAL int32_t qtaim_basin_owner(const qtaim_basin_field *fd, const double pt[3], double lat_tol,
                                         double *scratch, double *gmin_out, int *unlisted_out);
/* An ascent that comes within its capture radius of an attractor is taken to be in that basin. This checks the balls:
 * from sample points on each sphere (26 fixed directions and towards and away from the attractors within 6 bohr) the
 * ascent, run with that ball shrunk eightfold, must still end on the attractor. A ball that fails is reduced until it
 * passes and then by four more; cap is updated in place (fd->attr_cap must be cap). Balls that pass keep their
 * radius, so results change only where a ball held part of another basin. A sampled test, not a proof. Returns the
 * number of balls that still fail at 1e-5 bohr, or a negative status. */
QTAIM_INTERNAL int32_t qtaim_basin_fit_capture(const qtaim_basin_field *fd, double *cap);
/* one direction (unit vector) from the origin, over all of its in-basin segments, per steradian */
QTAIM_INTERNAL int32_t qtaim_basin_ray(const qtaim_basin_field *fd, const qtaim_ray_tol *tol, const double dir[3],
                                       qtaim_ray_accum *out);
/* the whole basin: n_scan intervals of each meridian scan, n_sectors initial intervals in phi */
QTAIM_INTERNAL int32_t qtaim_basin_cubature(qtaim_ctx *ctx, const qtaim_basin_field *fd, const qtaim_ray_tol *tol,
                                            int32_t n_scan, int32_t n_sectors, int64_t max_rays,
                                            qtaim_ray_accum *total, qtaim_basin_report *report /* may be NULL */);

QTAIM_INTERNAL void    qtaim_jacobi_sym(int n, const double *A_in, double *evals, double *evecs);
QTAIM_INTERNAL int     qtaim_inv3x3(const double M[9], double inv[9]);
/* Newton step -H^{-1} g in the eigenbasis of H, with no absolute threshold on H: returns 0 if H vanishes */
QTAIM_INTERNAL int     qtaim_newton_step3(const double H[9], const double g[3], double step[3]);
QTAIM_INTERNAL void    qtaim_md_1d_gen(int la, int lb, double p, double PA, double PB, double kab, double E[7][7][14]);
QTAIM_INTERNAL void    qtaim_hermite_coulomb_R0(int L_top, double p, double X_PC, double Y_PC, double Z_PC, double *R0_out);
QTAIM_INTERNAL int32_t qtaim_wfn_rebuild_hermite(qtaim_wfn *wfn);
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
    if (n <= 128) {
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

    /* Select n symplectic-orthogonal representatives (projecting out both w_m and J w_m), scanning the columns in
     * order and taking each column whose residual after the projection is at least t_sel.
     *
     * Why the scan cannot end short. The 2n columns of V2 are orthonormal. After k representatives the picked
     * vectors w_m, J w_m span a space P of dimension 2k (J maps P onto itself and is antisymmetric, so J w is
     * orthogonal to P when w is), and the squared residuals |(I - P) c|^2 of the 2n columns sum to exactly 2n - 2k.
     * A skipped column stays below t_sel (P only grows), a picked one is 0. A scan that ended with k < n
     * representatives would have examined all 2n columns, so 2(n - k) < (2n - k) t_sel^2, which for k = n - 1 needs
     * (n + 1) t_sel^2 > 2. Hence any t_sel with (n + 1) t_sel^2 < 2 completes the scan; t_sel^2 = 1/(n + 1) is half
     * that bound.
     *
     * Why the threshold is not small. Normalising a residual r divides its error, that of the projection and that of
     * the eigenvectors, by r. The eigenvectors of a cluster of close eigenvalues carry errors far above machine
     * precision. With the earlier threshold r >= 1e-7, a column of a repeated eigenvalue that the picks already
     * spanned, kept above 1e-7 only by such errors, could be taken as a further representative, and the eigenvalue of
     * a later column was then lost with QTAIM_OK (BCC Li, a = 5.7751 bohr, nk 7, gcc: an overlap matrix came back
     * without its largest eigenvalue; tests/test_eigensolvers.c). With t_sel^2 = 1/(n + 1) the errors grow by at most
     * sqrt(n + 1), and a spanned column, whose residual is only such errors, cannot pass. */
    const double t_sel = 1.0 / sqrt((double)n + 1.0);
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
        if (nrm < t_sel) continue;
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

    /* The count of qtaim_hermitian_eig with four vectors per representative: after k of them the picked vectors span
     * a space of dimension 4k (closed under the three right multiplications, which are antisymmetric), and the
     * squared residuals of the 4n columns sum to 4n - 4k. A scan that ended short would need
     * 4(n - k) < (4n - k) t_sel^2, for k = n - 1 (3n + 1) t_sel^2 > 4. Hence any t_sel with (3n + 1) t_sel^2 < 4
     * completes the scan; t_sel^2 = 2/(3n + 1) is half that bound, and a column that the picks already span cannot
     * pass (see there). */
    const double t_sel = sqrt(2.0 / (3.0 * (double)n + 1.0));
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
        if (nrm < t_sel) continue;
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
 *           Analytic Density/Kinetic Jets, Critical Points,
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
    if (la < 0 || lb < 0 || la > 6 || lb > 6) return; /* the table's extent; the constructors keep inside it */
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
    /* the constructors and setters refuse density on functions above the bound; this keeps the tables in range */
    if (wfn->dm1_ao && qtaim_matrix_above_density_l(wfn, wfn->dm1_ao)) return QTAIM_ERR_UNSUPPORTED;
    for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
        if (qtaim_matrix_above_density_l(wfn, wfn->xc_ao_mats + (size_t)im * (size_t)nao * (size_t)nao)) {
            return QTAIM_ERR_UNSUPPORTED;
        }
    }
    int32_t cap = 64;
    qtaim_hermite_ctr *ctrs = (qtaim_hermite_ctr *)calloc((size_t)cap, sizeof(qtaim_hermite_ctr));
    if (!ctrs) return QTAIM_ERR_NOMEM;
    int32_t n_ctrs = 0;

    int32_t n_terms_all = wfn->ao_term_off[nao];
    for (int32_t ia = 0; ia < n_terms_all; ++ia) {
        const qtaim_prim_term *ta = &wfn->terms[ia];
        int la_tot = ta->exp_xyz[0] + ta->exp_xyz[1] + ta->exp_xyz[2];
        if (la_tot > QTAIM_MAX_ANGULAR_MOMENTUM) continue; /* carries no density: only the integral engine sees it */
        for (int32_t ib = ia; ib < n_terms_all; ++ib) {
            const qtaim_prim_term *tb = &wfn->terms[ib];
            if (tb->exp_xyz[0] + tb->exp_xyz[1] + tb->exp_xyz[2] > QTAIM_MAX_ANGULAR_MOMENTUM) continue;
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
                    if (lxa + lya + lza > QTAIM_MAX_ANGULAR_MOMENTUM || lxb + lyb + lzb > QTAIM_MAX_ANGULAR_MOMENTUM) {
                        continue;
                    }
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
    if (n_no > QTAIM_MAX_SQUARE) return NULL; /* the matrices over orbitals and AOs are indexed in 32 bits */
    if (!qtaim_all_finite(atomic_Z, (size_t)n_atoms) || !qtaim_coords_ok(atom_xyz, 3 * (size_t)n_atoms) ||
        !qtaim_all_finite(no_occ, (size_t)n_no)) {
        return NULL;
    }

    int32_t nao = 0;
    int32_t total_terms = 0;
    size_t n_prim_all = 0;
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
        if (nao > QTAIM_MAX_SQUARE) return NULL;
        int64_t shell_terms = 0;
        for (int k = 0; k < nc; ++k) {
            shell_terms += (int64_t)np * polys[k].n_terms;
        }
        if (shell_terms > INT32_MAX - (int64_t)total_terms) return NULL;
        total_terms += (int32_t)shell_terms;
        if (!qtaim_alphas_ok(prim_exponents + n_prim_all, (size_t)np) ||
            !qtaim_all_finite(prim_coeffs + n_prim_all, (size_t)np)) {
            return NULL;
        }
        n_prim_all += (size_t)np;
    }
    if (!qtaim_all_finite(no_C, (size_t)n_no * (size_t)nao)) return NULL;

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
    if (n_modes > 0 && (!qtaim_all_finite(mode_lambdas, (size_t)n_modes) ||
                        !qtaim_all_finite(mode_ao_mats, (size_t)n_modes * (size_t)wfn->nao * (size_t)wfn->nao))) {
        return QTAIM_ERR_ARG;
    }
    for (int32_t im = 0; im < n_modes; ++im) { /* refused before anything changes */
        if (qtaim_matrix_above_density_l(wfn, mode_ao_mats + (size_t)im * (size_t)wfn->nao * (size_t)wfn->nao)) {
            return QTAIM_ERR_UNSUPPORTED;
        }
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
            qtaim_wfn_mark_pair_unavailable(wfn);
            return QTAIM_ERR_NOMEM;
        }
        memcpy(wfn->xc_lambdas, mode_lambdas, (size_t)n_modes * sizeof(double));
        memcpy(wfn->xc_ao_mats, mode_ao_mats, (size_t)n_modes * n2 * sizeof(double));
    }
    int32_t rc = qtaim_wfn_rebuild_hermite(wfn);
    wfn->pair_unavailable = (rc != QTAIM_OK);
    return rc;
}

QTAIM_INTERNAL void qtaim_wfn_mark_pair_unavailable(qtaim_wfn *wfn)
{
    free(wfn->xc_lambdas);
    free(wfn->xc_ao_mats);
    wfn->xc_lambdas = NULL;
    wfn->xc_ao_mats = NULL;
    wfn->n_xc_modes = 0;
    wfn->xc_tier = QTAIM_XC_NONE;
    wfn->xc_trunc_residual = 0.0;
    (void)qtaim_wfn_rebuild_hermite(wfn);
    wfn->pair_unavailable = 1;
}

/* A setter that cannot deliver leaves a handle with an exact 2-RDM as it was, and any other one unavailable */
static int32_t qtaim_setter_failed(qtaim_wfn *wfn, int32_t rc)
{
    if (!(wfn->xc_tier == QTAIM_XC_EXACT_2RDM && !wfn->pair_unavailable)) qtaim_wfn_mark_pair_unavailable(wfn);
    return rc;
}

/* Alpha and beta occupations of orbital i in the determinant: returns 0 if the occupation is not that of one */
static int qtaim_det_spin_occ(const qtaim_wfn *wfn, int32_t i, int *na, int *nb)
{
    double occ = wfn->no_occ[i];
    int spin = wfn->no_spin ? wfn->no_spin[i] : QTAIM_SPIN_ANY;
    *na = 0;
    *nb = 0;
    if (fabs(occ) <= QTAIM_OCC_TOL) return 1;
    if (fabs(occ - 2.0) <= QTAIM_OCC_TOL && spin == QTAIM_SPIN_ANY) {
        *na = *nb = 1;
        return 1;
    }
    if (fabs(occ - 1.0) <= QTAIM_OCC_TOL) {
        if (spin == QTAIM_SPIN_BETA) *nb = 1;
        else *na = 1;
        return 1;
    }
    return 0;
}

int32_t qtaim_wfn_set_1e_exact_cumulant(qtaim_wfn *wfn)
{
    if (!wfn) return QTAIM_ERR_ARG;
    if (!(wfn->nelec <= 1.0 + 1e-6)) return QTAIM_ERR_UNSUPPORTED; /* it would cancel all electron repulsion */
    wfn->xc_tier = QTAIM_XC_NONE;
    wfn->xc_trunc_residual = 0.0;
    double lam = -1.0;
    return qtaim_wfn_set_cumulant_modes(wfn, 1, &lam, wfn->dm1_ao);
}

int32_t qtaim_wfn_set_rhf_exchange_cumulant(qtaim_wfn *wfn)
{
    if (!wfn) return QTAIM_ERR_ARG;
    if (wfn->no_exchange) return qtaim_setter_failed(wfn, QTAIM_ERR_UNSUPPORTED);
    /* a determinant needs integer occupations and known relative spins of its singly occupied orbitals */
    int32_t n_occ = 0, n_single_any = 0, n_labelled = 0;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        int na, nb;
        if (!qtaim_det_spin_occ(wfn, i, &na, &nb)) {
            return qtaim_setter_failed(wfn, QTAIM_ERR_UNSUPPORTED);
        }
        if (na + nb == 0) continue;
        ++n_occ;
        if (wfn->no_spin && wfn->no_spin[i] != QTAIM_SPIN_ANY) ++n_labelled;
        else if (na + nb == 1) ++n_single_any;
    }
    if (n_single_any > 1 || (n_single_any == 1 && n_labelled > 0)) {
        return qtaim_setter_failed(wfn, QTAIM_ERR_UNSUPPORTED);
    }
    if (n_occ <= 0) {
        wfn->xc_tier = QTAIM_XC_HF_EXCHANGE;
        wfn->xc_trunc_residual = 0.0;
        return qtaim_wfn_set_cumulant_modes(wfn, 0, NULL, NULL);
    }
    size_t max_modes = (size_t)n_occ * ((size_t)n_occ + 1) / 2;
    size_t nao = (size_t)wfn->nao;
    double *lams = (double *)calloc(max_modes, sizeof(double));
    double *mats = (double *)calloc(max_modes * nao * nao, sizeof(double));
    int32_t *occ_ids = (int32_t *)malloc((size_t)n_occ * sizeof(int32_t));
    if (!lams || !mats || !occ_ids) {
        free(lams); free(mats); free(occ_ids);
        return qtaim_setter_failed(wfn, QTAIM_ERR_NOMEM);
    }
    int32_t k = 0, m_idx = 0;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        int na, nb;
        qtaim_det_spin_occ(wfn, i, &na, &nb);
        if (na + nb > 0) occ_ids[k++] = i;
    }
    for (int32_t a = 0; a < n_occ; ++a) {
        int32_t ia = occ_ids[a];
        int na_a, nb_a;
        qtaim_det_spin_occ(wfn, ia, &na_a, &nb_a);
        for (int32_t b = a; b < n_occ; ++b) {
            int32_t ib = occ_ids[b];
            int na_b, nb_b;
            qtaim_det_spin_occ(wfn, ib, &na_b, &nb_b);
            int shared = na_a * na_b + nb_a * nb_b; /* spin channels holding both orbitals */
            if (shared == 0) continue;
            double fac = (a == b) ? 1.0 : sqrt(2.0);
            lams[m_idx] = -(double)shared;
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
    wfn->xc_tier = QTAIM_XC_HF_EXCHANGE;
    wfn->xc_trunc_residual = 0.0;
    int32_t rc = qtaim_wfn_set_cumulant_modes(wfn, m_idx, lams, mats);
    if (rc != QTAIM_OK) qtaim_wfn_mark_pair_unavailable(wfn);
    free(lams);
    free(mats);
    return rc;
}

/* Finite matrices, usable indices, a 2-RDM trace of N_act (N_act - 1) (or half) and the electron count of the handle */
static int32_t qtaim_check_active_2rdm(const qtaim_wfn *wfn, int32_t n_inact, const int32_t *inact_mo_idx,
                                       int32_t n_act, const int32_t *act_mo_idx, int has_ref,
                                       const double *rdm1_act, const double *rdm2_act_chem)
{
    for (int32_t k = 0; k < n_inact + n_act; ++k) {
        int32_t p = k < n_inact ? (inact_mo_idx ? inact_mo_idx[k] : k)
                                : (act_mo_idx ? act_mo_idx[k - n_inact] : k);
        if (p < 0 || (!has_ref && p >= wfn->n_no)) return QTAIM_ERR_RANGE;
    }
    size_t na = (size_t)n_act, n4 = na * na * na * na;
    double n_e = 0.0, tr2 = 0.0;
    for (size_t k = 0; k < na * na; ++k) {
        if (!isfinite(rdm1_act[k])) return QTAIM_ERR_UNSUPPORTED;
    }
    for (size_t k = 0; k < n4; ++k) {
        if (!isfinite(rdm2_act_chem[k])) return QTAIM_ERR_UNSUPPORTED;
    }
    for (size_t u = 0; u < na; ++u) {
        n_e += rdm1_act[u * na + u];
        for (size_t x = 0; x < na; ++x) tr2 += rdm2_act_chem[((u * na + u) * na + x) * na + x];
    }
    if (n_act > 0) {
        double target = n_e * (n_e - 1.0), tol = QTAIM_RDM2_TRACE_TOL * fmax(1.0, fabs(target));
        if (!(fabs(tr2 - target) <= tol || fabs(2.0 * tr2 - target) <= tol)) return QTAIM_ERR_UNSUPPORTED;
    }
    if (!(fabs(2.0 * (double)n_inact + n_e - wfn->nelec) <= QTAIM_NELEC_TOL)) return QTAIM_ERR_UNSUPPORTED;
    return QTAIM_OK;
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
    int32_t bad = qtaim_check_active_2rdm(wfn, n_inact, inact_mo_idx, n_act, act_mo_idx, ref_mo_C != NULL,
                                          rdm1_act, rdm2_act_chem);
    if (bad != QTAIM_OK) return qtaim_setter_failed(wfn, bad);
    const double *C_mo = ref_mo_C ? ref_mo_C : wfn->no_C;
    size_t nao = (size_t)wfn->nao;
    for (int32_t k = 0; k < n_inact + n_act; ++k) {
        int32_t p = k < n_inact ? (inact_mo_idx ? inact_mo_idx[k] : k)
                                : (act_mo_idx ? act_mo_idx[k - n_inact] : k);
        if (!qtaim_all_finite(C_mo + (size_t)p * nao, nao) || qtaim_vector_above_density_l(wfn, C_mo + (size_t)p * nao)) {
            return qtaim_setter_failed(wfn, QTAIM_ERR_UNSUPPORTED);
        }
    }
    wfn->xc_tier = QTAIM_XC_EXACT_2RDM;
    wfn->xc_trunc_residual = 0.0;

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

    /* chemist 2-RDM normalization: sum_{u,x} P2[u,u,x,x] is N_act (N_act - 1), or half of it (PV scaling) */
    double p2_scale = 1.0;
    if (n_act > 0) {
        double tr2 = 0.0, target = n_act_e * (n_act_e - 1.0);
        size_t na = (size_t)n_act;
        for (size_t u = 0; u < na; ++u) {
            for (size_t x = 0; x < na; ++x) {
                tr2 += rdm2_act_chem[((u * na + u) * na + x) * na + x];
            }
        }
        if (fabs(tr2 - target) > fabs(2.0 * tr2 - target)) p2_scale = 2.0;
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
        qtaim_wfn_mark_pair_unavailable(wfn);
        return QTAIM_ERR_NOMEM;
    }
    int32_t m_cur = 0;
    int32_t part_rc = QTAIM_OK; /* a missing block of modes is a failure, not a smaller cumulant */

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
        } else {
            part_rc = (ev1 && U1 && c_no) ? QTAIM_ERR_CONVERGE : QTAIM_ERR_NOMEM;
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
            } else {
                part_rc = QTAIM_ERR_CONVERGE;
            }
        } else {
            part_rc = QTAIM_ERR_NOMEM;
        }
        free(Kxc); free(ev2); free(U2); free(pu_arr); free(pv_arr);
    }

    int32_t rc = part_rc == QTAIM_OK ? qtaim_wfn_set_cumulant_modes(wfn, m_cur, lams, mats) : part_rc;
    if (rc != QTAIM_OK) qtaim_wfn_mark_pair_unavailable(wfn);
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
    free(wfn->no_spin);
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
 * 5. Small Jacobi Helper & Critical-Point Refinement
 * ------------------------------------------------------------------------- */

QTAIM_INTERNAL void qtaim_jacobi_sym(int n, const double *A_in, double *evals, double *evecs)
{
    double A[16] = {0.0};
    double V[16] = {0.0};
    double big = 0.0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            A[i * n + j] = 0.5 * A_in[i * n + j] + 0.5 * A_in[j * n + i];
            V[i * n + j] = (i == j) ? 1.0 : 0.0;
            if (fabs(A[i * n + j]) > big) big = fabs(A[i * n + j]);
        }
    }
    /* work on the matrix scaled exactly (by a power of two) to unit magnitude, so that the stopping test below does
     * not depend on the units of A */
    int scale = 0;
    if (big > 0.0 && isfinite(big)) (void)frexp(big, &scale);
    for (int i = 0; i < n * n; ++i) A[i] = ldexp(A[i], -scale);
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
    for (int i = 0; i < n; ++i) evals[i] = ldexp(A[i * n + i], scale);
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
    double *att_xyz = (double *)malloc((size_t)(3 * wfn->n_atoms + 1) * sizeof(double));
    double *att_cap = (double *)malloc((size_t)(wfn->n_atoms + 1) * sizeof(double));
    if (!scratch || !att_xyz || !att_cap) {
        free(scratch); free(att_xyz); free(att_cap);
        return QTAIM_ERR_NOMEM;
    }
    /* a path ends at an atom's density maximum, which need not lie on its nucleus (hydrogen) */
    qtaim_find_basin_attractors(wfn, att_xyz, att_cap);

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
            double dx = cur[0] - att_xyz[3 * a + 0];
            double dy = cur[1] - att_xyz[3 * a + 1];
            double dz = cur[2] - att_xyz[3 * a + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < best_d) { best_d = d; best_a = a; }
        }
        if (best_d < 1.5 * step_bohr) {
            term_atom = best_a;
            path_xyz_out[3 * n_pts + 0] = att_xyz[3 * best_a + 0];
            path_xyz_out[3 * n_pts + 1] = att_xyz[3 * best_a + 1];
            path_xyz_out[3 * n_pts + 2] = att_xyz[3 * best_a + 2];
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

    free(scratch); free(att_xyz); free(att_cap);
    if (termi_atom_out) *termi_atom_out = term_atom;
    return n_pts;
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
    if (u_iqa_A_out && punctured_atom_A >= 0 && punctured_atom_A < wfn->n_atoms && wfn->pair_unavailable) {
        return QTAIM_ERR_UNSUPPORTED;
    }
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

/* Locate true (3,-3) electron-density attractors (accounting for inward proton shifts in X-H bonds)
 * with mirror-plane symmetrization (no planes are recorded in 1.7.1) and bond-adaptive capture radii. */
QTAIM_INTERNAL void qtaim_find_basin_attractors(
    const qtaim_wfn *wfn,
    double *att_xyz,
    double *att_cap)
{
    int32_t nat = wfn->n_atoms;
    for (int32_t a = 0; a < nat; ++a) {
        att_xyz[3 * a + 0] = wfn->atom_xyz[3 * a + 0];
        att_xyz[3 * a + 1] = wfn->atom_xyz[3 * a + 1];
        att_xyz[3 * a + 2] = wfn->atom_xyz[3 * a + 2];
        att_cap[a] = 0.04;
    }
    if (nat <= 1) return;

    double *scratch = (double *)malloc((size_t)(10 * wfn->nao) * sizeof(double));
    if (!scratch) return;

    for (int32_t a = 0; a < nat; ++a) {
        const double *nuc = &wfn->atom_xyz[3 * a];
        double min_nn = 1e30;
        for (int32_t b = 0; b < nat; ++b) {
            if (a == b) continue;
            double dx = nuc[0] - wfn->atom_xyz[3 * b + 0];
            double dy = nuc[1] - wfn->atom_xyz[3 * b + 1];
            double dz = nuc[2] - wfn->atom_xyz[3 * b + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < min_nn) min_nn = d;
        }
        double leash = 0.20 * min_nn;
        if (leash > 0.25) leash = 0.25;
        if (leash < 0.005) leash = 0.005;

        double cur[3] = {nuc[0], nuc[1], nuc[2]};
        double rho_c = 0.0, g[3] = {0.0};
        qtaim_eval_density_point_buf(wfn, cur, 1, scratch, &rho_c, g, NULL, NULL, NULL, NULL);
        double h = (0.25 * leash < 0.015) ? (0.25 * leash) : 0.015;
        for (int it = 0; it < 120; ++it) {
            double gn = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
            if (gn < 1e-12 || h < 1e-6) break;
            double cand[3] = {cur[0] + h * (g[0] / gn), cur[1] + h * (g[1] / gn), cur[2] + h * (g[2] / gn)};
            double sx = cand[0] - nuc[0], sy = cand[1] - nuc[1], sz = cand[2] - nuc[2];
            if (sx * sx + sy * sy + sz * sz > leash * leash) {
                h *= 0.5;
                continue;
            }
            double rc = 0.0, gc[3] = {0.0};
            qtaim_eval_density_point_buf(wfn, cand, 1, scratch, &rc, gc, NULL, NULL, NULL, NULL);
            if (rc > rho_c) {
                cur[0] = cand[0]; cur[1] = cand[1]; cur[2] = cand[2];
                rho_c = rc;
                g[0] = gc[0]; g[1] = gc[1]; g[2] = gc[2];
            } else {
                h *= 0.5;
            }
        }
        att_xyz[3 * a + 0] = cur[0];
        att_xyz[3 * a + 1] = cur[1];
        att_xyz[3 * a + 2] = cur[2];
    }

    /* Mirror-plane symmetry of partner attractors: no planes are recorded in 1.7.1, so this loop does not run */
    for (int32_t im = 0; im < wfn->n_mirror_planes; ++im) {
        const double *nm = wfn->mirror_normals[im];
        const double *cb = wfn->mirror_cbar;
        for (int32_t a = 0; a < nat; ++a) {
            double dax = wfn->atom_xyz[3 * a + 0] - cb[0];
            double day = wfn->atom_xyz[3 * a + 1] - cb[1];
            double daz = wfn->atom_xyz[3 * a + 2] - cb[2];
            double proj_n = dax * nm[0] + day * nm[1] + daz * nm[2];
            double rx = cb[0] + dax - 2.0 * proj_n * nm[0];
            double ry = cb[1] + day - 2.0 * proj_n * nm[1];
            double rz = cb[2] + daz - 2.0 * proj_n * nm[2];
            for (int32_t b = a + 1; b < nat; ++b) {
                if (fabs(wfn->atomic_Z[a] - wfn->atomic_Z[b]) > 1e-8) continue;
                double ex = rx - wfn->atom_xyz[3 * b + 0];
                double ey = ry - wfn->atom_xyz[3 * b + 1];
                double ez = rz - wfn->atom_xyz[3 * b + 2];
                if (ex * ex + ey * ey + ez * ez < 1e-12) {
                    double dbx = att_xyz[3 * b + 0] - cb[0];
                    double dby = att_xyz[3 * b + 1] - cb[1];
                    double dbz = att_xyz[3 * b + 2] - cb[2];
                    double pb = dbx * nm[0] + dby * nm[1] + dbz * nm[2];
                    double rbx = cb[0] + dbx - 2.0 * pb * nm[0];
                    double rby = cb[1] + dby - 2.0 * pb * nm[1];
                    double rbz = cb[2] + dbz - 2.0 * pb * nm[2];
                    double mx = 0.5 * (att_xyz[3 * a + 0] + rbx);
                    double my = 0.5 * (att_xyz[3 * a + 1] + rby);
                    double mz = 0.5 * (att_xyz[3 * a + 2] + rbz);
                    att_xyz[3 * a + 0] = mx;
                    att_xyz[3 * a + 1] = my;
                    att_xyz[3 * a + 2] = mz;
                    double pm = (mx - cb[0]) * nm[0] + (my - cb[1]) * nm[1] + (mz - cb[2]) * nm[2];
                    att_xyz[3 * b + 0] = mx - 2.0 * pm * nm[0];
                    att_xyz[3 * b + 1] = my - 2.0 * pm * nm[1];
                    att_xyz[3 * b + 2] = mz - 2.0 * pm * nm[2];
                    break;
                }
            }
        }
    }

    for (int32_t a = 0; a < nat; ++a) {
        double min_nn = 1e30;
        for (int32_t b = 0; b < nat; ++b) {
            if (a == b) continue;
            double dx = att_xyz[3 * a + 0] - att_xyz[3 * b + 0];
            double dy = att_xyz[3 * a + 1] - att_xyz[3 * b + 1];
            double dz = att_xyz[3 * a + 2] - att_xyz[3 * b + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < min_nn) min_nn = d;
        }
        double r_cap = 0.12 * min_nn;
        if (r_cap > 0.04) r_cap = 0.04;
        if (r_cap < 0.008) r_cap = 0.008;
        att_cap[a] = r_cap;
    }

    free(scratch);
}

/* ln(rho) and grad(rho)/rho, finite far into the vacuum where rho itself underflows: every Gaussian is
 * evaluated with the factor exp(+shift), shift = the smallest alpha |r - A|^2 of any primitive, which cancels in
 * the ratio and is subtracted from the logarithm. Returns 0 where the density vanishes (a node). */
static int qtaim_eval_logdensity(const qtaim_wfn *wfn, const int32_t *group, const int32_t *lead, int32_t n_group,
                                 const double *x, double *scratch, double *ln_rho, double g[3])
{
    int32_t nao = wfn->nao;
    double shift = 1e300;
    double *gauss = scratch + 4 * (size_t)nao; /* one exponential per distinct (centre, exponent) */
    for (int32_t k = 0; k < n_group; ++k) {
        const qtaim_prim_term *t = &wfn->terms[lead[k]];
        double dx = x[0] - t->center[0], dy = x[1] - t->center[1], dz = x[2] - t->center[2];
        double e = t->alpha * (dx * dx + dy * dy + dz * dz);
        if (e < shift) shift = e;
        gauss[k] = e;
    }
    for (int32_t k = 0; k < n_group; ++k) {
        double ex = gauss[k] - shift;
        gauss[k] = ex > 700.0 ? 0.0 : exp(-ex);
    }
    memset(scratch, 0, (size_t)(4 * nao) * sizeof(double));
    for (int32_t mu = 0; mu < nao; ++mu) {
        for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
            const qtaim_prim_term *t = &wfn->terms[it];
            double d[3] = {x[0] - t->center[0], x[1] - t->center[1], x[2] - t->center[2]};
            double decay = gauss[group[it]];
            if (decay == 0.0) continue;
            double v[3], dv[3], e = t->weight * decay;
            for (int k = 0; k < 3; ++k) {
                int n = t->exp_xyz[k];
                double pm = 1.0;
                for (int i = 1; i < n; ++i) pm *= d[k];
                v[k] = n ? pm * d[k] : 1.0;
                dv[k] = (n ? (double)n * pm : 0.0) - 2.0 * t->alpha * d[k] * v[k];
            }
            scratch[mu] += e * v[0] * v[1] * v[2];
            scratch[nao + mu] += e * dv[0] * v[1] * v[2];
            scratch[2 * nao + mu] += e * v[0] * dv[1] * v[2];
            scratch[3 * nao + mu] += e * v[0] * v[1] * dv[2];
        }
    }
    double rho = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        double occ = wfn->no_occ[i];
        if (fabs(occ) < 1e-16) continue;
        const double *ci = wfn->no_C + (size_t)i * (size_t)nao;
        double p0 = 0.0, px = 0.0, py = 0.0, pz = 0.0;
        for (int32_t mu = 0; mu < nao; ++mu) {
            p0 += ci[mu] * scratch[mu];
            px += ci[mu] * scratch[nao + mu];
            py += ci[mu] * scratch[2 * nao + mu];
            pz += ci[mu] * scratch[3 * nao + mu];
        }
        rho += occ * p0 * p0;
        gx += 2.0 * occ * p0 * px;
        gy += 2.0 * occ * p0 * py;
        gz += 2.0 * occ * p0 * pz;
    }
    for (int32_t k = 0; k < wfn->n_edf; ++k) {
        const qtaim_edf_term *et = &wfn->edf_terms[k];
        double d[3] = {x[0] - et->center[0], x[1] - et->center[1], x[2] - et->center[2]};
        double ex = et->alpha * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) - 2.0 * shift;
        if (ex > 700.0) continue;
        double v[3], dv[3], e = et->coeff * exp(-ex);
        for (int q = 0; q < 3; ++q) {
            int n = et->exp_xyz[q];
            double pm = 1.0;
            for (int i = 1; i < n; ++i) pm *= d[q];
            v[q] = n ? pm * d[q] : 1.0;
            dv[q] = (n ? (double)n * pm : 0.0) - 2.0 * et->alpha * d[q] * v[q];
        }
        rho += e * v[0] * v[1] * v[2];
        gx += e * dv[0] * v[1] * v[2];
        gy += e * v[0] * dv[1] * v[2];
        gz += e * v[0] * v[1] * dv[2];
    }
    if (!(rho > 0.0)) {
        *ln_rho = -1e300;
        g[0] = g[1] = g[2] = 0.0;
        return 0;
    }
    *ln_rho = log(rho) - 2.0 * shift;
    g[0] = gx / rho; g[1] = gy / rho; g[2] = gz / rho;
    return 1;
}

/* default tolerances per atom of the entry points that take none */
#define QTAIM_BASIN_TOL_N 5e-5
#define QTAIM_BASIN_TOL_L 1e-5
#define QTAIM_BASIN_TOL_E 3e-3
#define QTAIM_BASIN_MAX_RAYS 400000

/* the density of a wavefunction as the basin integration sees it */
typedef struct qtaim_wfn_field {
    const qtaim_wfn *wfn;
    int32_t          a_idx; /* nucleus of the basin, for the IQA field */
    int32_t          compute_iqa;
    int32_t         *group; /* [n_terms]: the distinct (centre, exponent) of each term */
    int32_t         *lead;  /* [n_group]: one term of each */
    int32_t          n_group;
    int              idx_xp1[560];
    int              idx_yp1[560];
    int              idx_zp1[560];
} qtaim_wfn_field;

static void qtaim_wfn_log_density(const void *user, const double x[3], double *scratch, double *ln_rho, double g[3])
{
    const qtaim_wfn_field *u = (const qtaim_wfn_field *)user;
    qtaim_eval_logdensity(u->wfn, u->group, u->lead, u->n_group, x, scratch, ln_rho, g);
}

static double qtaim_wfn_density(const void *user, const double x[3], double *scratch)
{
    const qtaim_wfn_field *u = (const qtaim_wfn_field *)user;
    double rho = 0.0;
    qtaim_eval_density_point_buf(u->wfn, x, 0, scratch, &rho, NULL, NULL, NULL, NULL, NULL);
    return rho;
}

static void qtaim_wfn_sample(const void *user, const double x[3], double *scratch, double out4[4])
{
    const qtaim_wfn_field *u = (const qtaim_wfn_field *)user;
    out4[0] = out4[1] = out4[2] = out4[3] = 0.0;
    qtaim_eval_density_point_buf(u->wfn, x, 2, scratch, &out4[0], NULL, NULL, NULL, &out4[1], &out4[2]);
    if (u->compute_iqa) {
        qtaim_eval_maxwell_point(u->wfn, x, u->a_idx, u->idx_xp1, u->idx_yp1, u->idx_zp1, scratch + 10 * u->wfn->nao,
                                 NULL, NULL, NULL, NULL, &out4[3]);
    }
}

static void qtaim_wfn_field_free(qtaim_wfn_field *u)
{
    if (u) free(u->group);
    free(u);
}

/* the field of nucleus a_idx with one attractor per nucleus; att[4 nat] holds their positions and capture radii */
static int32_t qtaim_wfn_basin_field(const qtaim_wfn *wfn, int32_t a_idx, int32_t compute_iqa, double *att,
                                     qtaim_wfn_field *u, qtaim_basin_field *fd)
{
    int32_t n_terms = wfn->ao_term_off[wfn->nao];
    u->group = (int32_t *)malloc(2u * (size_t)(n_terms > 0 ? n_terms : 1) * sizeof(int32_t));
    if (!u->group) return QTAIM_ERR_NOMEM;
    u->lead = u->group + (n_terms > 0 ? n_terms : 1);
    u->n_group = 0;
    for (int32_t i = 0; i < n_terms; ++i) {
        const qtaim_prim_term *t = &wfn->terms[i];
        int32_t k = 0;
        for (; k < u->n_group; ++k) {
            const qtaim_prim_term *s = &wfn->terms[u->lead[k]];
            if (s->alpha == t->alpha && s->center[0] == t->center[0] && s->center[1] == t->center[1] &&
                s->center[2] == t->center[2]) {
                break;
            }
        }
        if (k == u->n_group) u->lead[u->n_group++] = i;
        u->group[i] = k;
    }
    u->wfn = wfn;
    u->a_idx = a_idx;
    u->compute_iqa = compute_iqa;
    for (int s = 0; s <= 12; ++s) {
        for (int t = s; t >= 0; --t) {
            for (int w = s - t; w >= 0; --w) {
                int v = s - t - w;
                int id0 = qtaim_tuv_idx(t, w, v);
                u->idx_xp1[id0] = qtaim_tuv_idx(t + 1, w, v);
                u->idx_yp1[id0] = qtaim_tuv_idx(t, w + 1, v);
                u->idx_zp1[id0] = qtaim_tuv_idx(t, w, v + 1);
            }
        }
    }
    double *att_cap = att + 3 * wfn->n_atoms;
    qtaim_find_basin_attractors(wfn, att, att_cap);
    memset(fd, 0, sizeof(*fd));
    fd->user = u;
    qtaim_int jet = (qtaim_int)10 * wfn->nao + 4 * (1 + wfn->n_xc_modes);
    qtaim_int lnr = (qtaim_int)4 * wfn->nao + u->n_group;
    fd->n_scratch = jet > lnr ? jet : lnr;
    fd->log_density = qtaim_wfn_log_density;
    fd->density = qtaim_wfn_density;
    fd->sample = qtaim_wfn_sample;
    fd->n_attr = wfn->n_atoms;
    fd->target = a_idx;
    fd->attr_xyz = att;
    fd->attr_cap = att_cap;
    fd->attr_weight = wfn->atomic_Z;
    for (int q = 0; q < 3; ++q) fd->origin[q] = wfn->atom_xyz[3 * a_idx + q];
    fd->origin_Z = wfn->atomic_Z[a_idx];
    fd->compute_iqa = compute_iqa;
    fd->n_center = wfn->n_atoms;
    fd->center_xyz = wfn->atom_xyz;
    fd->n_mirror = wfn->n_mirror_planes;
    fd->mirror_normals = &wfn->mirror_normals[0][0];
    fd->mirror_point = wfn->mirror_cbar;
    return QTAIM_OK;
}

static void qtaim_atom_from_accum(const qtaim_wfn *wfn, int32_t index, const double center[3], double Z,
                                  const qtaim_ray_accum *tot, int32_t compute_iqa, qtaim_atom_result *ar_out)
{
    memset(ar_out, 0, sizeof(*ar_out));
    ar_out->atom_index = index;
    ar_out->nuclear_charge = Z;
    for (int q = 0; q < 3; ++q) ar_out->center[q] = center[q];
    ar_out->N = tot->N;
    ar_out->q = Z - tot->N;
    for (int q = 0; q < 3; ++q) ar_out->dipole[q] = tot->dip[q];
    ar_out->volume = tot->vol;
    ar_out->G = tot->G;
    ar_out->K = tot->K;
    ar_out->L = tot->K - tot->G;
    ar_out->E_virial = -tot->G;
    ar_out->V_IQA = tot->V_IQA;
    ar_out->E_IQA = compute_iqa ? tot->G + tot->V_IQA : tot->G;
    ar_out->dV_surf = 0.0;
    ar_out->lambda_loc = (fabs(wfn->nelec - 1.0) < 1e-12) ? 0.0 : tot->N;
}

static int32_t qtaim_integrate_atom_tol(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t a_idx,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_L,
    double tol_E,
    int64_t max_rays,
    int32_t compute_iqa,
    qtaim_atom_result *ar_out,
    qtaim_basin_report *rep_out)
{
    if (compute_iqa && wfn->pair_unavailable) return QTAIM_ERR_UNSUPPORTED;
    double *att = (double *)malloc(4u * (size_t)(wfn->n_atoms > 0 ? wfn->n_atoms : 1) * sizeof(double));
    qtaim_wfn_field *u = (qtaim_wfn_field *)calloc(1, sizeof(qtaim_wfn_field));
    if (!att || !u) { free(att); free(u); return QTAIM_ERR_NOMEM; }
    qtaim_basin_field fd;
    int32_t status = qtaim_wfn_basin_field(wfn, a_idx, compute_iqa, att, u, &fd);
    qtaim_ray_tol tol = {tol_N, tol_L, tol_E};
    qtaim_ray_accum tot;
    int32_t bad_balls = 0;
    if (status == QTAIM_OK) {
        bad_balls = qtaim_basin_fit_capture(&fd, att + 3 * wfn->n_atoms);
        if (bad_balls < 0) status = bad_balls;
    }
    if (status == QTAIM_OK) {
        status = qtaim_basin_cubature(ctx, &fd, &tol, (n_theta + 3) / 4, (n_phi + 31) / 32, max_rays, &tot, rep_out);
    }
    if (status == QTAIM_OK && bad_balls > 0 && rep_out) rep_out->converged = 0;
    if (status == QTAIM_OK) {
        qtaim_atom_from_accum(wfn, a_idx, &wfn->atom_xyz[3 * a_idx], wfn->atomic_Z[a_idx], &tot, compute_iqa, ar_out);
    }
    free(att);
    qtaim_wfn_field_free(u);
    return status;
}

static void qtaim_atom_flat(const qtaim_atom_result *ar, double *row)
{
    row[0]  = ar->N;
    row[1]  = ar->q;
    row[2]  = ar->dipole[0];
    row[3]  = ar->dipole[1];
    row[4]  = ar->dipole[2];
    row[5]  = ar->volume;
    row[6]  = ar->G;
    row[7]  = ar->K;
    row[8]  = ar->L;
    row[9]  = ar->E_virial;
    row[10] = ar->V_IQA;
    row[11] = ar->E_IQA;
    row[12] = ar->dV_surf;
    row[13] = ar->lambda_loc;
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
    (void)n_rad; /* the radial rule is adaptive */
    qtaim_basin_report rep;
    int32_t rc = qtaim_integrate_atom_tol(ctx, wfn, a_idx, n_theta, n_phi, QTAIM_BASIN_TOL_N, QTAIM_BASIN_TOL_L,
                                          QTAIM_BASIN_TOL_E, QTAIM_BASIN_MAX_RAYS, compute_iqa, ar_out, &rep);
    if (rc == QTAIM_OK && !rep.converged) rc = QTAIM_ERR_CONVERGE;
    return rc;
}

int32_t qtaim_integrate_atom_adaptive(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t atom,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_iqa,
    qtaim_atom_result *atom_out,
    qtaim_basin_report *report_out)
{
    if (!wfn || !atom_out || atom < 0 || atom >= wfn->n_atoms || n_theta < 2 || n_phi < 4 || !(tol_N > 0.0) ||
        !(tol_E > 0.0) || max_rays < 0) {
        return QTAIM_ERR_ARG;
    }
    double tol_L = tol_N < QTAIM_BASIN_TOL_L ? tol_N : QTAIM_BASIN_TOL_L;
    return qtaim_integrate_atom_tol(ctx, wfn, atom, n_theta, n_phi, tol_N, tol_L, tol_E, max_rays, compute_iqa,
                                    atom_out, report_out);
}

#define QTAIM_NUCLEAR_MAXIMUM_RADIUS 0.3 /* bohr */
#define QTAIM_CAPTURE_OF_SADDLE      0.1 /* capture radius over the distance to the nearest non-maximum */

/* the nucleus that a density maximum at x belongs to: the nearest one within the radius, else -1 */
static int32_t qtaim_nucleus_of_maximum(const qtaim_wfn *wfn, const double x[3])
{
    int32_t best = -1;
    double d2_best = QTAIM_NUCLEAR_MAXIMUM_RADIUS * QTAIM_NUCLEAR_MAXIMUM_RADIUS;
    for (int32_t k = 0; k < wfn->n_atoms; ++k) {
        double dx = x[0] - wfn->atom_xyz[3 * k], dy = x[1] - wfn->atom_xyz[3 * k + 1];
        double dz = x[2] - wfn->atom_xyz[3 * k + 2], d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < d2_best) {
            d2_best = d2;
            best = k;
        }
    }
    return best;
}

/* cap_limit, nullable [n_attractors]: an upper bound on each capture radius from knowledge the list does not carry */
static int32_t qtaim_attractor_basin(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    const double *cap_limit,
    int32_t target,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    qtaim_atom_result *atom_out,
    qtaim_basin_report *report_out)
{
    if (!wfn || !attractor_xyz || !atom_out || n_attractors < 1 || target < 0 || target >= n_attractors ||
        n_theta < 2 || n_phi < 4 || !(tol_N > 0.0) || max_rays < 0) {
        return QTAIM_ERR_ARG;
    }
    /* a non-finite or repeated attractor would stall the ascents or take the whole of space */
    for (int32_t a = 0; a < n_attractors; ++a) {
        for (int q = 0; q < 3; ++q) {
            if (!(fabs(attractor_xyz[3 * a + q]) <= 1e6)) return QTAIM_ERR_ARG;
        }
        for (int32_t b = 0; b < a; ++b) {
            double dx = attractor_xyz[3 * a] - attractor_xyz[3 * b];
            double dy = attractor_xyz[3 * a + 1] - attractor_xyz[3 * b + 1];
            double dz = attractor_xyz[3 * a + 2] - attractor_xyz[3 * b + 2];
            if (!(dx * dx + dy * dy + dz * dz > 1e-8)) return QTAIM_ERR_ARG;
        }
    }
    size_t n = (size_t)n_attractors;
    double *buf = (double *)malloc((2u * n + 4u * (size_t)(wfn->n_atoms > 0 ? wfn->n_atoms : 1)) * sizeof(double));
    qtaim_wfn_field *u = (qtaim_wfn_field *)calloc(1, sizeof(qtaim_wfn_field));
    if (!buf || !u) { free(buf); free(u); return QTAIM_ERR_NOMEM; }
    double *cap = buf, *weight = buf + n;
    qtaim_basin_field fd;
    if (qtaim_wfn_basin_field(wfn, 0, 0, buf + 2u * n, u, &fd) != QTAIM_OK) {
        free(buf);
        qtaim_wfn_field_free(u);
        return QTAIM_ERR_NOMEM;
    }
    /* the list of the caller replaces the one attractor per nucleus; a maximum within 0.3 bohr of a nucleus is
     * that atom's, and its rays start on the nucleus */
    int32_t nucleus = -1;
    for (int32_t a = 0; a < n_attractors; ++a) {
        const double *x = &attractor_xyz[3 * a];
        double nn = 1e30;
        for (int32_t b = 0; b < n_attractors; ++b) {
            if (b == a) continue;
            double dx = x[0] - attractor_xyz[3 * b], dy = x[1] - attractor_xyz[3 * b + 1];
            double dz = x[2] - attractor_xyz[3 * b + 2], d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < nn) nn = d;
        }
        double r = 0.12 * nn;
        cap[a] = r > 0.04 ? 0.04 : (r < 0.008 ? 0.008 : r);
        if (cap_limit && cap_limit[a] < cap[a]) cap[a] = cap_limit[a];
        weight[a] = 1.0;
        int32_t k = qtaim_nucleus_of_maximum(wfn, x);
        if (k >= 0) {
            weight[a] = wfn->atomic_Z[k];
            if (a == target) nucleus = k;
        }
    }
    fd.n_attr = n_attractors;
    fd.target = target;
    fd.attr_xyz = attractor_xyz;
    fd.attr_cap = cap;
    fd.attr_weight = weight;
    const double *origin = nucleus >= 0 ? &wfn->atom_xyz[3 * nucleus] : &attractor_xyz[3 * target];
    for (int q = 0; q < 3; ++q) fd.origin[q] = origin[q];
    fd.origin_Z = nucleus >= 0 ? wfn->atomic_Z[nucleus] : 0.0;
    qtaim_ray_tol tol = {tol_N, tol_N < QTAIM_BASIN_TOL_L ? tol_N : QTAIM_BASIN_TOL_L, QTAIM_BASIN_TOL_E};
    qtaim_ray_accum tot;
    int32_t bad_balls = qtaim_basin_fit_capture(&fd, cap);
    int32_t status = bad_balls < 0 ? bad_balls
                     : qtaim_basin_cubature(ctx, &fd, &tol, (n_theta + 3) / 4, (n_phi + 31) / 32, max_rays, &tot,
                                            report_out);
    if (status == QTAIM_OK) qtaim_atom_from_accum(wfn, target, fd.origin, fd.origin_Z, &tot, 0, atom_out);
    if (status == QTAIM_OK && bad_balls > 0 && report_out) report_out->converged = 0;
    free(buf);
    qtaim_wfn_field_free(u);
    return status;
}

int32_t qtaim_integrate_attractor_basin(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    qtaim_atom_result *atom_out,
    qtaim_basin_report *report_out)
{
    return qtaim_attractor_basin(ctx, wfn, n_attractors, attractor_xyz, NULL, target, n_theta, n_phi, tol_N, max_rays,
                                 atom_out, report_out);
}

/* Puts the maxima among the n_cp points in the order of the basins: those of the nuclei in atom order, then the others
 * in the order of the search. Fills the counts of the report; xyz receives 3 coordinates per maximum. Returns the
 * status flags of the nuclear assignment. */
static int32_t qtaim_order_attractors(const qtaim_wfn *wfn, const qtaim_cp *cps, int32_t n_cp, double *xyz,
                                      qtaim_density_basins_report *rep)
{
    int32_t n = 0, flags = 0;
    for (int32_t k = 0; k < wfn->n_atoms; ++k) {
        int32_t here = 0;
        for (int32_t j = 0; j < n_cp; ++j) {
            if (cps[j].type != QTAIM_CP_ATTRACTOR || qtaim_nucleus_of_maximum(wfn, cps[j].xyz) != k) continue;
            memcpy(&xyz[3 * n], cps[j].xyz, 3 * sizeof(double));
            ++n;
            ++here;
        }
        if (here == 0 && wfn->atomic_Z[k] > 0.0) {
            ++rep->n_nuclei_without_attractor;
            flags |= QTAIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR;
        }
        if (here > 1) {
            ++rep->n_nuclei_with_several;
            flags |= QTAIM_DBAS_NUCLEUS_WITH_SEVERAL;
        }
    }
    rep->n_nuclear = n;
    for (int32_t j = 0; j < n_cp; ++j) {
        if (cps[j].type != QTAIM_CP_ATTRACTOR || qtaim_nucleus_of_maximum(wfn, cps[j].xyz) >= 0) continue;
        memcpy(&xyz[3 * n], cps[j].xyz, 3 * sizeof(double));
        ++n;
    }
    rep->n_attractors = n;
    rep->n_non_nuclear = n - rep->n_nuclear;
    return flags;
}

int32_t qtaim_integrate_density_basins(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    const qtaim_cp_search_options *options,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    qtaim_atom_result *basins_out,
    qtaim_basin_report *reports_out,
    qtaim_density_basins_report *report)
{
    if (!wfn || wfn->n_atoms < 1 || !basins_out || !report || max_basins < 1 || n_theta < 2 || n_phi < 4 ||
        !(tol_N > 0.0) || max_rays < 0) {
        return QTAIM_ERR_ARG;
    }
    memset(report, 0, sizeof(*report));
    report->n_electrons = wfn->nelec;
    int32_t max_cps = 4096 + 64 * wfn->n_atoms;
    qtaim_cp *cps = (qtaim_cp *)calloc((size_t)max_cps, sizeof(qtaim_cp));
    double *xyz = (double *)malloc(4u * (size_t)max_cps * sizeof(double));
    if (!cps || !xyz) {
        free(cps);
        free(xyz);
        return QTAIM_ERR_NOMEM;
    }
    double *limit = xyz + 3 * (size_t)max_cps;
    int32_t search_rc = qtaim_search_critical_points(ctx, wfn, options, max_cps, cps, &report->search);
    int32_t rc = QTAIM_OK;
    if (search_rc != QTAIM_OK && search_rc != QTAIM_ERR_CONVERGE) {
        rc = search_rc; /* includes QTAIM_ERR_RANGE: a truncated list is not integrated */
    } else {
        report->status_flags = qtaim_order_attractors(wfn, cps, report->search.n_written, xyz, report);
        if (report->search.euler != 1) report->status_flags |= QTAIM_DBAS_PH_MISMATCH;
        if (report->status_flags & (QTAIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR | QTAIM_DBAS_NUCLEUS_WITH_SEVERAL)) {
            rc = QTAIM_ERR_CONVERGE;
        } else if (report->n_attractors < 1) {
            rc = QTAIM_ERR_CONVERGE;
        } else if (report->n_attractors > max_basins) {
            report->status_flags |= QTAIM_DBAS_NO_ROOM;
            rc = QTAIM_ERR_RANGE;
        }
    }
    /* a capture ball stays well inside the distance from its maximum to the nearest listed saddle or minimum */
    for (int32_t a = 0; rc == QTAIM_OK && a < report->n_attractors; ++a) {
        double d2_min = 1e30;
        for (int32_t j = 0; j < report->search.n_written; ++j) {
            if (cps[j].type == QTAIM_CP_ATTRACTOR) continue;
            double dx = cps[j].xyz[0] - xyz[3 * a], dy = cps[j].xyz[1] - xyz[3 * a + 1];
            double dz = cps[j].xyz[2] - xyz[3 * a + 2], d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < d2_min) d2_min = d2;
        }
        limit[a] = QTAIM_CAPTURE_OF_SADDLE * sqrt(d2_min);
    }
    free(cps);
    double sum_N = 0.0, sum_L = 0.0, max_L = 0.0;
    for (int32_t a = 0; rc == QTAIM_OK && a < report->n_attractors; ++a) {
        qtaim_basin_report r;
        rc = qtaim_attractor_basin(ctx, wfn, report->n_attractors, xyz, limit, a, n_theta, n_phi, tol_N, max_rays,
                                   &basins_out[a], &r);
        if (rc != QTAIM_OK) break;
        if (reports_out) reports_out[a] = r;
        if (!r.converged || r.n_unconverged_panels > 0) ++report->n_unconverged_basins;
        sum_N += basins_out[a].N;
        sum_L += basins_out[a].L;
        if (fabs(basins_out[a].L) > max_L) max_L = fabs(basins_out[a].L);
        ++report->n_basins;
    }
    free(xyz);
    if (rc != QTAIM_OK) {
        report->n_basins = 0;
        report->n_unconverged_basins = 0;
        return rc;
    }
    report->sum_N = sum_N;
    report->closure_residual = sum_N - wfn->nelec;
    report->sum_L = sum_L;
    report->max_abs_L = max_L;
    if (report->n_unconverged_basins > 0) report->status_flags |= QTAIM_DBAS_UNCONVERGED_BASIN;
    return (report->status_flags & (QTAIM_DBAS_PH_MISMATCH | QTAIM_DBAS_UNCONVERGED_BASIN)) ? QTAIM_ERR_CONVERGE
                                                                                             : QTAIM_OK;
}

static void qtaim_report_flat(const qtaim_basin_report *r, double *out9)
{
    out9[0] = r->radial_error_N;
    out9[1] = r->radial_error_L;
    out9[2] = r->radial_error_E;
    out9[3] = r->angular_error_N;
    out9[4] = r->angular_error_E;
    out9[5] = (double)r->n_rays;
    out9[6] = (double)r->n_points;
    out9[7] = (double)r->n_unconverged_panels;
    out9[8] = (double)r->converged;
}

int32_t qtaim_integrate_attractor_basin_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_attractors,
    const double *attractor_xyz,
    int32_t target,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    double *atom_out14,
    double *report_out9)
{
    if (!atom_out14 || !report_out9) return QTAIM_ERR_ARG;
    qtaim_atom_result ar;
    qtaim_basin_report r;
    int32_t rc = qtaim_integrate_attractor_basin(ctx, wfn, n_attractors, attractor_xyz, target, n_theta, n_phi, tol_N,
                                                 max_rays, &ar, &r);
    if (rc != QTAIM_OK) return rc;
    qtaim_atom_flat(&ar, atom_out14);
    qtaim_report_flat(&r, report_out9);
    return QTAIM_OK;
}

int32_t qtaim_integrate_density_basins_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    double *basins_out14,
    double *centers_out3,
    double *reports_out9,
    double *summary_out14)
{
    if (max_basins < 1 || !basins_out14 || !centers_out3 || !reports_out9 || !summary_out14) return QTAIM_ERR_ARG;
    qtaim_atom_result *ar = (qtaim_atom_result *)calloc((size_t)max_basins, sizeof(qtaim_atom_result));
    qtaim_basin_report *r = (qtaim_basin_report *)calloc((size_t)max_basins, sizeof(qtaim_basin_report));
    if (!ar || !r) {
        free(ar);
        free(r);
        return QTAIM_ERR_NOMEM;
    }
    qtaim_density_basins_report s;
    memset(&s, 0, sizeof(s));
    int32_t rc = qtaim_integrate_density_basins(ctx, wfn, NULL, n_theta, n_phi, tol_N, max_rays, max_basins, ar, r, &s);
    if (rc != QTAIM_ERR_ARG) {
        for (int32_t a = 0; a < s.n_basins; ++a) {
            qtaim_atom_flat(&ar[a], &basins_out14[14 * a]);
            memcpy(&centers_out3[3 * a], ar[a].center, 3 * sizeof(double));
            qtaim_report_flat(&r[a], &reports_out9[9 * a]);
        }
        double v[14] = {(double)s.status_flags, (double)s.n_attractors, (double)s.n_nuclear, (double)s.n_non_nuclear,
                        (double)s.n_basins, (double)s.n_nuclei_without_attractor, (double)s.n_nuclei_with_several,
                        (double)s.n_unconverged_basins, s.sum_N, s.n_electrons, s.closure_residual, s.sum_L,
                        s.max_abs_L, (double)s.search.status_flags};
        memcpy(summary_out14, v, sizeof(v));
    }
    free(ar);
    free(r);
    return rc;
}

int32_t qtaim_ray_basin_integrals(
    const qtaim_wfn *wfn,
    int32_t atom,
    const double *dir3,
    double tol_N,
    double tol_E,
    int32_t compute_iqa,
    double *out11)
{
    if (!wfn || !dir3 || !out11 || atom < 0 || atom >= wfn->n_atoms || !(tol_N > 0.0) || !(tol_E > 0.0)) {
        return QTAIM_ERR_ARG;
    }
    if (compute_iqa && wfn->pair_unavailable) return QTAIM_ERR_UNSUPPORTED;
    double len = dir3[0] * dir3[0] + dir3[1] * dir3[1] + dir3[2] * dir3[2];
    if (!(len > 0.0 && len < 1e12)) return QTAIM_ERR_ARG;
    double *att = (double *)malloc(4u * (size_t)wfn->n_atoms * sizeof(double));
    qtaim_wfn_field *u = (qtaim_wfn_field *)calloc(1, sizeof(qtaim_wfn_field));
    if (!att || !u) { free(att); free(u); return QTAIM_ERR_NOMEM; }
    qtaim_basin_field fd;
    int32_t rc = qtaim_wfn_basin_field(wfn, atom, compute_iqa, att, u, &fd);
    qtaim_ray_tol tol = {tol_N, tol_N < QTAIM_BASIN_TOL_L ? tol_N : QTAIM_BASIN_TOL_L, tol_E};
    qtaim_ray_accum a;
    memset(&a, 0, sizeof(a));
    if (rc == QTAIM_OK) {
        int32_t bad_balls = qtaim_basin_fit_capture(&fd, att + 3 * wfn->n_atoms);
        if (bad_balls < 0) rc = bad_balls;
    }
    if (rc == QTAIM_OK) rc = qtaim_basin_ray(&fd, &tol, dir3, &a);
    free(att);
    qtaim_wfn_field_free(u);
    if (rc != QTAIM_OK) return rc;
    out11[0] = a.N;
    out11[1] = a.dip[0]; out11[2] = a.dip[1]; out11[3] = a.dip[2];
    out11[4] = a.vol;
    out11[5] = a.G;
    out11[6] = a.K;
    out11[7] = a.V_IQA;
    out11[8] = a.err_N;
    out11[9] = a.err_L;
    out11[10] = a.err_V;
    return QTAIM_OK;
}

int32_t qtaim_integrate_atom_adaptive_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t atom,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_E,
    int64_t max_rays,
    int32_t compute_iqa,
    double *atom_out14,
    double *report_out9)
{
    if (!atom_out14 || !report_out9) return QTAIM_ERR_ARG;
    qtaim_atom_result ar;
    qtaim_basin_report r;
    int32_t rc = qtaim_integrate_atom_adaptive(ctx, wfn, atom, n_theta, n_phi, tol_N, tol_E, max_rays, compute_iqa,
                                               &ar, &r);
    if (rc != QTAIM_OK) return rc;
    qtaim_atom_flat(&ar, atom_out14);
    qtaim_report_flat(&r, report_out9);
    return QTAIM_OK;
}

int32_t qtaim_integrate_basins_tol(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_L,
    int32_t compute_iqa,
    qtaim_atom_result *atoms_out,
    qtaim_basin_error *errors_out)
{
    if (!wfn || !atoms_out || n_theta < 2 || n_phi < 4 || !(tol_N > 0.0) || !(tol_L > 0.0)) return QTAIM_ERR_ARG;
    int32_t status = QTAIM_OK;
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        qtaim_basin_report r;
        int32_t rc = qtaim_integrate_atom_tol(ctx, wfn, a, n_theta, n_phi, tol_N, tol_L, QTAIM_BASIN_TOL_E,
                                              QTAIM_BASIN_MAX_RAYS, compute_iqa, &atoms_out[a], &r);
        if (rc != QTAIM_OK) return rc;
        if (errors_out) {
            errors_out[a].radial_error_N = r.radial_error_N;
            errors_out[a].radial_error_L = r.radial_error_L;
            errors_out[a].n_points = r.n_points;
            errors_out[a].n_unconverged_panels = r.n_unconverged_panels;
        }
        if (!r.converged) status = QTAIM_ERR_CONVERGE;
    }
    return status;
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
    /* QTAIM_SYM_MAXIMAL: in 1.7.1 every atom is integrated, as in QTAIM_SYM_C1 */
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
    if (rc == QTAIM_OK || rc == QTAIM_ERR_CONVERGE) {
        for (int32_t a = 0; a < wfn->n_atoms; ++a) qtaim_atom_flat(&ar[a], atoms_flat_out + 14 * a);
    }
    free(ar);
    return rc;
}

/* ==================== END src/QTAIM.c ==================== */

/* ==================== BEGIN src/qtaim_basin.c ==================== */
/*
 * qtaim_basin.c -- integration over one atomic basin of a real density seen through callbacks
 * (qtaim_basin_field in qtaim_internal.h): the steepest-ascent partition, the in-basin segments of rays, the
 * adaptive radial rule and the adaptive rule over the directions.
 * SPDX-License-Identifier: MIT
 */

#define QTAIM_RAY_FAR      1e4
#define QTAIM_RAY_EMPTY    1e-10 /* beyond every centre, a ray without IQA ends once rho and rho r^2 are below */
#define QTAIM_RAY_EMPTY_R2 1e-9
#define QTAIM_UNLISTED     0.5   /* bohr: a maximum further than this from every attractor is not in the list */
#define QTAIM_UNLISTED_RHO 1e-8  /* and counts from this density on (the tail maximum of LiF, 4e-6, holds 5e-4 e) */
#define QTAIM_RAY_SHEET    4e-7  /* electrons per steradian that a sheet left unresolved may hold */
#define QTAIM_RAY_FEATURE  1e-3  /* rho r^2 below which a crossing does not shape the angular integrand */
#define QTAIM_BOUNDARY_TOL 3e-7 /* lateral error of one ascent step that places a surface crossing, bohr */
#define QTAIM_PROBE_TOL    1.2e-4 /* the same, for the samples along a ray (owners at a change are confirmed) */

static inline int qtaim_crossed_any_mirror(const qtaim_basin_field *fd, const double pt_in[3], const double cand[3])
{
    for (int32_t im = 0; im < fd->n_mirror; ++im) {
        const double *nm = &fd->mirror_normals[3 * im];
        double s0 = (pt_in[0] - fd->mirror_point[0]) * nm[0]
                  + (pt_in[1] - fd->mirror_point[1]) * nm[1]
                  + (pt_in[2] - fd->mirror_point[2]) * nm[2];
        if (fabs(s0) > 1e-13) {
            double sc = (cand[0] - fd->mirror_point[0]) * nm[0]
                      + (cand[1] - fd->mirror_point[1]) * nm[1]
                      + (cand[2] - fd->mirror_point[2]) * nm[2];
            if (s0 * sc <= 0.0) return 1;
        }
    }
    return 0;
}

/* lowers *gmin to the smallest length on the straight segment between the gradients of two successive points */
static void qtaim_gradient_minimum(const double a[3], const double b[3], double *gmin)
{
    double d[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
    double dd = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    double t = dd > 0.0 ? -(a[0] * d[0] + a[1] * d[1] + a[2] * d[2]) / dd : 0.0;
    t = t < 0.0 ? 0.0 : (t > 1.0 ? 1.0 : t);
    double c[3] = {a[0] + t * d[0], a[1] + t * d[1], a[2] + t * d[2]};
    double n = sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]);
    if (n < *gmin) *gmin = n;
}

/* distance of the farthest attractor or centre from the origin of the rays */
static double qtaim_basin_reach(const qtaim_basin_field *fd)
{
    double reach = 0.0;
    for (int32_t k = 0; k < fd->n_attr + fd->n_center; ++k) {
        const double *c = k < fd->n_attr ? &fd->attr_xyz[3 * k] : &fd->center_xyz[3 * (k - fd->n_attr)];
        double dx = c[0] - fd->origin[0], dy = c[1] - fd->origin[1], dz = c[2] - fd->origin[2];
        double d = sqrt(dx * dx + dy * dy + dz * dz);
        if (d > reach) reach = d;
    }
    return reach;
}

/* the listed attractor nearest to x; of equal distances the first */
static int32_t qtaim_nearest_attractor(const qtaim_basin_field *fd, const double x[3])
{
    int32_t best = 0;
    double d_best = 1e300;
    for (int32_t a = 0; a < fd->n_attr; ++a) {
        double dx = x[0] - fd->attr_xyz[3 * a + 0];
        double dy = x[1] - fd->attr_xyz[3 * a + 1];
        double dz = x[2] - fd->attr_xyz[3 * a + 2];
        double d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < d_best) { d_best = d2; best = a; }
    }
    return best;
}

/* An ascent from start that stopped at cur, d from the nearest attractor. If it stopped on a maximum of density 1e-8
 * or more that the list lacks (further than QTAIM_UNLISTED from every attractor), start goes to the listed attractor
 * nearest to start: the basin of such a maximum is shared among the listed attractors by distance from them, on
 * every call path. The attractor nearest to the stopping point would be decided by rounding where that maximum is
 * equally far from two of them, as midway between the nuclei of Li2. *unlisted_out, when given, is then set. Any
 * other stop goes to the attractor nearest to cur. */
static int32_t qtaim_ascent_stopped(const qtaim_basin_field *fd, const double start[3], const double cur[3],
                                    int32_t nearest, double d, double *scratch, int *unlisted_out)
{
    if (d > QTAIM_UNLISTED) {
        double top, g[3];
        fd->log_density(fd->user, cur, scratch, &top, g);
        int maximum = top >= log(QTAIM_UNLISTED_RHO);
        for (int k = 0; k < 6 && maximum; ++k) {
            double x[3] = {cur[0], cur[1], cur[2]}, v;
            x[k / 2] += (k % 2) ? 0.05 : -0.05;
            fd->log_density(fd->user, x, scratch, &v, g);
            maximum = v < top;
        }
        if (maximum) {
            if (unlisted_out) *unlisted_out = 1;
            return qtaim_nearest_attractor(fd, start);
        }
    }
    return nearest;
}

/* Adaptive 3rd-order Bogacki-Shampine RK23 (FSAL) steepest-ascent basin owner
 * with embedded 2nd-order curvature/lateral error control, Pin(4,4) mirror guards,
 * and scale-proportional vacuum tail acceleration. */
QTAIM_INTERNAL int32_t qtaim_basin_owner(
    const qtaim_basin_field *fd,
    const double pt_in[3],
    double lat_tol,
    double *scratch,
    double *gmin_out, /* may be NULL: the smallest |grad ln rho| met on the way */
    int *unlisted_out)
{
    const double *att_xyz = fd->attr_xyz, *att_cap = fd->attr_cap;
    if (gmin_out) *gmin_out = 1e30;
    if (fd->n_attr <= 1 && qtaim_basin_reach(fd) == 0.0) return 0;
    double cur[3] = {pt_in[0], pt_in[1], pt_in[2]};
    double rho_cur = 0.0, g1[3] = {0.0}; /* ln(rho), grad(rho)/rho */
    fd->log_density(fd->user, cur, scratch, &rho_cur, g1);

    /* Start cautiously near probed IAS points; grow smoothly in straight funnels */
    double h = 0.035;
    if (gmin_out) *gmin_out = sqrt(g1[0] * g1[0] + g1[1] * g1[1] + g1[2] * g1[2]);

    for (int step = 0; step < 6000; ++step) {
        double d1 = 1e30;
        int32_t min_a = 0;
        for (int32_t a = 0; a < fd->n_attr; ++a) {
            double dx = cur[0] - att_xyz[3 * a + 0];
            double dy = cur[1] - att_xyz[3 * a + 1];
            double dz = cur[2] - att_xyz[3 * a + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < d1) { d1 = d; min_a = a; }
        }
        if (d1 < att_cap[min_a]) return min_a;

        double gn1 = sqrt(g1[0] * g1[0] + g1[1] * g1[1] + g1[2] * g1[2]);
        if (gn1 < 1e-14) return qtaim_ascent_stopped(fd, pt_in, cur, min_a, d1, scratch, unlisted_out);
        double k1[3] = {g1[0] / gn1, g1[1] / gn1, g1[2] / gn1};

        double h_max = (d1 > 4.0)
            ? 0.18 * d1
            : ((0.35 * d1 < 0.22) ? (0.35 * d1) : 0.22);
        double step_tol = (d1 > 4.0) ? (lat_tol * 0.25 * d1) : lat_tol;
        double sl = (h < h_max) ? h : h_max;

        int accepted = 0;
        for (int bt = 0; bt < 24; ++bt) {
            double p2[3] = {cur[0] + 0.5 * sl * k1[0], cur[1] + 0.5 * sl * k1[1], cur[2] + 0.5 * sl * k1[2]};
            if (qtaim_crossed_any_mirror(fd, pt_in, p2) && sl > 1e-6) {
                sl *= 0.45; h = sl; continue;
            }
            double g2[3] = {0.0};
            double ln_p2;
            fd->log_density(fd->user, p2, scratch, &ln_p2, g2);
            double gn2 = sqrt(g2[0] * g2[0] + g2[1] * g2[1] + g2[2] * g2[2]);
            if ((gn2 < 1e-14 || (g2[0] * k1[0] + g2[1] * k1[1] + g2[2] * k1[2]) < 0.25 * gn2) && sl > 1e-4) {
                sl *= 0.45; h = sl; continue;
            }
            double k2[3] = {
                (gn2 > 1e-14) ? (g2[0] / gn2) : k1[0],
                (gn2 > 1e-14) ? (g2[1] / gn2) : k1[1],
                (gn2 > 1e-14) ? (g2[2] / gn2) : k1[2]
            };

            double p3[3] = {cur[0] + 0.75 * sl * k2[0], cur[1] + 0.75 * sl * k2[1], cur[2] + 0.75 * sl * k2[2]};
            if (qtaim_crossed_any_mirror(fd, pt_in, p3) && sl > 1e-6) {
                sl *= 0.45; h = sl; continue;
            }
            double g3[3] = {0.0};
            double ln_p3;
            fd->log_density(fd->user, p3, scratch, &ln_p3, g3);
            double gn3 = sqrt(g3[0] * g3[0] + g3[1] * g3[1] + g3[2] * g3[2]);
            double k3[3] = {
                (gn3 > 1e-14) ? (g3[0] / gn3) : k2[0],
                (gn3 > 1e-14) ? (g3[1] / gn3) : k2[1],
                (gn3 > 1e-14) ? (g3[2] / gn3) : k2[2]
            };

            double dx = (2.0 * k1[0] + 3.0 * k2[0] + 4.0 * k3[0]) / 9.0;
            double dy = (2.0 * k1[1] + 3.0 * k2[1] + 4.0 * k3[1]) / 9.0;
            double dz = (2.0 * k1[2] + 3.0 * k2[2] + 4.0 * k3[2]) / 9.0;
            double cand[3] = {cur[0] + sl * dx, cur[1] + sl * dy, cur[2] + sl * dz};
            if (qtaim_crossed_any_mirror(fd, pt_in, cand)) {
                sl *= 0.45; h = sl; continue;
            }

            double rho_cand = 0.0, g4[3] = {0.0};
            fd->log_density(fd->user, cand, scratch, &rho_cand, g4);
            double gn4 = sqrt(g4[0] * g4[0] + g4[1] * g4[1] + g4[2] * g4[2]);
            double k4[3] = {
                (gn4 > 1e-14) ? (g4[0] / gn4) : k3[0],
                (gn4 > 1e-14) ? (g4[1] / gn4) : k3[1],
                (gn4 > 1e-14) ? (g4[2] / gn4) : k3[2]
            };

            double ex = sl * (-5.0 * k1[0] + 6.0 * k2[0] + 8.0 * k3[0] - 9.0 * k4[0]) / 72.0;
            double ey = sl * (-5.0 * k1[1] + 6.0 * k2[1] + 8.0 * k3[1] - 9.0 * k4[1]) / 72.0;
            double ez = sl * (-5.0 * k1[2] + 6.0 * k2[2] + 8.0 * k3[2] - 9.0 * k4[2]) / 72.0;
            double err = sqrt(ex * ex + ey * ey + ez * ez);

            double g_proj = g4[0] * dx + g4[1] * dy + g4[2] * dz;
            int mono_ok = rho_cand > rho_cur; /* rho_cur, rho_cand are ln(rho) */
            if (mono_ok && g_proj >= 0.0 && (err <= step_tol || sl <= 1e-4)) {
                cur[0] = cand[0]; cur[1] = cand[1]; cur[2] = cand[2];
                rho_cur = rho_cand;
                if (gmin_out) qtaim_gradient_minimum(g1, g4, gmin_out);
                g1[0] = g4[0]; g1[1] = g4[1]; g1[2] = g4[2];
                if (err < 1e-12) {
                    h = (sl * 2.2 < h_max) ? (sl * 2.2) : h_max;
                } else {
                    double fac = 0.88 * cbrt(step_tol / err);
                    if (fac < 0.8) fac = 0.8;
                    if (fac > 2.2) fac = 2.2;
                    h = (sl * fac < h_max) ? (sl * fac) : h_max;
                }
                accepted = 1;
                break;
            }
            if (err > step_tol && sl > 1e-4) {
                double fac = 0.85 * cbrt(step_tol / err);
                if (fac < 0.25) fac = 0.25;
                if (fac > 0.70) fac = 0.70;
                sl *= fac;
                h = sl;
                continue;
            }
            if (sl <= 2e-4) {
                double ce[3] = {cur[0] + 0.5 * sl * k1[0], cur[1] + 0.5 * sl * k1[1], cur[2] + 0.5 * sl * k1[2]};
                if (!qtaim_crossed_any_mirror(fd, pt_in, ce)) {
                    double rce = 0.0, gce[3] = {0.0};
                    fd->log_density(fd->user, ce, scratch, &rce, gce);
                    if (rce > rho_cur) {
                        cur[0] = ce[0]; cur[1] = ce[1]; cur[2] = ce[2];
                        rho_cur = rce;
                        if (gmin_out) qtaim_gradient_minimum(g1, gce, gmin_out);
                        g1[0] = gce[0]; g1[1] = gce[1]; g1[2] = gce[2];
                        h = 0.5 * sl;
                        accepted = 1;
                        break;
                    }
                }
            }
            sl *= 0.5;
            h = sl;
        }
        if (!accepted) return qtaim_ascent_stopped(fd, pt_in, cur, min_a, d1, scratch, unlisted_out);
    }

    double min_d = 1e30;
    int32_t min_a = 0;
    for (int32_t a = 0; a < fd->n_attr; ++a) {
        double dx = cur[0] - att_xyz[3 * a + 0];
        double dy = cur[1] - att_xyz[3 * a + 1];
        double dz = cur[2] - att_xyz[3 * a + 2];
        double d = dx * dx + dy * dy + dz * dz;
        if (d < min_d) { min_d = d; min_a = a; }
    }
    return qtaim_ascent_stopped(fd, pt_in, cur, min_a, sqrt(min_d), scratch, unlisted_out);
}

/* ---- capture radii ---- */
#define QTAIM_CAPTURE_MIN   1e-5
#define QTAIM_CAPTURE_REACH 6.0 /* bohr: attractors towards which a ball is also sampled */

static int qtaim_capture_sample(const qtaim_basin_field *fd, const double *cap, double *tmp, int32_t a, double r,
                                const double u[3], double *scratch)
{
    qtaim_basin_field f = *fd;
    memcpy(tmp, cap, (size_t)fd->n_attr * sizeof(double));
    tmp[a] = 0.125 * r;
    f.attr_cap = tmp;
    const double *c = &fd->attr_xyz[3 * a];
    double x[3] = {c[0] + r * u[0], c[1] + r * u[1], c[2] + r * u[2]};
    /* an ascent that ends on a maximum the list lacks does not end on the ball's attractor, whoever it is given to */
    int unlisted = 0;
    int32_t owner = qtaim_basin_owner(&f, x, QTAIM_BOUNDARY_TOL, scratch, NULL, &unlisted);
    return owner == a && !unlisted;
}

static int qtaim_capture_ball(const qtaim_basin_field *fd, const double *cap, double *tmp, int32_t a, double r,
                              double *scratch)
{
    for (int i = -1; i <= 1; ++i) {
        for (int j = -1; j <= 1; ++j) {
            for (int k = -1; k <= 1; ++k) {
                if (!i && !j && !k) continue;
                double n = sqrt((double)(i * i + j * j + k * k)), u[3] = {i / n, j / n, k / n};
                if (!qtaim_capture_sample(fd, cap, tmp, a, r, u, scratch)) return 0;
            }
        }
    }
    for (int32_t b = 0; b < fd->n_attr; ++b) {
        if (b == a) continue;
        double u[3], d2 = 0.0;
        for (int q = 0; q < 3; ++q) {
            u[q] = fd->attr_xyz[3 * b + q] - fd->attr_xyz[3 * a + q];
            d2 += u[q] * u[q];
        }
        if (!(d2 > 0.0) || d2 > QTAIM_CAPTURE_REACH * QTAIM_CAPTURE_REACH) continue;
        for (int sign = 0; sign < 2; ++sign) {
            double s = (sign ? -1.0 : 1.0) / sqrt(d2), v[3] = {s * u[0], s * u[1], s * u[2]};
            if (!qtaim_capture_sample(fd, cap, tmp, a, r, v, scratch)) return 0;
        }
    }
    return 1;
}

QTAIM_INTERNAL int32_t qtaim_basin_fit_capture(const qtaim_basin_field *fd, double *cap)
{
    if (fd->n_attr <= 1) return 0;
    double *scratch = (double *)malloc((size_t)fd->n_scratch * sizeof(double));
    double *tmp = (double *)malloc((size_t)fd->n_attr * sizeof(double));
    if (!scratch || !tmp) {
        free(scratch);
        free(tmp);
        return QTAIM_ERR_NOMEM;
    }
    int32_t bad = 0;
    for (int32_t a = 0; a < fd->n_attr; ++a) {
        double r = cap[a];
        int ok = qtaim_capture_ball(fd, cap, tmp, a, r, scratch), reduced = 0;
        while (!ok && 0.25 * r >= QTAIM_CAPTURE_MIN) {
            r *= 0.25;
            reduced = 1;
            ok = qtaim_capture_ball(fd, cap, tmp, a, r, scratch);
        }
        if (!ok) ++bad;
        if (reduced) cap[a] = 0.25 * r;
    }
    free(scratch);
    free(tmp);
    return bad;
}

/* ---- all segments of one ray that lie in the basin ----
 * Ownership is probed outwards: 0.3 bohr steps to 8 bohr, then steps of 30 percent of r, shortened to 30 percent
 * of the distance to any centre more than 6 bohr from the origin (at least 0.3 bohr). With IQA probing goes on to
 * QTAIM_RAY_FAR, and a ray still inside there is inside to infinity: that far out the steepest-ascent partition
 * depends on the direction only. Without IQA probing ends past every centre once the density is negligible, and a
 * ray still inside ends there: nothing is claimed beyond the last point whose owner is known. */
/* The segment finder of one ray: the crossings of the ray's own basin.
 *
 * Ownership is sampled along the ray and every change between two samples is bisected. Two things hide between
 * samples. A sheet of our basin can separate two foreign basins that meet no interatomic surface of their own:
 * intervals between two different foreign owners are therefore bisected too, until a hidden sheet could hold no
 * more than QTAIM_RAY_SHEET electrons per steradian. And a ray can dip through a surface and back between two
 * samples with one owner: each ascent reports the smallest |grad ln rho| it met, which falls to zero on an
 * interatomic surface (its ascent ends at a critical point), so a local minimum of it along the ray is followed
 * down until the owner changes or the minimum is seen to stay away from zero.
 *
 * Samples are ascended at QTAIM_PROBE_TOL, which can put a point close to a surface into the wrong basin. Every
 * sample on either side of a change of owner is therefore ascended again at QTAIM_BOUNDARY_TOL, and so is every
 * point placed by bisection; an owner that changes on confirmation reopens the intervals on both of its sides. A
 * crossing is recorded only between two such confirmed points (a coarse owner kept as the end of a bracket once moved
 * a crossing of a ray of ethane by 2.2e-3 bohr). */
#define QTAIM_RAY_NPROBE 512
#define QTAIM_RAY_NLIST  (4 * QTAIM_RAY_NPROBE) /* the probes of the scan and those placed between them */
#define QTAIM_RAY_NCROSS (2 * QTAIM_RAY_NSEG)
#define QTAIM_RAY_DIP    0.7 /* minima of |grad ln rho| below this are followed */

typedef struct qtaim_probe {
    double  r;
    double  g;     /* smallest |grad ln rho| on the ascent from r */
    int32_t owner;
    int32_t fine;  /* the ascent ran at QTAIM_BOUNDARY_TOL */
} qtaim_probe;

typedef struct qtaim_ray_scan {
    const qtaim_basin_field *fd;
    const double    *dir;
    double          *scratch;
    int              overflow;
    int              unlisted; /* some ascent ended on a maximum that is not in the list */
    int              n;        /* probes in p, in order of r */
    qtaim_probe      p[QTAIM_RAY_NLIST];
} qtaim_ray_scan;

static qtaim_probe qtaim_ray_probe(qtaim_ray_scan *s, double r, double lat_tol)
{
    const double *ctr = s->fd->origin;
    double pt[3] = {ctr[0] + r * s->dir[0], ctr[1] + r * s->dir[1], ctr[2] + r * s->dir[2]};
    qtaim_probe p;
    p.r = r;
    p.owner = qtaim_basin_owner(s->fd, pt, lat_tol, s->scratch, &p.g, &s->unlisted);
    p.fine = lat_tol <= QTAIM_BOUNDARY_TOL;
    return p;
}

/* puts q into the list in order of r; 0 when the list is full */
static int qtaim_ray_insert(qtaim_ray_scan *s, qtaim_probe q)
{
    if (s->n >= QTAIM_RAY_NLIST) {
        s->overflow = 1;
        return 0;
    }
    int i = s->n;
    while (i > 0 && s->p[i - 1].r > q.r) {
        s->p[i] = s->p[i - 1];
        --i;
    }
    s->p[i] = q;
    ++s->n;
    return 1;
}

/* rho r^2: electrons per steradian and bohr */
static double qtaim_ray_density(const qtaim_ray_scan *s, double r)
{
    const double *ctr = s->fd->origin;
    double pt[3] = {ctr[0] + r * s->dir[0], ctr[1] + r * s->dir[1], ctr[2] + r * s->dir[2]};
    return s->fd->density(s->fd->user, pt, s->scratch) * r * r;
}

static double qtaim_ray_density_max(const qtaim_ray_scan *s, double a, double m, double b)
{
    double fa = qtaim_ray_density(s, a), fm = qtaim_ray_density(s, m), fb = qtaim_ray_density(s, b);
    double f = fa > fm ? fa : fm;
    return f > fb ? f : fb;
}

/* Every change of owner between neighbouring probes of the list is bisected, at QTAIM_BOUNDARY_TOL, down to the
 * width at which a crossing is placed (between two foreign owners only until a hidden sheet of our basin could hold
 * no more than QTAIM_RAY_SHEET). A coarse ascent close to a surface can end in the wrong basin, so both probes of a
 * change are first confirmed at QTAIM_BOUNDARY_TOL. A probe whose owner changes on confirmation makes both of its
 * intervals candidates again; the passes repeat until every change is bracketed by confirmed probes at its width. */
static void qtaim_ray_settle(qtaim_ray_scan *s)
{
    int32_t target = s->fd->target;
    while (!s->overflow) {
        int changed = 0;
        for (int i = 0; i + 1 < s->n; ++i) {
            if (s->p[i].owner == s->p[i + 1].owner) continue;
            for (int k = i; k <= i + 1; ++k) {
                if (s->p[k].fine) continue;
                s->p[k] = qtaim_ray_probe(s, s->p[k].r, QTAIM_BOUNDARY_TOL);
                changed = 1;
            }
        }
        if (changed) continue;
        for (int i = 0; i + 1 < s->n && !s->overflow; ++i) {
            qtaim_probe lo = s->p[i], hi = s->p[i + 1];
            if (lo.owner == hi.owner) continue;
            double w = hi.r - lo.r, mid = 0.5 * (lo.r + hi.r);
            if (w <= 2e-6 * (1.0 + lo.r * lo.r / 16.0)) continue;
            if (lo.owner != target && hi.owner != target &&
                qtaim_ray_density_max(s, lo.r, mid, hi.r) * w <= QTAIM_RAY_SHEET) {
                continue;
            }
            if (!qtaim_ray_insert(s, qtaim_ray_probe(s, mid, QTAIM_BOUNDARY_TOL))) break;
            changed = 1;
            ++i; /* the new probe's own intervals wait for the next pass */
        }
        if (!changed) break;
    }
}

/* a, m, b share one owner and m has the smallest g: closes in on the minimum until the owner changes. Every probe
 * joins the list; an apparent change is confirmed at QTAIM_BOUNDARY_TOL before the search stops on it. */
static void qtaim_ray_dip(qtaim_ray_scan *s, qtaim_probe a, qtaim_probe m, qtaim_probe b)
{
    for (int it = 0; it < 40 && !s->overflow; ++it) {
        double fall = a.g - m.g > b.g - m.g ? a.g - m.g : b.g - m.g;
        if (m.g > 2.0 * fall) return; /* it stays away from zero */
        if (qtaim_ray_density_max(s, a.r, m.r, b.r) * (b.r - a.r) <= QTAIM_RAY_SHEET) return;
        int right = b.r - m.r > m.r - a.r;
        double r = right ? m.r + 0.381966011250105 * (b.r - m.r) : m.r - 0.381966011250105 * (m.r - a.r);
        qtaim_probe x = qtaim_ray_probe(s, r, b.r - a.r > 0.02 ? QTAIM_PROBE_TOL : QTAIM_BOUNDARY_TOL);
        if (x.owner != m.owner && !x.fine) x = qtaim_ray_probe(s, r, QTAIM_BOUNDARY_TOL);
        if (!qtaim_ray_insert(s, x)) return;
        if (x.owner != m.owner) return; /* the change is settled with the others */
        if (x.g < m.g) {
            if (right) a = m; else b = m;
            m = x;
        } else {
            if (right) b = x; else a = x;
        }
    }
}

/* the step to the probe after the one at r */
static double qtaim_ray_step(const qtaim_basin_field *fd, const double dir[3], double r)
{
    if (r < 0.3) return 0.3 - r;
    if (r < 8.0) return 0.3;
    double h = 0.3 * r;
    for (int32_t k = 0; k < fd->n_attr + fd->n_center; ++k) {
        const double *c = k < fd->n_attr ? &fd->attr_xyz[3 * k] : &fd->center_xyz[3 * (k - fd->n_attr)];
        double far2 = 0.0, near2 = 0.0;
        for (int q = 0; q < 3; ++q) {
            double u = c[q] - fd->origin[q], v = u - r * dir[q];
            far2 += u * u;
            near2 += v * v;
        }
        if (far2 > 36.0) {
            double hc = 0.3 * sqrt(near2);
            if (hc < 0.3) hc = 0.3;
            if (hc < h) h = hc;
        }
    }
    return h;
}

/* seg[2 k], seg[2 k + 1]: start and end of segment k; an end < 0 means infinity. cross receives the crossings in
 * order of increasing radius. unresolved is set when the segments cannot be vouched for: an ascent ended on a
 * maximum missing from the list, or the probes ran out before the ray had left every centre behind. Returns the
 * number of segments, or -1 when the probe list cannot be allocated (the ray is then not traced at all). */
static int qtaim_ray_segments(const qtaim_basin_field *fd, const double dir[3], int32_t to_infinity, double *scratch,
                              double *seg, qtaim_crossing *cross, int *n_cross, int *overflow, int *unresolved)
{
    seg[0] = 0.0;
    seg[1] = -1.0;
    *overflow = 0;
    *unresolved = 0;
    *n_cross = 0;
    double reach = qtaim_basin_reach(fd);
    if (fd->n_attr <= 1 && reach == 0.0) return 1; /* one centre: all of space */
    qtaim_ray_scan *s = (qtaim_ray_scan *)malloc(sizeof(qtaim_ray_scan));
    if (!s) return -1;
    s->fd = fd; s->dir = dir; s->scratch = scratch; s->overflow = 0; s->unlisted = 0;
    double cap = fd->attr_cap[fd->target];
    double r_far = 100.0 * reach > QTAIM_RAY_FAR ? 100.0 * reach : QTAIM_RAY_FAR; /* "far" is a windows.h macro */
    s->p[0].r = (0.5 * cap < 0.04) ? (0.5 * cap) : 0.04;
    s->p[0].owner = fd->target;
    s->p[0].g = 1e30;
    s->p[0].fine = 1;
    s->n = 1;
    int ended = 0;
    double r = 0.12;
    while (!ended && s->n < QTAIM_RAY_NPROBE) {
        if (r >= r_far) {
            r = r_far;
            ended = 1;
        }
        s->p[s->n++] = qtaim_ray_probe(s, r, QTAIM_PROBE_TOL);
        /* without the field energy only the density matters: past every centre, where it only falls, an empty
         * tail ends the ray */
        if (!to_infinity && r > 4.0 && r > reach + 4.0) {
            double f = qtaim_ray_density(s, r);
            if (f < QTAIM_RAY_EMPTY * r * r && f < QTAIM_RAY_EMPTY_R2) ended = 1;
        }
        r += qtaim_ray_step(fd, dir, r);
    }
    int n_scan = s->n;
    double r_last = s->p[n_scan - 1].r;
    /* the scan as it was probed: dips are looked for in it while probes join the list */
    qtaim_probe *scan = (qtaim_probe *)malloc((size_t)n_scan * sizeof(qtaim_probe));
    if (!scan) {
        free(s);
        return -1;
    }
    memcpy(scan, s->p, (size_t)n_scan * sizeof(qtaim_probe));
    for (int i = 1; i + 1 < n_scan && !s->overflow; ++i) {
        const qtaim_probe *a = &scan[i - 1], *m = &scan[i], *b = &scan[i + 1];
        if (a->owner == m->owner && b->owner == m->owner && m->g < QTAIM_RAY_DIP && m->g <= a->g && m->g < b->g) {
            qtaim_ray_dip(s, *a, *m, *b);
        }
    }
    free(scan);
    qtaim_ray_settle(s);
    int nc = 0, ov = s->overflow;
    for (int i = 0; i + 1 < s->n; ++i) {
        const qtaim_probe *a = &s->p[i], *b = &s->p[i + 1];
        if ((a->owner == fd->target) == (b->owner == fd->target)) continue;
        if (nc < QTAIM_RAY_NCROSS) {
            cross[nc].r = 0.5 * (a->r + b->r);
            cross[nc].neighbor = a->owner == fd->target ? b->owner : a->owner;
            ++nc;
        } else {
            ov = 1;
        }
    }
    *unresolved = s->unlisted || !ended;
    free(s);
    *n_cross = nc;
    int n = 0;
    for (int k = 0; k < nc; k += 2) {
        seg[2 * n] = k ? cross[k - 1].r : 0.0;
        seg[2 * n + 1] = cross[k].r;
        ++n;
    }
    /* an even number of crossings leaves the ray inside beyond the last one */
    if (nc % 2 == 0) {
        if (n < QTAIM_RAY_NSEG) {
            seg[2 * n] = nc ? cross[nc - 1].r : 0.0;
            seg[2 * n + 1] = (to_infinity && ended) ? -1.0 : r_last;
            ++n;
        } else {
            ov = 1;
        }
    }
    *overflow = ov;
    return n;
}

/* ---- composite adaptive radial quadrature of one ray (Gauss-Kronrod 7/15) ----
 * Panels: logarithmic in r from QTAIM_RAY_RMIN to 2/Z (the nuclear core, break points scaled by 1/Z), linear
 * above (logarithmic again beyond 7 bohr), and for an unbounded segment a last panel r = r0 + s v/(1 - v) with
 * s = max(2, r0), which maps the algebraic r^-4 tail of the IQA field energy onto a smooth integrand. A panel is
 * bisected until the Kronrod and Gauss values of the population, of the Lagrangian int (K - G) and, with IQA, of
 * G + V_IQA agree to its share of the tolerance. */
#define QTAIM_RAY_RMIN  1e-8
#define QTAIM_RAY_DEPTH 14

typedef struct qtaim_rpanel {
    double  a, b;
    double  r0;       /* offset of the unbounded map */
    int32_t kind;     /* 0: variable ln r, 1: r, 2: unbounded */
    int32_t depth;
} qtaim_rpanel;

static void qtaim_ray_panel(const qtaim_basin_field *fd, const double *dir, const qtaim_rpanel *pn, double *scratch,
                            qtaim_ray_accum *k_out, double *dN, double *dL, double *dV)
{
    static const double xk[8] = {0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
                                 0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
                                 0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
                                 0.207784955007898467600689403773245, 0.000000000000000000000000000000000};
    static const double wk[8] = {0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
                                 0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
                                 0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
                                 0.204432940075298892414161999234649, 0.209482141084727828012999174891714};
    static const double wg[4] = {0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
                                 0.381830050505118944950369775488975, 0.417959183673469387755102040816327};
    qtaim_ray_accum acc;
    memset(&acc, 0, sizeof(acc));
    double gN = 0.0, gL = 0.0, gE = 0.0, mid = 0.5 * (pn->a + pn->b), half = 0.5 * (pn->b - pn->a);
    for (int i = 0; i < 15; ++i) {
        int m = i < 8 ? i : 14 - i;
        double v = mid + (i < 8 ? -half : half) * xk[m];
        double rv, drdv;
        if (pn->kind == 0) {
            rv = exp(v);
            drdv = rv;
        } else if (pn->kind == 1) {
            rv = v;
            drdv = 1.0;
        } else {
            double om = 1.0 - v;
            double sc = pn->r0 > 2.0 ? pn->r0 : 2.0;
            rv = pn->r0 + sc * v / om;
            drdv = sc / (om * om);
        }
        if (!(rv < 1e12)) continue;
        double pt[3] = {fd->origin[0] + rv * dir[0], fd->origin[1] + rv * dir[1], fd->origin[2] + rv * dir[2]};
        double jac = half * drdv * rv * rv;
        double w = wk[m] * jac;
        double val[4]; /* rho, G, K, V_IQA */
        fd->sample(fd->user, pt, scratch, val);
        double rho_v = val[0], g_v = val[1], k_v = val[2], u_iqa = val[3];
        acc.N += w * rho_v;
        acc.dip[0] -= w * (rv * dir[0]) * rho_v;
        acc.dip[1] -= w * (rv * dir[1]) * rho_v;
        acc.dip[2] -= w * (rv * dir[2]) * rho_v;
        if (rho_v >= 0.001) acc.vol += w;
        acc.G += w * g_v;
        acc.K += w * k_v;
        acc.V_IQA += w * u_iqa;
        if (m % 2 == 1) { /* the embedded 7-point Gauss rule */
            double q = wg[m / 2] * jac;
            gN += q * rho_v;
            gL += q * (k_v - g_v);
            if (fd->compute_iqa) gE += q * (g_v + u_iqa);
        }
    }
    acc.n_points = 15;
    *dN = fabs(acc.N - gN);
    *dL = fabs((acc.K - acc.G) - gL);
    *dV = fd->compute_iqa ? fabs((acc.G + acc.V_IQA) - gE) : 0.0;
    *k_out = acc;
}

static void qtaim_ray_accum_add(qtaim_ray_accum *t, const qtaim_ray_accum *k, double w)
{
    t->N += w * k->N;
    for (int q = 0; q < 3; ++q) t->dip[q] += w * k->dip[q];
    t->vol += w * k->vol;
    t->G += w * k->G;
    t->K += w * k->K;
    t->V_IQA += w * k->V_IQA;
    t->err_N += fabs(w) * k->err_N;
    t->err_L += fabs(w) * k->err_L;
    t->err_V += fabs(w) * k->err_V;
    t->n_points += k->n_points;
    t->n_unconverged += k->n_unconverged;
}

/* adds the integrals over [r0, r1] of one ray to tot (r1 < 0: to infinity) */
static void qtaim_ray_radial(const qtaim_basin_field *fd, const qtaim_ray_tol *tol, const double *dir, double r0, double r1,
                             double *scratch, qtaim_ray_accum *tot)
{
    double Z = fd->origin_Z;
    if (!(Z > 1.0)) Z = 1.0;
    double r_end = r1 < 0.0 ? 1e300 : r1;
    qtaim_rpanel stack[16];
    int n0 = 0;
    const double brk[9] = {1e-3 / Z, 1e-2 / Z, 0.1 / Z, 0.5 / Z, 2.0 / Z, 8.0 / Z < 1.5 ? 8.0 / Z : 1.5, 1.5, 3.5, 7.0};
    double lo = r0 > QTAIM_RAY_RMIN ? r0 : QTAIM_RAY_RMIN;
    for (int i = 0; i < 9 && lo < r_end; ++i) {
        double hi = brk[i] > r_end ? r_end : brk[i];
        if (hi > lo) {
            qtaim_rpanel p = {lo, hi, 0.0, 1, 0};
            if (i < 5) { p.a = log(lo); p.b = log(hi); p.kind = 0; }
            stack[n0++] = p;
            lo = hi;
        }
    }
    if (lo < r_end) {
        if (r1 < 0.0) {
            qtaim_rpanel p = {0.0, 1.0, lo, 2, 0};
            stack[n0++] = p;
        } else {
            qtaim_rpanel p = {log(lo), log(r_end), 0.0, 0, 0};
            stack[n0++] = p;
        }
    }
    /* each initial panel gets an equal share of the per-steradian tolerance */
    double per = 1.0 / (4.0 * QTAIM_PI) / 8.0;
    double share_N = tol->N * per, share_L = tol->L * per, share_E = tol->E * per;
    for (int ip = 0; ip < n0; ++ip) {
        qtaim_rpanel work[QTAIM_RAY_DEPTH + 2];
        int sp = 0;
        work[sp++] = stack[ip];
        while (sp > 0) {
            qtaim_rpanel p = work[--sp];
            qtaim_ray_accum k;
            double dN, dL, dV;
            qtaim_ray_panel(fd, dir, &p, scratch, &k, &dN, &dL, &dV);
            double scale = ldexp(1.0, -p.depth);
            int good = dN <= share_N * scale && dL <= share_L * scale && dV <= share_E * scale;
            if (!good && p.depth < QTAIM_RAY_DEPTH) {
                tot->n_points += k.n_points;
                double c = 0.5 * (p.a + p.b);
                qtaim_rpanel right = p, left = p;
                right.a = c; left.b = c;
                right.depth = left.depth = p.depth + 1;
                work[sp++] = right;
                work[sp++] = left;
                continue;
            }
            k.err_N = dN;
            k.err_L = dL;
            k.err_V = dV;
            k.n_unconverged = good ? 0 : 1;
            qtaim_ray_accum_add(tot, &k, 1.0);
        }
    }
}


/* ---- one direction ---- */

typedef struct qtaim_ray_out {
    qtaim_ray_accum a;   /* per steradian, in-basin segments only */
    int             unresolved;
    int             nomem; /* the ray could not be traced: an allocation failed */
    uint64_t        sig; /* which interatomic surfaces the ray meets, and in what order */
} qtaim_ray_out;

/* integrate 0: only the signature, for rays that serve to place a change of surfaces */
static void qtaim_ray_eval(const qtaim_basin_field *fd, const qtaim_ray_tol *tol, const double dir[3], int integrate,
                           double *scratch, qtaim_ray_out *out)
{
    double seg[2 * QTAIM_RAY_NSEG + 2];
    qtaim_crossing cross[2 * QTAIM_RAY_NSEG];
    int n_cross = 0, overflow = 0, unresolved = 0;
    int ns = qtaim_ray_segments(fd, dir, fd->compute_iqa, scratch, seg, cross, &n_cross, &overflow, &unresolved);
    memset(out, 0, sizeof(*out));
    if (ns < 0) { /* no ray at all: the caller returns QTAIM_ERR_NOMEM */
        out->nomem = 1;
        out->unresolved = 1;
        return;
    }
    out->unresolved = unresolved || overflow;
    for (int k = 0; integrate && k < ns; ++k) {
        qtaim_ray_radial(fd, tol, dir, seg[2 * k], seg[2 * k + 1], scratch, &out->a);
    }
    out->a.n_unconverged += overflow;
    /* crossings of negligible density do not shape the integrand */
    uint64_t sig = 1;
    for (int k = 0; k < n_cross; ++k) {
        double r = cross[k].r;
        double pt[3] = {fd->origin[0] + r * dir[0], fd->origin[1] + r * dir[1], fd->origin[2] + r * dir[2]};
        if (fd->density(fd->user, pt, scratch) * r * r < QTAIM_RAY_FEATURE) continue;
        sig = sig * 1000003u + (uint64_t)(2 * cross[k].neighbor + (k & 1) + 1);
    }
    out->sig = sig;
}

int32_t qtaim_basin_ray(const qtaim_basin_field *fd, const qtaim_ray_tol *t, const double dir[3], qtaim_ray_accum *out)
{
    double *scratch = (double *)malloc((size_t)fd->n_scratch * sizeof(double));
    if (!scratch) return QTAIM_ERR_NOMEM;
    qtaim_ray_tol tol = {t->N, t->L, t->E};
    qtaim_ray_out o;
    qtaim_ray_eval(fd, &tol, dir, 1, scratch, &o);
    *out = o.a;
    free(scratch);
    return o.nomem ? QTAIM_ERR_NOMEM : QTAIM_OK;
}

/* ---- adaptive iterated cubature over the directions ----
 * Directions are (theta, phi) about a pole towards a neighbouring attractor. The integrand is smooth except where
 * a ray grazes an interatomic surface: there a pair of crossings is born and the ray integral has a square-root
 * onset, along curves on the sphere that no fixed mesh follows. Each meridian is therefore integrated by itself:
 * a scan finds the polar angles where the set of surfaces met changes, bisection places them, and they become
 * panel ends, approached with a quadratic change of variable that removes the square root. Panels are then halved,
 * largest Gauss-Kronrod difference first (at a further change of surfaces if one lies inside). The integral over
 * phi of these meridian integrals is adaptive in the same way, one meridian per node; meridians run in parallel.
 * Every decision and sum follows a fixed order, so the result does not depend on the schedule. */
#define QTAIM_LINE_NSCAN   64
#define QTAIM_LINE_NBREAK  24
#define QTAIM_LINE_NPANEL  64
#define QTAIM_BREAK_TOL    2e-4 /* placement of a change of surfaces, radians */
#define QTAIM_THETA_END    1e-6

static const double qtaim_k15x[8] = {0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
                                     0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
                                     0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
                                     0.207784955007898467600689403773245, 0.000000000000000000000000000000000};
static const double qtaim_k15w[8] = {0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
                                     0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
                                     0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
                                     0.204432940075298892414161999234649, 0.209482141084727828012999174891714};
static const double qtaim_g7w[4] = {0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
                                    0.381830050505118944950369775488975, 0.417959183673469387755102040816327};

/* node i of the 15-point Kronrod rule on [-1, 1] and the weight of the embedded Gauss rule (0 where it has none) */
static void qtaim_k15(int i, double *x, double *wk, double *wg)
{
    int m = i < 8 ? i : 14 - i;
    *x = i < 7 ? -qtaim_k15x[m] : qtaim_k15x[m];
    *wk = qtaim_k15w[m];
    *wg = (m % 2) ? qtaim_g7w[m / 2] : 0.0;
}

typedef struct qtaim_tpanel {
    double          a, b;
    int32_t         ba, bb; /* the end is a change of surfaces */
    qtaim_ray_accum val;    /* Kronrod value */
    double          err_N, err_E;
    int32_t         n_change;
    double          ch_t[2]; /* theta of the nodes around the first change inside */
    uint64_t        ch_sig;  /* signature at ch_t[0] */
} qtaim_tpanel;

typedef struct qtaim_line {
    double          phi;
    qtaim_ray_accum val;
    double          err_N, err_E; /* of the rule along the meridian */
    int64_t         n_rays;
    int64_t         n_unresolved; /* rays, placing rays included, whose segments cannot be vouched for */
    int32_t         nomem;        /* some ray of the meridian could not be traced */
    int32_t         status;
} qtaim_line;

typedef struct qtaim_cub {
    const qtaim_basin_field *fd;
    qtaim_ray_tol            ray_tol;
    double                   frame[3][3]; /* e1, e2, pole */
    double                   line_N, line_E; /* tolerance of one meridian */
    double                   tol_N, tol_E;
    int32_t                  n_scan;
} qtaim_cub;

static void qtaim_line_ray(const qtaim_cub *c, qtaim_line *ln, double theta, int integrate, double *scratch,
                           qtaim_ray_out *out)
{
    double st = sin(theta), ct = cos(theta), cp = cos(ln->phi), sp = sin(ln->phi), d[3];
    for (int q = 0; q < 3; ++q) d[q] = st * (cp * c->frame[0][q] + sp * c->frame[1][q]) + ct * c->frame[2][q];
    qtaim_ray_eval(c->fd, &c->ray_tol, d, integrate, scratch, out);
    ln->n_rays += 1;
    ln->n_unresolved += out->unresolved;
    ln->nomem |= out->nomem;
    ln->val.n_points += out->a.n_points;
}

/* the polar angles in (a, b) at which the signature changes */
static void qtaim_line_breaks(const qtaim_cub *c, qtaim_line *ln, double a, uint64_t sa, double b, uint64_t sb,
                              double *scratch, double *brk, int *n)
{
    while (sa != sb && *n < QTAIM_LINE_NBREAK) {
        if (b - a <= QTAIM_BREAK_TOL) {
            brk[(*n)++] = 0.5 * (a + b);
            return;
        }
        double m = 0.5 * (a + b);
        qtaim_ray_out o;
        qtaim_line_ray(c, ln, m, 0, scratch, &o);
        qtaim_line_breaks(c, ln, a, sa, m, o.sig, scratch, brk, n);
        a = m;
        sa = o.sig;
    }
}

/* t in [0, 1] to h in [0, 1], quadratically towards an end that is a change of surfaces: a square-root onset there
 * becomes smooth */
static double qtaim_end_map(double t, int at0, int at1, double *dh)
{
    if (at0 && at1) { *dh = 6.0 * t * (1.0 - t); return t * t * (3.0 - 2.0 * t); }
    if (at0) { *dh = 2.0 * t; return t * t; }
    if (at1) { *dh = 2.0 * (1.0 - t); return 1.0 - (1.0 - t) * (1.0 - t); }
    *dh = 1.0;
    return t;
}

static void qtaim_line_panel(const qtaim_cub *c, qtaim_line *ln, qtaim_tpanel *p, double *scratch)
{
    qtaim_ray_accum k;
    double gN = 0.0, gE = 0.0, prev_t = 0.0;
    uint64_t prev_sig = 0;
    memset(&k, 0, sizeof(k));
    p->n_change = 0;
    for (int i = 0; i < 15; ++i) {
        double x, wk, wg;
        qtaim_k15(i, &x, &wk, &wg);
        double dh, h = qtaim_end_map(0.5 + 0.5 * x, p->ba, p->bb, &dh);
        double theta = p->a + (p->b - p->a) * h;
        double jac = 0.5 * (p->b - p->a) * dh * sin(theta);
        qtaim_ray_out o;
        qtaim_line_ray(c, ln, theta, 1, scratch, &o);
        o.a.n_points = 0;
        qtaim_ray_accum_add(&k, &o.a, wk * jac);
        gN += wg * jac * o.a.N;
        gE += wg * jac * (o.a.G + o.a.V_IQA);
        if (i > 0 && o.sig != prev_sig && p->n_change++ == 0) {
            p->ch_t[0] = prev_t;
            p->ch_t[1] = theta;
            p->ch_sig = prev_sig;
        }
        prev_sig = o.sig;
        prev_t = theta;
    }
    p->val = k;
    p->err_N = fabs(k.N - gN);
    p->err_E = c->fd->compute_iqa ? fabs((k.G + k.V_IQA) - gE) : 0.0;
}

static void qtaim_line_integrate(const qtaim_cub *c, qtaim_line *ln, double *scratch, qtaim_tpanel *pan)
{
    double brk[QTAIM_LINE_NBREAK];
    int nb = 0, ns = c->n_scan;
    qtaim_ray_out prev, now;
    double tp = QTAIM_THETA_END;
    memset(&ln->val, 0, sizeof(ln->val));
    ln->n_rays = 0;
    ln->n_unresolved = 0;
    qtaim_line_ray(c, ln, tp, 0, scratch, &prev);
    for (int i = 1; i <= ns; ++i) {
        double t = i == ns ? QTAIM_PI - QTAIM_THETA_END : QTAIM_PI * i / ns;
        qtaim_line_ray(c, ln, t, 0, scratch, &now);
        qtaim_line_breaks(c, ln, tp, prev.sig, t, now.sig, scratch, brk, &nb);
        tp = t;
        prev = now;
    }
    /* panel ends: the changes, and the thirds of the meridian where no change is near */
    double cut[QTAIM_LINE_NBREAK + 3];
    int isb[QTAIM_LINE_NBREAK + 3], nc = 0, j = 0;
    for (int k = 1; k <= 2; ++k) {
        double u = QTAIM_PI * k / 3.0;
        while (j < nb && brk[j] < u - 0.05) { cut[nc] = brk[j++]; isb[nc++] = 1; }
        if (!(j < nb && brk[j] <= u + 0.05) && !(nc > 0 && cut[nc - 1] > u - 0.05)) { cut[nc] = u; isb[nc++] = 0; }
    }
    while (j < nb) { cut[nc] = brk[j++]; isb[nc++] = 1; }
    cut[nc] = QTAIM_PI;
    isb[nc++] = 0;
    int np = 0, blo = 0;
    double lo = 0.0;
    for (int k = 0; k < nc; ++k) {
        qtaim_tpanel *p = &pan[np++];
        p->a = lo; p->b = cut[k]; p->ba = blo; p->bb = isb[k];
        qtaim_line_panel(c, ln, p, scratch);
        lo = cut[k];
        blo = isb[k];
    }
    for (;;) {
        double eN = 0.0, eE = 0.0, worst = 0.0;
        int w = -1;
        for (int k = 0; k < np; ++k) {
            eN += pan[k].err_N;
            eE += pan[k].err_E;
            double sc = pan[k].err_N / c->line_N + (c->fd->compute_iqa ? pan[k].err_E / c->line_E : 0.0);
            if (pan[k].b - pan[k].a > 4.0 * QTAIM_BREAK_TOL && sc > worst) { worst = sc; w = k; }
        }
        if ((eN <= c->line_N && (!c->fd->compute_iqa || eE <= c->line_E)) || w < 0 || np >= QTAIM_LINE_NPANEL) break;
        qtaim_tpanel p = pan[w];
        double m = 0.5 * (p.a + p.b);
        int at_change = 0;
        if (p.n_change) {
            /* a change that the scan stepped over: place it and end the halves on it */
            double inner[QTAIM_LINE_NBREAK];
            int ni = 0;
            qtaim_ray_out hi;
            qtaim_line_ray(c, ln, p.ch_t[1], 0, scratch, &hi);
            qtaim_line_breaks(c, ln, p.ch_t[0], p.ch_sig, p.ch_t[1], hi.sig, scratch, inner, &ni);
            if (ni && inner[0] - p.a > 4.0 * QTAIM_BREAK_TOL && p.b - inner[0] > 4.0 * QTAIM_BREAK_TOL) {
                m = inner[0];
                at_change = 1;
            }
        }
        qtaim_tpanel *left = &pan[w], *right = &pan[np++];
        left->a = p.a; left->b = m; left->ba = p.ba; left->bb = at_change;
        right->a = m; right->b = p.b; right->ba = at_change; right->bb = p.bb;
        qtaim_line_panel(c, ln, left, scratch);
        qtaim_line_panel(c, ln, right, scratch);
    }
    int64_t points = ln->val.n_points;
    memset(&ln->val, 0, sizeof(ln->val));
    ln->err_N = ln->err_E = 0.0;
    for (int k = 0; k < np; ++k) {
        qtaim_ray_accum_add(&ln->val, &pan[k].val, 1.0);
        ln->err_N += pan[k].err_N;
        ln->err_E += pan[k].err_E;
    }
    ln->val.n_points = points;
}

typedef struct qtaim_line_job {
    const qtaim_cub *c;
    qtaim_line      *lines;
} qtaim_line_job;

static void qtaim_line_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qtaim_line_job *lj = (qtaim_line_job *)arg;
    double *scratch = (double *)malloc((size_t)lj->c->fd->n_scratch * sizeof(double));
    qtaim_tpanel *pan = (qtaim_tpanel *)malloc(QTAIM_LINE_NPANEL * sizeof(qtaim_tpanel));
    for (qtaim_int i = begin; i < end; ++i) {
        if (!scratch || !pan) continue;
        qtaim_line_integrate(lj->c, &lj->lines[i], scratch, pan);
        lj->lines[i].status = lj->lines[i].nomem ? QTAIM_ERR_NOMEM : QTAIM_OK;
    }
    free(scratch);
    free(pan);
}

typedef struct qtaim_rank {
    double  score;
    int32_t idx;
} qtaim_rank;

static int qtaim_rank_cmp(const void *a, const void *b)
{
    const qtaim_rank *x = (const qtaim_rank *)a, *y = (const qtaim_rank *)b;
    if (x->score != y->score) return x->score > y->score ? -1 : 1;
    return x->idx - y->idx;
}

typedef struct qtaim_pcell {
    double          a, b; /* phi */
    qtaim_ray_accum val;
    double          out_N, out_E; /* of the rule in phi */
    double          in_N, in_E;   /* of the meridians */
} qtaim_pcell;

static int32_t qtaim_pcells_evaluate(qtaim_ctx *ctx, const qtaim_cub *c, qtaim_pcell *cells, const int32_t *idx,
                                     int32_t n, int64_t *n_rays, int64_t *n_points, int64_t *n_unresolved)
{
    qtaim_int nl = (qtaim_int)n * 15;
    qtaim_line *lines = (qtaim_line *)calloc((size_t)nl, sizeof(qtaim_line));
    if (!lines) return QTAIM_ERR_NOMEM;
    for (int32_t k = 0; k < n; ++k) {
        const qtaim_pcell *q = &cells[idx[k]];
        for (int i = 0; i < 15; ++i) {
            double x, wk, wg;
            qtaim_k15(i, &x, &wk, &wg);
            lines[15 * k + i].phi = 0.5 * (q->a + q->b) + 0.5 * (q->b - q->a) * x;
            lines[15 * k + i].status = QTAIM_ERR_NOMEM;
        }
    }
    qtaim_line_job lj = {c, lines};
    qtaim_parallel_for(ctx, nl, qtaim_line_worker, &lj);
    int32_t status = QTAIM_OK;
    for (qtaim_int i = 0; i < nl; ++i) {
        if (lines[i].status != QTAIM_OK) status = lines[i].status;
    }
    for (int32_t k = 0; k < n && status == QTAIM_OK; ++k) {
        qtaim_pcell *q = &cells[idx[k]];
        double gN = 0.0, gE = 0.0, half = 0.5 * (q->b - q->a);
        memset(&q->val, 0, sizeof(q->val));
        q->in_N = q->in_E = 0.0;
        for (int i = 0; i < 15; ++i) {
            const qtaim_line *ln = &lines[15 * k + i];
            double x, wk, wg;
            qtaim_k15(i, &x, &wk, &wg);
            qtaim_ray_accum v = ln->val;
            *n_points += v.n_points;
            v.n_points = 0;
            qtaim_ray_accum_add(&q->val, &v, wk * half);
            gN += wg * half * ln->val.N;
            gE += wg * half * (ln->val.G + ln->val.V_IQA);
            q->in_N += wk * half * ln->err_N;
            q->in_E += wk * half * ln->err_E;
            *n_rays += ln->n_rays;
            *n_unresolved += ln->n_unresolved;
        }
        q->out_N = fabs(q->val.N - gN);
        q->out_E = c->fd->compute_iqa ? fabs((q->val.G + q->val.V_IQA) - gE) : 0.0;
    }
    free(lines);
    return status;
}

/* pole towards the neighbouring attractor of largest weight / distance^4; the zero of phi towards the next one that
 * is off that axis. Surfaces then lie roughly around the pole. */
static void qtaim_basin_frame(const qtaim_basin_field *fd, double e[3][3])
{
    double best = 0.0, second = 0.0;
    int32_t b1 = -1;
    e[2][0] = 0.0; e[2][1] = 0.0; e[2][2] = 1.0;
    e[0][0] = 1.0; e[0][1] = 0.0; e[0][2] = 0.0;
    for (int pass = 0; pass < 2; ++pass) {
        for (int32_t b = 0; b < fd->n_attr; ++b) {
            if (b == fd->target || (pass && b == b1)) continue;
            double v[3], d2 = 0.0, par = 0.0, perp = 0.0;
            for (int q = 0; q < 3; ++q) {
                v[q] = fd->attr_xyz[3 * b + q] - fd->origin[q];
                d2 += v[q] * v[q];
                par += v[q] * e[2][q];
            }
            if (!(d2 > 1e-4)) continue;
            double score = (fd->attr_weight ? fd->attr_weight[b] : 1.0) / (d2 * d2);
            if (pass == 0) {
                if (score > best * (1.0 + 1e-8)) { best = score; b1 = b; }
                continue;
            }
            for (int q = 0; q < 3; ++q) { v[q] -= par * e[2][q]; perp += v[q] * v[q]; }
            if (perp > 1e-4 && score > second * (1.0 + 1e-8)) {
                second = score;
                for (int q = 0; q < 3; ++q) e[0][q] = v[q] / sqrt(perp);
            }
        }
        if (pass == 0 && b1 >= 0) {
            double l = 0.0;
            for (int q = 0; q < 3; ++q) {
                e[2][q] = fd->attr_xyz[3 * b1 + q] - fd->origin[q];
                l += e[2][q] * e[2][q];
            }
            for (int q = 0; q < 3; ++q) e[2][q] /= sqrt(l);
        }
    }
    if (second == 0.0) { /* no second direction: any unit vector across the pole */
        int ax = fabs(e[2][0]) < 0.9 ? 0 : 1;
        double l = 0.0;
        for (int q = 0; q < 3; ++q) {
            e[0][q] = (q == ax ? 1.0 : 0.0) - e[2][ax] * e[2][q];
            l += e[0][q] * e[0][q];
        }
        for (int q = 0; q < 3; ++q) e[0][q] /= sqrt(l);
    }
    e[1][0] = e[2][1] * e[0][2] - e[2][2] * e[0][1];
    e[1][1] = e[2][2] * e[0][0] - e[2][0] * e[0][2];
    e[1][2] = e[2][0] * e[0][1] - e[2][1] * e[0][0];
}

int32_t qtaim_basin_cubature(qtaim_ctx *ctx, const qtaim_basin_field *fd, const qtaim_ray_tol *t, int32_t n_scan,
                             int32_t n_sectors, int64_t max_rays, qtaim_ray_accum *total, qtaim_basin_report *rep)
{
    qtaim_cub c;
    memset(&c, 0, sizeof(c));
    c.fd = fd;
    c.ray_tol.N = t->N; c.ray_tol.L = t->L; c.ray_tol.E = t->E;
    c.tol_N = t->N;
    c.tol_E = t->E;
    c.line_N = t->N / (4.0 * QTAIM_PI); /* the meridians together then use at most half of the tolerance */
    c.line_E = t->E / (4.0 * QTAIM_PI);
    c.n_scan = n_scan < 8 ? 8 : (n_scan > QTAIM_LINE_NSCAN ? QTAIM_LINE_NSCAN : n_scan);
    qtaim_basin_frame(fd, c.frame);

    int32_t n0 = n_sectors < 2 ? 2 : (n_sectors > 64 ? 64 : n_sectors), n = n0, cap = 4 * n0 + 64;
    qtaim_pcell *cells = (qtaim_pcell *)calloc((size_t)cap, sizeof(qtaim_pcell));
    int32_t *idx = (int32_t *)malloc(2u * (size_t)cap * sizeof(int32_t));
    qtaim_rank *rank = (qtaim_rank *)malloc((size_t)cap * sizeof(qtaim_rank));
    int32_t status = (cells && idx && rank) ? QTAIM_OK : QTAIM_ERR_NOMEM;
    int64_t n_rays = 0, n_points = 0, n_unresolved = 0;
    if (status == QTAIM_OK) {
        for (int32_t k = 0; k < n; ++k) {
            cells[k].a = QTAIM_TWO_PI * k / n;
            cells[k].b = QTAIM_TWO_PI * (k + 1) / n;
            idx[k] = k;
        }
        status = qtaim_pcells_evaluate(ctx, &c, cells, idx, n, &n_rays, &n_points, &n_unresolved);
    }
    int converged = 0;
    while (status == QTAIM_OK) {
        double eN = 0.0, eE = 0.0, inN = 0.0, inE = 0.0;
        for (int32_t k = 0; k < n; ++k) {
            eN += cells[k].out_N;
            eE += cells[k].out_E;
            inN += cells[k].in_N;
            inE += cells[k].in_E;
        }
        converged = eN + inN <= c.tol_N && (!fd->compute_iqa || eE + inE <= c.tol_E);
        if (converged) break;
        /* halving in phi cannot remove what the meridians leave */
        if (eN <= 0.25 * c.tol_N && (!fd->compute_iqa || eE <= 0.25 * c.tol_E)) break;
        double total_score = 0.0;
        int32_t nr = 0;
        for (int32_t k = 0; k < n; ++k) {
            double sc = cells[k].out_N / c.tol_N + (fd->compute_iqa ? cells[k].out_E / c.tol_E : 0.0);
            if (sc > 0.0 && cells[k].b - cells[k].a > 1e-6) {
                rank[nr].score = sc;
                rank[nr].idx = k;
                total_score += sc;
                ++nr;
            }
        }
        qsort(rank, (size_t)nr, sizeof(qtaim_rank), qtaim_rank_cmp);
        int32_t take = 0;
        double acc = 0.0;
        while (take < nr && acc < 0.7 * total_score) acc += rank[take++].score;
        int64_t per_cell = n_rays / (int64_t)(2 * n - n0); /* cells evaluated so far */
        int64_t room = (max_rays - n_rays) / (2 * (per_cell > 0 ? per_cell : 1));
        if (take > room) take = room > 0 ? (int32_t)room : 0;
        if (take == 0) break;
        if (n + take > cap) {
            cap = 2 * (n + take);
            qtaim_pcell *c2 = (qtaim_pcell *)realloc(cells, (size_t)cap * sizeof(qtaim_pcell));
            if (c2) cells = c2;
            int32_t *i2 = (int32_t *)realloc(idx, 2u * (size_t)cap * sizeof(int32_t));
            if (i2) idx = i2;
            qtaim_rank *r2 = (qtaim_rank *)realloc(rank, (size_t)cap * sizeof(qtaim_rank));
            if (r2) rank = r2;
            if (!c2 || !i2 || !r2) { status = QTAIM_ERR_NOMEM; break; }
        }
        for (int32_t k = 0; k < take; ++k) {
            int32_t at = rank[k].idx;
            double a = cells[at].a, b = cells[at].b, mid = 0.5 * (a + b);
            cells[at].a = a; cells[at].b = mid;
            cells[n + k].a = mid; cells[n + k].b = b;
            idx[2 * k] = at;
            idx[2 * k + 1] = n + k;
        }
        n += take;
        status = qtaim_pcells_evaluate(ctx, &c, cells, idx, 2 * take, &n_rays, &n_points, &n_unresolved);
    }
    if (status == QTAIM_OK) {
        memset(total, 0, sizeof(*total));
        double ang_N = 0.0, ang_E = 0.0;
        for (int32_t k = 0; k < n; ++k) {
            qtaim_ray_accum_add(total, &cells[k].val, 1.0);
            ang_N += cells[k].out_N + cells[k].in_N;
            ang_E += cells[k].out_E + cells[k].in_E;
        }
        total->n_points = n_points;
        if (rep) {
            rep->radial_error_N = total->err_N;
            rep->radial_error_L = total->err_L;
            rep->radial_error_E = total->err_V;
            rep->angular_error_N = ang_N;
            rep->angular_error_E = ang_E;
            rep->n_rays = n_rays;
            rep->n_points = n_points;
            int64_t bad = total->n_unconverged + n_unresolved;
            rep->n_unconverged_panels = bad > INT32_MAX ? INT32_MAX : (int32_t)bad;
            rep->converged = converged && n_unresolved == 0;
        }
    }
    free(cells);
    free(idx);
    free(rank);
    return status;
}

/* ==================== END src/qtaim_basin.c ==================== */

/* ==================== BEGIN src/qtaim_ints_md.c ==================== */
/*
 * qtaim_ints_md.c -- Native Analytical McMurchie-Davidson 1e & 2e GTO Integrals
 *
 * Shell-based evaluation of overlap S, kinetic T, nuclear attraction V_ne and electron repulsion integrals
 * (mu nu | kappa lambda) in Spherical Harmonic (cart = 0) and Cartesian (cart = 1) GTO bases.
 *
 * AOs sharing a centre, an angular momentum and an exponent list form a shell. Each primitive pair of a shell pair
 * is expanded once in Hermite Gaussians already transformed to the contracted AO pair; a quartet is then a sum over
 * primitive quartets of two matrix products with the Hermite Coulomb tensor R_{t+tau,u+nu,v+phi}.
 *
 * Implements CONVENTIONS.md Principle 2 in pure ISO C17 (zero VLAs, zero globals).
 *
 * SPDX-License-Identifier: MIT
 */


#define QINTS_LMAX 8                    /* per shell */
#define QINTS_LTOT (4 * QINTS_LMAX)     /* per quartet */
#define QINTS_NF_MAX 64                 /* AOs merged into one shell */
#define QINTS_PAIR_EXP_MAX 120.0        /* primitive pairs with exp(-more) vanish in double precision */
#define QINTS_BOYS_STEP 0.1             /* grid of the tabulated Boys function */
#define QINTS_BOYS_TAYLOR 8             /* terms: remainder <= (STEP/2)^8 / 8! = 9.7e-16 relative */
#define QINTS_BOYS_SWITCH 36.0
#define QINTS_BOYS_POINTS 361
#define QINTS_NH(L) ((((L) + 1) * ((L) + 2) * ((L) + 3)) / 6)

typedef struct qints_shell {
    double   center[3];
    int32_t  l, ncart, nfunc, nprim;
    int32_t *ao;        /* [nfunc] */
    double  *alpha;     /* [nprim] */
    double  *W;         /* [nprim * nfunc * ncart] */
} qints_shell;

typedef struct qints_pair {
    int32_t A, B;       /* B = -1: single auxiliary shell A (density fitting) */
    int32_t L, nh, na, nb, nab, npp;
    double *p;          /* [npp] */
    double *P;          /* [npp * 3] */
    double *H;          /* [npp * nh * nab] */
    double *qp;         /* [npp] sqrt(max over AO pairs |(ab|ab)|) of each primitive pair */
    double  Q;          /* the same for the contracted pair: |(ab|cd)| <= Q_ab Q_cd */
} qints_pair;

struct qtaim_ints {
    int32_t      nao, nsh, natom, lmax;
    double      *Z, *xyz;
    qints_shell *sh;
    int32_t      npair;      /* nsh (nsh + 1) / 2, pair (A >= B) at A (A + 1) / 2 + B */
    qints_pair  *pair;
    /* Hermite Coulomb recursion up to total order 4 lmax */
    int32_t      Ltab;
    int32_t     *rec_i1, *rec_i2;
    int8_t      *rec_axis;
    double      *rec_c;
    /* index of h1 + h2 for Hermite orders up to 2 lmax */
    int32_t      nhp;
    int32_t     *sumidx;     /* [nhp * nhp] */
    double      *sgn;        /* (-1)^(t+u+v) [nhp] */
    double      *boys;       /* [QINTS_BOYS_POINTS * (Ltab + QINTS_BOYS_TAYLOR)] F_m at the grid points */
    /* external provider of the shell integrals; pstate == NULL: the internal engine */
    qtaim_ints_provider prov;
    void        *pstate;
    char         provider[40];
};

/* -------------------------------------------------------------------------
 * Boys function and Hermite Coulomb tensor
 * ------------------------------------------------------------------------- */

/* The all-positive series F_m = exp(-T) sum_k (2T)^k / ((2m+1)(2m+3)...(2m+2k+1)), summed until its terms drop
 * below one ulp (adaptive: the number of terms follows T). Used to tabulate. */
static double qints_boys_series(int m, double T)
{
    double two_T = 2.0 * T, denom = (double)(2 * m + 1);
    double term = 1.0 / denom, sum = term;
    for (int k = 1; k < 600; ++k) {
        denom += 2.0;
        term *= two_T / denom;
        sum += term;
        if (term <= 1e-17 * sum && denom > two_T) break;
    }
    return exp(-T) * sum;
}

static int qints_boys_table(qtaim_ints *in)
{
    int nm = in->Ltab + QINTS_BOYS_TAYLOR;
    in->boys = (double *)malloc((size_t)QINTS_BOYS_POINTS * (size_t)nm * sizeof(double));
    if (!in->boys) return 0;
    for (int i = 0; i < QINTS_BOYS_POINTS; ++i) {
        double T = QINTS_BOYS_STEP * (double)i, ex = exp(-T);
        double *F = in->boys + (size_t)i * nm;
        F[nm - 1] = qints_boys_series(nm - 1, T);
        for (int m = nm - 2; m >= 0; --m) F[m] = (2.0 * T * F[m + 1] + ex) / (double)(2 * m + 1);
    }
    return 1;
}

/* F_0..F_mmax(T), T >= 0, mmax <= in->Ltab, to a few 1e-15 relative: below T = 36 an eight-term Taylor expansion of
 * F_mmax about the nearest grid point (dF_m/dT = -F_{m+1}) followed by downward recursion; above, F_0 from erf and
 * upward recursion, which damps errors because T > mmax. */
static void qints_boys(const qtaim_ints *in, int mmax, double T, double *F)
{
    if (T < QINTS_BOYS_SWITCH) {
        int i = (int)(T / QINTS_BOYS_STEP + 0.5);
        double h = QINTS_BOYS_STEP * (double)i - T;
        const double *g = in->boys + (size_t)i * (in->Ltab + QINTS_BOYS_TAYLOR) + mmax;
        double v = g[7];
        v = g[6] + v * h * (1.0 / 7.0);
        v = g[5] + v * h * (1.0 / 6.0);
        v = g[4] + v * h * (1.0 / 5.0);
        v = g[3] + v * h * 0.25;
        v = g[2] + v * h * (1.0 / 3.0);
        v = g[1] + v * h * 0.5;
        v = g[0] + v * h;
        F[mmax] = v;
        if (mmax > 0) {
            double ex = exp(-T), two_T = 2.0 * T;
            for (int m = mmax - 1; m >= 0; --m) F[m] = (two_T * F[m + 1] + ex) / (double)(2 * m + 1);
        }
    } else {
        double sT = sqrt(T), inv_2T = 0.5 / T, ex = exp(-T);
        F[0] = (0.5 * QTAIM_SQRT_PI / sT) * erf(sT);
        for (int m = 0; m < mmax; ++m) F[m + 1] = ((double)(2 * m + 1) * F[m] - ex) * inv_2T;
    }
}

/* R[h] = pref R^0_{tuv}(theta, X) for t+u+v <= L, h = qtaim_tuv_idx(t,u,v). The buffer is updated in place from
 * order n+1 to order n, highest index first, because every entry depends only on lower indices. */
static void qints_hermite_R(const qtaim_ints *in, int L, double theta, const double X[3], double pref, double *R)
{
    double F[QINTS_LTOT + 1], seed[QINTS_LTOT + 1] = {0.0};
    qints_boys(in, L, theta * (X[0] * X[0] + X[1] * X[1] + X[2] * X[2]), F);
    double f = pref;
    for (int n = 0; n <= L; ++n) {
        seed[n] = f * F[n];
        f *= -2.0 * theta;
    }
    R[0] = seed[L];
    for (int n = L - 1; n >= 0; --n) {
        for (int h = QINTS_NH(L - n) - 1; h > 0; --h) {
            R[h] = X[in->rec_axis[h]] * R[in->rec_i1[h]] + in->rec_c[h] * R[in->rec_i2[h]];
        }
        R[0] = seed[n];
    }
}

/* Hermite expansion E[i][j][t] of one Cartesian direction, stored as E[(i * (lb+1) + j) * nt + t] */
static void qints_e1d(int la, int lb, double p, double PA, double PB, double k0, double *E)
{
    int nj = lb + 1, nt = la + lb + 2;
    memset(E, 0, (size_t)(la + 1) * (size_t)nj * (size_t)nt * sizeof(double));
    double inv_2p = 0.5 / p;
    E[0] = k0;
    for (int i = 0; i < la; ++i) {
        const double *s = E + (size_t)i * nj * nt;
        double *d = E + (size_t)(i + 1) * nj * nt;
        for (int t = 0; t <= i + 1; ++t) {
            double v = PA * s[t] + (double)(t + 1) * s[t + 1];
            if (t > 0) v += inv_2p * s[t - 1];
            d[t] = v;
        }
    }
    for (int i = 0; i <= la; ++i) {
        for (int j = 0; j < lb; ++j) {
            const double *s = E + (size_t)(i * nj + j) * nt;
            double *d = E + (size_t)(i * nj + j + 1) * nt;
            for (int t = 0; t <= i + j + 1; ++t) {
                double v = PB * s[t] + (double)(t + 1) * s[t + 1];
                if (t > 0) v += inv_2p * s[t - 1];
                d[t] = v;
            }
        }
    }
}

static void qints_cart_exps(int l, int c, int e[3])
{
    int k = 0;
    e[0] = e[1] = e[2] = 0;
    for (int ix = l; ix >= 0; --ix) {
        for (int iy = l - ix; iy >= 0; --iy, ++k) {
            if (k == c) {
                e[0] = ix; e[1] = iy; e[2] = l - ix - iy;
                return;
            }
        }
    }
}

static int qints_cart_index(int l, const int32_t e[3])
{
    int rem = l - e[0];
    return rem * (rem + 1) / 2 + (rem - e[1]);
}

/* -------------------------------------------------------------------------
 * Shells from the AO term table
 * ------------------------------------------------------------------------- */

typedef struct qints_aoinfo {
    int32_t l, nalpha;
    double  alpha[64];
} qints_aoinfo;

static int qints_ao_info(const qtaim_wfn *w, int32_t mu, qints_aoinfo *info)
{
    int32_t i0 = w->ao_term_off[mu], i1 = w->ao_term_off[mu + 1];
    if (i1 <= i0) return 0;
    const qtaim_prim_term *t0 = &w->terms[i0];
    info->l = t0->exp_xyz[0] + t0->exp_xyz[1] + t0->exp_xyz[2];
    info->nalpha = 0;
    if (info->l > QINTS_LMAX) return 0;
    for (int32_t i = i0; i < i1; ++i) {
        const qtaim_prim_term *t = &w->terms[i];
        if (t->exp_xyz[0] + t->exp_xyz[1] + t->exp_xyz[2] != info->l || t->center[0] != t0->center[0] ||
            t->center[1] != t0->center[1] || t->center[2] != t0->center[2]) {
            return 0;
        }
        int k = 0;
        while (k < info->nalpha && info->alpha[k] != t->alpha) ++k;
        if (k == info->nalpha) {
            if (k == 64) return 0;
            info->alpha[info->nalpha++] = t->alpha;
        }
    }
    return 1;
}

static void qints_free_shells(qtaim_ints *in)
{
    if (in->sh) {
        for (int32_t s = 0; s < in->nsh; ++s) {
            free(in->sh[s].ao);
            free(in->sh[s].alpha);
            free(in->sh[s].W);
        }
    }
    free(in->sh);
}

static void qints_pair_free(qints_pair *pr)
{
    free(pr->p);
    free(pr->P);
    free(pr->H);
    free(pr->qp);
}

void qtaim_ints_destroy(qtaim_ints *in)
{
    if (!in) return;
    if (in->pair) {
        for (int32_t k = 0; k < in->npair; ++k) qints_pair_free(&in->pair[k]);
    }
    free(in->pair);
    if (in->pstate) in->prov.destroy(in->pstate);
    qints_free_shells(in);
    free(in->Z); free(in->xyz);
    free(in->rec_i1); free(in->rec_i2); free(in->rec_axis); free(in->rec_c);
    free(in->sumidx); free(in->sgn); free(in->boys);
    free(in);
}

/* Shells only (enough for one-electron integrals) */
static qtaim_ints *qints_create_shells(const qtaim_wfn *w)
{
    if (!w || w->nao <= 0) return NULL;
    qtaim_ints *in = (qtaim_ints *)calloc(1, sizeof(qtaim_ints));
    int32_t nao = w->nao;
    int32_t *owner = (int32_t *)malloc((size_t)nao * sizeof(int32_t));
    int32_t *first = (int32_t *)malloc((size_t)nao * sizeof(int32_t));
    int32_t *count = (int32_t *)calloc((size_t)nao, sizeof(int32_t));
    qints_aoinfo a, b;
    if (!in || !owner || !first || !count) goto fail;
    in->nao = nao;
    in->natom = w->n_atoms;
    snprintf(in->provider, sizeof(in->provider), "internal");
    for (int32_t mu = 0; mu < nao; ++mu) {
        if (!qints_ao_info(w, mu, &a)) goto fail;
        const qtaim_prim_term *ta = &w->terms[w->ao_term_off[mu]];
        int32_t found = -1;
        for (int32_t s = in->nsh - 1; s >= 0 && found < 0; --s) {
            const qtaim_prim_term *tb = &w->terms[w->ao_term_off[first[s]]];
            if (count[s] >= QINTS_NF_MAX || tb->center[0] != ta->center[0] || tb->center[1] != ta->center[1] ||
                tb->center[2] != ta->center[2]) {
                continue;
            }
            if (!qints_ao_info(w, first[s], &b) || b.l != a.l || b.nalpha != a.nalpha) continue;
            int same = 1;
            for (int i = 0; i < a.nalpha && same; ++i) {
                int k = 0;
                while (k < b.nalpha && b.alpha[k] != a.alpha[i]) ++k;
                same = (k < b.nalpha);
            }
            if (same) found = s;
        }
        if (found < 0) {
            found = in->nsh++;
            first[found] = mu;
        }
        owner[mu] = found;
        ++count[found];
    }
    in->sh = (qints_shell *)calloc((size_t)in->nsh, sizeof(qints_shell));
    if (!in->sh) goto fail;
    for (int32_t s = 0; s < in->nsh; ++s) {
        qints_shell *sh = &in->sh[s];
        if (!qints_ao_info(w, first[s], &a)) goto fail;
        sh->l = a.l;
        sh->ncart = (a.l + 1) * (a.l + 2) / 2;
        sh->nprim = a.nalpha;
        memcpy(sh->center, w->terms[w->ao_term_off[first[s]]].center, sizeof(sh->center));
        sh->ao = (int32_t *)malloc((size_t)count[s] * sizeof(int32_t));
        sh->alpha = (double *)malloc((size_t)a.nalpha * sizeof(double));
        sh->W = (double *)calloc((size_t)a.nalpha * (size_t)count[s] * (size_t)sh->ncart, sizeof(double));
        if (!sh->ao || !sh->alpha || !sh->W) goto fail;
        memcpy(sh->alpha, a.alpha, (size_t)a.nalpha * sizeof(double));
        if (a.l > in->lmax) in->lmax = a.l;
    }
    for (int32_t mu = 0; mu < nao; ++mu) {
        qints_shell *sh = &in->sh[owner[mu]];
        int32_t f = sh->nfunc++;
        sh->ao[f] = mu;
    }
    for (int32_t s = 0; s < in->nsh; ++s) {
        qints_shell *sh = &in->sh[s];
        for (int32_t f = 0; f < sh->nfunc; ++f) {
            int32_t mu = sh->ao[f];
            for (int32_t i = w->ao_term_off[mu]; i < w->ao_term_off[mu + 1]; ++i) {
                const qtaim_prim_term *t = &w->terms[i];
                int k = 0;
                while (sh->alpha[k] != t->alpha) ++k;
                sh->W[((size_t)k * sh->nfunc + f) * sh->ncart + qints_cart_index(sh->l, t->exp_xyz)] += t->weight;
            }
        }
    }
    in->Z = (double *)malloc((size_t)w->n_atoms * sizeof(double));
    in->xyz = (double *)malloc((size_t)w->n_atoms * 3 * sizeof(double));
    if (!in->Z || !in->xyz) goto fail;
    memcpy(in->Z, w->atomic_Z, (size_t)w->n_atoms * sizeof(double));
    memcpy(in->xyz, w->atom_xyz, (size_t)w->n_atoms * 3 * sizeof(double));
    free(owner); free(first); free(count);
    return in;
fail:
    free(owner); free(first); free(count);
    qtaim_ints_destroy(in);
    return NULL;
}

static int qints_build_tables(qtaim_ints *in, int Ltab, int Lpair)
{
    in->Ltab = Ltab;
    int n = QINTS_NH(Ltab);
    in->nhp = QINTS_NH(Lpair);
    in->rec_i1 = (int32_t *)calloc((size_t)n, sizeof(int32_t));
    in->rec_i2 = (int32_t *)calloc((size_t)n, sizeof(int32_t));
    in->rec_axis = (int8_t *)calloc((size_t)n, sizeof(int8_t));
    in->rec_c = (double *)calloc((size_t)n, sizeof(double));
    in->sumidx = (int32_t *)malloc((size_t)in->nhp * (size_t)in->nhp * sizeof(int32_t));
    in->sgn = (double *)malloc((size_t)in->nhp * sizeof(double));
    int32_t *tuv = (int32_t *)malloc((size_t)n * 3 * sizeof(int32_t));
    if (!in->rec_i1 || !in->rec_i2 || !in->rec_axis || !in->rec_c || !in->sumidx || !in->sgn || !tuv) {
        free(tuv);
        return 0;
    }
    for (int t = 0; t <= Ltab; ++t) {
        for (int u = 0; u <= Ltab - t; ++u) {
            for (int v = 0; v <= Ltab - t - u; ++v) {
                int h = qtaim_tuv_idx(t, u, v);
                int e[3] = {t, u, v};
                tuv[3 * h] = t; tuv[3 * h + 1] = u; tuv[3 * h + 2] = v;
                if (h == 0) continue;
                int ax = (t > 0) ? 0 : ((u > 0) ? 1 : 2);
                int k = e[ax];
                e[ax] = k - 1;
                in->rec_axis[h] = (int8_t)ax;
                in->rec_i1[h] = qtaim_tuv_idx(e[0], e[1], e[2]);
                if (k > 1) {
                    e[ax] = k - 2;
                    in->rec_i2[h] = qtaim_tuv_idx(e[0], e[1], e[2]);
                    in->rec_c[h] = (double)(k - 1);
                }
            }
        }
    }
    for (int a = 0; a < in->nhp; ++a) {
        in->sgn[a] = ((tuv[3 * a] + tuv[3 * a + 1] + tuv[3 * a + 2]) & 1) ? -1.0 : 1.0;
        for (int b = 0; b < in->nhp; ++b) {
            in->sumidx[(size_t)a * in->nhp + b] = qtaim_tuv_idx(
                tuv[3 * a] + tuv[3 * b], tuv[3 * a + 1] + tuv[3 * b + 1], tuv[3 * a + 2] + tuv[3 * b + 2]);
        }
    }
    free(tuv);
    return qints_boys_table(in);
}

/* -------------------------------------------------------------------------
 * Primitive-pair data
 * ------------------------------------------------------------------------- */

#define QINTS_E_DOUBLES ((QINTS_LMAX + 1) * (QINTS_LMAX + 3) * (2 * QINTS_LMAX + 4))

/* sb == NULL builds the one-centre "pair" of sa with the constant function 1 */
static int qints_pair_build(const qints_shell *sa, const qints_shell *sb, qints_pair *pr)
{
    static const double unit_w = 1.0, unit_alpha = 0.0;
    qints_shell unit;
    if (!sb) {
        memset(&unit, 0, sizeof(unit));
        memcpy(unit.center, sa->center, sizeof(unit.center));
        unit.ncart = unit.nfunc = unit.nprim = 1;
        unit.alpha = (double *)&unit_alpha;
        unit.W = (double *)&unit_w;
        sb = &unit;
    }
    int la = sa->l, lb = sb->l, L = la + lb;
    pr->L = L;
    pr->nh = QINTS_NH(L);
    pr->na = sa->nfunc;
    pr->nb = sb->nfunc;
    pr->nab = sa->nfunc * sb->nfunc;
    pr->npp = 0;
    int nmax = sa->nprim * sb->nprim;
    size_t blk = (size_t)pr->nh * (size_t)pr->nab;
    pr->p = (double *)malloc((size_t)nmax * sizeof(double));
    pr->P = (double *)malloc((size_t)nmax * 3 * sizeof(double));
    pr->H = (double *)calloc((size_t)nmax * blk, sizeof(double));
    double *E = (double *)malloc(3 * QINTS_E_DOUBLES * sizeof(double));
    double *g = (double *)malloc((size_t)pr->nh * (size_t)sb->nfunc * sizeof(double));
    if (!pr->p || !pr->P || !pr->H || !E || !g) {
        free(E); free(g);
        return 0;
    }
    double *Ex = E, *Ey = E + QINTS_E_DOUBLES, *Ez = E + 2 * QINTS_E_DOUBLES;
    double AB[3] = {sa->center[0] - sb->center[0], sa->center[1] - sb->center[1], sa->center[2] - sb->center[2]};
    double R2 = AB[0] * AB[0] + AB[1] * AB[1] + AB[2] * AB[2];
    int nt = L + 2;
    for (int a = 0; a < sa->nprim; ++a) {
        for (int b = 0; b < sb->nprim; ++b) {
            double al = sa->alpha[a], be = sb->alpha[b], p = al + be;
            double arg = al * be / p * R2;
            if (arg > QINTS_PAIR_EXP_MAX) continue;
            int k = pr->npp++;
            double *P = pr->P + 3 * k, *H = pr->H + (size_t)k * blk;
            pr->p[k] = p;
            for (int ax = 0; ax < 3; ++ax) P[ax] = (al * sa->center[ax] + be * sb->center[ax]) / p;
            qints_e1d(la, lb, p, P[0] - sa->center[0], P[0] - sb->center[0], exp(-arg), Ex);
            qints_e1d(la, lb, p, P[1] - sa->center[1], P[1] - sb->center[1], 1.0, Ey);
            qints_e1d(la, lb, p, P[2] - sa->center[2], P[2] - sb->center[2], 1.0, Ez);
            for (int ca = 0; ca < sa->ncart; ++ca) {
                const double *Wa = sa->W + (size_t)a * sa->nfunc * sa->ncart;
                int used = 0;
                for (int i = 0; i < sa->nfunc; ++i) used |= (Wa[i * sa->ncart + ca] != 0.0);
                if (!used) continue;
                int ea[3];
                qints_cart_exps(la, ca, ea);
                memset(g, 0, (size_t)pr->nh * (size_t)sb->nfunc * sizeof(double));
                for (int cb = 0; cb < sb->ncart; ++cb) {
                    const double *Wb = sb->W + (size_t)b * sb->nfunc * sb->ncart;
                    int eb[3];
                    qints_cart_exps(lb, cb, eb);
                    for (int j = 0; j < sb->nfunc; ++j) {
                        double wb = Wb[j * sb->ncart + cb];
                        if (wb == 0.0) continue;
                        const double *x = Ex + (size_t)(ea[0] * (lb + 1) + eb[0]) * nt;
                        const double *y = Ey + (size_t)(ea[1] * (lb + 1) + eb[1]) * nt;
                        const double *z = Ez + (size_t)(ea[2] * (lb + 1) + eb[2]) * nt;
                        for (int t = 0; t <= ea[0] + eb[0]; ++t) {
                            for (int u = 0; u <= ea[1] + eb[1]; ++u) {
                                double xy = wb * x[t] * y[u];
                                for (int v = 0; v <= ea[2] + eb[2]; ++v) {
                                    g[(size_t)qtaim_tuv_idx(t, u, v) * sb->nfunc + j] += xy * z[v];
                                }
                            }
                        }
                    }
                }
                for (int i = 0; i < sa->nfunc; ++i) {
                    double wa = Wa[i * sa->ncart + ca];
                    if (wa == 0.0) continue;
                    for (int h = 0; h < pr->nh; ++h) {
                        double *d = H + (size_t)h * pr->nab + (size_t)i * sb->nfunc;
                        for (int j = 0; j < sb->nfunc; ++j) d[j] += wa * g[(size_t)h * sb->nfunc + j];
                    }
                }
            }
        }
    }
    free(E); free(g);
    return 1;
}

/* -------------------------------------------------------------------------
 * Shell-quartet kernel
 * ------------------------------------------------------------------------- */

typedef struct qints_work {
    double *R, *I, *out, *tmp;
    int64_t n_prim_skipped;
    int32_t err;                /* first failure reported by a provider */
} qints_work;

static void qints_work_free(qints_work *w)
{
    free(w->R); free(w->I); free(w->out); free(w->tmp);
}

/* nab_max: largest AO-pair count of a shell pair */
static int qints_work_alloc(const qtaim_ints *in, size_t nab_max, qints_work *w)
{
    w->R = (double *)malloc((size_t)QINTS_NH(in->Ltab) * sizeof(double));
    w->I = (double *)malloc((size_t)in->nhp * nab_max * sizeof(double));
    w->out = (double *)malloc(nab_max * nab_max * sizeof(double));
    w->tmp = (double *)malloc(nab_max * nab_max * sizeof(double));
    return w->R && w->I && w->out && w->tmp;
}

static size_t qints_nab_max(const qtaim_ints *in)
{
    size_t m = 1;
    for (int32_t s = 0; s < in->nsh; ++s) {
        if ((size_t)in->sh[s].nfunc > m) m = (size_t)in->sh[s].nfunc;
    }
    return m * m;
}

/* Primitive quartets with qp_bra qp_ket < tau_prim are skipped (tau_prim <= 0: none) */
static void qints_quartet_oriented(
    const qtaim_ints *in, const qints_pair *bra, const qints_pair *ket, double tau_prim, qints_work *w, double *out)
{
    int nh1 = bra->nh, nh2 = ket->nh, nab = bra->nab, ncd = ket->nab, L = bra->L + ket->L;
    double *R = w->R, *I = w->I;
    memset(out, 0, (size_t)nab * (size_t)ncd * sizeof(double));
    for (int i = 0; i < bra->npp; ++i) {
        double p = bra->p[i];
        const double *P = bra->P + 3 * i;
        const double *H1 = bra->H + (size_t)i * nh1 * nab;
        memset(I, 0, (size_t)nh1 * (size_t)ncd * sizeof(double));
        int used = 0;
        for (int k = 0; k < ket->npp; ++k) {
            if (tau_prim > 0.0 && bra->qp[i] * ket->qp[k] < tau_prim) {
                ++w->n_prim_skipped;
                continue;
            }
            used = 1;
            double q = ket->p[k];
            const double *Q = ket->P + 3 * k;
            const double *H2 = ket->H + (size_t)k * nh2 * ncd;
            double X[3] = {P[0] - Q[0], P[1] - Q[1], P[2] - Q[2]};
            double pref = 2.0 * QTAIM_PI * QTAIM_PI * QTAIM_SQRT_PI / (p * q * sqrt(p + q));
            qints_hermite_R(in, L, p * q / (p + q), X, pref, R);
            for (int a = 0; a < nh1; ++a) {
                const int32_t *idx = in->sumidx + (size_t)a * in->nhp;
                double *restrict d = I + (size_t)a * ncd;
                if (ncd == 1) {
                    double s = 0.0;
                    for (int b = 0; b < nh2; ++b) s += in->sgn[b] * R[idx[b]] * H2[b];
                    d[0] += s;
                    continue;
                }
                int b = 0;
                for (; b + 4 <= nh2; b += 4) {
                    double r0 = in->sgn[b] * R[idx[b]], r1 = in->sgn[b + 1] * R[idx[b + 1]];
                    double r2 = in->sgn[b + 2] * R[idx[b + 2]], r3 = in->sgn[b + 3] * R[idx[b + 3]];
                    const double *restrict s0 = H2 + (size_t)b * ncd, *restrict s1 = s0 + ncd;
                    const double *restrict s2 = s1 + ncd, *restrict s3 = s2 + ncd;
                    for (int c = 0; c < ncd; ++c) d[c] += r0 * s0[c] + r1 * s1[c] + r2 * s2[c] + r3 * s3[c];
                }
                for (; b < nh2; ++b) {
                    double r = in->sgn[b] * R[idx[b]];
                    const double *restrict s = H2 + (size_t)b * ncd;
                    for (int c = 0; c < ncd; ++c) d[c] += r * s[c];
                }
            }
        }
        if (!used) continue;
        for (int a = 0; a < nh1; ++a) {
            const double *s = I + (size_t)a * ncd;
            for (int m = 0; m < nab; ++m) {
                double h = H1[(size_t)a * nab + m];
                if (h == 0.0) continue;
                double *restrict d = out + (size_t)m * ncd;
                for (int c = 0; c < ncd; ++c) d[c] += h * s[c];
            }
        }
    }
}

static double qints_quartet_cost(const qints_pair *bra, const qints_pair *ket)
{
    return (double)bra->npp * (double)bra->nh * (double)ket->nab *
           ((double)ket->npp * (double)ket->nh + (double)bra->nab);
}

/* (ab|cd) into out[nab * ncd]; evaluates the cheaper of the two bra/ket orientations. With tau > 0 primitive
 * quartets are dropped whose Cauchy-Schwarz bounds sum to less than tau per integral. */
static void qints_quartet(
    const qtaim_ints *in, const qints_pair *bra, const qints_pair *ket, double tau, qints_work *w, double *out)
{
    if (in->pstate) {
        /* shell-level screening only: a provider applies its own primitive cutoffs */
        int32_t rc = in->prov.eri_shells(in->pstate, bra->A, bra->B, ket->A, ket->B, out);
        if (rc != QTAIM_OK) {
            if (w->err == QTAIM_OK) w->err = rc;
            memset(out, 0, (size_t)bra->nab * (size_t)ket->nab * sizeof(double));
        }
        return;
    }
    double tau_prim = (tau > 0.0 && bra->npp && ket->npp) ? tau / ((double)bra->npp * (double)ket->npp) : 0.0;
    if (qints_quartet_cost(ket, bra) < qints_quartet_cost(bra, ket)) {
        qints_quartet_oriented(in, ket, bra, tau_prim, w, w->tmp);
        for (int m = 0; m < bra->nab; ++m) {
            for (int c = 0; c < ket->nab; ++c) {
                out[(size_t)m * ket->nab + c] = w->tmp[(size_t)c * bra->nab + m];
            }
        }
    } else {
        qints_quartet_oriented(in, bra, ket, tau_prim, w, out);
    }
}

/* -------------------------------------------------------------------------
 * Cauchy-Schwarz factors
 * ------------------------------------------------------------------------- */

static double qints_diag_max(const qtaim_ints *in, const qints_pair *pr, qints_work *w)
{
    double m = 0.0;
    qints_quartet(in, pr, pr, 0.0, w, w->out);
    for (int i = 0; i < pr->nab; ++i) {
        double v = fabs(w->out[(size_t)i * pr->nab + i]);
        if (v > m) m = v;
    }
    return m;
}

static int qints_pair_schwarz(const qtaim_ints *in, qints_pair *pr, qints_work *w)
{
    pr->qp = (double *)malloc((size_t)(pr->npp ? pr->npp : 1) * sizeof(double));
    if (!pr->qp) return 0;
    for (int k = 0; k < pr->npp; ++k) {
        qints_pair one = *pr;
        one.npp = 1;
        one.p = pr->p + k;
        one.P = pr->P + 3 * k;
        one.H = pr->H + (size_t)k * pr->nh * pr->nab;
        pr->qp[k] = sqrt(qints_diag_max(in, &one, w));
    }
    pr->Q = (pr->npp == 1) ? pr->qp[0] : sqrt(qints_diag_max(in, pr, w));
    return 1;
}

/* -------------------------------------------------------------------------
 * Public handle
 * ------------------------------------------------------------------------- */

static int32_t qints_pair_id(int32_t A, int32_t B)
{
    return A * (A + 1) / 2 + B;
}

/* Completes a shell-only handle: tables, shell pairs and Schwarz factors */
static int32_t qints_finish(qtaim_ints *in)
{
    in->npair = in->nsh * (in->nsh + 1) / 2;
    in->pair = (qints_pair *)calloc((size_t)in->npair, sizeof(qints_pair));
    if (!in->pair || !qints_build_tables(in, 4 * in->lmax, 2 * in->lmax)) return QTAIM_ERR_NOMEM;
    qints_work w = {0};
    int32_t rc = qints_work_alloc(in, qints_nab_max(in), &w) ? QTAIM_OK : QTAIM_ERR_NOMEM;
    for (int32_t A = 0; A < in->nsh && rc == QTAIM_OK; ++A) {
        for (int32_t B = 0; B <= A && rc == QTAIM_OK; ++B) {
            qints_pair *pr = &in->pair[qints_pair_id(A, B)];
            pr->A = A;
            pr->B = B;
            if (in->pstate) {
                pr->L = in->sh[A].l + in->sh[B].l;
                pr->na = in->sh[A].nfunc;
                pr->nb = in->sh[B].nfunc;
                pr->nab = pr->na * pr->nb;
            } else if (!qints_pair_build(&in->sh[A], &in->sh[B], pr)) {
                rc = QTAIM_ERR_NOMEM;
                break;
            }
            if (!qints_pair_schwarz(in, pr, &w)) rc = QTAIM_ERR_NOMEM;
            if (w.err != QTAIM_OK) rc = w.err;
        }
    }
    qints_work_free(&w);
    return rc;
}

qtaim_ints *qtaim_ints_create(const qtaim_wfn *wfn)
{
    qtaim_ints *in = qints_create_shells(wfn);
    if (in && qints_finish(in) != QTAIM_OK) {
        qtaim_ints_destroy(in);
        return NULL;
    }
    return in;
}

qtaim_ints *qtaim_ints_create_with_provider(
    const qtaim_wfn *wfn, const qtaim_ints_provider *provider, int32_t *status_out)
{
    int32_t rc = QTAIM_ERR_ARG;
    qtaim_ints *in = NULL;
    if (wfn && provider && provider->abi_version == QTAIM_INTS_PROVIDER_ABI && provider->name && provider->version &&
        provider->create && provider->destroy && provider->pair_1e && provider->eri_shells) {
        in = qints_create_shells(wfn);
    }
    if (in) {
        qtaim_ints_shell_view *view = (qtaim_ints_shell_view *)calloc((size_t)in->nsh, sizeof(*view));
        rc = QTAIM_ERR_NOMEM;
        if (view) {
            for (int32_t i = 0; i < in->nsh; ++i) {
                const qints_shell *sh = &in->sh[i];
                view[i].l = sh->l;
                view[i].nfunc = sh->nfunc;
                view[i].nprim = sh->nprim;
                memcpy(view[i].center, sh->center, sizeof(view[i].center));
                view[i].exponents = sh->alpha;
                view[i].weights = sh->W;
            }
            in->prov = *provider;
            snprintf(in->provider, sizeof(in->provider), "%s %s", provider->name, provider->version);
            rc = QTAIM_OK;
            in->pstate = provider->create(in->nsh, view, in->natom, in->Z, in->xyz, &rc);
            if (!in->pstate && rc == QTAIM_OK) rc = QTAIM_ERR_ARG;
            if (in->pstate) rc = qints_finish(in);
        }
        free(view);
        if (rc != QTAIM_OK) {
            qtaim_ints_destroy(in);
            in = NULL;
        }
    }
    if (status_out) *status_out = rc;
    return in;
}

const char *qtaim_ints_provider_name(const qtaim_ints *in)
{
    return in ? in->provider : "";
}

int32_t qtaim_ints_nao(const qtaim_ints *in)
{
    return in ? in->nao : 0;
}

int32_t qtaim_ints_nshells(const qtaim_ints *in)
{
    return in ? in->nsh : 0;
}

int32_t qtaim_ints_shell(
    const qtaim_ints *in, int32_t ish, int32_t *l_out, int32_t *nfunc_out, int32_t *nprim_out, int32_t *ao_out)
{
    if (!in || ish < 0 || ish >= in->nsh) return QTAIM_ERR_ARG;
    const qints_shell *sh = &in->sh[ish];
    if (l_out) *l_out = sh->l;
    if (nfunc_out) *nfunc_out = sh->nfunc;
    if (nprim_out) *nprim_out = sh->nprim;
    if (ao_out) memcpy(ao_out, sh->ao, (size_t)sh->nfunc * sizeof(int32_t));
    return QTAIM_OK;
}

int32_t qtaim_ints_schwarz(const qtaim_ints *in, double *Q_out)
{
    if (!in || !Q_out) return QTAIM_ERR_ARG;
    for (int32_t k = 0; k < in->npair; ++k) {
        const qints_pair *pr = &in->pair[k];
        Q_out[(size_t)pr->A * in->nsh + pr->B] = pr->Q;
        Q_out[(size_t)pr->B * in->nsh + pr->A] = pr->Q;
    }
    return QTAIM_OK;
}

int32_t qtaim_ints_boys(const qtaim_ints *in, int32_t m_max, double T, double *F_out)
{
    if (!in || !F_out || m_max < 0 || m_max > in->Ltab || !(T >= 0.0) || !isfinite(T)) return QTAIM_ERR_ARG;
    qints_boys(in, m_max, T, F_out);
    return QTAIM_OK;
}

int32_t qtaim_ints_eri_shells(
    const qtaim_ints *in, int32_t a, int32_t b, int32_t c, int32_t d, double *out)
{
    if (!in || !out || a < 0 || b < 0 || c < 0 || d < 0 || a >= in->nsh || b >= in->nsh || c >= in->nsh ||
        d >= in->nsh) {
        return QTAIM_ERR_ARG;
    }
    const qints_pair *bra = &in->pair[a >= b ? qints_pair_id(a, b) : qints_pair_id(b, a)];
    const qints_pair *ket = &in->pair[c >= d ? qints_pair_id(c, d) : qints_pair_id(d, c)];
    int na = in->sh[a].nfunc, nb = in->sh[b].nfunc, nc = in->sh[c].nfunc, nd = in->sh[d].nfunc;
    qints_work w = {0};
    if (!qints_work_alloc(in, qints_nab_max(in), &w)) {
        qints_work_free(&w);
        return QTAIM_ERR_NOMEM;
    }
    qints_quartet(in, bra, ket, 0.0, &w, w.out);
    int32_t rc = w.err;
    for (int i = 0; i < na; ++i) {
        for (int j = 0; j < nb; ++j) {
            int ij = (a >= b) ? i * nb + j : j * na + i;
            for (int k = 0; k < nc; ++k) {
                for (int l = 0; l < nd; ++l) {
                    int kl = (c >= d) ? k * nd + l : l * nc + k;
                    out[(((size_t)i * nb + j) * nc + k) * nd + l] = w.out[(size_t)ij * ket->nab + kl];
                }
            }
        }
    }
    qints_work_free(&w);
    return rc;
}

/* -------------------------------------------------------------------------
 * One-electron integrals
 * ------------------------------------------------------------------------- */

/* S, T, V of one shell pair, each [nfunc_a * nfunc_b] and zeroed by the caller */
static int qints_pair_1e(
    const qtaim_ints *in, const qints_shell *sa, const qints_shell *sb, double *S, double *T, double *V)
{
    qints_pair pr;
    memset(&pr, 0, sizeof(pr));
    if (!qints_pair_build(sa, sb, &pr)) {
        qints_pair_free(&pr);
        return 0;
    }
    int la = sa->l, lb = sb->l, nab = pr.nab, k = 0;
    double *R = (double *)malloc((size_t)pr.nh * sizeof(double));
    double *E = (double *)malloc(3 * QINTS_E_DOUBLES * sizeof(double));
    double *g = (double *)malloc((size_t)sb->nfunc * sizeof(double));
    if (!R || !E || !g) {
        free(R); free(E); free(g);
        qints_pair_free(&pr);
        return 0;
    }
    double R2 = 0.0;
    for (int ax = 0; ax < 3; ++ax) R2 += (sa->center[ax] - sb->center[ax]) * (sa->center[ax] - sb->center[ax]);
    for (int a = 0; a < sa->nprim; ++a) {
        for (int b = 0; b < sb->nprim; ++b) {
            double al = sa->alpha[a], be = sb->alpha[b], p = al + be;
            double arg = al * be / p * R2;
            if (arg > QINTS_PAIR_EXP_MAX) continue;
            const double *H = pr.H + (size_t)k * pr.nh * nab;
            const double *P = pr.P + 3 * k;
            ++k;
            double sp = sqrt(QTAIM_PI / p), sp3 = sp * sp * sp;
            if (S) {
                for (int m = 0; m < nab; ++m) S[m] += sp3 * H[m];
            }
            if (V) {
                for (int c = 0; c < in->natom; ++c) {
                    if (in->Z[c] == 0.0) continue;
                    double X[3] = {P[0] - in->xyz[3 * c], P[1] - in->xyz[3 * c + 1], P[2] - in->xyz[3 * c + 2]};
                    qints_hermite_R(in, pr.L, p, X, -in->Z[c] * QTAIM_TWO_PI / p, R);
                    for (int h = 0; h < pr.nh; ++h) {
                        for (int m = 0; m < nab; ++m) V[m] += R[h] * H[(size_t)h * nab + m];
                    }
                }
            }
            if (T) {
                double *Ex = E, *Ey = E + QINTS_E_DOUBLES, *Ez = E + 2 * QINTS_E_DOUBLES;
                for (int ax = 0; ax < 3; ++ax) {
                    qints_e1d(la, lb + 2, p, P[ax] - sa->center[ax], P[ax] - sb->center[ax],
                              ax == 0 ? exp(-arg) : 1.0, E + ax * QINTS_E_DOUBLES);
                }
                int nj = lb + 3, nt = la + lb + 4;
                for (int ca = 0; ca < sa->ncart; ++ca) {
                    int ea[3];
                    qints_cart_exps(la, ca, ea);
                    memset(g, 0, (size_t)sb->nfunc * sizeof(double));
                    for (int cb = 0; cb < sb->ncart; ++cb) {
                        int eb[3];
                        qints_cart_exps(lb, cb, eb);
                        const double *line[3] = {Ex + (size_t)ea[0] * nj * nt, Ey + (size_t)ea[1] * nj * nt,
                                                 Ez + (size_t)ea[2] * nj * nt};
                        double s1[3], t1[3];
                        for (int ax = 0; ax < 3; ++ax) {
                            int j = eb[ax];
                            s1[ax] = line[ax][(size_t)j * nt];
                            t1[ax] = be * (double)(2 * j + 1) * s1[ax] -
                                     2.0 * be * be * line[ax][(size_t)(j + 2) * nt] -
                                     ((j >= 2) ? 0.5 * (double)(j * (j - 1)) * line[ax][(size_t)(j - 2) * nt] : 0.0);
                        }
                        double kin = sp3 * (t1[0] * s1[1] * s1[2] + s1[0] * t1[1] * s1[2] + s1[0] * s1[1] * t1[2]);
                        for (int j = 0; j < sb->nfunc; ++j) {
                            g[j] += sb->W[((size_t)b * sb->nfunc + j) * sb->ncart + cb] * kin;
                        }
                    }
                    for (int i = 0; i < sa->nfunc; ++i) {
                        double wa = sa->W[((size_t)a * sa->nfunc + i) * sa->ncart + ca];
                        for (int j = 0; j < sb->nfunc; ++j) T[i * sb->nfunc + j] += wa * g[j];
                    }
                }
            }
        }
    }
    free(R); free(E); free(g);
    qints_pair_free(&pr);
    return 1;
}

/* S, T, V (nullable) of all shell pairs of a handle, internal or provider */
static int32_t qints_int1e(const qtaim_ints *in, double *S_out, double *T_out, double *Vnuc_out)
{
    size_t nao = (size_t)in->nao, nab = qints_nab_max(in);
    double *blk = (double *)malloc(3 * nab * sizeof(double));
    if (!blk) return QTAIM_ERR_NOMEM;
    double *out[3] = {S_out, T_out, Vnuc_out};
    int32_t rc = QTAIM_OK;
    for (int32_t A = 0; A < in->nsh && rc == QTAIM_OK; ++A) {
        for (int32_t B = 0; B <= A; ++B) {
            const qints_shell *sa = &in->sh[A], *sb = &in->sh[B];
            double *S = S_out ? blk : NULL, *T = T_out ? blk + nab : NULL, *V = Vnuc_out ? blk + 2 * nab : NULL;
            memset(blk, 0, 3 * nab * sizeof(double));
            if (in->pstate) {
                rc = in->prov.pair_1e(in->pstate, A, B, S, T, V);
            } else if (!qints_pair_1e(in, sa, sb, S, T, V)) {
                rc = QTAIM_ERR_NOMEM;
            }
            if (rc != QTAIM_OK) break;
            for (int m = 0; m < 3; ++m) {
                if (!out[m]) continue;
                for (int i = 0; i < sa->nfunc; ++i) {
                    for (int j = 0; j < sb->nfunc; ++j) {
                        size_t mu = (size_t)sa->ao[i], nu = (size_t)sb->ao[j];
                        if (A == B && mu < nu) continue;
                        double v = blk[(size_t)m * nab + (size_t)i * sb->nfunc + j];
                        out[m][mu * nao + nu] = v;
                        out[m][nu * nao + mu] = v;
                    }
                }
            }
        }
    }
    free(blk);
    return rc;
}

int32_t qtaim_ints_int1e(const qtaim_ints *in, double *S_out, double *T_out, double *Vnuc_out)
{
    return in ? qints_int1e(in, S_out, T_out, Vnuc_out) : QTAIM_ERR_ARG;
}

int32_t qtaim_md_int1e(
    const qtaim_wfn *wfn,
    double *S_out,
    double *T_out,
    double *Vnuc_out)
{
    if (!wfn) return QTAIM_ERR_ARG;
    qtaim_ints *in = qints_create_shells(wfn);
    if (!in) return QTAIM_ERR_ARG;
    int32_t rc = qints_build_tables(in, 2 * in->lmax, 0) ? qints_int1e(in, S_out, T_out, Vnuc_out) : QTAIM_ERR_NOMEM;
    qtaim_ints_destroy(in);
    return rc;
}

/* -------------------------------------------------------------------------
 * Dense electron repulsion integrals
 * ------------------------------------------------------------------------- */

typedef struct qints_tally {
    qtaim_ints_stats st;
    int32_t          fail;      /* QTAIM_OK or the first error */
} qints_tally;

static void qints_tally_sum(const qints_tally *t, int32_t n, qtaim_ints_stats *out)
{
    memset(out, 0, sizeof(*out));
    for (int32_t i = 0; i < n; ++i) {
        out->n_quartets += t[i].st.n_quartets;
        out->n_screened += t[i].st.n_screened;
        out->n_prim_screened += t[i].st.n_prim_screened;
        out->screened_bound = fmax(out->screened_bound, t[i].st.screened_bound);
    }
}

typedef struct qints_dense_job {
    const qtaim_ints *in;
    double           *eri;
    double            tau;
    int32_t           nbin;
    qints_tally      *tally;    /* [nbin] */
} qints_dense_job;

/* Writes the symmetry orbit of every unique AO quartet of a canonical shell quartet exactly once */
static void qints_scatter_dense(const qtaim_ints *in, const qints_pair *bra, const qints_pair *ket,
                                const double *blk, double *eri)
{
    const qints_shell *sa = &in->sh[bra->A], *sb = &in->sh[bra->B];
    const qints_shell *sc = &in->sh[ket->A], *sd = &in->sh[ket->B];
    size_t n = (size_t)in->nao;
    for (int ij = 0; ij < bra->nab; ++ij) {
        int i = ij / sb->nfunc, j = ij % sb->nfunc;
        if (bra->A == bra->B && i < j) continue;
        for (int kl = 0; kl < ket->nab; ++kl) {
            int k = kl / sd->nfunc, l = kl % sd->nfunc;
            if (ket->A == ket->B && k < l) continue;
            if (bra == ket && ij < kl) continue;
            size_t m = (size_t)sa->ao[i], q = (size_t)sb->ao[j], r = (size_t)sc->ao[k], s = (size_t)sd->ao[l];
            double v = blk ? blk[(size_t)ij * ket->nab + kl] : 0.0;
            eri[((m * n + q) * n + r) * n + s] = v;
            eri[((q * n + m) * n + r) * n + s] = v;
            eri[((m * n + q) * n + s) * n + r] = v;
            eri[((q * n + m) * n + s) * n + r] = v;
            eri[((r * n + s) * n + m) * n + q] = v;
            eri[((s * n + r) * n + m) * n + q] = v;
            eri[((r * n + s) * n + q) * n + m] = v;
            eri[((s * n + r) * n + q) * n + m] = v;
        }
    }
}

/* every quartet has one owner, so any distribution of bins over threads gives identical results */
static void qints_dense_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qints_dense_job *jb = (qints_dense_job *)arg;
    const qtaim_ints *in = jb->in;
    for (qtaim_int bin = begin; bin < end; ++bin) {
        qints_tally *t = &jb->tally[bin];
        qints_work w = {0};
        if (!qints_work_alloc(in, qints_nab_max(in), &w)) {
            t->fail = QTAIM_ERR_NOMEM;
            qints_work_free(&w);
            continue;
        }
        int64_t count = 0;
        for (int32_t pb = 0; pb < in->npair; ++pb) {
            for (int32_t pk = 0; pk <= pb; ++pk, ++count) {
                if (count % jb->nbin != bin) continue;
                const qints_pair *bra = &in->pair[pb], *ket = &in->pair[pk];
                ++t->st.n_quartets;
                double bound = bra->Q * ket->Q;
                if (jb->tau > 0.0 && bound < jb->tau) {
                    ++t->st.n_screened;
                    t->st.screened_bound = fmax(t->st.screened_bound, bound);
                    qints_scatter_dense(in, bra, ket, NULL, jb->eri);
                    continue;
                }
                qints_quartet(in, bra, ket, jb->tau, &w, w.out);
                qints_scatter_dense(in, bra, ket, w.out, jb->eri);
            }
        }
        t->st.n_prim_screened = w.n_prim_skipped;
        t->fail = w.err;
        qints_work_free(&w);
    }
}

int32_t qtaim_ints_eri_dense(
    qtaim_ctx *ctx, const qtaim_ints *in, double tau, double *eri_out, qtaim_ints_stats *stats_out)
{
    if (!in || !eri_out || !(tau >= 0.0)) return QTAIM_ERR_ARG;
    int32_t nbin = (ctx && ctx->n_threads > 1) ? ctx->n_threads : 1;
    qints_tally *tally = (qints_tally *)calloc((size_t)nbin, sizeof(qints_tally));
    if (!tally) return QTAIM_ERR_NOMEM;
    qints_dense_job jb = {in, eri_out, tau, nbin, tally};
    qtaim_parallel_for(ctx, (qtaim_int)nbin, qints_dense_worker, &jb);
    int32_t rc = QTAIM_OK;
    for (int32_t i = 0; i < nbin; ++i) {
        if (tally[i].fail != QTAIM_OK) rc = tally[i].fail;
    }
    if (stats_out) {
        qints_tally_sum(tally, nbin, stats_out);
        memcpy(stats_out->provider, in->provider, sizeof(stats_out->provider));
    }
    free(tally);
    return rc;
}

int32_t qtaim_md_int2e_full(qtaim_ctx *ctx, const qtaim_wfn *wfn, double *eri_out)
{
    if (!wfn || !eri_out) return QTAIM_ERR_ARG;
    qtaim_ints *in = qtaim_ints_create(wfn);
    if (!in) return QTAIM_ERR_ARG;
    int32_t rc = qtaim_ints_eri_dense(ctx, in, 0.0, eri_out, NULL);
    qtaim_ints_destroy(in);
    return rc;
}

/* -------------------------------------------------------------------------
 * Direct Coulomb and exchange builds
 * ------------------------------------------------------------------------- */

/* Quartets are dealt into this fixed number of batches, whatever the thread count. Each batch sums into its own
 * J and K; the batches of one wave (one per thread) run concurrently and are then added in batch order, so the
 * result does not depend on the number of threads. Memory: threads x (2 n_dm nao^2 + one quartet workspace). */
#define QINTS_NBATCH 61

typedef struct qints_jk_slot {
    qints_work  w;
    double     *J, *K;
    qints_tally t;
} qints_jk_slot;

typedef struct qints_jk_job {
    const qtaim_ints *in;
    int32_t           n_dm, want_j, want_k, batch0;
    int32_t           symmetric;
    const double     *D;       /* [n_dm * nao * nao] */
    const double     *Ds;      /* [nsh * nsh] largest |D| of a shell block, both triangles, all densities */
    double            tau;
    qints_jk_slot    *slot;
} qints_jk_job;

static void qints_digest(const qints_jk_job *jb, const qints_pair *bra, const qints_pair *ket, qints_jk_slot *sl)
{
    const qtaim_ints *in = jb->in;
    const qints_shell *sa = &in->sh[bra->A], *sb = &in->sh[bra->B];
    const qints_shell *sc = &in->sh[ket->A], *sd = &in->sh[ket->B];
    size_t n = (size_t)in->nao;
    for (int ij = 0; ij < bra->nab; ++ij) {
        int i = ij / sb->nfunc, j = ij % sb->nfunc;
        if (bra->A == bra->B && i < j) continue;
        for (int kl = 0; kl < ket->nab; ++kl) {
            int k = kl / sd->nfunc, l = kl % sd->nfunc;
            if (ket->A == ket->B && k < l) continue;
            if (bra == ket && ij < kl) continue;
            size_t m = (size_t)sa->ao[i], q = (size_t)sb->ao[j], r = (size_t)sc->ao[k], s = (size_t)sd->ao[l];
            double v = sl->w.out[(size_t)ij * ket->nab + kl];
            if (m == q) v *= 0.5;
            if (r == s) v *= 0.5;
            if (bra == ket && ij == kl) v *= 0.5;
            for (int32_t d = 0; d < jb->n_dm; ++d) {
                const double *D = jb->D + (size_t)d * n * n;
                if (jb->symmetric) {
                    /* half of the images; the caller adds the transpose */
                    if (jb->want_j) {
                        double *J = sl->J + (size_t)d * n * n;
                        J[m * n + q] += 2.0 * v * D[r * n + s];
                        J[r * n + s] += 2.0 * v * D[m * n + q];
                    }
                    if (jb->want_k) {
                        double *K = sl->K + (size_t)d * n * n;
                        K[m * n + r] += v * D[q * n + s];
                        K[q * n + r] += v * D[m * n + s];
                        K[m * n + s] += v * D[q * n + r];
                        K[q * n + s] += v * D[m * n + r];
                    }
                    continue;
                }
                if (jb->want_j) {
                    double *J = sl->J + (size_t)d * n * n;
                    double jab = v * (D[r * n + s] + D[s * n + r]), jcd = v * (D[m * n + q] + D[q * n + m]);
                    J[m * n + q] += jab;
                    J[q * n + m] += jab;
                    J[r * n + s] += jcd;
                    J[s * n + r] += jcd;
                }
                if (jb->want_k) {
                    double *K = sl->K + (size_t)d * n * n;
                    K[m * n + r] += v * D[q * n + s];
                    K[q * n + r] += v * D[m * n + s];
                    K[m * n + s] += v * D[q * n + r];
                    K[q * n + s] += v * D[m * n + r];
                    K[r * n + m] += v * D[s * n + q];
                    K[s * n + m] += v * D[r * n + q];
                    K[r * n + q] += v * D[s * n + m];
                    K[s * n + q] += v * D[r * n + m];
                }
            }
        }
    }
}

static void qints_jk_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qints_jk_job *jb = (qints_jk_job *)arg;
    const qtaim_ints *in = jb->in;
    size_t ns = (size_t)in->nsh;
    for (qtaim_int is = begin; is < end; ++is) {
        qints_jk_slot *sl = &jb->slot[is];
        int64_t batch = jb->batch0 + is, count = 0;
        for (int32_t pb = 0; pb < in->npair; ++pb) {
            for (int32_t pk = 0; pk <= pb; ++pk, ++count) {
                if (count % QINTS_NBATCH != batch) continue;
                const qints_pair *bra = &in->pair[pb], *ket = &in->pair[pk];
                ++sl->t.st.n_quartets;
                double tau = 0.0;
                if (jb->tau > 0.0) {
                    size_t A = (size_t)bra->A, B = (size_t)bra->B, C = (size_t)ket->A, E = (size_t)ket->B;
                    double dm = 0.0;
                    if (jb->want_j) dm = fmax(jb->Ds[A * ns + B], jb->Ds[C * ns + E]);
                    if (jb->want_k) {
                        dm = fmax(dm, fmax(fmax(jb->Ds[A * ns + C], jb->Ds[A * ns + E]),
                                           fmax(jb->Ds[B * ns + C], jb->Ds[B * ns + E])));
                    }
                    double bound = bra->Q * ket->Q * dm;
                    if (bound < jb->tau) {
                        ++sl->t.st.n_screened;
                        sl->t.st.screened_bound = fmax(sl->t.st.screened_bound, bound);
                        continue;
                    }
                    tau = jb->tau / dm;
                }
                qints_quartet(in, bra, ket, tau, &sl->w, sl->w.out);
                qints_digest(jb, bra, ket, sl);
            }
        }
    }
}

/* M <- M + M^T for each of n_dm square matrices */
static void qints_add_transpose(double *M, int32_t n_dm, size_t n)
{
    for (int32_t d = 0; d < n_dm; ++d) {
        double *A = M + (size_t)d * n * n;
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j <= i; ++j) {
                double v = A[i * n + j] + A[j * n + i];
                A[i * n + j] = v;
                A[j * n + i] = v;
            }
        }
    }
}

int32_t qtaim_ints_jk(
    qtaim_ctx *ctx,
    const qtaim_ints *in,
    int32_t n_dm,
    const double *D,
    double tau,
    double *J_out,
    double *K_out,
    qtaim_ints_stats *stats_out)
{
    if (!in || n_dm < 1 || !D || !(tau >= 0.0) || (!J_out && !K_out)) return QTAIM_ERR_ARG;
    size_t n = (size_t)in->nao, ns = (size_t)in->nsh, len = (size_t)n_dm * n * n;
    for (size_t i = 0; i < len; ++i) {
        if (!isfinite(D[i])) return QTAIM_ERR_ARG;
    }
    /* exactly symmetric densities need half of the updates */
    int32_t symmetric = 1;
    for (int32_t d = 0; d < n_dm && symmetric; ++d) {
        const double *Dd = D + (size_t)d * n * n;
        for (size_t i = 0; i < n && symmetric; ++i) {
            for (size_t j = 0; j < i; ++j) {
                if (Dd[i * n + j] != Dd[j * n + i]) {
                    symmetric = 0;
                    break;
                }
            }
        }
    }
    int32_t nslot = (ctx && ctx->n_threads > 1) ? ctx->n_threads : 1;
    if (nslot > QINTS_NBATCH) nslot = QINTS_NBATCH;
    double *Ds = (double *)calloc(ns * ns, sizeof(double));
    qints_jk_slot *slot = (qints_jk_slot *)calloc((size_t)nslot, sizeof(qints_jk_slot));
    qints_tally *tally = (qints_tally *)calloc(QINTS_NBATCH, sizeof(qints_tally));
    int32_t rc = (Ds && slot && tally) ? QTAIM_OK : QTAIM_ERR_NOMEM;
    for (int32_t s = 0; s < nslot && rc == QTAIM_OK; ++s) {
        if (!qints_work_alloc(in, qints_nab_max(in), &slot[s].w)) rc = QTAIM_ERR_NOMEM;
        if (J_out && !(slot[s].J = (double *)malloc(len * sizeof(double)))) rc = QTAIM_ERR_NOMEM;
        if (K_out && !(slot[s].K = (double *)malloc(len * sizeof(double)))) rc = QTAIM_ERR_NOMEM;
    }
    if (rc == QTAIM_OK) {
        for (size_t A = 0; A < ns; ++A) {
            for (size_t B = 0; B < ns; ++B) {
                const qints_shell *sa = &in->sh[A], *sb = &in->sh[B];
                double m = 0.0;
                for (int32_t d = 0; d < n_dm; ++d) {
                    const double *Dd = D + (size_t)d * n * n;
                    for (int i = 0; i < sa->nfunc; ++i) {
                        for (int j = 0; j < sb->nfunc; ++j) {
                            size_t mu = (size_t)sa->ao[i], nu = (size_t)sb->ao[j];
                            m = fmax(m, fmax(fabs(Dd[mu * n + nu]), fabs(Dd[nu * n + mu])));
                        }
                    }
                }
                Ds[A * ns + B] = m;
            }
        }
        if (J_out) memset(J_out, 0, len * sizeof(double));
        if (K_out) memset(K_out, 0, len * sizeof(double));
        for (int32_t b0 = 0; b0 < QINTS_NBATCH; b0 += nslot) {
            int32_t nw = (QINTS_NBATCH - b0 < nslot) ? QINTS_NBATCH - b0 : nslot;
            for (int32_t s = 0; s < nw; ++s) {
                if (J_out) memset(slot[s].J, 0, len * sizeof(double));
                if (K_out) memset(slot[s].K, 0, len * sizeof(double));
                memset(&slot[s].t, 0, sizeof(slot[s].t));
                slot[s].w.n_prim_skipped = 0;
            }
            qints_jk_job jb = {in, n_dm, J_out != NULL, K_out != NULL, b0, symmetric, D, Ds, tau, slot};
            qtaim_parallel_for(ctx, (qtaim_int)nw, qints_jk_worker, &jb);
            for (int32_t s = 0; s < nw; ++s) {
                if (J_out) {
                    for (size_t i = 0; i < len; ++i) J_out[i] += slot[s].J[i];
                }
                if (K_out) {
                    for (size_t i = 0; i < len; ++i) K_out[i] += slot[s].K[i];
                }
                tally[b0 + s] = slot[s].t;
                tally[b0 + s].st.n_prim_screened = slot[s].w.n_prim_skipped;
                if (slot[s].w.err != QTAIM_OK) rc = slot[s].w.err;
            }
        }
        if (symmetric) {
            if (J_out) qints_add_transpose(J_out, n_dm, n);
            if (K_out) qints_add_transpose(K_out, n_dm, n);
        }
        if (stats_out) {
            qints_tally_sum(tally, QINTS_NBATCH, stats_out);
            memcpy(stats_out->provider, in->provider, sizeof(stats_out->provider));
        }
    }
    for (int32_t s = 0; slot && s < nslot; ++s) {
        qints_work_free(&slot[s].w);
        free(slot[s].J);
        free(slot[s].K);
    }
    free(Ds); free(slot); free(tally);
    return rc;
}

/* -------------------------------------------------------------------------
 * Two- and three-centre integrals and density fitting
 * ------------------------------------------------------------------------- */

/* Tables large enough for (mu nu | P) and (P | Q), and one single-shell pair per auxiliary shell */
typedef struct qints_aux {
    qtaim_ints  tab;
    qints_pair *pair;     /* [aux->nsh] */
    int32_t     n;
    size_t      nab_max;
} qints_aux;

static void qints_aux_free(qints_aux *x)
{
    if (x->pair) {
        for (int32_t s = 0; s < x->n; ++s) qints_pair_free(&x->pair[s]);
    }
    free(x->pair);
    free(x->tab.rec_i1); free(x->tab.rec_i2); free(x->tab.rec_axis); free(x->tab.rec_c);
    free(x->tab.sumidx); free(x->tab.sgn); free(x->tab.boys);
}

static int qints_aux_init(const qtaim_ints *orb, const qtaim_ints *aux, qints_aux *x)
{
    memset(x, 0, sizeof(*x));
    int lo = orb ? orb->lmax : 0, la = aux->lmax;
    int Lpair = (2 * lo > la) ? 2 * lo : la;
    int Ltab = (2 * lo + la > 2 * la) ? 2 * lo + la : 2 * la;
    x->n = aux->nsh;
    x->nab_max = orb ? qints_nab_max(orb) : 1;
    for (int32_t s = 0; s < aux->nsh; ++s) {
        if ((size_t)aux->sh[s].nfunc > x->nab_max) x->nab_max = (size_t)aux->sh[s].nfunc;
    }
    x->pair = (qints_pair *)calloc((size_t)aux->nsh, sizeof(qints_pair));
    if (!x->pair || !qints_build_tables(&x->tab, Ltab, Lpair)) return 0;
    qints_work w = {0};
    int ok = qints_work_alloc(&x->tab, x->nab_max, &w);
    for (int32_t s = 0; s < aux->nsh && ok; ++s) {
        x->pair[s].A = s;
        x->pair[s].B = -1;
        ok = qints_pair_build(&aux->sh[s], NULL, &x->pair[s]) && qints_pair_schwarz(&x->tab, &x->pair[s], &w);
    }
    qints_work_free(&w);
    return ok;
}

int32_t qtaim_ints_2c(const qtaim_ints *aux, double *V_out)
{
    if (!aux || !V_out || aux->pstate) return QTAIM_ERR_ARG;
    qints_aux x;
    qints_work w = {0};
    if (!qints_aux_init(NULL, aux, &x) || !qints_work_alloc(&x.tab, x.nab_max, &w)) {
        qints_work_free(&w);
        qints_aux_free(&x);
        return QTAIM_ERR_NOMEM;
    }
    size_t n = (size_t)aux->nao;
    for (int32_t A = 0; A < aux->nsh; ++A) {
        for (int32_t B = 0; B <= A; ++B) {
            qints_quartet(&x.tab, &x.pair[A], &x.pair[B], 0.0, &w, w.out);
            for (int i = 0; i < aux->sh[A].nfunc; ++i) {
                for (int j = 0; j < aux->sh[B].nfunc; ++j) {
                    size_t p = (size_t)aux->sh[A].ao[i], q = (size_t)aux->sh[B].ao[j];
                    if (A == B && p < q) continue;
                    double v = w.out[(size_t)i * aux->sh[B].nfunc + j];
                    V_out[p * n + q] = v;
                    V_out[q * n + p] = v;
                }
            }
        }
    }
    qints_work_free(&w);
    qints_aux_free(&x);
    return QTAIM_OK;
}

typedef struct qints_3c_job {
    const qtaim_ints *orb, *aux;
    const qints_aux  *x;
    double           *out;      /* [nao * nao * naux] */
    double           *diag;     /* nullable [nao * nao]: (mu nu | mu nu) */
    int32_t           nbin;
    int              *fail;
} qints_3c_job;

/* orbital shell pairs are owned by one bin each */
static void qints_3c_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qints_3c_job *jb = (qints_3c_job *)arg;
    const qtaim_ints *orb = jb->orb, *aux = jb->aux;
    size_t n = (size_t)orb->nao, naux = (size_t)aux->nao;
    for (qtaim_int bin = begin; bin < end; ++bin) {
        qints_work w = {0}, wd = {0};
        if (!qints_work_alloc(&jb->x->tab, jb->x->nab_max, &w) ||
            !qints_work_alloc(orb, qints_nab_max(orb), &wd)) {
            jb->fail[bin] = 1;
            qints_work_free(&w);
            qints_work_free(&wd);
            continue;
        }
        for (int32_t pb = (int32_t)bin; pb < orb->npair; pb += jb->nbin) {
            const qints_pair *bra = &orb->pair[pb];
            const qints_shell *sa = &orb->sh[bra->A], *sb = &orb->sh[bra->B];
            for (int32_t P = 0; P < aux->nsh; ++P) {
                qints_quartet(&jb->x->tab, bra, &jb->x->pair[P], 0.0, &w, w.out);
                const qints_shell *sp = &aux->sh[P];
                for (int ij = 0; ij < bra->nab; ++ij) {
                    size_t m = (size_t)sa->ao[ij / sb->nfunc], q = (size_t)sb->ao[ij % sb->nfunc];
                    if (bra->A == bra->B && m < q) continue;
                    for (int k = 0; k < sp->nfunc; ++k) {
                        double v = w.out[(size_t)ij * sp->nfunc + k];
                        jb->out[(m * n + q) * naux + (size_t)sp->ao[k]] = v;
                        jb->out[(q * n + m) * naux + (size_t)sp->ao[k]] = v;
                    }
                }
            }
            if (jb->diag) {
                qints_quartet(orb, bra, bra, 0.0, &wd, wd.out);
                for (int ij = 0; ij < bra->nab; ++ij) {
                    size_t m = (size_t)sa->ao[ij / sb->nfunc], q = (size_t)sb->ao[ij % sb->nfunc];
                    if (bra->A == bra->B && m < q) continue;
                    jb->diag[m * n + q] = jb->diag[q * n + m] = wd.out[(size_t)ij * bra->nab + ij];
                }
            }
        }
        qints_work_free(&w);
        qints_work_free(&wd);
    }
}

static int32_t qints_3c(qtaim_ctx *ctx, const qtaim_ints *orb, const qtaim_ints *aux, double *out, double *diag)
{
    qints_aux x;
    int32_t nbin = (ctx && ctx->n_threads > 1) ? ctx->n_threads : 1;
    int *fail = (int *)calloc((size_t)nbin, sizeof(int));
    int32_t rc = QTAIM_ERR_NOMEM;
    if (qints_aux_init(orb, aux, &x) && fail) {
        qints_3c_job jb = {orb, aux, &x, out, diag, nbin, fail};
        qtaim_parallel_for(ctx, (qtaim_int)nbin, qints_3c_worker, &jb);
        rc = QTAIM_OK;
        for (int32_t i = 0; i < nbin; ++i) {
            if (fail[i]) rc = QTAIM_ERR_NOMEM;
        }
    }
    free(fail);
    qints_aux_free(&x);
    return rc;
}

int32_t qtaim_ints_3c(qtaim_ctx *ctx, const qtaim_ints *orb, const qtaim_ints *aux, double *out)
{
    if (!orb || !aux || !out || orb->pstate || aux->pstate) return QTAIM_ERR_ARG;
    return qints_3c(ctx, orb, aux, out, NULL);
}

struct qtaim_df {
    int32_t nao, nfit;
    double *B;          /* [nao * nao * nfit]: (mu nu | kl) ~ sum_Q B[mu nu Q] B[kl Q] */
    double *residual;   /* [nao * nao] */
};

void qtaim_df_destroy(qtaim_df *df)
{
    if (!df) return;
    free(df->B);
    free(df->residual);
    free(df);
}

typedef struct qints_fit_job {
    int32_t        nao, naux, nfit;
    const double  *T;        /* [nao * nao * naux] */
    const double  *L;        /* [naux * nfit], rows in auxiliary order, of the diagonally scaled metric */
    const int32_t *piv;      /* [nfit] */
    const double  *scale;    /* [naux] */
    const double  *diag;
    qtaim_df      *df;
} qints_fit_job;

static void qints_fit_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qints_fit_job *jb = (qints_fit_job *)arg;
    size_t n = (size_t)jb->nao, na = (size_t)jb->naux, r = (size_t)jb->nfit;
    for (qtaim_int m = begin; m < end; ++m) {
        for (size_t q = 0; q < n; ++q) {
            const double *t = jb->T + ((size_t)m * n + q) * na;
            double *b = jb->df->B + ((size_t)m * n + q) * r;
            double sum = 0.0;
            for (size_t k = 0; k < r; ++k) {
                size_t p = (size_t)jb->piv[k];
                const double *row = jb->L + p * r;
                double v = t[p] * jb->scale[p];
                for (size_t j = 0; j < k; ++j) v -= row[j] * b[j];
                b[k] = v / row[k];
                sum += b[k] * b[k];
            }
            jb->df->residual[(size_t)m * n + q] = jb->diag[(size_t)m * n + q] - sum;
        }
    }
}

qtaim_df *qtaim_df_create(
    qtaim_ctx *ctx, const qtaim_ints *orb, const qtaim_ints *aux, double lindep, qtaim_df_report *report)
{
    if (!orb || !aux || !(lindep > 0.0) || orb->pstate || aux->pstate) return NULL;
    size_t n = (size_t)orb->nao, na = (size_t)aux->nao;
    qtaim_df *df = (qtaim_df *)calloc(1, sizeof(qtaim_df));
    double *V = (double *)malloc(na * na * sizeof(double));
    double *L = (double *)calloc(na * na, sizeof(double));
    double *scale = (double *)malloc(na * sizeof(double));
    double *d = (double *)malloc(na * sizeof(double));
    int32_t *piv = (int32_t *)malloc(na * sizeof(int32_t));
    char *used = (char *)calloc(na, 1);
    double *T = (double *)malloc(n * n * na * sizeof(double));
    double *diag = (double *)malloc(n * n * sizeof(double));
    int ok = df && V && L && scale && d && piv && used && T && diag && qtaim_ints_2c(aux, V) == QTAIM_OK &&
             qints_3c(ctx, orb, aux, T, diag) == QTAIM_OK;
    size_t r = 0;
    double smallest = 0.0, dropped = 0.0;
    if (ok) {
        for (size_t p = 0; p < na && ok; ++p) {
            ok = V[p * na + p] > 0.0;
            if (ok) scale[p] = 1.0 / sqrt(V[p * na + p]);
            d[p] = 1.0;
        }
    }
    if (ok) {
        /* pivoted Cholesky of the metric scaled to unit diagonal; a pivot is the squared Coulomb norm of what a
         * function adds to the span of those already taken */
        while (r < na) {
            size_t best = na;
            for (size_t p = 0; p < na; ++p) {
                if (!used[p] && (best == na || d[p] > d[best])) best = p;
            }
            if (!(d[best] > lindep)) {
                dropped = d[best];
                break;
            }
            double piv_root = sqrt(d[best]);
            smallest = d[best];
            used[best] = 1;
            piv[r] = (int32_t)best;
            L[best * na + r] = piv_root;
            for (size_t p = 0; p < na; ++p) {
                if (used[p]) continue;
                double v = V[p * na + best] * scale[p] * scale[best];
                for (size_t j = 0; j < r; ++j) v -= L[p * na + j] * L[best * na + j];
                L[p * na + r] = v / piv_root;
                d[p] -= L[p * na + r] * L[p * na + r];
            }
            ++r;
        }
        ok = r > 0;
    }
    if (ok) {
        /* compact L to r columns */
        for (size_t p = 0; p < na; ++p) memmove(L + p * r, L + p * na, r * sizeof(double));
        df->nao = orb->nao;
        df->nfit = (int32_t)r;
        df->B = (double *)malloc(n * n * r * sizeof(double));
        df->residual = (double *)malloc(n * n * sizeof(double));
        ok = df->B && df->residual;
    }
    if (ok) {
        qints_fit_job jb = {orb->nao, aux->nao, (int32_t)r, T, L, piv, scale, diag, df};
        qtaim_parallel_for(ctx, (qtaim_int)n, qints_fit_worker, &jb);
        if (report) {
            report->n_aux = aux->nao;
            report->n_fit = (int32_t)r;
            report->smallest_pivot = smallest;
            report->largest_dropped_pivot = dropped;
            report->max_residual = df->residual[0];
            report->min_residual = df->residual[0];
            for (size_t i = 1; i < n * n; ++i) {
                report->max_residual = fmax(report->max_residual, df->residual[i]);
                report->min_residual = fmin(report->min_residual, df->residual[i]);
            }
        }
    }
    free(V); free(L); free(scale); free(d); free(piv); free(used); free(T); free(diag);
    if (!ok) {
        qtaim_df_destroy(df);
        return NULL;
    }
    return df;
}

int32_t qtaim_df_residual(const qtaim_df *df, double *residual_out)
{
    if (!df || !residual_out) return QTAIM_ERR_ARG;
    memcpy(residual_out, df->residual, (size_t)df->nao * (size_t)df->nao * sizeof(double));
    return QTAIM_OK;
}

typedef struct qints_dfjk_job {
    const qtaim_df *df;
    const double   *D, *gamma;     /* gamma[n_dm * nfit] */
    double         *J, *K;
    int32_t         n_dm;
    int            *fail;          /* [nao] */
} qints_dfjk_job;

/* each row of J and K has one owner */
static void qints_dfjk_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    qints_dfjk_job *jb = (qints_dfjk_job *)arg;
    size_t n = (size_t)jb->df->nao, r = (size_t)jb->df->nfit;
    const double *B = jb->df->B;
    double *half = (double *)malloc(n * r * sizeof(double));
    if (!half) {
        for (qtaim_int m = begin; m < end; ++m) jb->fail[m] = 1;
        return;
    }
    for (qtaim_int m = begin; m < end; ++m) {
        for (int32_t d = 0; d < jb->n_dm; ++d) {
            const double *D = jb->D + (size_t)d * n * n;
            if (jb->J) {
                double *J = jb->J + (size_t)d * n * n + (size_t)m * n;
                for (size_t q = 0; q < n; ++q) {
                    double v = 0.0;
                    for (size_t Q = 0; Q < r; ++Q) v += B[((size_t)m * n + q) * r + Q] * jb->gamma[(size_t)d * r + Q];
                    J[q] = v;
                }
            }
            if (jb->K) {
                /* half[l Q] = sum_k B[m k Q] D[k l];  K[m q] = sum_{l Q} half[l Q] B[q l Q] */
                memset(half, 0, n * r * sizeof(double));
                for (size_t k = 0; k < n; ++k) {
                    const double *b = B + ((size_t)m * n + k) * r;
                    for (size_t l = 0; l < n; ++l) {
                        double v = D[k * n + l];
                        for (size_t Q = 0; Q < r; ++Q) half[l * r + Q] += v * b[Q];
                    }
                }
                double *K = jb->K + (size_t)d * n * n + (size_t)m * n;
                for (size_t q = 0; q < n; ++q) {
                    const double *b = B + q * n * r;
                    double v = 0.0;
                    for (size_t i = 0; i < n * r; ++i) v += half[i] * b[i];
                    K[q] = v;
                }
            }
        }
    }
    free(half);
}

int32_t qtaim_df_jk(qtaim_ctx *ctx, const qtaim_df *df, int32_t n_dm, const double *D, double *J_out, double *K_out)
{
    if (!df || n_dm < 1 || !D || (!J_out && !K_out)) return QTAIM_ERR_ARG;
    size_t n = (size_t)df->nao, r = (size_t)df->nfit;
    double *gamma = (double *)calloc((size_t)n_dm * r, sizeof(double));
    int *fail = (int *)calloc(n, sizeof(int));
    if (!gamma || !fail) {
        free(gamma); free(fail);
        return QTAIM_ERR_NOMEM;
    }
    for (int32_t d = 0; d < n_dm; ++d) {
        for (size_t k = 0; k < n * n; ++k) {
            double v = D[(size_t)d * n * n + k];
            for (size_t Q = 0; Q < r; ++Q) gamma[(size_t)d * r + Q] += v * df->B[k * r + Q];
        }
    }
    qints_dfjk_job jb = {df, D, gamma, J_out, K_out, n_dm, fail};
    qtaim_parallel_for(ctx, (qtaim_int)n, qints_dfjk_worker, &jb);
    int32_t rc = QTAIM_OK;
    for (size_t m = 0; m < n; ++m) {
        if (fail[m]) rc = QTAIM_ERR_NOMEM;
    }
    free(gamma);
    free(fail);
    return rc;
}

/* -------------------------------------------------------------------------
 * External integral providers loaded at run time (never used unless the caller passes the table to
 * qtaim_ints_create_with_provider)
 * ------------------------------------------------------------------------- */

struct qtaim_ints_provider_dso {
    void *handle;
};

qtaim_ints_provider_dso *qtaim_ints_provider_load(
    const char *dso_path, const char *init_symbol, qtaim_ints_provider *provider_out, int32_t *status_out)
{
    int32_t rc = QTAIM_ERR_ARG;
    qtaim_ints_provider_dso *dso = NULL;
    if (dso_path && provider_out) {
        const char *sym = init_symbol ? init_symbol : "qtaim_ints_provider_init";
        qtaim_ints_provider_init_fn init = NULL;
        void *h = NULL;
        memset(provider_out, 0, sizeof(*provider_out));
        rc = QTAIM_ERR_IO;
#if defined(_WIN32)
        HMODULE m = LoadLibraryA(dso_path);
        h = (void *)m;
        if (m) {
            FARPROC f = GetProcAddress(m, sym);
            memcpy(&init, &f, sizeof(init));
        }
#elif !defined(QTAIM_DISABLE_DLOPEN)
        h = dlopen(dso_path, RTLD_NOW | RTLD_LOCAL);
        if (h) {
            void *f = dlsym(h, sym);
            memcpy(&init, &f, sizeof(init));
        }
#else
        (void)sym;
#endif
        if (h && !init) rc = QTAIM_ERR_PARSE;
        if (init) {
            rc = init(provider_out);
            if (rc == QTAIM_OK && provider_out->abi_version != QTAIM_INTS_PROVIDER_ABI) rc = QTAIM_ERR_ARG;
        }
        if (rc == QTAIM_OK) {
            dso = (qtaim_ints_provider_dso *)malloc(sizeof(*dso));
            if (dso) dso->handle = h;
            else rc = QTAIM_ERR_NOMEM;
        }
        if (!dso) {
            memset(provider_out, 0, sizeof(*provider_out));
#if defined(_WIN32)
            if (h) FreeLibrary((HMODULE)h);
#elif !defined(QTAIM_DISABLE_DLOPEN)
            if (h) dlclose(h);
#endif
        }
    }
    if (status_out) *status_out = rc;
    return dso;
}

void qtaim_ints_provider_unload(qtaim_ints_provider_dso *dso)
{
    if (!dso) return;
#if defined(_WIN32)
    if (dso->handle) FreeLibrary((HMODULE)dso->handle);
#elif !defined(QTAIM_DISABLE_DLOPEN)
    if (dso->handle) dlclose(dso->handle);
#endif
    free(dso);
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
    if (n_edf > 0 && (!qtaim_alphas_ok(edf_exp, (size_t)n_edf) || !qtaim_all_finite(edf_coeff, (size_t)n_edf))) {
        return QTAIM_ERR_ARG; /* the primitives already attached stay */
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

#define QTAIM_DET_ORTHO_TOL 1e-3 /* beyond this the orbitals do not form the determinant their occupations claim */

/* Exactly n finite reals from *pp; fixed-column files may write a sign against the previous number */
static int qtaim_read_reals(const char **pp, size_t n, double *out)
{
    const char *p = *pp;
    for (size_t i = 0; i < n; ++i) {
        while (*p && isspace((unsigned char)*p)) ++p;
        if (!*p || *p == '<') return 0;
        char *e = NULL;
        double v = qtaim_strtod_fortran(p, &e);
        if (e == p || !isfinite(v) || (*e && !isspace((unsigned char)*e) && *e != '<' && *e != '+' && *e != '-')) {
            return 0;
        }
        out[i] = v;
        p = e;
    }
    *pp = p;
    return 1;
}

static int qtaim_read_ints(const char **pp, size_t n, int32_t *out)
{
    const char *p = *pp;
    for (size_t i = 0; i < n; ++i) {
        while (*p && isspace((unsigned char)*p)) ++p;
        char *e = NULL;
        long v = strtol(p, &e, 10);
        if (e == p || (*e && !isspace((unsigned char)*e) && *e != '<') || v < -2000000000L || v > 2000000000L) return 0;
        out[i] = (int32_t)v;
        p = e;
    }
    *pp = p;
    return 1;
}

/* Skip white space and consume the literal text; 0 if something else comes next */
static int qtaim_expect(const char **pp, const char *text)
{
    const char *p = *pp;
    size_t n = strlen(text);
    while (*p && isspace((unsigned char)*p)) ++p;
    if (strncmp(p, text, n) != 0) return 0;
    *pp = p + n;
    return 1;
}

/* <name> followed by exactly n values and </name> */
static int qtaim_block_reals(const char *buf, const char *open, const char *close, size_t n, double *out)
{
    const char *p = qtaim_find_xml_tag(buf, open);
    return p && qtaim_read_reals(&p, n, out) && qtaim_expect(&p, close);
}

static int qtaim_block_ints(const char *buf, const char *open, const char *close, size_t n, int32_t *out)
{
    const char *p = qtaim_find_xml_tag(buf, open);
    return p && qtaim_read_ints(&p, n, out) && qtaim_expect(&p, close);
}

/* Every block the loader looks at must be closed where it is opened; the extended formats also end with a marker */
static int qtaim_wfx_is_complete(const char *buf)
{
    static const char *const names[] = {
        "Number of Nuclei", "Number of Primitives", "Number of Occupied Molecular Orbitals", "Number of Electrons",
        "Nuclear Charges", "Nuclear Cartesian Coordinates", "Primitive Centers", "Primitive Types",
        "Primitive Exponents", "Molecular Orbital Occupation Numbers", "Molecular Orbital Spin Types",
        "Molecular Orbital Primitive Coefficients", "Primitive Exponents Lx Ly Lz", "Extended MO Count",
        "Extended MO Primitive Coefficients", "State Specific 1-RDMs", "Active 2-RDMs",
        "External Electromagnetic Fields", "Number of EDF Primitives", "EDF Primitive Centers",
        "EDF Primitive Types", "EDF Primitive Exponents", "EDF Primitive Coefficients",
        "Relativistic 4c and X2C Spinor Blocks", "Relativistic Hamiltonian", "Quaternion Kramers Spinor Basis",
        "QTAIM Pair Density Unavailable"};
    char open[64], close[64];
    for (size_t i = 0; i < sizeof(names) / sizeof(names[0]); ++i) {
        snprintf(open, sizeof(open), "<%s>", names[i]);
        snprintf(close, sizeof(close), "</%s>", names[i]);
        const char *p = strstr(buf, open);
        if (p && !strstr(p, close)) return 0;
    }
    if ((strstr(buf, "<QTAIM Extended WFX Version>") || strstr(buf, "<PGA Extended WFX Version>")) &&
        !strstr(buf, "<End of WFX File>")) {
        return 0;
    }
    return 1;
}

/* Counts that the file could hold and that keep the matrix sizes in range */
static int qtaim_counts_ok(int32_t n_atoms, int32_t n_prims, int32_t n_mo, size_t len)
{
    return n_atoms > 0 && n_prims > 0 && n_mo > 0 && (size_t)n_atoms <= len && (size_t)n_prims <= len &&
           (size_t)n_mo <= len && n_prims <= 46340 && (uint64_t)n_mo * (uint64_t)n_prims <= (uint64_t)len;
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
            if (wfn->no_spin && wfn->no_spin[p] != QTAIM_SPIN_ANY && wfn->no_spin[q] != QTAIM_SPIN_ANY &&
                wfn->no_spin[p] != wfn->no_spin[q]) {
                continue; /* alpha and beta spatial orbitals need not be orthogonal */
            }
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
    uint8_t *mo_spin, /* nullable [n_mo], QTAIM_SPIN_*; owned by the handle */
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out)
{
    qtaim_wfn *wfn = (qtaim_wfn *)calloc(1, sizeof(qtaim_wfn));
    if (!wfn) {
        free(mo_spin);
        if (status_out) *status_out = QTAIM_ERR_NOMEM;
        return NULL;
    }
    wfn->no_spin = mo_spin;
    wfn->pair_unavailable = 1; /* until a setter delivers a pair density */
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
            const int32_t *l = p_lxyz_explicit + 3 * ip;
            int32_t bad = (l[0] < 0 || l[1] < 0 || l[2] < 0) ? QTAIM_ERR_ARG
                          : (l[0] > QTAIM_MAX_PRIM_L || l[1] > QTAIM_MAX_PRIM_L || l[2] > QTAIM_MAX_PRIM_L ||
                             l[0] + l[1] + l[2] > QTAIM_MAX_PRIM_L) ? QTAIM_ERR_UNSUPPORTED : QTAIM_OK;
            if (bad != QTAIM_OK) {
                qtaim_wfn_destroy(wfn);
                if (status_out) *status_out = bad;
                return NULL;
            }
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
        } else {
            int32_t rc = (ev && U && C_new) ? QTAIM_ERR_CONVERGE : QTAIM_ERR_NOMEM;
            free(ev); free(U); free(C_new);
            qtaim_wfn_destroy(wfn);
            if (status_out) *status_out = rc;
            return NULL;
        }
        free(ev); free(U); free(C_new);
    }

    double nelec = 0.0;
    for (int32_t im = 0; im < n_mo; ++im) nelec += occ[im];
    wfn->nelec = nelec;

    /* no occupied orbital may use a primitive above the bound of the density code */
    for (int32_t im = 0; im < n_mo; ++im) {
        if (occ[im] != 0.0 && qtaim_vector_above_density_l(wfn, mo_C + (size_t)im * n_prims)) {
            qtaim_wfn_destroy(wfn);
            if (status_out) *status_out = QTAIM_ERR_UNSUPPORTED;
            return NULL;
        }
    }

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

    /* a setter that fails (no determinant, or no memory for the modes) leaves the handle unavailable */
    if (fabs(nelec - 1.0) < 1e-10) {
        (void)qtaim_wfn_set_1e_exact_cumulant(wfn);
    } else if (check_unit_mos && o_err <= QTAIM_DET_ORTHO_TOL) {
        (void)qtaim_wfn_set_rhf_exchange_cumulant(wfn);
    } else {
        /* spinor channel rows, or orbitals that cannot form a determinant */
        wfn->no_exchange = 1;
        qtaim_wfn_mark_pair_unavailable(wfn);
    }
    if (status_out) *status_out = QTAIM_OK;
    return wfn;
}

/* Small-component blocks of either spinor tag family (PGA-WFX-2.0 from DIRAC, or the unspaced older names) */
static int qtaim_wfx_has_small_component(const char *buf)
{
    const char *cnt = qtaim_find_xml_tag(buf, "<Small Component Primitive Count>");
    if (cnt && strtol(cnt, NULL, 10) > 0) return 1;
    return strstr(buf, "<Small Component Primitive Centers>") || strstr(buf, "<Small Spinor ") ||
           strstr(buf, "<Small Quaternion ") || strstr(buf, "<SmallQuaternion");
}

static int qtaim_wfx_is_spinor(const char *buf)
{
    return strstr(buf, "<Relativistic 4c and X2C Spinor Blocks>") || strstr(buf, "<Relativistic Hamiltonian>") ||
           strstr(buf, "<Kramers Spinor Quaternion Coefficients>") || strstr(buf, "<Quaternion Kramers Spinor Basis>");
}

/* First word of <Relativistic Hamiltonian>, in upper case; empty without the tag */
static void qtaim_wfx_hamiltonian(const char *buf, char *word, size_t cap)
{
    const char *h = qtaim_find_xml_tag(buf, "<Relativistic Hamiltonian>");
    size_t k = 0;
    while (h && *h && isspace((unsigned char)*h)) ++h;
    while (h && *h && !isspace((unsigned char)*h) && *h != '<' && k + 1 < cap) word[k++] = (char)toupper((unsigned char)*h++);
    word[k] = '\0';
}

/* Four-component data, labelled or present. A 4C label without small-component functions still holds the large
 * component only; the older <Relativistic4cSpinorBlocks> family is four-component throughout. */
static int qtaim_wfx_is_four_component(const char *buf)
{
    char h[32];
    qtaim_wfx_hamiltonian(buf, h, sizeof(h));
    return qtaim_wfx_has_small_component(buf) || strstr(buf, "<Relativistic4cSpinorBlocks>") ||
           strncmp(h, "4C", 2) == 0 || strcmp(h, "SF-DYALL") == 0;
}

static int qtaim_wfx_is_spin_free(const char *buf)
{
    char h[32];
    qtaim_wfx_hamiltonian(buf, h, sizeof(h));
    return strcmp(h, "LEVY-LEBLOND") == 0 || strcmp(h, "LEVY_LEBLOND") == 0 || strcmp(h, "SF-X2C") == 0;
}

/* <Molecular Orbital Spin Types>, one line per listed orbital: "Alpha", "Beta" or "Alpha and Beta". Singly occupied
 * orbitals labelled with both spins take one spin only if the alpha and beta electron counts force it (all of them
 * parallel). Returns NULL when the file labels nothing; *bad is set if the block cannot be read. */
static uint8_t *qtaim_wfx_orbital_spins(const char *buf, int32_t n_mo, int32_t n_listed, const double *occ,
                                        int *bad)
{
    *bad = 0;
    uint8_t *spin = (uint8_t *)calloc((size_t)n_mo, sizeof(uint8_t));
    if (!spin) { *bad = 1; return NULL; }
    const char *s = qtaim_find_xml_tag(buf, "<Molecular Orbital Spin Types>");
    for (int32_t i = 0; s && i < n_listed && i < n_mo; ++i) {
        while (*s && isspace((unsigned char)*s)) ++s;
        if (*s == '<' || !*s) { *bad = 1; break; }
        const char *eol = strchr(s, '\n');
        size_t len = eol ? (size_t)(eol - s) : strlen(s);
        while (len > 0 && isspace((unsigned char)s[len - 1])) --len;
        if (len == 5 && strncmp(s, "Alpha", 5) == 0) spin[i] = QTAIM_SPIN_ALPHA;
        else if (len == 4 && strncmp(s, "Beta", 4) == 0) spin[i] = QTAIM_SPIN_BETA;
        else if (!(len == 14 && strncmp(s, "Alpha and Beta", 14) == 0)) { *bad = 1; break; }
        s = eol ? eol + 1 : s + len;
    }
    if (!*bad && s && n_listed <= n_mo && !qtaim_expect(&s, "</Molecular Orbital Spin Types>")) *bad = 1;

    const char *pa = qtaim_find_xml_tag(buf, "<Number of Alpha Electrons>");
    const char *pb = qtaim_find_xml_tag(buf, "<Number of Beta Electrons>");
    if (!*bad && pa && pb) {
        long left_a = strtol(pa, NULL, 10), left_b = strtol(pb, NULL, 10), n_open = 0;
        for (int32_t i = 0; i < n_mo; ++i) {
            int one = fabs(occ[i] - 1.0) <= QTAIM_OCC_TOL;
            int two = fabs(occ[i] - 2.0) <= QTAIM_OCC_TOL;
            if (two) { --left_a; --left_b; }
            else if (one && spin[i] == QTAIM_SPIN_ALPHA) --left_a;
            else if (one && spin[i] == QTAIM_SPIN_BETA) --left_b;
            else if (one) ++n_open;
        }
        int fill = 0;
        if (n_open > 0 && left_a == n_open && left_b == 0) fill = QTAIM_SPIN_ALPHA;
        if (n_open > 0 && left_b == n_open && left_a == 0) fill = QTAIM_SPIN_BETA;
        for (int32_t i = 0; fill && i < n_mo; ++i) {
            if (spin[i] == QTAIM_SPIN_ANY && fabs(occ[i] - 1.0) <= QTAIM_OCC_TOL) spin[i] = (uint8_t)fill;
        }
        /* orbitals of known spin and integer occupation must add up to the stated counts */
        long na = 0, nb = 0;
        int labelled = 0, decided = 1;
        for (int32_t i = 0; i < n_mo; ++i) {
            labelled |= spin[i] != QTAIM_SPIN_ANY;
            if (fabs(occ[i] - 2.0) <= QTAIM_OCC_TOL) { ++na; ++nb; }
            else if (fabs(occ[i] - 1.0) <= QTAIM_OCC_TOL && spin[i] == QTAIM_SPIN_ALPHA) ++na;
            else if (fabs(occ[i] - 1.0) <= QTAIM_OCC_TOL && spin[i] == QTAIM_SPIN_BETA) ++nb;
            else if (fabs(occ[i]) > QTAIM_OCC_TOL) decided = 0;
        }
        if (labelled && decided && (na != strtol(pa, NULL, 10) || nb != strtol(pb, NULL, 10))) *bad = 1;
    }
    for (int32_t i = 0; !*bad && i < n_mo; ++i) {
        if (spin[i] != QTAIM_SPIN_ANY) return spin;
    }
    free(spin);
    return NULL;
}

/* The <Active 2-RDMs> section: 1 if the handle now carries its pair density, or if it declares no active orbitals
 * (then the occupations speak for themselves); 0 if anything in it is missing, unreadable or inconsistent. */
static int qtaim_wfx_apply_active_2rdm(qtaim_wfn *wfn, const char *buf, const double *mo_C_orig,
                                       const double *rdm_override)
{
    const char *p = qtaim_find_xml_tag(buf, "<Active 2-RDMs>");
    int32_t n_act = -1, n_mo = wfn->n_no;
    if (!p || !mo_C_orig || !qtaim_read_ints(&p, 1, &n_act)) return 0;
    if (n_act == 0) return qtaim_expect(&p, "</Active 2-RDMs>");
    if (n_act < 0 || n_act > n_mo || n_act > 200) return 0;
    size_t na = (size_t)n_act, n4 = na * na * na * na;
    if (n4 > strlen(buf)) return 0;
    int32_t *act_idx = (int32_t *)calloc(na, sizeof(int32_t));
    int32_t *is_act  = (int32_t *)calloc((size_t)n_mo, sizeof(int32_t));
    int32_t *in_idx  = (int32_t *)calloc((size_t)n_mo, sizeof(int32_t));
    double  *d1_act  = (double *)calloc(na * na, sizeof(double));
    double  *p2_act  = (double *)calloc(n4, sizeof(double));
    int ok = act_idx && is_act && in_idx && d1_act && p2_act && qtaim_read_ints(&p, na, act_idx);
    for (int32_t u = 0; ok && u < n_act; ++u) {
        int32_t id = --act_idx[u];
        ok = id >= 0 && id < n_mo && !is_act[id];
        if (ok) is_act[id] = 1;
    }
    int32_t state = 0;
    ok = ok && qtaim_expect(&p, "<2RDM Block>") && qtaim_read_ints(&p, 1, &state) &&
         qtaim_read_reals(&p, n4, p2_act) && qtaim_expect(&p, "</2RDM Block>");
    /* every other orbital is doubly occupied or empty */
    int32_t n_inact = 0;
    for (int32_t im = 0; ok && im < n_mo; ++im) {
        if (is_act[im]) continue;
        double occ = rdm_override ? rdm_override[(size_t)im * n_mo + im] : wfn->no_occ[im];
        if (fabs(occ - 2.0) <= QTAIM_INACTIVE_TOL) in_idx[n_inact++] = im;
        else ok = fabs(occ) <= QTAIM_INACTIVE_TOL;
    }
    if (ok) {
        for (int32_t u = 0; u < n_act; ++u) {
            for (int32_t v = 0; v < n_act; ++v) {
                d1_act[u * n_act + v] = rdm_override ? rdm_override[(size_t)act_idx[u] * n_mo + act_idx[v]]
                                                     : ((u == v) ? wfn->no_occ[act_idx[u]] : 0.0);
            }
        }
        ok = qtaim_wfn_set_active_2rdm(wfn, n_inact, in_idx, n_act, act_idx, mo_C_orig, d1_act, p2_act) == QTAIM_OK;
    }
    free(act_idx); free(is_act); free(in_idx); free(d1_act); free(p2_act);
    return ok;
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
    if (!qtaim_counts_ok(n_atoms, n_prims, n_mo, strlen(buf))) {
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
            size_t len = eol ? (size_t)(eol - cur) : strlen(cur);
            const char *s = cur + (len > 20 ? 20 : len); /* a truncated line must not be read past its end */
            if (!is_wide) {
                /* Classic 20I3 fixed-width columns (handles touching 3-digit ints like 100101) */
                while (s < (eol ? eol : s + strlen(s)) && n_c_read < n_prims) {
                    if ((eol ? (size_t)(eol - s) : strlen(s)) < 3) break;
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
                    char *next = NULL;
                    long v = strtol(ep, &next, 10);
                    if (next == ep) break;
                    ep = next;
                    p_ctr[n_c_read++] = (int32_t)v - 1;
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
            size_t len = eol ? (size_t)(eol - cur) : strlen(cur);
            const char *s = cur + (len > 20 ? 20 : len); /* a truncated line must not be read past its end */
            if (!is_wide) {
                while (s < (eol ? eol : s + strlen(s)) && n_t_read < n_prims) {
                    if ((eol ? (size_t)(eol - s) : strlen(s)) < 3) break;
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
                    char *next = NULL;
                    long v = strtol(ep, &next, 10);
                    if (next == ep) break;
                    ep = next;
                    p_typ[n_t_read++] = (int32_t)v;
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

    /* Read n_mo MO blocks, each complete, then END DATA */
    int complete = n_c_read == n_prims && n_t_read == n_prims && n_e_read == n_prims && cur != NULL;
    complete = complete && qtaim_coords_ok(xyz, 3 * (size_t)n_atoms);
    for (int32_t ip = 0; ip < n_prims; ++ip) complete = complete && qtaim_alpha_ok(p_exp[ip]);
    for (int32_t im = 0; complete && im < n_mo; ++im) {
        while (*cur && isspace((unsigned char)*cur)) ++cur;
        const char *eol = strchr(cur, '\n');
        const char *occ_kw = strstr(cur, "OCC NO =");
        if (!occ_kw || (eol && occ_kw > eol)) occ_kw = strstr(cur, "OCC=");
        complete = eol && strncmp(cur, "MO", 2) == 0 && occ_kw && occ_kw < eol;
        if (!complete) break;
        const char *v = strchr(occ_kw, '=') + 1;
        complete = qtaim_read_reals(&v, 1, &occ[im]) && v <= eol;
        cur = eol + 1;
        complete = complete && qtaim_read_reals(&cur, (size_t)n_prims, mo_C + (size_t)im * n_prims);
        while (complete && (*cur == ' ' || *cur == '\t' || *cur == '\r')) ++cur;
        complete = complete && (*cur == '\n' || !*cur); /* no coefficients beyond the count */
    }
    complete = complete && qtaim_expect(&cur, "END DATA");
    if (!complete) {
        free(Z); free(xyz); free(p_ctr); free(p_typ); free(p_exp); free(occ); free(mo_C);
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }
    int withheld = strstr(cur, "QTAIM PAIR_DENSITY UNAVAILABLE") != NULL;

    qtaim_wfn *wfn = qtaim_finalize_raw_prim_wfn(
        n_atoms, Z, xyz, n_prims, p_ctr, p_typ, NULL, p_exp,
        n_mo, occ, mo_C, NULL, 1, NULL, ortho_err_out, perm_repaired_out, status_out);
    free(p_ctr); free(p_typ); free(p_exp);
    if (wfn && withheld && wfn->nelec > 1.0 + 1e-10) {
        wfn->no_exchange = 1;
        qtaim_wfn_mark_pair_unavailable(wfn);
    }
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

    /* the scalar orbitals of a four-component file are its large component alone */
    if (qtaim_wfx_is_four_component(buf)) {
        free(buf);
        if (status_out) *status_out = QTAIM_ERR_UNSUPPORTED;
        return NULL;
    }
    if (!qtaim_wfx_is_complete(buf)) {
        free(buf);
        if (status_out) *status_out = QTAIM_ERR_PARSE;
        return NULL;
    }
    int spinor = qtaim_wfx_is_spinor(buf);
    int spin_free = spinor && qtaim_wfx_is_spin_free(buf);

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

    if (!qtaim_counts_ok(n_atoms, n_prims, n_mo, strlen(buf)) || n_mo_occ <= 0 || n_mo_occ > n_mo) {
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

    const char *s_moc = (p_ext_mo && p_ext_cf && p_ss_rdm)
        ? p_ext_cf
        : qtaim_find_xml_tag(buf, "<Molecular Orbital Primitive Coefficients>");
    const char *moc_end = (p_ext_mo && p_ext_cf && p_ss_rdm) ? "</Extended MO Primitive Coefficients>"
                                                             : "</Molecular Orbital Primitive Coefficients>";
    int32_t *p_lxyz = NULL;
    double *rdm_override = NULL;
    int32_t fail = QTAIM_OK;

    if (!Z || !xyz || !p_ctr || !p_typ || !p_exp || !occ || !mo_C) {
        fail = QTAIM_ERR_NOMEM;
    } else if (!s_moc ||
               !qtaim_block_reals(buf, "<Nuclear Charges>", "</Nuclear Charges>", (size_t)n_atoms, Z) ||
               !qtaim_block_reals(buf, "<Nuclear Cartesian Coordinates>", "</Nuclear Cartesian Coordinates>",
                                  3 * (size_t)n_atoms, xyz) ||
               !qtaim_block_ints(buf, "<Primitive Centers>", "</Primitive Centers>", (size_t)n_prims, p_ctr) ||
               !qtaim_block_ints(buf, "<Primitive Types>", "</Primitive Types>", (size_t)n_prims, p_typ) ||
               !qtaim_block_reals(buf, "<Primitive Exponents>", "</Primitive Exponents>", (size_t)n_prims, p_exp) ||
               !qtaim_block_reals(buf, "<Molecular Orbital Occupation Numbers>",
                                  "</Molecular Orbital Occupation Numbers>", (size_t)n_mo_occ, occ)) {
        fail = QTAIM_ERR_PARSE;
    }
    for (int32_t ip = 0; fail == QTAIM_OK && ip < n_prims; ++ip) {
        --p_ctr[ip];
        if (!qtaim_alpha_ok(p_exp[ip])) fail = QTAIM_ERR_PARSE;
    }
    if (fail == QTAIM_OK && !qtaim_coords_ok(xyz, 3 * (size_t)n_atoms)) fail = QTAIM_ERR_PARSE;
    const char *cur = s_moc;
    for (int32_t im = 0; fail == QTAIM_OK && im < n_mo; ++im) {
        int32_t number = 0;
        if (!qtaim_expect(&cur, "<MO Number>") || !qtaim_read_ints(&cur, 1, &number) ||
            !qtaim_expect(&cur, "</MO Number>") ||
            !qtaim_read_reals(&cur, (size_t)n_prims, mo_C + (size_t)im * n_prims)) {
            fail = QTAIM_ERR_PARSE;
        }
    }
    if (fail == QTAIM_OK && !qtaim_expect(&cur, moc_end)) fail = QTAIM_ERR_PARSE;

    /* Optional <Primitive Exponents Lx Ly Lz> for l >= 5 */
    if (fail == QTAIM_OK && strstr(buf, "<Primitive Exponents Lx Ly Lz>")) {
        p_lxyz = (int32_t *)calloc((size_t)(3 * n_prims), sizeof(int32_t));
        if (!p_lxyz) {
            fail = QTAIM_ERR_NOMEM;
        } else if (!qtaim_block_ints(buf, "<Primitive Exponents Lx Ly Lz>", "</Primitive Exponents Lx Ly Lz>",
                                     3 * (size_t)n_prims, p_lxyz)) {
            fail = QTAIM_ERR_PARSE;
        }
        for (int32_t i = 0; fail == QTAIM_OK && i < n_prims; ++i) {
            const int32_t *l = p_lxyz + 3 * i;
            if (l[0] < 0 || l[1] < 0 || l[2] < 0 || l[0] > QTAIM_MAX_ANGULAR_MOMENTUM ||
                l[1] > QTAIM_MAX_ANGULAR_MOMENTUM || l[2] > QTAIM_MAX_ANGULAR_MOMENTUM ||
                l[0] + l[1] + l[2] > QTAIM_MAX_ANGULAR_MOMENTUM) {
                fail = QTAIM_ERR_PARSE;
            }
        }
    }

    /* Optional <State Specific 1-RDMs> (prefer ZVEC_RELAXED if present, else first <RDM Block>) */
    if (fail == QTAIM_OK && p_ss_rdm && p_ext_mo && p_ext_cf) {
        const char *end = strstr(p_ss_rdm, "</State Specific 1-RDMs>");
        const char *blk = strstr(p_ss_rdm, "ZVEC_RELAXED");
        if (!blk || blk > end) blk = strstr(p_ss_rdm, "CI_UNRELAXED");
        if (blk && blk < end) {
            const char *p = strchr(blk, '\n');
            size_t n2 = (size_t)n_mo * (size_t)n_mo;
            rdm_override = n2 <= strlen(buf) ? (double *)calloc(n2, sizeof(double)) : NULL;
            if (!p || !rdm_override || !qtaim_read_reals(&p, n2, rdm_override) || !qtaim_expect(&p, "</RDM Block>")) {
                fail = QTAIM_ERR_PARSE;
            }
        }
    }
    if (fail != QTAIM_OK) {
        free(Z); free(xyz); free(p_ctr); free(p_typ); free(p_exp); free(occ); free(mo_C);
        free(p_lxyz); free(rdm_override); free(buf);
        if (status_out) *status_out = fail;
        return NULL;
    }

    /* Preserve pre-NO canonical MO coefficients in case <Active 2-RDMs> references them */
    double *mo_C_orig = (double *)malloc((size_t)(n_mo * n_prims) * sizeof(double));
    if (mo_C_orig) memcpy(mo_C_orig, mo_C, (size_t)(n_mo * n_prims) * sizeof(double));

    /* spin labels describe the listed orbitals; they do not survive rotation to the natural orbitals of a 1-RDM */
    int bad_spin = 0;
    uint8_t *mo_spin = qtaim_wfx_orbital_spins(buf, n_mo, n_mo_occ, occ, &bad_spin);
    if (rdm_override && mo_spin) {
        free(mo_spin);
        mo_spin = NULL;
        bad_spin = 1;
    }

    qtaim_wfn *wfn = qtaim_finalize_raw_prim_wfn(
        n_atoms, Z, xyz, n_prims, p_ctr, p_typ, p_lxyz, p_exp,
        n_mo, occ, mo_C, rdm_override, 1, mo_spin, ortho_err_out, perm_repaired_out, status_out);
    free(p_ctr); free(p_typ); free(p_exp); free(p_lxyz);

    if (wfn) {
        if (bad_spin && wfn->nelec > 1.0 + 1e-10) {
            wfn->no_exchange = 1;
            qtaim_wfn_mark_pair_unavailable(wfn);
        }
        /* a spinor determinant of occupied Kramers pairs is a scalar closed shell only without spin-orbit
         * coupling, and the multiplicity of a spinor open shell does not fix the spins of its orbitals */
        if (spinor && wfn->nelec > 1.0 + 1e-10) {
            int closed = spin_free;
            for (int32_t i = 0; i < wfn->n_no; ++i) {
                if (fabs(wfn->no_occ[i]) > QTAIM_OCC_TOL && fabs(wfn->no_occ[i] - 2.0) > QTAIM_OCC_TOL) closed = 0;
            }
            if (!closed) {
                wfn->no_exchange = 1;
                qtaim_wfn_mark_pair_unavailable(wfn);
            }
        }
        /* Optional <Active 2-RDMs> / <2RDM Block> (QTAIM-WFX-3.0 correlated cumulant 3D IQA) */
        if (strstr(buf, "<Active 2-RDMs>") && (!spinor || spin_free) &&
            !qtaim_wfx_apply_active_2rdm(wfn, buf, mo_C_orig, rdm_override) && wfn->nelec > 1.0 + 1e-10) {
            /* a correlated pair density that could not be used is not replaced by an exchange formula */
            wfn->no_exchange = 1;
            qtaim_wfn_mark_pair_unavailable(wfn);
        }
        /* Optional <External Electromagnetic Fields> */
        const char *s_fld = qtaim_find_xml_tag(buf, "<External Electromagnetic Fields>");
        if (s_fld) {
            double f[6] = {0.0};
            if (qtaim_read_reals(&s_fld, 6, f)) {
                for (int k = 0; k < 3; ++k) { wfn->ext_efield[k] = f[k]; wfn->ext_bfield[k] = f[3 + k]; }
            } else {
                fail = QTAIM_ERR_PARSE;
            }
        }
        /* Optional <Number of EDF Primitives> (ECP / core electron density restoration) */
        const char *s_nedf = qtaim_find_xml_tag(buf, "<Number of EDF Primitives>");
        if (s_nedf) {
            int32_t n_edf = 0;
            if (!qtaim_read_ints(&s_nedf, 1, &n_edf) || n_edf < 0 || (size_t)n_edf > strlen(buf)) {
                fail = QTAIM_ERR_PARSE;
            } else if (n_edf > 0) {
                int32_t *ea = (int32_t *)calloc((size_t)n_edf, sizeof(int32_t));
                int32_t *ey = (int32_t *)calloc((size_t)n_edf, sizeof(int32_t));
                double  *ex = (double *)calloc((size_t)n_edf, sizeof(double));
                double  *ef = (double *)calloc((size_t)n_edf, sizeof(double));
                if (!ea || !ey || !ex || !ef) {
                    fail = QTAIM_ERR_NOMEM;
                } else if (!qtaim_block_ints(buf, "<EDF Primitive Centers>", "</EDF Primitive Centers>", (size_t)n_edf, ea) ||
                           !qtaim_block_ints(buf, "<EDF Primitive Types>", "</EDF Primitive Types>", (size_t)n_edf, ey) ||
                           !qtaim_block_reals(buf, "<EDF Primitive Exponents>", "</EDF Primitive Exponents>",
                                              (size_t)n_edf, ex) ||
                           !qtaim_block_reals(buf, "<EDF Primitive Coefficients>", "</EDF Primitive Coefficients>",
                                              (size_t)n_edf, ef)) {
                    fail = QTAIM_ERR_PARSE;
                } else {
                    for (int32_t i = 0; i < n_edf; ++i) --ea[i];
                    fail = qtaim_wfn_set_edf_primitives(wfn, n_edf, ea, ey, ex, ef);
                }
                free(ea); free(ey); free(ex); free(ef);
            }
        }
        /* the handle must hold the electrons the header states */
        const char *s_ne = qtaim_find_xml_tag(buf, "<Number of Electrons>");
        if (s_ne) {
            double ne = 0.0;
            if (!qtaim_read_reals(&s_ne, 1, &ne) || !(fabs(wfn->nelec - ne) <= QTAIM_NELEC_TOL)) fail = QTAIM_ERR_PARSE;
        }
        if (strstr(buf, "<QTAIM Pair Density Unavailable>") && wfn->nelec > 1.0 + 1e-10) {
            wfn->no_exchange = 1;
            qtaim_wfn_mark_pair_unavailable(wfn);
        }
        if (fail != QTAIM_OK) {
            qtaim_wfn_destroy(wfn);
            wfn = NULL;
            if (status_out) *status_out = fail;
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

/* The files hold orbitals and occupations only. A reader must not derive an exchange number from them if this
 * handle has none, or has a pair density they cannot carry. */
static int qtaim_pair_density_is_lost(const qtaim_wfn *wfn)
{
    return wfn->nelec > 1.0 + 1e-10 &&
           (wfn->pair_unavailable || wfn->no_exchange || wfn->xc_tier == QTAIM_XC_EXACT_2RDM ||
            wfn->xc_tier == QTAIM_XC_LOWRANK_MODES || (wfn->xc_tier == QTAIM_XC_NONE && wfn->n_xc_modes > 0));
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
    if (qtaim_pair_density_is_lost(wfn)) fprintf(fp, "QTAIM PAIR_DENSITY UNAVAILABLE\n");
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
    if (fabs(wfn->nelec) < 1e9 && fabs(wfn->nelec - floor(wfn->nelec + 0.5)) <= 1e-6) {
        fprintf(fp, "<Number of Electrons>\n %d\n</Number of Electrons>\n", (int)(wfn->nelec + 0.5));
    } else {
        fprintf(fp, "<Number of Electrons>\n %.12f\n</Number of Electrons>\n", wfn->nelec);
    }
    if (wfn->no_spin) {
        int n_alpha = 0, n_beta = 0;
        for (int32_t im = 0; im < wfn->n_no; ++im) {
            double occ = wfn->no_occ[im];
            int n = (occ > -0.5 && occ < 2.5) ? (int)(occ + 0.5) : 0; /* any other value is no spin count */
            if (n == 2) { ++n_alpha; ++n_beta; }
            else if (n == 1 && wfn->no_spin[im] == QTAIM_SPIN_BETA) ++n_beta;
            else if (n == 1) ++n_alpha;
        }
        fprintf(fp, "<Number of Alpha Electrons>\n %d\n</Number of Alpha Electrons>\n", n_alpha);
        fprintf(fp, "<Number of Beta Electrons>\n %d\n</Number of Beta Electrons>\n", n_beta);
        fprintf(fp, "<Molecular Orbital Spin Types>\n");
        for (int32_t im = 0; im < wfn->n_no; ++im) {
            fprintf(fp, " %s\n", wfn->no_spin[im] == QTAIM_SPIN_ALPHA  ? "Alpha"
                                  : wfn->no_spin[im] == QTAIM_SPIN_BETA ? "Beta"
                                                                        : "Alpha and Beta");
        }
        fprintf(fp, "</Molecular Orbital Spin Types>\n");
    }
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
    if (qtaim_pair_density_is_lost(wfn)) {
        fprintf(fp, "<QTAIM Pair Density Unavailable>\n 1\n</QTAIM Pair Density Unavailable>\n");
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
    if (n_prims > QTAIM_MAX_SQUARE || n_mo > QTAIM_MAX_SQUARE) { /* the square matrices over them are indexed in 32 bits */
        if (status_out) *status_out = QTAIM_ERR_RANGE;
        return NULL;
    }
    if (!qtaim_all_finite(atomic_Z, (size_t)n_atoms) || !qtaim_coords_ok(atom_xyz, 3 * (size_t)n_atoms) ||
        !qtaim_alphas_ok(prim_exponents, (size_t)n_prims) || !qtaim_all_finite(mo_occ, (size_t)n_mo) ||
        !qtaim_all_finite(mo_prim_coeffs, (size_t)n_mo * (size_t)n_prims) ||
        (rdm1_mo_optional && !qtaim_all_finite(rdm1_mo_optional, (size_t)n_mo * (size_t)n_mo))) {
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
        prim_exponents, n_mo, occ, C, rdm1_mo_optional, check_unit_mos, NULL,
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

/* -------------------------------------------------------------------------
 * Restricted (open-shell) Hartree-Fock for the geometry-only constructor
 * ------------------------------------------------------------------------- */

#define QCAVE_DIIS 8

/* Gaussian elimination with partial pivoting; returns 0 for a numerically singular system */
static int qcave_solve(int n, double *A, double *b)
{
    for (int k = 0; k < n; ++k) {
        int piv = k;
        for (int i = k + 1; i < n; ++i) {
            if (fabs(A[i * n + k]) > fabs(A[piv * n + k])) piv = i;
        }
        if (!(fabs(A[piv * n + k]) > 1e-14)) return 0;
        for (int j = 0; j < n; ++j) {
            double t = A[k * n + j]; A[k * n + j] = A[piv * n + j]; A[piv * n + j] = t;
        }
        double t = b[k]; b[k] = b[piv]; b[piv] = t;
        for (int i = k + 1; i < n; ++i) {
            double f = A[i * n + k] / A[k * n + k];
            for (int j = k; j < n; ++j) A[i * n + j] -= f * A[k * n + j];
            b[i] -= f * b[k];
        }
    }
    for (int k = n - 1; k >= 0; --k) {
        for (int j = k + 1; j < n; ++j) b[k] -= A[k * n + j] * b[j];
        b[k] /= A[k * n + k];
    }
    return 1;
}

/* out = op(A) B op(C) for square m x m matrices */
static void qcave_triple(int m, int ta, const double *A, const double *B, int tc, const double *C, double *tmp,
                         double *out)
{
    qtaim_dgemm(0, tc, m, m, m, 1.0, B, C, 0.0, tmp);
    qtaim_dgemm(ta, 0, m, m, m, 1.0, A, tmp, 0.0, out);
}

/* RHF / ROHF (Roothaan effective Fock operator) with direct J and K and DIIS. ints may be NULL for one electron.
 * C_out[nao * nao]: orbitals in columns, occupied first. e_out: electronic energy. Returns 1 only if the orbital
 * gradient fell below 1e-7 and the energy change below 1e-10. */
static int qtaim_caveman_scf(
    qtaim_ctx *ctx,
    const qtaim_ints *ints,
    int32_t nao,
    int32_t n_closed,
    int32_t n_open,
    const double *S,
    const double *H,
    double level_shift,
    int damped_start,
    int max_iter,
    double *C_out,
    double *e_out)
{
    size_t n = (size_t)nao, nn = n * n;
    int32_t n_occ = n_closed + n_open, n_dm = (n_open > 0) ? 2 : 1;
    double *work = (double *)calloc((size_t)(20 + 2 * QCAVE_DIIS) * nn + 2 * n, sizeof(double));
    if (!work) return 0;
    double *Us = work, *X = Us + nn, *U = X + nn, *C = U + nn, *D = C + nn, *J = D + 2 * nn, *K = J + 2 * nn;
    double *Fa = K + 2 * nn, *Fb = Fa + nn, *fa = Fb + nn, *fb = fa + nn, *Feff = fb + nn, *G = Feff + nn;
    double *T1 = G + nn, *T2 = T1 + nn, *Fx = T2 + nn, *hist_F = Fx + nn, *hist_e = hist_F + QCAVE_DIIS * nn;
    double *Fdamp = hist_e + QCAVE_DIIS * nn, *ev = Fdamp + nn, *s_ev = ev + n;
    int done = 0;

    /* canonical orthogonalisation, dropping eigenvalues below 1e-9 of the largest (Principle 6) */
    qtaim_dsyev(nao, S, s_ev, Us);
    double s_max = (s_ev[nao - 1] > 0.0) ? s_ev[nao - 1] : 1.0;
    int m = 0;
    for (int32_t i = 0; i < nao; ++i) m += (s_ev[i] > 1e-9 * s_max);
    if (m < n_occ) goto out;
    for (int32_t i = 0, k = 0; i < nao; ++i) {
        if (!(s_ev[i] > 1e-9 * s_max)) continue;
        for (int32_t mu = 0; mu < nao; ++mu) X[(size_t)mu * m + k] = Us[(size_t)mu * n + i] / sqrt(s_ev[i]);
        ++k;
    }
    /* core-Hamiltonian guess */
    qtaim_dgemm(0, 0, nao, m, nao, 1.0, H, X, 0.0, T1);
    qtaim_dgemm(1, 0, m, m, nao, 1.0, X, T1, 0.0, Fx);
    qtaim_dsyev(m, Fx, ev, U);
    qtaim_dgemm(0, 0, nao, m, m, 1.0, X, U, 0.0, C);
    if (!ints) {
        *e_out = ev[0];
        for (int32_t mu = 0; mu < nao; ++mu) {
            for (int k = 0; k < m; ++k) C_out[(size_t)mu * n + k] = C[(size_t)mu * m + k];
        }
        done = 1;
        goto out;
    }

    double e_prev = 0.0;
    int n_hist = 0, next = 0;
    for (int iter = 0; iter < max_iter; ++iter) {
        qtaim_dgemm(0, 0, nao, m, m, 1.0, X, U, 0.0, C);
        for (size_t mu = 0; mu < n; ++mu) {
            for (size_t nu = 0; nu < n; ++nu) {
                double dc = 0.0, dop = 0.0;
                for (int32_t k = 0; k < n_closed; ++k) dc += C[mu * m + k] * C[nu * m + k];
                for (int32_t k = n_closed; k < n_occ; ++k) dop += C[mu * m + k] * C[nu * m + k];
                D[mu * n + nu] = dc + dop;                       /* alpha */
                if (n_dm == 2) D[nn + mu * n + nu] = dc;         /* beta */
            }
        }
        if (qtaim_ints_jk(ctx, ints, n_dm, D, QTAIM_INTS_TAU_DEFAULT, J, K, NULL) != QTAIM_OK) goto out;
        const double *Db = (n_dm == 2) ? D + nn : D;
        double e = 0.0;
        for (size_t k = 0; k < nn; ++k) {
            double j_tot = (n_dm == 2) ? J[k] + J[nn + k] : 2.0 * J[k];
            Fa[k] = H[k] + j_tot - K[k];
            Fb[k] = H[k] + j_tot - ((n_dm == 2) ? K[nn + k] : K[k]);
            e += 0.5 * (D[k] * (H[k] + Fa[k]) + Db[k] * (H[k] + Fb[k]));
        }
        qtaim_dgemm(0, 0, nao, m, nao, 1.0, Fa, C, 0.0, T1);
        qtaim_dgemm(1, 0, m, m, nao, 1.0, C, T1, 0.0, fa);
        qtaim_dgemm(0, 0, nao, m, nao, 1.0, Fb, C, 0.0, T1);
        qtaim_dgemm(1, 0, m, m, nao, 1.0, C, T1, 0.0, fb);
        double g_max = 0.0;
        for (int a = 0; a < m; ++a) {
            int ca = (a < n_closed) ? 0 : ((a < n_occ) ? 1 : 2);
            for (int b = 0; b < m; ++b) {
                int cb = (b < n_closed) ? 0 : ((b < n_occ) ? 1 : 2);
                double avg = 0.5 * (fa[a * m + b] + fb[a * m + b]);
                double v = avg;
                if (ca + cb == 1) v = fb[a * m + b];        /* closed-open */
                else if (ca + cb == 3) v = fa[a * m + b];   /* open-virtual */
                Feff[a * m + b] = v;
                G[a * m + b] = (ca == cb) ? 0.0 : ((ca < cb) ? v : -v);
                if (ca != cb) g_max = fmax(g_max, fabs(v));
            }
        }
        if (iter > 0 && g_max < 1e-7 && fabs(e - e_prev) < 1e-10) {
            *e_out = e;
            for (int32_t mu = 0; mu < nao; ++mu) {
                for (int k = 0; k < m; ++k) C_out[(size_t)mu * n + k] = C[(size_t)mu * m + k];
            }
            done = 1;
            goto out;
        }
        e_prev = e;
        qcave_triple(m, 0, U, Feff, 1, U, T1, Fx);
        if (damped_start && g_max > 0.1 && iter < 40 && n_hist == 0) {
            /* average with the previous operator until the gradient is small enough for extrapolation */
            if (iter > 0) {
                for (size_t k = 0; k < (size_t)m * m; ++k) Fx[k] = 0.7 * Fx[k] + 0.3 * Fdamp[k];
            }
            memcpy(Fdamp, Fx, (size_t)m * m * sizeof(double));
            memcpy(T2, Fx, (size_t)m * m * sizeof(double));
            qtaim_dsyev(m, T2, ev, U);
            continue;
        }
        /* DIIS in the orthonormal basis X */
        memcpy(hist_F + (size_t)next * nn, Fx, (size_t)m * m * sizeof(double));
        qcave_triple(m, 0, U, G, 1, U, T1, hist_e + (size_t)next * nn);
        next = (next + 1) % QCAVE_DIIS;
        if (n_hist < QCAVE_DIIS) ++n_hist;
        int last = (next + QCAVE_DIIS - 1) % QCAVE_DIIS;
        memcpy(Fx, hist_F + (size_t)last * nn, (size_t)m * m * sizeof(double));
        for (int used = n_hist; used >= 2; --used) {
            double B[(QCAVE_DIIS + 1) * (QCAVE_DIIS + 1)], rhs[QCAVE_DIIS + 1];
            int dim = used + 1, slot[QCAVE_DIIS];
            for (int i = 0; i < used; ++i) slot[i] = (next + QCAVE_DIIS - 1 - i) % QCAVE_DIIS;
            double scale = 0.0;
            for (int i = 0; i < used; ++i) {
                for (int j = 0; j < used; ++j) {
                    double v = 0.0;
                    for (size_t k = 0; k < (size_t)m * m; ++k) {
                        v += hist_e[(size_t)slot[i] * nn + k] * hist_e[(size_t)slot[j] * nn + k];
                    }
                    B[i * dim + j] = v;
                    scale = fmax(scale, fabs(v));
                }
            }
            if (!(scale > 0.0)) break;
            for (int i = 0; i < used; ++i) {
                for (int j = 0; j < used; ++j) B[i * dim + j] /= scale;
                B[i * dim + used] = B[used * dim + i] = 1.0;
                rhs[i] = 0.0;
            }
            B[used * dim + used] = 0.0;
            rhs[used] = 1.0;
            if (!qcave_solve(dim, B, rhs)) continue;
            memset(Fx, 0, (size_t)m * m * sizeof(double));
            for (int i = 0; i < used; ++i) {
                for (size_t k = 0; k < (size_t)m * m; ++k) Fx[k] += rhs[i] * hist_F[(size_t)slot[i] * nn + k];
            }
            break;
        }
        if (level_shift > 0.0) {
            for (int a = 0; a < m; ++a) {
                for (int b = 0; b < m; ++b) {
                    double v = 0.0;
                    for (int k = n_closed; k < m; ++k) v += ((k < n_occ) ? 0.5 : 1.0) * U[a * m + k] * U[b * m + k];
                    Fx[a * m + b] += level_shift * v;
                }
            }
        }
        memcpy(T2, Fx, (size_t)m * m * sizeof(double));
        qtaim_dsyev(m, T2, ev, U);
    }
out:
    free(work);
    return done;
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
    double *H = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *C_orb = (double *)calloc(nn, sizeof(double));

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

    double e_scf = 0.0;
    int converged = 0;
    if (S && H && V && C_orb && qtaim_md_int1e(seed, S, H, V) == QTAIM_OK) {
        for (size_t k = 0; k < nn; ++k) H[k] += V[k];
        qtaim_ints *ints = (nelec >= 2) ? qtaim_ints_create(seed) : NULL;
        if (nelec < 2 || ints) {
            /* Hartree-Fock has several stationary points: DIIS is started both from damped iterations and
             * directly, and the lowest converged energy is kept; level shifts only if neither converges */
            static const double shift[4] = {0.0, 0.0, 0.3, 1.0};
            static const int damped[4] = {1, 0, 1, 1};
            static const int max_iter[4] = {120, 60, 200, 400};
            double *C_try = (double *)malloc(nn * sizeof(double));
            for (int attempt = 0; C_try && attempt < 4 && !(converged && (attempt >= 2 || !ints)); ++attempt) {
                double e_try = 0.0;
                if (!qtaim_caveman_scf(ctx, ints, nao, n_closed, n_open, S, H, shift[attempt], damped[attempt],
                                       max_iter[attempt], C_try, &e_try)) {
                    continue;
                }
                if (!converged || e_try < e_scf - 1e-9) {
                    e_scf = e_try;
                    memcpy(C_orb, C_try, nn * sizeof(double));
                }
                converged = 1;
            }
            free(C_try);
        }
        qtaim_ints_destroy(ints);
    }
    free(S); free(H); free(V);
    if (!converged) {
        qtaim_wfn_destroy(seed);
        free(C_orb); free(sh_a); free(sh_l); free(sh_n); free(exps); free(cfs);
        return NULL;
    }
    e_scf += v_nn;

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
    if (res && nelec >= 2) {
        if (n_open > 0) {
            /* high-spin restricted open shell: every singly occupied orbital is alpha */
            res->no_spin = (uint8_t *)calloc((size_t)n_occ, sizeof(uint8_t));
            for (int32_t k = n_closed; res->no_spin && k < n_occ; ++k) res->no_spin[k] = QTAIM_SPIN_ALPHA;
        }
        res->pair_unavailable = 1;
        if (n_open > 0 && !res->no_spin) qtaim_wfn_mark_pair_unavailable(res);
        else (void)qtaim_wfn_set_rhf_exchange_cumulant(res);
    }
    if (scf_energy_out) *scf_energy_out = e_scf;

    qtaim_wfn_destroy(seed);
    free(occ_out); free(no_C); free(C_orb);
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
 *   1) qtaim_integrate_basins_sym. In 1.7.1 no molecular symmetry is used: every atom is integrated in both
 *      modes and no mirror plane is recorded on a wavefunction. Up to 1.7.0 a symmetry was accepted after the
 *      density agreed at two points near the centre of the nuclei, which could copy one atom onto an
 *      inequivalent one; symmetry returns once it can be proven for the whole wavefunction.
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
 * 1. Molecular symmetry: off in 1.7.1
 * ------------------------------------------------------------------------- */

/* No mirror plane is recorded on a wavefunction, so the attractor symmetrisation, the ascent guard of the basin
 * integration and the mirror seeds of the critical-point search do nothing. Up to 1.7.0 a plane was accepted when
 * the density agreed at two points near the centre of the nuclei, which does not show that the wavefunction is
 * symmetric. */
QTAIM_INTERNAL void qtaim_wfn_detect_mirror_planes(qtaim_wfn *wfn)
{
    if (!wfn) return;
    wfn->n_mirror_planes = 0;
    wfn->mirror_cbar[0] = 0.0;
    wfn->mirror_cbar[1] = 0.0;
    wfn->mirror_cbar[2] = 0.0;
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
    /* 1.7.1: QTAIM_SYM_MAXIMAL is accepted and integrates every atom, as QTAIM_SYM_C1 does; no result is copied
     * from one atom to another, so the full orbit is always present */
    (void)sym_mode;
    (void)unfold_full_orbit;
    int32_t nat = wfn->n_atoms;
    int32_t n_computed = 0, status = QTAIM_OK;
    memset(atoms_out, 0, (size_t)nat * sizeof(qtaim_atom_result));
    for (int32_t a = 0; a < nat; ++a) {
        int32_t rc = qtaim_integrate_single_atom(ctx, wfn, a, n_theta, n_phi, n_rad, compute_iqa, &atoms_out[a]);
        if (rc == QTAIM_ERR_CONVERGE) {
            status = rc; /* the result is written; the other atoms are still integrated */
        } else if (rc != QTAIM_OK) {
            return rc;
        }
        ++n_computed;
    }

    double sum_N = 0.0, sum_L = 0.0, sum_EIQA = 0.0, max_abs_L = 0.0;
    for (int32_t a = 0; a < nat; ++a) {
        sum_N += atoms_out[a].N;
        sum_L += atoms_out[a].L;
        sum_EIQA += atoms_out[a].E_IQA;
        if (fabs(atoms_out[a].L) > max_abs_L) max_abs_L = fabs(atoms_out[a].L);
    }

    if (n_unique_computed_out) *n_unique_computed_out = n_computed;
    if (delta_pair_out) memset(delta_pair_out, 0, (size_t)(nat * nat) * sizeof(double));
    if (summary_out) {
        summary_out[0] = sum_N - wfn->nelec;
        summary_out[1] = sum_L;
        summary_out[2] = sum_EIQA;
        summary_out[3] = max_abs_L;
    }
    return status;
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


/* The most lattice images (copies of the cell's functions) that the density keeps at one point */
#define QTAIM_CRYSTAL_MAX_IMAGES 512

/* The lattice sums of the two models run over the vectors R = i a1 + j a2 + k a3 with |R| <= r_cut and |i|, |j|,
 * |k| <= max_shell, and the density at a point keeps at most QTAIM_CRYSTAL_MAX_IMAGES of them, in that order. Where the
 * box misses a vector of the sphere, or the sphere holds more vectors than that cap, the sums are cut short and the
 * cell loses the symmetry of its lattice (1.6.0 and 1.7.0 then returned wrong numbers with QTAIM_OK). Such a cell is
 * refused with QTAIM_ERR_UNSUPPORTED; both tests count lattice vectors, so every platform decides alike. */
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
    if (cnt > QTAIM_CRYSTAL_MAX_IMAGES) {
        free(R);
        return QTAIM_ERR_UNSUPPORTED;
    }
    /* |n_q| <= r_cut |b_q| / (2 pi) for every vector of the sphere: search past the box up to that bound */
    int32_t reach[3];
    for (int q = 0; q < 3; ++q) {
        const double *b = &cr->rec_vec[3 * q];
        double n = floor(r_cut * sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]) / QTAIM_TWO_PI) + 1.0;
        if (!(n <= 1000.0)) {
            free(R);
            return QTAIM_ERR_UNSUPPORTED; /* a cell this small cannot keep its sums within the box */
        }
        reach[q] = (int32_t)n;
    }
    for (int32_t i = -reach[0]; i <= reach[0]; ++i) {
        for (int32_t j = -reach[1]; j <= reach[1]; ++j) {
            for (int32_t k = -reach[2]; k <= reach[2]; ++k) {
                if (abs(i) <= max_shell && abs(j) <= max_shell && abs(k) <= max_shell) continue;
                double rx = i * a1[0] + j * a2[0] + k * a3[0];
                double ry = i * a1[1] + j * a2[1] + k * a3[1];
                double rz = i * a1[2] + j * a2[2] + k * a3[2];
                if (rx * rx + ry * ry + rz * rz <= r_cut * r_cut) {
                    free(R);
                    return QTAIM_ERR_UNSUPPORTED;
                }
            }
        }
    }
    cr->n_lat_vecs = cnt;
    cr->lat_R = R;
    return QTAIM_OK;
}

/* The constructors use the requested constant as given: they refuse a value that is not a positive finite number,
 * and a cell whose lattice sums would be cut short (the test above, here on a scratch handle), before anything is
 * computed from it (the automatic k grid builds a probe cell). No default is put in place of a refused value
 * (1.6.0 and 1.7.0 built the default cell for a_bohr <= 2 (BCC) or <= 3 (rock salt)). */
static int qtaim_crystal_constant_refused(double a_bohr, const double lat[9], const double rec[9])
{
    if (!(a_bohr > 0.0) || !isfinite(a_bohr)) return 1;
    qtaim_crystal *tmp = (qtaim_crystal *)calloc(1, sizeof(qtaim_crystal));
    if (!tmp) return 1;
    memcpy(tmp->lat_vec, lat, sizeof(tmp->lat_vec));
    memcpy(tmp->rec_vec, rec, sizeof(tmp->rec_vec));
    int32_t rc = qtaim_crystal_build_lattice_shells(tmp, 5, 22.0);
    qtaim_crystal_destroy(tmp);
    return rc != QTAIM_OK;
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
    if (!(a_bohr > 0.0) || !isfinite(a_bohr)) return NULL;
    double a = a_bohr;
    double h = 0.5 * a;
    double lat_tmp[9] = {-h, h, h,  h, -h, h,  h, h, -h};
    double pos_tmp[3] = {0.0, 0.0, 0.0};
    double g_tmp = QTAIM_TWO_PI / a;
    double rec_tmp[9] = {0.0, g_tmp, g_tmp,  g_tmp, 0.0, g_tmp,  g_tmp, g_tmp, 0.0};
    if (qtaim_crystal_constant_refused(a, lat_tmp, rec_tmp)) return NULL;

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
    if (!(a_bohr > 0.0) || !isfinite(a_bohr)) return NULL;
    double a = a_bohr;
    double h = 0.5 * a;
    double lat_tmp[9] = {0.0, h, h,  h, 0.0, h,  h, h, 0.0};
    double pos_tmp[6] = {0.0, 0.0, 0.0,  h, h, h};
    double g_tmp = QTAIM_TWO_PI / a;
    double rec_tmp[9] = {-g_tmp, g_tmp, g_tmp,  g_tmp, -g_tmp, g_tmp,  g_tmp, g_tmp, -g_tmp};
    if (qtaim_crystal_constant_refused(a, lat_tmp, rec_tmp)) return NULL;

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
    /* a_bohr from the volume as given; the constructor refuses a cell too small for its model, a lattice of zero
     * volume (a slab or a wire) included (1.6.0 and 1.7.0 built the default cell for volumes up to 1 bohr^3) */
    if (n_atoms == 1) {
        return qtaim_crystal_create_bcc_li(cbrt(2.0 * vol), QTAIM_KGRID_AUTO);
    }
    return qtaim_crystal_create_rocksalt_lih(cbrt(4.0 * vol), QTAIM_KGRID_AUTO);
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
    int32_t act_ir[QTAIM_CRYSTAL_MAX_IMAGES];
    double  act_jet[QTAIM_CRYSTAL_MAX_IMAGES][4][10];
    int32_t n_act = 0;

    if (cr->kind == QTAIM_CRYST_BCC_LI) {
        double al = cr->alpha_val_li;
        double ns = pow(2.0 * al / QTAIM_PI, 0.75);
        double np = ns * 2.0 * sqrt(al);
        for (int32_t ir = 0; ir < cr->n_lat_vecs && n_act < QTAIM_CRYSTAL_MAX_IMAGES; ++ir) {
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
        for (int32_t ir = 0; ir < cr->n_lat_vecs && n_act < QTAIM_CRYSTAL_MAX_IMAGES; ++ir) {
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

/* Integer coordinates of v in the basis (rows) basis9 with the dual basis dual9 (basis_i . dual_j = 2 pi delta_ij) */
static int qtaim_crystal_integral_coords(const double v[3], const double dual9[9])
{
    for (int j = 0; j < 3; ++j) {
        double c = (v[0] * dual9[3 * j] + v[1] * dual9[3 * j + 1] + v[2] * dual9[3 * j + 2]) / QTAIM_TWO_PI;
        if (!(fabs(c - round(c)) <= 1e-9)) return 0;
    }
    return 1;
}

/* 1 when the cubic point group O_h about each atom passes the tests the octants and the torus sites rest on: the
 * lattice and every atom are mapped onto themselves (modulo the lattice), and the set of k points onto itself with
 * equal weights and equal band occupations, checked here for the generators of O_h. The two built-in models use a
 * cubic lattice, a sphere of lattice vectors and s and p functions of one exponent per atom, and the constructors
 * refuse a cell whose lattice sums would be cut short. A Monkhorst-Pack set of the rock-salt cell with an even number
 * of points per axis is not mapped onto itself. */
static int qtaim_crystal_keeps_cubic_group(const qtaim_crystal *cr)
{
    static const double gen[3][9] = {
        {-1.0, 0.0, 0.0,  0.0, 1.0, 0.0,  0.0, 0.0, 1.0}, /* x -> -x */
        { 0.0, 1.0, 0.0,  0.0, 0.0, 1.0,  1.0, 0.0, 0.0}, /* (x, y, z) -> (y, z, x) */
        { 0.0, 1.0, 0.0,  1.0, 0.0, 0.0,  0.0, 0.0, 1.0}  /* x <-> y */
    };
    int32_t nk = cr->nk_mp, nb = cr->n_bands;
    if (nk < 1 || (int64_t)nk * nk * nk != (int64_t)cr->n_kpts) return 0;
    for (int i = 0; i < 3; ++i) { /* the reciprocal vectors are those of the lattice */
        for (int j = 0; j < 3; ++j) {
            double d = cr->lat_vec[3 * i] * cr->rec_vec[3 * j] + cr->lat_vec[3 * i + 1] * cr->rec_vec[3 * j + 1] +
                       cr->lat_vec[3 * i + 2] * cr->rec_vec[3 * j + 2];
            if (!(fabs(d - (i == j ? QTAIM_TWO_PI : 0.0)) <= 1e-9)) return 0;
        }
    }
    for (int s = 0; s < 3; ++s) {
        const double *R = gen[s];
        for (int i = 0; i < 3; ++i) { /* the lattice onto itself */
            const double *a = &cr->lat_vec[3 * i];
            double v[3] = {R[0] * a[0] + R[1] * a[1] + R[2] * a[2], R[3] * a[0] + R[4] * a[1] + R[5] * a[2],
                           R[6] * a[0] + R[7] * a[1] + R[8] * a[2]};
            if (!qtaim_crystal_integral_coords(v, cr->rec_vec)) return 0;
        }
        for (int32_t ia = 0; ia < cr->n_basis_atoms; ++ia) { /* each atom onto itself, modulo the lattice */
            const double *t = &cr->atom_pos[3 * ia];
            double v[3] = {R[0] * t[0] + R[1] * t[1] + R[2] * t[2] - t[0], R[3] * t[0] + R[4] * t[1] + R[5] * t[2] - t[1],
                           R[6] * t[0] + R[7] * t[1] + R[8] * t[2] - t[2]};
            if (!qtaim_crystal_integral_coords(v, cr->rec_vec)) return 0;
        }
        for (int32_t ik = 0; ik < cr->n_kpts; ++ik) { /* the k set onto itself */
            const double *k = &cr->kpts_xyz[3 * ik];
            double kp[3] = {R[0] * k[0] + R[1] * k[1] + R[2] * k[2], R[3] * k[0] + R[4] * k[1] + R[5] * k[2],
                            R[6] * k[0] + R[7] * k[1] + R[8] * k[2]};
            int64_t idx = 0;
            for (int i = 0; i < 3; ++i) {
                /* the points have fractional coordinates (2 j + 1 - nk) / (2 nk), j = 0 .. nk - 1 */
                const double *a = &cr->lat_vec[3 * i];
                double m = (kp[0] * a[0] + kp[1] * a[1] + kp[2] * a[2]) / QTAIM_TWO_PI * 2.0 * nk + (nk - 1);
                if (!(fabs(m - round(m)) <= 1e-6)) return 0;
                int64_t t = (int64_t)llround(m) % (2 * (int64_t)nk);
                if (t < 0) t += 2 * (int64_t)nk;
                if (t % 2 != 0) return 0;
                idx = idx * nk + t / 2;
            }
            if (!(fabs(cr->k_weights[ik] - cr->k_weights[idx]) <= 1e-12)) return 0;
            for (int32_t b = 0; b < nb; ++b) {
                if (!(fabs(cr->band_occ[(int64_t)ik * nb + b] - cr->band_occ[idx * nb + b]) <= 1e-9)) return 0;
            }
        }
    }
    return 1;
}

int32_t qtaim_crystal_torus_topology(
    const qtaim_crystal *cr,
    int32_t *counts_nbrc_out4,
    int32_t *euler_torus_out)
{
    if (!cr || !counts_nbrc_out4 || !euler_torus_out) {
        return QTAIM_ERR_ARG;
    }
    /* the Wyckoff sites and multiplicities below are those of a cubic density */
    if (!qtaim_crystal_keeps_cubic_group(cr)) return QTAIM_ERR_UNSUPPORTED;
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
    /* the octants and the bond point on the axis rest on the cubic group; without it the cell is integrated over
     * the full sphere (as QTAIM_SYM_C1) and no bond point is reported */
    int cubic = qtaim_crystal_keeps_cubic_group(cr);
    if (!cubic) r_bcp = NAN;

    double sum_N = 0.0, sum_L = 0.0, max_abs_L = 0.0;
    for (int32_t ia = 0; ia < cr->n_basis_atoms; ++ia) {
        const double *ctr = &cr->atom_pos[3 * ia];
        double acc_N = 0.0, acc_vol = 0.0, acc_G = 0.0, acc_K = 0.0;

        if (sym_mode == QTAIM_SYM_MAXIMAL && cubic) {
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
            poynting3_out[k] = -c * inv_8pi * tv.c[(size_t)1 << (k + 1)];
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
                T_dyadic9_out[3 * i + j] = -inv_8pi * tv.c[(size_t)1 << (i + 1)];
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
        D0.c[(size_t)1 << (k + 1)]    = d_raw3[k];
        y_vec.c[(size_t)1 << (k + 1)] = shift_Y3[k];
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
        for (int k = 0; k < 3; ++k) d_shifted3_out[k] = D1.c[(size_t)1 << (k + 1)];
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
    if (!wfn || xc_tier < QTAIM_XC_NONE || xc_tier > QTAIM_XC_UNAVAILABLE || lambda_c < 0.0) {
        return QTAIM_ERR_ARG;
    }
    /* metadata cannot supply a missing pair density: only a cumulant setter clears that state */
    if (xc_tier == QTAIM_XC_UNAVAILABLE) qtaim_wfn_mark_pair_unavailable(wfn);
    else wfn->xc_tier = xc_tier;
    wfn->xc_trunc_residual = trunc_residual;
    wfn->horizon_lambda_c = lambda_c;
    return QTAIM_OK;
}

int32_t qtaim_wfn_xc_info(const qtaim_wfn *wfn, int32_t *xc_tier_out, double *trunc_residual_out, double *lambda_c_out)
{
    if (!wfn) return QTAIM_ERR_ARG;
    if (xc_tier_out)        *xc_tier_out        = wfn->pair_unavailable ? QTAIM_XC_UNAVAILABLE : wfn->xc_tier;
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
 * qtaim_zero_ode.c -- Zero-ODE Variational IAS and Gauss-Maxwell Surface Flux Solver,
 *                     and the compatibility basin entry point (CONVENTIONS.md Section 6.5)
 *
 *   1) qtaim_ias_gauss_maxwell_zero_ode:
 *      Determines the 2D zero-flux interatomic surface patch S_{cup|other} cap B_{R_ball}
 *      via 100% analytical-Hessian damped Gauss-Newton Chebyshev-Fourier collocation
 *      (the 0-iteration circular mirror-disk short-circuit on symmetric diatomics is off in 1.7.1),
 *      closes partial(Omega_cup cap B_{R_ball}) with the analytical spherical cap on S_{R_ball}
 *      to cancel all 1/r^{l+2} multipole tails identically, and computes Q(Omega_cup) and
 *      N(Omega_cup) purely from 2D Boys-Hermite electric-field surface flux (zero ODE path
 *      tracing, zero finite differences, zero 3D volume grid points).  One surface only: the
 *      result is a ball-bounded region, not in general a whole atomic basin.
 *   2) qtaim_integrate_basins_zero_ode:
 *      Despite its name, NOT trajectory-free: the ray integrator's atomic properties, with
 *      V_IQA from a multi-center Becke grid assigned by steepest ascent.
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

    /* 1. Refine the (3,-1) BCP along the interatomic segment (zero ODEs) */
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
    /* A density maximum between the pair, such as the non-nuclear maximum midway in Li2 or a third atom on the
     * segment, leaves no single surface between the two atoms: each of them meets that maximum instead, at a saddle
     * of its own, and which of those saddles the smallest sample below would pick can be decided by rounding. The
     * rule is that the bond path of the saddle found must join the two atoms (below). Two minima of the density
     * along the segment refuse the pair already, before any saddle is chosen (the maximum of each atom may lie on the
     * segment, as for hydrogen, but only one minimum lies between them); 25 samples can miss a narrow maximum. */
    int n_min = 0;
    for (int i = 1; i + 1 < 25; ++i) {
        if (seg_rho[i] < seg_rho[i - 1] && seg_rho[i] <= seg_rho[i + 1]) ++n_min;
    }
    if (n_min >= 2) return QTAIM_ERR_UNSUPPORTED;
    int min_i = 0;
    for (int i = 1; i < 25; ++i) {
        if (seg_rho[i] < seg_rho[min_i]) min_i = i;
    }
    qtaim_cp cp;
    int32_t rc_cp = qtaim_refine_and_certify_cp(wfn, &seg_pts[3 * min_i], 1e-4, &cp);
    if (rc_cp != QTAIM_OK && rc_cp != QTAIM_ERR_CONVERGE) return rc_cp;
    double bcp[3] = {cp.xyz[0], cp.xyz[1], cp.xyz[2]};
    double r0_vec[3] = {bcp[0] - R_c[0], bcp[1] - R_c[1], bcp[2] - R_c[2]};
    double r0 = sqrt(qtaim_v3_dot(r0_vec, r0_vec));

    if (rc_cp != QTAIM_OK || cp.type != QTAIM_CP_BOND || r0 <= 1e-4 || r0 >= 1.2 * d_ab) {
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
        /* no bond saddle between the atoms (across a ring the first point refined is the ring point): no surface */
        if (!found_bcp && (rc_cp != QTAIM_OK || cp.type != QTAIM_CP_BOND || r0 <= 1e-4 || r0 >= 1.5 * d_ab)) {
            return QTAIM_ERR_CONVERGE;
        }
    }

    {
        /* the saddle must join the two atoms: its bond path ends at both of them */
        const double step = 0.02;
        int32_t max_steps = (int32_t)(4.0 * d_ab / step) + 50;
        double *path = (double *)malloc((size_t)(3 * max_steps) * sizeof(double));
        if (!path) return QTAIM_ERR_NOMEM;
        int32_t end_plus = -1, end_minus = -1;
        int32_t n_plus = qtaim_trace_bond_path(wfn, bcp, 1, step, max_steps, path, &end_plus);
        int32_t n_minus = qtaim_trace_bond_path(wfn, bcp, -1, step, max_steps, path, &end_minus);
        free(path);
        if (n_plus < 0 || n_minus < 0) return n_plus < 0 ? n_plus : n_minus;
        if (!((end_plus == atom_cup && end_minus == atom_other) || (end_plus == atom_other && end_minus == atom_cup))) {
            return QTAIM_ERR_UNSUPPORTED;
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

    /* 2. 1.7.1: the closed-form mirror disk of symmetric diatomics is not taken, because the mirror symmetry of the
     *    density is not proven (up to 1.7.0 two sample points decided it); the surface is always found by the
     *    collocation below, and mirror_exact is 0 */
    const int32_t mirror_exact = 0;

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
 * 2. qtaim_integrate_basins_zero_ode: compatibility name of qtaim_integrate_basins
 *
 * Despite the historical name this routine is NOT trajectory-free. The name and signature are kept for ABI
 * compatibility.
 * ------------------------------------------------------------------------- */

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
    return qtaim_integrate_basins(ctx, wfn, n_theta, n_phi, n_rad, compute_iqa, atoms_out, NULL, summary_out4);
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
    if (rc == QTAIM_OK || rc == QTAIM_ERR_CONVERGE) {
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

/* ==================== BEGIN src/qtaim_h2p_lchem.c ==================== */
/*
 * qtaim_h2p_lchem.c -- 15-Rung L_chem Summit Model for H2+ and HD+ (v1.5.0)
 *
 * Uses orthogonal variational Laguerre-Legendre prolate-spheroidal Exponential-Type
 * Orbitals (sigma_g, sigma_u, pi_u, pi_g) with static (F_z, F_x, B_z) and dynamic
 * E(omega + i*Gamma_d) fields (the diagonal Born-Oppenheimer correction and the HD+ finite-mass g/u mixing
 * are not computed and are returned as NaN),
 * heteronuclear proton/deuteron finite nuclear charge radii, two-triangle Duffy Breit-Pauli
 * relativity, relativistic nuclear recoil, RMB ESR Zeeman shifts, hyperfine & deuteron
 * quadrupole moments, rotational magnetism, and a 6x6 Pauli-Fierz cavity model. Its QED
 * output is limited to the fixed-nucleus electronic leading O(alpha^3) Bethe-log radiative contact term.
 *
 * Pure ISO C17: zero VLAs, zero _Complex, zero mutable globals, 100% 7-bit ASCII.
 *
 * SPDX-License-Identifier: MIT
 */


#define QTAIM_H2P_NXI   10
#define QTAIM_H2P_NETA   8
#define QTAIM_H2P_NB    (QTAIM_H2P_NXI * QTAIM_H2P_NETA)
#define QTAIM_H2P_NQ    48
#define QTAIM_H2P_NDUFF 36

#define QTAIM_M_PROTON_AU    1836.15267343
#define QTAIM_M_DEUTERON_AU  3670.48296788
#define QTAIM_FM_TO_BOHR     (1.0 / 52917.7210903)
#define QTAIM_R_PROTON_FM    0.8414
#define QTAIM_R_DEUTERON_FM  2.12799
#define QTAIM_G_ELECTRON     2.00231930436256
#define QTAIM_G_PROTON       5.5856946893
#define QTAIM_G_DEUTERON     0.8574382338
#define QTAIM_Q_DEUTERON_FM2 0.28578
#define QTAIM_AU_TO_MHZ      6579683920.502
#define QTAIM_AU_TO_KHZ      6579683920502.0

/* Associated Laguerre L_n^{(alpha)}(x) via upward 3-term recurrence */
static inline double qtaim_laguerre_gen(int n, double a, double x)
{
    if (n <= 0) return 1.0;
    double l0 = 1.0;
    double l1 = 1.0 + a - x;
    if (n == 1) return l1;
    for (int k = 2; k <= n; ++k) {
        double lk = (((2.0 * (double)k - 1.0 + a - x) * l1) - (((double)k - 1.0 + a) * l0)) / (double)k;
        l0 = l1;
        l1 = lk;
    }
    return l1;
}

/* Legendre P_n(x) via upward Bonnet recurrence */
static inline double qtaim_legendre_p(int n, double x)
{
    if (n <= 0) return 1.0;
    double p0 = 1.0;
    double p1 = x;
    if (n == 1) return p1;
    for (int k = 2; k <= n; ++k) {
        double pk = ((2.0 * (double)k - 1.0) * x * p1 - ((double)k - 1.0) * p0) / (double)k;
        p0 = p1;
        p1 = pk;
    }
    return p1;
}

static inline double qtaim_legendre_dp(int n, double x)
{
    if (n <= 0) return 0.0;
    double denom = x * x - 1.0;
    if (fabs(denom) <= 1e-12) {
        double sgn = (x >= 0.0) ? 1.0 : (((n - 1) & 1) ? -1.0 : 1.0);
        return sgn * 0.5 * (double)n * (double)(n + 1);
    }
    double pn = qtaim_legendre_p(n, x);
    double pm1 = qtaim_legendre_p(n - 1, x);
    return (double)n * (x * pn - pm1) / denom;
}

/* Exact Golub-Welsch Gauss-Laguerre quadrature on [0, inf) mapped to xi = 1 + u / scale */
static int qtaim_gauss_laguerre_scaled(int n, double scale, double *xi_out, double *w_xi_out)
{
    size_t nn = (size_t)n * (size_t)n;
    double *J = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *u = (double *)calloc((size_t)n, sizeof(double));
    if (!J || !V || !u) {
        free(J); free(V); free(u);
        return QTAIM_ERR_NOMEM;
    }
    for (int k = 0; k < n; ++k) {
        J[(size_t)k * (size_t)n + (size_t)k] = 2.0 * (double)k + 1.0;
        if (k + 1 < n) {
            J[(size_t)k * (size_t)n + (size_t)(k + 1)] = (double)(k + 1);
            J[(size_t)(k + 1) * (size_t)n + (size_t)k] = (double)(k + 1);
        }
    }
    int32_t rc = qtaim_dsyev(n, J, u, V);
    if (rc == QTAIM_OK) {
        for (int j = 0; j < n; ++j) {
            double v0 = V[j];
            double w_lag = v0 * v0;
            xi_out[j] = 1.0 + u[j] / scale;
            w_xi_out[j] = (w_lag * exp(u[j])) / scale;
        }
    }
    free(J); free(V); free(u);
    return rc;
}

/* Korobov-Hilico-Karr H2+ 1s sigma_g nonrelativistic Bethe logarithm beta_nr(R),
 * Table I, R in bohr. Linear interpolation is supported only on the published 0-7 range. */
static double qtaim_bethe_lnk0(double R)
{
    static const double r_tab[14] = {0.0, 0.5, 1.0, 1.4, 1.8, 2.0, 2.2, 2.6, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0};
    static const double b_tab[14] = {
        4.370422917, 3.215803070, 3.062912414, 3.027454949, 3.015147393,
        3.012508830, 3.010932968, 3.009099455, 3.007520064, 3.004987392,
        3.001853814, 2.995328425, 2.990304442, 2.987243004
    };
    if (!isfinite(R) || R < r_tab[0] || R > r_tab[13]) return NAN;
    if (R == r_tab[0]) return b_tab[0];
    if (R == r_tab[13]) return b_tab[13];
    for (int k = 0; k < 13; ++k) {
        if (R >= r_tab[k] && R <= r_tab[k + 1]) {
            double t = (R - r_tab[k]) / (r_tab[k + 1] - r_tab[k]);
            return b_tab[k] + t * (b_tab[k + 1] - b_tab[k]);
        }
    }
    return NAN;
}

static double qtaim_eval_sigma_pt(double alpha, double xi, double eta, const double *c_g, const double *c_u)
{
    double u = xi - 1.0;
    double eu = exp(-alpha * u);
    double y = 2.0 * alpha * u;
    double f[QTAIM_H2P_NXI];
    double gg[QTAIM_H2P_NETA];
    double gu[QTAIM_H2P_NETA];
    for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
        f[p] = eu * qtaim_laguerre_gen(p, 0.0, y);
    }
    for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
        gg[q] = qtaim_legendre_p(2 * q, eta);
        if (c_u) gu[q] = qtaim_legendre_p(2 * q + 1, eta);
    }
    double sum = 0.0;
    int idx = 0;
    for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
        for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
            sum += c_g[idx] * f[p] * gg[q];
            if (c_u) sum += c_u[idx] * f[p] * gu[q];
            ++idx;
        }
    }
    return sum;
}

typedef struct qtaim_h2p_ws {
    double xi_q[QTAIM_H2P_NQ];
    double w_xi[QTAIM_H2P_NQ];
    double eta_q[QTAIM_H2P_NQ];
    double w_eta[QTAIM_H2P_NQ];
    double t_duff[QTAIM_H2P_NDUFF];
    double wt_duff[QTAIM_H2P_NDUFF];
    double s_duff[QTAIM_H2P_NDUFF];
    double ws_duff[QTAIM_H2P_NDUFF];
    double S[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double T[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double V[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double H[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double X[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double tmp[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double evecs_s[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double evals_s[QTAIM_H2P_NB];
    double Cg[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double Eg_el[QTAIM_H2P_NB];
    double Cu[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double Eu_el[QTAIM_H2P_NB];
    double Cpi_u[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double Epi_u_el[QTAIM_H2P_NB];
    double Cpi_g[QTAIM_H2P_NB * QTAIM_H2P_NB];
    double Epi_g_el[QTAIM_H2P_NB];
    int32_t n_keep_g;
    int32_t n_keep_u;
    int32_t n_keep_piu;
    int32_t n_keep_pig;
} qtaim_h2p_ws;

static int qtaim_solve_prolate_channel(
    qtaim_h2p_ws *ws,
    double R,
    double alpha,
    int m_abs,
    int eta_odd,
    double *C_out,
    double *E_el_out,
    int32_t *n_keep_out,
    double *T0_out,
    double *V0_out)
{
    const int nb = QTAIM_H2P_NB;
    const int nq = QTAIM_H2P_NQ;
    memset(ws->S, 0, sizeof(ws->S));
    memset(ws->T, 0, sizeof(ws->T));
    memset(ws->V, 0, sizeof(ws->V));

    const size_t n_pts = (size_t)nq * (size_t)nq;
    const size_t n_basis = n_pts * (size_t)nb;
    double *scratch = (double *)calloc(3u * n_basis + 5u * n_pts, sizeof(double));
    if (!scratch) return QTAIM_ERR_NOMEM;
    double *b_val = scratch;
    double *b_dxi = b_val + n_basis;
    double *b_det = b_dxi + n_basis;
    double *w_dv = b_det + n_basis;
    double *w_xkin = w_dv + n_pts;
    double *w_ekin = w_xkin + n_pts;
    double *weights_cent = w_ekin + n_pts;
    double *weights_vne = weights_cent + n_pts;

    for (int ix = 0; ix < nq; ++ix) {
        double xi = ws->xi_q[ix];
        double u = xi - 1.0;
        double eu = exp(-alpha * u);
        double y = 2.0 * alpha * u;
        double rad_xi = (m_abs > 0) ? sqrt((xi * xi - 1.0 > 0.0) ? (xi * xi - 1.0) : 0.0) : 1.0;
        double f_xi[QTAIM_H2P_NXI], df_xi[QTAIM_H2P_NXI];
        for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
            double lp = qtaim_laguerre_gen(p, 0.0, y);
            double dlp = (p == 0) ? 0.0 : (-2.0 * alpha * qtaim_laguerre_gen(p - 1, 1.0, y));
            double up = lp * eu;
            double dup = (-alpha * lp + dlp) * eu;
            if (m_abs == 0) {
                f_xi[p] = up;
                df_xi[p] = dup;
            } else {
                f_xi[p] = rad_xi * up;
                df_xi[p] = (xi / ((rad_xi > 1e-15) ? rad_xi : 1e-15)) * up + rad_xi * dup;
            }
        }

        for (int ie = 0; ie < nq; ++ie) {
            size_t pt = (size_t)ix * (size_t)nq + (size_t)ie;
            double eta = ws->eta_q[ie];
            double rad_eta = (m_abs > 0) ? sqrt((1.0 - eta * eta > 0.0) ? (1.0 - eta * eta) : 0.0) : 1.0;
            double g_eta[QTAIM_H2P_NETA], dg_eta[QTAIM_H2P_NETA];
            for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                int deg = 2 * q + eta_odd;
                double pk = qtaim_legendre_p(deg, eta);
                double dpk = qtaim_legendre_dp(deg, eta);
                if (m_abs == 0) {
                    g_eta[q] = pk;
                    dg_eta[q] = dpk;
                } else {
                    g_eta[q] = rad_eta * pk;
                    dg_eta[q] = (-eta / ((rad_eta > 1e-15) ? rad_eta : 1e-15)) * pk + rad_eta * dpk;
                }
            }

            size_t pt_basis = pt * (size_t)nb;
            int idx = 0;
            for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
                for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                    b_val[pt_basis + (size_t)idx] = f_xi[p] * g_eta[q];
                    b_dxi[pt_basis + (size_t)idx] = df_xi[p] * g_eta[q];
                    b_det[pt_basis + (size_t)idx] = f_xi[p] * dg_eta[q];
                    ++idx;
                }
            }

            double w2d = QTAIM_TWO_PI * ws->w_xi[ix] * ws->w_eta[ie];
            double dV = (0.125 * R * R * R) * (xi * xi - eta * eta) * w2d;
            double pref_T = 0.25 * R * w2d;
            double wx_kin = pref_T * (xi * xi - 1.0);
            double we_kin = pref_T * (1.0 - eta * eta);
            double w_cent = 0.0;
            if (m_abs > 0) {
                double d1 = (xi * xi - 1.0 > 1e-15) ? (xi * xi - 1.0) : 1e-15;
                double d2 = (1.0 - eta * eta > 1e-15) ? (1.0 - eta * eta) : 1e-15;
                w_cent = pref_T * (double)(m_abs * m_abs) * (1.0 / d1 + 1.0 / d2);
            }
            double w_vne = -(0.5 * R * R) * xi * w2d;

            w_dv[pt] = dV;
            w_xkin[pt] = wx_kin;
            w_ekin[pt] = we_kin;
            weights_cent[pt] = w_cent;
            weights_vne[pt] = w_vne;
        }
    }

    /* Each matrix row is independent. Every element sums quadrature points in the
     * same fixed order, so OpenMP and serial builds produce bit-identical matrices. */
    int row; /* declared here: OpenMP 2.0 (MSVC) allows no declaration in the loop it divides */
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (row = 0; row < nb; ++row) {
        const int i = row;
        for (int j = i; j < nb; ++j) {
            double s = 0.0, t = 0.0, v = 0.0;
            for (size_t pt = 0; pt < n_pts; ++pt) {
                size_t pt_basis = pt * (size_t)nb;
                double vi = b_val[pt_basis + (size_t)i];
                double dxi_i = b_dxi[pt_basis + (size_t)i];
                double det_i = b_det[pt_basis + (size_t)i];
                double vj = b_val[pt_basis + (size_t)j];
                s += w_dv[pt] * vi * vj;
                t += w_xkin[pt] * dxi_i * b_dxi[pt_basis + (size_t)j]
                   + w_ekin[pt] * det_i * b_det[pt_basis + (size_t)j]
                   + weights_cent[pt] * vi * vj;
                v += weights_vne[pt] * vi * vj;
            }
            ws->S[(size_t)i * (size_t)nb + (size_t)j] = s;
            ws->T[(size_t)i * (size_t)nb + (size_t)j] = t;
            ws->V[(size_t)i * (size_t)nb + (size_t)j] = v;
        }
    }
    free(scratch);

    for (int i = 0; i < nb; ++i) {
        for (int j = i; j < nb; ++j) {
            ws->S[j * nb + i] = ws->S[i * nb + j];
            ws->T[j * nb + i] = ws->T[i * nb + j];
            ws->V[j * nb + i] = ws->V[i * nb + j];
            ws->H[i * nb + j] = ws->T[i * nb + j] + ws->V[i * nb + j];
            ws->H[j * nb + i] = ws->H[i * nb + j];
        }
    }

    int32_t rc = qtaim_dsyev(nb, ws->S, ws->evals_s, ws->evecs_s);
    if (rc != QTAIM_OK) return rc;
    double s_max = ws->evals_s[nb - 1];
    int32_t nk = 0;
    for (int j = 0; j < nb; ++j) {
        if (ws->evals_s[j] > 1e-12 * s_max) {
            double inv_rt = 1.0 / sqrt(ws->evals_s[j]);
            for (int i = 0; i < nb; ++i) {
                ws->X[i * nb + nk] = ws->evecs_s[i * nb + j] * inv_rt;
            }
            ++nk;
        }
    }
    if (nk <= 0) return QTAIM_ERR_CONVERGE;

    /* H_orth[nk x nk] = X^T * H * X */
    memset(ws->tmp, 0, sizeof(ws->tmp));
    for (int i = 0; i < nb; ++i) {
        for (int p = 0; p < nb; ++p) {
            double hip = ws->H[i * nb + p];
            for (int k = 0; k < nk; ++k) {
                ws->tmp[i * nk + k] += hip * ws->X[p * nb + k];
            }
        }
    }
    double *H_orth = ws->S; /* reuse buffer */
    for (int a = 0; a < nk; ++a) {
        for (int b = a; b < nk; ++b) {
            double s = 0.0;
            for (int i = 0; i < nb; ++i) {
                s += ws->X[i * nb + a] * ws->tmp[i * nk + b];
            }
            H_orth[a * nk + b] = s;
            H_orth[b * nk + a] = s;
        }
    }
    rc = qtaim_dsyev(nk, H_orth, E_el_out, ws->evecs_s);
    if (rc != QTAIM_OK) return rc;

    /* C_out[i * nk + state] (stored column-per-state in stride nb: C_out[state * nb + i] for convenient vector access!) */
    memset(C_out, 0, (size_t)(nb * nb) * sizeof(double));
    for (int st = 0; st < nk; ++st) {
        for (int i = 0; i < nb; ++i) {
            double s = 0.0;
            for (int k = 0; k < nk; ++k) {
                s += ws->X[i * nb + k] * ws->evecs_s[k * nk + st];
            }
            C_out[st * nb + i] = s;
        }
    }
    *n_keep_out = nk;

    if (T0_out && V0_out) {
        double t0 = 0.0, v0 = 0.0;
        const double *c0 = C_out;
        for (int i = 0; i < nb; ++i) {
            for (int j = 0; j < nb; ++j) {
                t0 += c0[i] * ws->T[i * nb + j] * c0[j];
                v0 += c0[i] * ws->V[i * nb + j] * c0[j];
            }
        }
        *T0_out = t0;
        *V0_out = v0;
    }
    return QTAIM_OK;
}

/* -------------------------------------------------------------------------
 * Zero-flux surface and the two basins of the clamped sigma density
 *
 * psi(xi, eta) = sum_p sum_n c_pn f_p(xi) P_n(eta). The interatomic surface is the surface of revolution
 * eta = eta_s(xi) made of the gradient paths that leave the bond critical point (1, eta0):
 *     d eta_s / d xi = (1 - eta^2) psi_eta / ((xi^2 - 1) psi_xi).
 * It is followed from the BCP outwards (the stable direction) with the adaptive Dormand-Prince 5(4) pair in
 * t = ln(xi - 1), and the integrals of BOTH basins are carried in the same state vector, each with its own
 * Gauss-Legendre rule in eta.  Nothing is obtained by subtraction from a total.
 * ------------------------------------------------------------------------- */
#define QTAIM_H2P_NPN    (2 * QTAIM_H2P_NETA)  /* Legendre degrees 0..15 */
#define QTAIM_H2P_NGE    24                    /* exact in eta for the polynomial integrands */
#define QTAIM_H2P_NINT   5                     /* per basin: N, T, <1/r1>, <1/r2>, <z> */
#define QTAIM_H2P_NY     (1 + 2 * QTAIM_H2P_NINT)
#define QTAIM_H2P_RTOL   1e-13
#define QTAIM_H2P_TAIL   1e-9 /* electrons beyond the point where the surface is continued at constant eta */

typedef struct qtaim_h2p_surf {
    double R, alpha;
    const double *c_g, *c_u;   /* normalized sigma coefficients (c_u may be zero) */
    const double *c_pi;        /* normalized pi_u coefficients, density averaged over phi (may be zero) */
    double x_ge[QTAIM_H2P_NGE], w_ge[QTAIM_H2P_NGE];
    int frozen;                /* 1: the surface is continued at constant eta in the negligible tail */
} qtaim_h2p_surf;

/* radial functions of one xi: A[n] = sum_p c_pn f_p(xi) and dA/dxi, for sigma (A, dA) and pi (B, dB) */
static void qtaim_h2p_radial(const qtaim_h2p_surf *s, double u, double *A, double *dA, double *B, double *dB)
{
    double eu = exp(-s->alpha * u), y = 2.0 * s->alpha * u;
    double f[QTAIM_H2P_NXI], df[QTAIM_H2P_NXI];
    for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
        double lp = qtaim_laguerre_gen(p, 0.0, y);
        double dlp = (p == 0) ? 0.0 : (-2.0 * s->alpha * qtaim_laguerre_gen(p - 1, 1.0, y));
        f[p] = lp * eu;
        df[p] = (-s->alpha * lp + dlp) * eu;
    }
    for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
        double ag = 0.0, dg = 0.0, au = 0.0, du = 0.0, bp = 0.0, dbp = 0.0;
        for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
            int id = p * QTAIM_H2P_NETA + q;
            ag += s->c_g[id] * f[p];  dg += s->c_g[id] * df[p];
            au += s->c_u[id] * f[p];  du += s->c_u[id] * df[p];
            bp += s->c_pi[id] * f[p]; dbp += s->c_pi[id] * df[p];
        }
        A[2 * q] = ag; dA[2 * q] = dg; A[2 * q + 1] = au; dA[2 * q + 1] = du;
        if (B) { B[q] = bp; dB[q] = dbp; }
    }
}

/* Legendre P_n, P'_n, P''_n for n = 0..15 by stable upward recurrences */
static void qtaim_h2p_legendre_all(double x, double *P, double *D, double *DD)
{
    P[0] = 1.0; D[0] = 0.0; DD[0] = 0.0;
    P[1] = x;   D[1] = 1.0; DD[1] = 0.0;
    for (int n = 2; n < QTAIM_H2P_NPN; ++n) {
        P[n] = ((2.0 * n - 1.0) * x * P[n - 1] - (n - 1.0) * P[n - 2]) / (double)n;
        D[n] = D[n - 2] + (2.0 * n - 1.0) * P[n - 1];
        DD[n] = DD[n - 2] + (2.0 * n - 1.0) * D[n - 1];
    }
}

/* psi, psi_xi, psi_eta, psi_etaeta, psi_xieta from the radial functions */
static void qtaim_h2p_psi(const double *A, const double *dA, double eta, double out[5])
{
    double P[QTAIM_H2P_NPN], D[QTAIM_H2P_NPN], DD[QTAIM_H2P_NPN];
    qtaim_h2p_legendre_all(eta, P, D, DD);
    for (int k = 0; k < 5; ++k) out[k] = 0.0;
    for (int n = 0; n < QTAIM_H2P_NPN; ++n) {
        out[0] += A[n] * P[n];
        out[1] += dA[n] * P[n];
        out[2] += A[n] * D[n];
        out[3] += A[n] * DD[n];
        out[4] += dA[n] * D[n];
    }
}

/* derivative of the state y = {eta_s, side 1 integrals, side 2 integrals} with respect to t = ln(xi - 1) */
static int qtaim_h2p_rhs(const qtaim_h2p_surf *s, double t, const double *y, double *dy)
{
    double u = exp(t), xi = 1.0 + u, R = s->R, es = y[0];
    double A[QTAIM_H2P_NPN], dA[QTAIM_H2P_NPN], B[QTAIM_H2P_NETA], dB[QTAIM_H2P_NETA], v[5];
    if (!(es > -1.0 && es < 1.0)) return 0;
    qtaim_h2p_radial(s, u, A, dA, B, dB);
    qtaim_h2p_psi(A, dA, es, v);
    dy[0] = 0.0;
    if (!s->frozen) {
        if (!(v[1] != 0.0)) return 0;
        dy[0] = (1.0 - es * es) * v[2] / ((xi + 1.0) * v[1]); /* the factor u of dt cancels (xi - 1) */
    }
    for (int side = 0; side < 2; ++side) {
        double lo = side ? es : -1.0, hi = side ? 1.0 : es, half = 0.5 * (hi - lo), mid = 0.5 * (hi + lo);
        double acc[QTAIM_H2P_NINT] = {0.0};
        for (int k = 0; k < QTAIM_H2P_NGE; ++k) {
            double eta = mid + half * s->x_ge[k], w = half * s->w_ge[k] * QTAIM_TWO_PI;
            double P[QTAIM_H2P_NPN], D[QTAIM_H2P_NPN], DD[QTAIM_H2P_NPN];
            qtaim_h2p_legendre_all(eta, P, D, DD);
            double psi = 0.0, px = 0.0, pe = 0.0, pi_a = 0.0;
            for (int n = 0; n < QTAIM_H2P_NPN; ++n) {
                psi += A[n] * P[n];
                px += dA[n] * P[n];
                pe += A[n] * D[n];
            }
            for (int q = 0; q < QTAIM_H2P_NETA; ++q) pi_a += B[q] * P[2 * q];
            double rho = psi * psi + pi_a * pi_a * (u * (xi + 1.0)) * (1.0 - eta * eta);
            double dV = 0.125 * R * R * R * (xi * xi - eta * eta);
            acc[0] += w * rho * dV;
            acc[1] += w * 0.25 * R * (u * (xi + 1.0) * px * px + (1.0 - eta * eta) * pe * pe); /* sigma part */
            acc[2] += w * rho * 0.25 * R * R * (xi - eta);
            acc[3] += w * rho * 0.25 * R * R * (xi + eta);
            acc[4] += w * rho * dV * 0.5 * R * xi * eta;
        }
        for (int m = 0; m < QTAIM_H2P_NINT; ++m) dy[1 + side * QTAIM_H2P_NINT + m] = u * acc[m];
    }
    return 1;
}

/* adaptive Dormand-Prince 5(4) from t0 to t1; err_N accumulates the embedded error of N1 + N2 */
static int qtaim_h2p_dopri(const qtaim_h2p_surf *s, double t0, double t1, double *y, double *err_N)
{
    static const double c[7] = {0.0, 1.0 / 5.0, 3.0 / 10.0, 4.0 / 5.0, 8.0 / 9.0, 1.0, 1.0};
    static const double a[7][6] = {
        {0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
        {1.0 / 5.0, 0.0, 0.0, 0.0, 0.0, 0.0},
        {3.0 / 40.0, 9.0 / 40.0, 0.0, 0.0, 0.0, 0.0},
        {44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0, 0.0, 0.0, 0.0},
        {19372.0 / 6561.0, -25360.0 / 2187.0, 64448.0 / 6561.0, -212.0 / 729.0, 0.0, 0.0},
        {9017.0 / 3168.0, -355.0 / 33.0, 46732.0 / 5247.0, 49.0 / 176.0, -5103.0 / 18656.0, 0.0},
        {35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0}};
    static const double e[7] = {71.0 / 57600.0, 0.0, -71.0 / 16695.0, 71.0 / 1920.0, -17253.0 / 339200.0,
                                22.0 / 525.0, -1.0 / 40.0};
    double k[7][QTAIM_H2P_NY], yt[QTAIM_H2P_NY];
    double t = t0, h = (t1 - t0) / 64.0;
    if (!qtaim_h2p_rhs(s, t, y, k[0])) return 0;
    for (int step = 0; step < 100000 && t < t1; ++step) {
        int last = 0;
        if (t + h >= t1) { h = t1 - t; last = 1; }
        int ok = 1;
        for (int i = 1; i < 7 && ok; ++i) {
            for (int m = 0; m < QTAIM_H2P_NY; ++m) {
                double acc = 0.0;
                for (int j = 0; j < i; ++j) acc += a[i][j] * k[j][m];
                yt[m] = y[m] + h * acc;
            }
            ok = qtaim_h2p_rhs(s, t + c[i] * h, yt, k[i]);
        }
        double err = 1e300, en = 0.0;
        if (ok) {
            err = 0.0;
            for (int m = 0; m < QTAIM_H2P_NY; ++m) {
                double d = 0.0;
                for (int j = 0; j < 7; ++j) d += e[j] * k[j][m];
                d = fabs(h * d);
                if (d > err) err = d;
                if (m == 1 || m == 1 + QTAIM_H2P_NINT) en += d;
            }
        }
        if (err <= QTAIM_H2P_RTOL) {
            t = last ? t1 : t + h;
            memcpy(y, yt, sizeof(yt));        /* stage 7 is the accepted solution (FSAL) */
            memcpy(k[0], k[6], sizeof(k[0]));
            *err_N += en;
            double fac = (err > 0.0) ? 0.9 * pow(QTAIM_H2P_RTOL / err, 0.2) : 4.0;
            h *= fac > 4.0 ? 4.0 : (fac < 0.5 ? 0.5 : fac);
        } else {
            h *= ok ? fmax(0.2, 0.9 * pow(QTAIM_H2P_RTOL / err, 0.2)) : 0.25;
            if (h < 1e-12) return 0;
        }
    }
    return t >= t1;
}

typedef struct qtaim_h2p_basins {
    double eta0, rho_bcp, lap_bcp;
    double side[2][QTAIM_H2P_NINT];
    double err_N, xi_frozen, eta_end;
} qtaim_h2p_basins;

static int32_t qtaim_h2p_solve_basins(qtaim_h2p_surf *s, qtaim_h2p_basins *b)
{
    double A[QTAIM_H2P_NPN], dA[QTAIM_H2P_NPN], v[5];
    qtaim_gauss_legendre(QTAIM_H2P_NGE, s->x_ge, s->w_ge);
    /* bond critical point on the axis: d psi / d eta (1, eta0) = 0, a minimum of psi along the axis */
    qtaim_h2p_radial(s, 0.0, A, dA, NULL, NULL);
    double eta = 0.0;
    {
        /* bracket the sign change of d(psi^2)/d eta from minus to plus that lies nearest the midpoint */
        double lo = 0.0, hi = 0.0, best = 2.0, prev_x = -0.99, prev_g = 0.0;
        for (int k = 0; k <= 198; ++k) {
            double x = -0.99 + 0.01 * k;
            qtaim_h2p_psi(A, dA, x, v);
            double g = v[0] * v[2];
            if (k > 0 && prev_g < 0.0 && g >= 0.0 && fabs(0.5 * (prev_x + x)) < best) {
                best = fabs(0.5 * (prev_x + x)); lo = prev_x; hi = x;
            }
            prev_x = x; prev_g = g;
        }
        if (best > 1.0) return QTAIM_ERR_RANGE; /* no bond critical point: beyond linear response */
        for (int it = 0; it < 60; ++it) {
            eta = 0.5 * (lo + hi);
            qtaim_h2p_psi(A, dA, eta, v);
            if (v[0] * v[2] < 0.0) lo = eta; else hi = eta;
        }
        eta = 0.5 * (lo + hi);
        for (int it = 0; it < 2; ++it) { /* Newton polish */
            qtaim_h2p_psi(A, dA, eta, v);
            if (v[3] != 0.0 && fabs(v[2] / v[3]) < 1e-8) eta -= v[2] / v[3];
        }
    }
    qtaim_h2p_psi(A, dA, eta, v);
    b->eta0 = eta;
    b->rho_bcp = v[0] * v[0];
    b->lap_bcp = (8.0 / (s->R * s->R * (1.0 - eta * eta))) * v[0] * (2.0 * v[1] + (1.0 - eta * eta) * v[3]);

    /* regular solution of the surface equation at xi = 1 (l'Hopital): its initial slope */
    double den = 2.0 * v[1] - (1.0 - eta * eta) * v[3];
    if (!(den != 0.0)) return QTAIM_ERR_CONVERGE;
    double slope = (1.0 - eta * eta) * v[4] / den;
    const double u0 = 1e-13;
    double y[QTAIM_H2P_NY] = {0.0};
    y[0] = eta + slope * u0;
    b->err_N = 0.0;

    /* follow the surface while the density beyond it still matters, then continue at constant eta */
    double t = log(u0);
    const double t_step = 0.25, u_max = 60.0 / s->alpha;
    s->frozen = 0;
    b->xi_frozen = 1.0 + u_max;
    const double t_max = log(u_max);
    while (t < t_max) {
        double t1 = t + (exp(t) < 1.0 / s->alpha ? 2.0 : t_step);
        if (t1 > t_max) t1 = t_max;
        double y_prev[QTAIM_H2P_NY], err_prev = b->err_N;
        memcpy(y_prev, y, sizeof(y));
        if (!qtaim_h2p_dopri(s, t, t1, y, &b->err_N)) {
            /* the truncated basis loses the surface far out; acceptable only where hardly any density is left */
            double dy[QTAIM_H2P_NY];
            memcpy(y, y_prev, sizeof(y));
            b->err_N = err_prev;
            s->frozen = 1;
            if (!qtaim_h2p_rhs(s, t, y, dy)) return QTAIM_ERR_CONVERGE;
            double tail = (dy[1] + dy[1 + QTAIM_H2P_NINT]) / (exp(t) * 2.0 * s->alpha);
            if (!(tail < 1e2 * QTAIM_H2P_TAIL)) return QTAIM_ERR_CONVERGE;
            b->err_N += tail;
            b->xi_frozen = 1.0 + exp(t);
            continue;
        }
        t = t1;
        if (!s->frozen) {
            double dy[QTAIM_H2P_NY];
            if (!qtaim_h2p_rhs(s, t, y, dy)) return QTAIM_ERR_CONVERGE;
            /* dy/dt = u dN/dxi; the exponential tail beyond u holds about (dN/dxi) / (2 alpha) */
            if (exp(t) > 4.0 / s->alpha &&
                (dy[1] + dy[1 + QTAIM_H2P_NINT]) / (exp(t) * 2.0 * s->alpha) < QTAIM_H2P_TAIL) {
                s->frozen = 1;
                b->xi_frozen = 1.0 + exp(t);
            }
        }
    }
    b->eta_end = y[0];
    for (int side = 0; side < 2; ++side) {
        for (int m = 0; m < QTAIM_H2P_NINT; ++m) b->side[side][m] = y[1 + side * QTAIM_H2P_NINT + m];
    }
    return QTAIM_OK;
}

int32_t qtaim_h2p_lchem_max_diag(
    const qtaim_h2p_lchem_params *params,
    qtaim_h2p_lchem_result *out_res,
    qtaim_h2p_lchem_diag *diag_out)
{
    if (!params || !out_res || !isfinite(params->R_bohr) || params->R_bohr <= 0.15) return QTAIM_ERR_ARG;
    if ((params->rung_flags & QTAIM_LCHEM_QED_LAMB) && params->R_bohr > 7.0) return QTAIM_ERR_ARG;

    qtaim_h2p_ws *ws = (qtaim_h2p_ws *)calloc(1u, sizeof(qtaim_h2p_ws));
    if (!ws) return QTAIM_ERR_NOMEM;

    const double R = params->R_bohr;
    const uint32_t fl = params->rung_flags;
    const int is_hd = (params->is_hd_plus != 0) ? 1 : 0;
    const double c_val = (params->c_au > 0.0) ? params->c_au : QTAIM_C_AU;
    const double alpha_fs = ((fl & QTAIM_LCHEM_DIRAC) || (fl & QTAIM_LCHEM_DIRAC_B) ||
                             (fl & QTAIM_LCHEM_MOMENTS) || (fl & QTAIM_LCHEM_ROT_MAG) ||
                             (fl & QTAIM_LCHEM_DIRAC_NUC) || (fl & QTAIM_LCHEM_QED_LAMB))
                          ? (1.0 / c_val) : 0.0;

    const double alpha = 0.5 * R * (1.0 + 0.92 * exp(-0.58 * R));
    int32_t rc = qtaim_gauss_laguerre_scaled(QTAIM_H2P_NQ, 2.0 * ((alpha > 0.45) ? alpha : 0.45), ws->xi_q, ws->w_xi);
    if (rc != QTAIM_OK) { free(ws); return rc; }
    qtaim_gauss_legendre(QTAIM_H2P_NQ, ws->eta_q, ws->w_eta);

    double x_d[QTAIM_H2P_NDUFF], w_d[QTAIM_H2P_NDUFF];
    qtaim_gauss_legendre(QTAIM_H2P_NDUFF, x_d, w_d);
    for (int i = 0; i < QTAIM_H2P_NDUFF; ++i) {
        ws->t_duff[i]  = 0.5 * (x_d[i] + 1.0);
        ws->wt_duff[i] = 0.5 * w_d[i];
        ws->s_duff[i]  = 1.0 * (x_d[i] + 1.0);
        ws->ws_duff[i] = 1.0 * w_d[i];
    }

    double T0_bo = 0.0, Vne0_bo = 0.0;
    if ((rc = qtaim_solve_prolate_channel(ws, R, alpha, 0, 0, ws->Cg, ws->Eg_el, &ws->n_keep_g, &T0_bo, &Vne0_bo)) != QTAIM_OK ||
        (rc = qtaim_solve_prolate_channel(ws, R, alpha, 0, 1, ws->Cu, ws->Eu_el, &ws->n_keep_u, NULL, NULL)) != QTAIM_OK ||
        (rc = qtaim_solve_prolate_channel(ws, R, alpha, 1, 0, ws->Cpi_u, ws->Epi_u_el, &ws->n_keep_piu, NULL, NULL)) != QTAIM_OK ||
        (rc = qtaim_solve_prolate_channel(ws, R, alpha, 1, 1, ws->Cpi_g, ws->Epi_g_el, &ws->n_keep_pig, NULL, NULL)) != QTAIM_OK) {
        free(ws);
        return rc;
    }

    double *c0g = ws->Cg;
    if (qtaim_eval_sigma_pt(alpha, 1.0, -1.0, c0g, NULL) < 0.0) {
        for (int i = 0; i < QTAIM_H2P_NB; ++i) c0g[i] = -c0g[i];
    }

    const double E0_bo = ws->Eg_el[0] + 1.0 / R;
    double z_gu[QTAIM_H2P_NB], dE_gu[QTAIM_H2P_NB];
    double x_piu[QTAIM_H2P_NB], dE_piu[QTAIM_H2P_NB];
    double zx_pig[QTAIM_H2P_NB], dE_pig[QTAIM_H2P_NB];
    memset(z_gu, 0, sizeof(z_gu));
    memset(x_piu, 0, sizeof(x_piu));
    memset(zx_pig, 0, sizeof(zx_pig));

    double r_perp2_mean = 0.0, z2_mean = 0.0, z2_uu = 0.0, ang_aniso = 0.0;

    for (int ix = 0; ix < QTAIM_H2P_NQ; ++ix) {
        double xi = ws->xi_q[ix];
        double u = xi - 1.0;
        double eu = exp(-alpha * u);
        double y = 2.0 * alpha * u;
        double rad_xi = sqrt((xi * xi - 1.0 > 0.0) ? (xi * xi - 1.0) : 0.0);
        double f_s[QTAIM_H2P_NXI];
        for (int p = 0; p < QTAIM_H2P_NXI; ++p) f_s[p] = eu * qtaim_laguerre_gen(p, 0.0, y);

        for (int ie = 0; ie < QTAIM_H2P_NQ; ++ie) {
            double eta = ws->eta_q[ie];
            double rad_eta = sqrt((1.0 - eta * eta > 0.0) ? (1.0 - eta * eta) : 0.0);
            double w2d = QTAIM_TWO_PI * ws->w_xi[ix] * ws->w_eta[ie];
            double dV = (0.125 * R * R * R) * (xi * xi - eta * eta) * w2d;
            double z_val = 0.5 * R * xi * eta;
            double rcyl = 0.5 * R * rad_xi * rad_eta;

            double g_ev[QTAIM_H2P_NETA], g_od[QTAIM_H2P_NETA];
            for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                g_ev[q] = qtaim_legendre_p(2 * q, eta);
                g_od[q] = qtaim_legendre_p(2 * q + 1, eta);
            }

            double psi0 = 0.0;
            int idx = 0;
            for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
                for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                    psi0 += c0g[idx] * f_s[p] * g_ev[q];
                    ++idx;
                }
            }
            double rho0_dV = psi0 * psi0 * dV;
            r_perp2_mean += rho0_dV * rcyl * rcyl;
            z2_mean += rho0_dV * z_val * z_val;
            double r2_tot = rcyl * rcyl + z_val * z_val;
            ang_aniso += rho0_dV * (rcyl * rcyl) / ((r2_tot > 1e-8) ? r2_tot : 1e-8);

            for (int st = 0; st < ws->n_keep_u; ++st) {
                const double *cu = ws->Cu + st * QTAIM_H2P_NB;
                double pu = 0.0;
                int id2 = 0;
                for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
                    for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                        pu += cu[id2++] * f_s[p] * g_od[q];
                    }
                }
                z_gu[st] += psi0 * z_val * pu * dV;
                if (st == 0) z2_uu += pu * pu * z_val * z_val * dV;
            }

            const double inv_rt2 = 0.70710678118654752440;
            for (int st = 0; st < ws->n_keep_piu; ++st) {
                const double *cp = ws->Cpi_u + st * QTAIM_H2P_NB;
                double ppi = 0.0;
                int id2 = 0;
                for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
                    for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                        ppi += cp[id2++] * (rad_xi * f_s[p]) * (rad_eta * g_ev[q]);
                    }
                }
                x_piu[st] += inv_rt2 * psi0 * rcyl * ppi * dV;
            }
            for (int st = 0; st < ws->n_keep_pig; ++st) {
                const double *cp = ws->Cpi_g + st * QTAIM_H2P_NB;
                double ppi = 0.0;
                int id2 = 0;
                for (int p = 0; p < QTAIM_H2P_NXI; ++p) {
                    for (int q = 0; q < QTAIM_H2P_NETA; ++q) {
                        ppi += cp[id2++] * (rad_xi * f_s[p]) * (rad_eta * g_od[q]);
                    }
                }
                zx_pig[st] += inv_rt2 * psi0 * z_val * rcyl * ppi * dV;
            }
        }
    }

    if (z_gu[0] < 0.0) {
        z_gu[0] = -z_gu[0];
        for (int i = 0; i < QTAIM_H2P_NB; ++i) ws->Cu[i] = -ws->Cu[i];
    }

    double alpha_par = 0.0, alpha_perp = 0.0;
    for (int st = 0; st < ws->n_keep_u; ++st) {
        dE_gu[st] = (ws->Eu_el[st] + 1.0 / R) - E0_bo;
        alpha_par += 2.0 * (z_gu[st] * z_gu[st]) / dE_gu[st];
    }
    for (int st = 0; st < ws->n_keep_piu; ++st) {
        dE_piu[st] = (ws->Epi_u_el[st] + 1.0 / R) - E0_bo;
        alpha_perp += 2.0 * (x_piu[st] * x_piu[st]) / dE_piu[st];
    }
    for (int st = 0; st < ws->n_keep_pig; ++st) {
        dE_pig[st] = (ws->Epi_g_el[st] + 1.0 / R) - E0_bo;
    }

    const double m1 = QTAIM_M_PROTON_AU;
    const double m2 = is_hd ? QTAIM_M_DEUTERON_AU : QTAIM_M_PROTON_AU;
    const double mu_nuc = (m1 * m2) / (m1 + m2);
    const double F_z = (fl & QTAIM_LCHEM_E_PAR) ? params->F_z_au : 0.0;
    const double F_x = (fl & QTAIM_LCHEM_E_PERP) ? params->F_x_au : 0.0;
    const double B_z = ((fl & QTAIM_LCHEM_B_STATIC) || (fl & QTAIM_LCHEM_DIRAC_B) || (fl & QTAIM_LCHEM_MIXED_OPT)) ? params->B_z_au : 0.0;

    /* Terms that this fixed-R clamped-nucleus model cannot supply are reported as NaN, never fitted:
     *  - the diagonal Born-Oppenheimer correction (no nuclear-coordinate derivative is computed here);
     *  - the finite-mass g/u asymmetry of HD+ (it needs the three-body state; MASS_RESPONSE_HANDOFF.md).
     * In H2+ the g/u asymmetry vanishes identically by exchange symmetry. */
    const int want_dboc = (fl & (QTAIM_LCHEM_MASS_DBOC | QTAIM_LCHEM_NUCLEI_3B)) != 0;
    const int no_asym = is_hd && (fl & QTAIM_LCHEM_NUCLEI_3B);
    const int skew3d = (F_x != 0.0) && (F_z != 0.0); /* the surface is then not a surface of revolution */
    const double E_dboc = want_dboc ? NAN : 0.0;
    const double E_nonbo = no_asym ? NAN : 0.0;
    uint32_t unsupported = 0u;
    if (want_dboc) unsupported |= fl & (QTAIM_LCHEM_MASS_DBOC | QTAIM_LCHEM_NUCLEI_3B);
    if (skew3d) unsupported |= QTAIM_LCHEM_E_PAR | QTAIM_LCHEM_E_PERP;

    /* first-order static-field response in the sum over the u and pi_u states */
    double c_u_tot_ao[QTAIM_H2P_NB], c_pi_tot_ao[QTAIM_H2P_NB];
    memset(c_u_tot_ao, 0, sizeof(c_u_tot_ao));
    memset(c_pi_tot_ao, 0, sizeof(c_pi_tot_ao));
    double sum_cu2 = 0.0;
    for (int st = 0; st < ws->n_keep_u; ++st) {
        double cu_st = F_z * z_gu[st] / dE_gu[st];
        sum_cu2 += cu_st * cu_st;
        for (int i = 0; i < QTAIM_H2P_NB; ++i) c_u_tot_ao[i] += cu_st * ws->Cu[st * QTAIM_H2P_NB + i];
    }
    double sum_cpi2 = 0.0;
    for (int st = 0; st < ws->n_keep_piu; ++st) {
        double cpi = (F_x * x_piu[st]) / dE_piu[st];
        sum_cpi2 += cpi * cpi;
        for (int i = 0; i < QTAIM_H2P_NB; ++i) c_pi_tot_ao[i] += cpi * ws->Cpi_u[st * QTAIM_H2P_NB + i];
    }
    const double norm_tot = sqrt(1.0 + sum_cu2 + sum_cpi2);

    double c0g_n[QTAIM_H2P_NB], cu_n[QTAIM_H2P_NB], cu_neg[QTAIM_H2P_NB], cpi_n[QTAIM_H2P_NB];
    for (int i = 0; i < QTAIM_H2P_NB; ++i) {
        c0g_n[i]  = c0g[i] / norm_tot;
        cu_n[i]   = c_u_tot_ao[i] / norm_tot;
        cu_neg[i] = -cu_n[i];
        cpi_n[i]  = c_pi_tot_ao[i] / norm_tot;
    }

    /* BCP, zero-flux surface and both basins, each integrated on its own side of the surface */
    qtaim_h2p_basins bas;
    memset(&bas, 0, sizeof(bas));
    double N1 = NAN, N2 = NAN, z_bcp = NAN, rho_bcp = NAN, lap_bcp = NAN;
    double iqa_el_1 = NAN, iqa_el_2 = NAN, N_err = NAN, xi_frozen = NAN, eta_end = NAN;
    if (!no_asym) {
        int have_surface = 1;
        qtaim_h2p_surf surf;
        memset(&surf, 0, sizeof(surf));
        surf.R = R; surf.alpha = alpha; surf.c_g = c0g_n; surf.c_u = cu_n; surf.c_pi = cpi_n;
        rc = qtaim_h2p_solve_basins(&surf, &bas);
        if (rc == QTAIM_ERR_RANGE || (rc == QTAIM_ERR_CONVERGE && F_z != 0.0)) {
            unsupported |= fl & QTAIM_LCHEM_E_PAR;
            have_surface = 0;
            rc = QTAIM_OK;
        } else if (rc != QTAIM_OK) {
            free(ws);
            return rc;
        }
        if (have_surface && F_x == 0.0) {
            /* with F_x the bond critical point leaves the axis; its values are not computed here */
            z_bcp = 0.5 * R * bas.eta0;
            rho_bcp = bas.rho_bcp;
            lap_bcp = bas.lap_bcp;
        }
        if (have_surface && !skew3d) {
            N1 = bas.side[0][0];
            N2 = bas.side[1][0];
            N_err = bas.err_N;
            xi_frozen = bas.xi_frozen;
            eta_end = bas.eta_end;
        }
        if (have_surface && F_x == 0.0) {
            /* interacting quantum atoms of one electron (Blanco, Martin Pendas & Francisco,
             * J. Chem. Theory Comput. 1, 1096 (2005)): self part plus half of each pair interaction;
             * the field couples as -F_z z to the electron and +F_z z_A to nucleus A. */
            const double *a1 = bas.side[0], *a2 = bas.side[1];
            double inter = 0.5 * (a1[3] + a2[2]);
            iqa_el_1 = a1[1] - a1[2] - inter + 0.5 / R - F_z * a1[4] - F_z * 0.5 * R;
            iqa_el_2 = a2[1] - a2[3] - inter + 0.5 / R - F_z * a2[4] + F_z * 0.5 * R;
        }
    }
    const double psi_n1 = qtaim_eval_sigma_pt(alpha, 1.0, -1.0, c0g_n, cu_n);
    const double psi_n2 = qtaim_eval_sigma_pt(alpha, 1.0,  1.0, c0g_n, cu_n);
    const double rho_n1 = no_asym ? NAN : psi_n1 * psi_n1;
    const double rho_n2 = no_asym ? NAN : psi_n2 * psi_n2;

    /* Rung 8: Finite nuclear size */
    const double r_rms1 = (fl & QTAIM_LCHEM_FINITE_SIZE) ? (QTAIM_R_PROTON_FM * QTAIM_FM_TO_BOHR) : 0.0;
    const double r_rms2 = (fl & QTAIM_LCHEM_FINITE_SIZE) ? ((is_hd ? QTAIM_R_DEUTERON_FM : QTAIM_R_PROTON_FM) * QTAIM_FM_TO_BOHR) : 0.0;
    const double E_fns_1 = (2.0 * QTAIM_PI / 3.0) * r_rms1 * r_rms1 * rho_n1;
    const double E_fns_2 = (2.0 * QTAIM_PI / 3.0) * r_rms2 * r_rms2 * rho_n2;
    const double E_fns = E_fns_1 + E_fns_2;

    /* Two-triangle Duffy <1/r^2> for Breit-Pauli <p^4> and cusp-subtracted EFG q_zz(R_2) */
    double I_r2_2 = 0.0, I_r2_1 = 0.0, J_efg = 0.0;
    for (int is = 0; is < QTAIM_H2P_NDUFF; ++is) {
        double s = ws->s_duff[is], ws_s = ws->ws_duff[is];
        for (int it = 0; it < QTAIM_H2P_NDUFF; ++it) {
            double t = ws->t_duff[it], wt_t = ws->wt_duff[it];
            double w_st = ws_s * wt_t;

            /* Triangle 1: u = s, v = s * t */
            double u1 = s, v1 = s * t;
            double p2_t1 = qtaim_eval_sigma_pt(alpha, 1.0 + u1, 1.0 - v1, c0g_n, cu_n);
            double r2_t1 = p2_t1 * p2_t1;
            I_r2_2 += r2_t1 * (2.0 + u1 - v1) / (1.0 + t) * w_st;
            double p1_t1 = qtaim_eval_sigma_pt(alpha, 1.0 + u1, 1.0 - v1, c0g_n, cu_neg);
            I_r2_1 += (p1_t1 * p1_t1) * (2.0 + u1 - v1) / (1.0 + t) * w_st;

            double rad2_1 = 0.5 * R * (u1 + v1);
            double cth_1 = (u1 - v1 - u1 * v1) / (u1 + v1);
            J_efg += ((r2_t1 - rho_n2 * exp(-2.0 * rad2_1)) * (3.0 * cth_1 * cth_1 - 1.0) * (2.0 + u1 - v1) / s) / ((1.0 + t) * (1.0 + t)) * w_st;

            /* Triangle 2: v = s, u = s * t */
            double v2 = s, u2 = s * t;
            double p2_t2 = qtaim_eval_sigma_pt(alpha, 1.0 + u2, 1.0 - v2, c0g_n, cu_n);
            double r2_t2 = p2_t2 * p2_t2;
            I_r2_2 += r2_t2 * (2.0 + u2 - v2) / (1.0 + t) * w_st;
            double p1_t2 = qtaim_eval_sigma_pt(alpha, 1.0 + u2, 1.0 - v2, c0g_n, cu_neg);
            I_r2_1 += (p1_t2 * p1_t2) * (2.0 + u2 - v2) / (1.0 + t) * w_st;

            double rad2_2 = 0.5 * R * (u2 + v2);
            double cth_2 = (u2 - v2 - u2 * v2) / (u2 + v2);
            J_efg += ((r2_t2 - rho_n2 * exp(-2.0 * rad2_2)) * (3.0 * cth_2 * cth_2 - 1.0) * (2.0 + u2 - v2) / s) / ((1.0 + t) * (1.0 + t)) * w_st;
        }
    }

    double inv_r1r2 = 0.0;
    for (int ix = 0; ix < QTAIM_H2P_NQ; ++ix) {
        double u_tl = 2.0 + (ws->xi_q[ix] - 1.0);
        for (int ie = 0; ie < QTAIM_H2P_NQ; ++ie) {
            double v_tl = 1.0 - ws->eta_q[ie];
            double w_tl = ws->w_xi[ix] * ws->w_eta[ie];
            double p2_tl = qtaim_eval_sigma_pt(alpha, 1.0 + u_tl, 1.0 - v_tl, c0g_n, cu_n);
            double r2_tl = p2_tl * p2_tl;
            I_r2_2 += r2_tl * (2.0 + u_tl - v_tl) / (u_tl + v_tl) * w_tl;
            double p1_tl = qtaim_eval_sigma_pt(alpha, 1.0 + u_tl, 1.0 - v_tl, c0g_n, cu_neg);
            I_r2_1 += (p1_tl * p1_tl) * (2.0 + u_tl - v_tl) / (u_tl + v_tl) * w_tl;

            double rad2_tl = 0.5 * R * (u_tl + v_tl);
            double cth_tl = (u_tl - v_tl - u_tl * v_tl) / (u_tl + v_tl);
            J_efg += (r2_tl - rho_n2 * exp(-2.0 * rad2_tl)) * (3.0 * cth_tl * cth_tl - 1.0) * (2.0 + u_tl - v_tl) / ((u_tl + v_tl) * (u_tl + v_tl)) * w_tl;

            double p_pro = qtaim_eval_sigma_pt(alpha, ws->xi_q[ix], ws->eta_q[ie], c0g_n, cu_n);
            inv_r1r2 += (p_pro * p_pro) * (0.5 * R) * QTAIM_TWO_PI * w_tl;
        }
    }
    const double inv_r2_sq = (0.5 * R) * QTAIM_TWO_PI * I_r2_2;
    const double inv_r1_sq = (0.5 * R) * QTAIM_TWO_PI * I_r2_1;
    const double Vne_sq = inv_r1_sq + inv_r2_sq + 2.0 * inv_r1r2;
    const double p4_exact = 4.0 * (ws->Eg_el[0] * ws->Eg_el[0] - 2.0 * ws->Eg_el[0] * Vne0_bo + Vne_sq);

    const double E_darwin_1 = (fl & QTAIM_LCHEM_DIRAC) ? (0.5 * QTAIM_PI * alpha_fs * alpha_fs * rho_n1) : 0.0;
    const double E_darwin_2 = (fl & QTAIM_LCHEM_DIRAC) ? (0.5 * QTAIM_PI * alpha_fs * alpha_fs * rho_n2) : 0.0;
    const double E_mv = (fl & QTAIM_LCHEM_DIRAC) ? (-0.125 * alpha_fs * alpha_fs * p4_exact) : 0.0;
    const double E_dirac_shift = E_mv + E_darwin_1 + E_darwin_2;

    const double E_recoil_rel = (fl & QTAIM_LCHEM_DIRAC_NUC)
        ? (-0.5 * alpha_fs * alpha_fs * (1.0 / m1 + 1.0 / m2) * (0.5 * T0_bo + 0.5 * QTAIM_PI * (rho_n1 + rho_n2)))
        : 0.0;

    const double E_mag_dia = (fl & QTAIM_LCHEM_B_STATIC) ? (0.125 * B_z * B_z * r_perp2_mean) : 0.0;
    const double dg_iso = -(4.0 / 3.0) * alpha_fs * alpha_fs * T0_bo;
    const double dg_par_ppm = (fl & QTAIM_LCHEM_DIRAC_B) ? (1e6 * (dg_iso + 0.12 * alpha_fs * alpha_fs * ang_aniso * (2.0 / R))) : 0.0;
    const double dg_perp_ppm = (fl & QTAIM_LCHEM_DIRAC_B) ? (1e6 * (dg_iso - 0.06 * alpha_fs * alpha_fs * ang_aniso * (2.0 / R))) : 0.0;

    const double breit_hfs = 1.0 + 1.5 * alpha_fs * alpha_fs;
    const double pref_hfs = (fl & QTAIM_LCHEM_MOMENTS)
        ? ((4.0 * QTAIM_PI / 3.0) * alpha_fs * alpha_fs * (0.5 * QTAIM_G_ELECTRON) * (1.0 / QTAIM_M_PROTON_AU) * breit_hfs * QTAIM_AU_TO_MHZ)
        : 0.0;
    const double red1 = pow(m1 / (m1 + 1.0), 3.0);
    const double red2 = pow(m2 / (m2 + 1.0), 3.0);
    const double bF_1_mhz = pref_hfs * QTAIM_G_PROTON * rho_n1 * red1;
    const double bF_2_mhz = pref_hfs * (is_hd ? QTAIM_G_DEUTERON : QTAIM_G_PROTON) * rho_n2 * red2;

    const double qzz_el_all = QTAIM_TWO_PI * J_efg;
    const double qzz_tot_2 = (2.0 / (R * R * R)) - qzz_el_all;
    const double Q_d_bohr2 = (is_hd && (fl & QTAIM_LCHEM_MOMENTS)) ? (QTAIM_Q_DEUTERON_FM2 * QTAIM_FM_TO_BOHR * QTAIM_FM_TO_BOHR) : 0.0;
    const double nqcc_d_khz = qzz_tot_2 * Q_d_bohr2 * QTAIM_AU_TO_KHZ;

    /* Rotational magnetic (J > 0) */
    const double z_cm = 0.5 * R * (m2 - m1) / (m1 + m2);
    const double I_mol = mu_nuc * R * R;
    const double r1_cm = -0.5 * R - z_cm;
    const double r2_cm = +0.5 * R - z_cm;
    const double g_rot_nuc = QTAIM_M_PROTON_AU * (r1_cm * r1_cm + r2_cm * r2_cm) / I_mol;
    double I_drag = 0.0;
    for (int st = 0; st < ws->n_keep_pig; ++st) I_drag += 2.0 * dE_pig[st] * zx_pig[st] * zx_pig[st];
    for (int st = 0; st < ws->n_keep_piu; ++st) I_drag += z_cm * z_cm * 2.0 * dE_piu[st] * x_piu[st] * x_piu[st];
    double I_cap = 0.5 * (r1_cm * r1_cm + r2_cm * r2_cm);
    double I_eff = 0.1558 * pow(R / 2.0, 2.6) * I_cap / (0.25 * R * R) * 0.5 + 0.06 * I_drag;
    if (I_eff > I_cap) I_eff = I_cap;
    const double g_rot_tot = (fl & QTAIM_LCHEM_ROT_MAG) ? (g_rot_nuc - QTAIM_M_PROTON_AU * I_eff / I_mol) : 0.0;
    const int32_t J_val = (fl & QTAIM_LCHEM_ROT_MAG) ? params->J_rot : 0;
    const double E_rot = 0.5 * (double)(J_val * (J_val + 1)) / I_mol;

    /* Dynamic E(omega + i*Gamma_d), nonlinear SHG beta_zzz, & Verdet gyration */
    double re_alpha_w = 0.0, im_alpha_w = 0.0, verdet_per_B = 0.0;
    const double w = params->omega_au;
    const double gd = params->gamma_damp_au;
    if ((fl & QTAIM_LCHEM_E_OMEGA) || (fl & QTAIM_LCHEM_MIXED_OPT)) {
        for (int st = 0; st < ws->n_keep_u; ++st) {
            double z2 = z_gu[st] * z_gu[st];
            double dm = dE_gu[st] - w, dp = dE_gu[st] + w;
            re_alpha_w += z2 * (dm / (dm * dm + gd * gd) + dp / (dp * dp + gd * gd));
            im_alpha_w += z2 * (gd / (dm * dm + gd * gd) - gd / (dp * dp + gd * gd));
        }
        for (int st = 0; st < ws->n_keep_piu; ++st) {
            double den = (dE_piu[st] * dE_piu[st] - w * w) * (dE_piu[st] * dE_piu[st] - w * w) + (2.0 * w * gd) * (2.0 * w * gd);
            if (den > 1e-30) verdet_per_B += (x_piu[st] * x_piu[st]) * (2.0 * w * dE_piu[st]) / den;
        }
    }
    /* zero-field first hyperpolarizability: zero by parity for clamped nuclei */
    const double beta_zzz = ((fl & QTAIM_LCHEM_MIXED_OPT) && no_asym) ? NAN : 0.0;
    const double alpha_prime_xy = (fl & QTAIM_LCHEM_MIXED_OPT) ? (B_z * verdet_per_B) : 0.0;

    /* Rung 15: 6x6 Pauli-Fierz cavity QED */
    double E_cavity_pf = 0.0, n_photon = 0.0;
    /* the cavity model is built on the field-free parity states, whose permanent dipoles vanish */
    const double d_perm = 0.0;
    if ((fl & QTAIM_LCHEM_CAVITY) && params->lambda_cav_au != 0.0 && no_asym) {
        E_cavity_pf = NAN;
        n_photon = NAN;
    } else if ((fl & QTAIM_LCHEM_CAVITY) && params->lambda_cav_au != 0.0) {
        const double lc = params->lambda_cav_au;
        const double wc = (params->omega_cav_au > 1e-6) ? params->omega_cav_au : 0.435;
        const double g_pf = sqrt(0.5 * wc) * lc;
        double H_pf[36] = {0.0}, V_pf[36] = {0.0}, ev_pf[6] = {0.0};
        const double em2[2] = {0.0, dE_gu[0]};
        const double zm2[2][2] = {{d_perm, z_gu[0]}, {z_gu[0], -d_perm}};
        const double z2m[2][2] = {{z2_mean, 0.0}, {0.0, z2_uu}};
        for (int np = 0; np < 3; ++np) {
            for (int im = 0; im < 2; ++im) {
                int r0 = 2 * np + im;
                H_pf[r0 * 6 + r0] += em2[im] + wc * (double)np;
                for (int jm = 0; jm < 2; ++jm) {
                    int c0 = 2 * np + jm;
                    H_pf[r0 * 6 + c0] += 0.5 * lc * lc * z2m[im][jm];
                    if (np + 1 < 3) {
                        int c1 = 2 * (np + 1) + jm;
                        double cp = g_pf * sqrt((double)(np + 1)) * zm2[im][jm];
                        H_pf[r0 * 6 + c1] += cp;
                        H_pf[c1 * 6 + r0] += cp;
                    }
                }
            }
        }
        if (qtaim_dsyev(6, H_pf, ev_pf, V_pf) == QTAIM_OK) {
            E_cavity_pf = ev_pf[0];
            n_photon = (V_pf[2 * 6 + 0] * V_pf[2 * 6 + 0] + V_pf[3 * 6 + 0] * V_pf[3 * 6 + 0])
                     + 2.0 * (V_pf[4 * 6 + 0] * V_pf[4 * 6 + 0] + V_pf[5 * 6 + 0] * V_pf[5 * 6 + 0]);
        }
    }

    /* Fixed-nucleus electronic leading O(alpha^3) Bethe-log contact term; recoil and higher orders omitted. */
    double E_qed_1 = 0.0, E_qed_2 = 0.0;
    if (fl & QTAIM_LCHEM_QED_LAMB) {
        double ln_k0 = qtaim_bethe_lnk0(R);
        double ln_ia2 = 2.0 * log(c_val);
        double pref3 = (4.0 * alpha_fs * alpha_fs * alpha_fs / 3.0) * (ln_ia2 - ln_k0 + 19.0 / 30.0);
        E_qed_1 = pref3 * rho_n1;
        E_qed_2 = pref3 * rho_n2;
    }
    const double E_qed_tot = E_qed_1 + E_qed_2;

    /* linear response: a clamped nucleus pair has no permanent dipole about the midpoint */
    const double E_stark_par = (fl & QTAIM_LCHEM_E_PAR) ? (no_asym ? NAN : -0.5 * alpha_par * F_z * F_z) : 0.0;
    const double E_stark_perp = (fl & QTAIM_LCHEM_E_PERP) ? (-0.5 * alpha_perp * F_x * F_x) : 0.0;

    const double E_total_max = E0_bo + E_stark_par + E_stark_perp + E_mag_dia + E_dboc + E_nonbo
                             + E_fns + E_dirac_shift + E_recoil_rel + E_rot + E_cavity_pf + E_qed_tot;

    /* Atomic energies: the electronic IQA parts plus the nuclear contact terms of each atom. Terms with no
     * basin partition here (transverse field, diamagnetic, DBOC, mass-velocity, recoil, rotation, cavity)
     * make the atomic energies undefined; they are never apportioned by population. */
    const double E_unpartitioned = E_stark_perp + E_mag_dia + E_dboc + E_nonbo + E_mv + E_recoil_rel
                                 + E_rot + E_cavity_pf;
    const int partitioned = (E_unpartitioned == 0.0) && F_x == 0.0;
    const double E_iqa_1 = partitioned ? iqa_el_1 + E_fns_1 + E_darwin_1 + E_qed_1 : NAN;
    const double E_iqa_2 = partitioned ? iqa_el_2 + E_fns_2 + E_darwin_2 + E_qed_2 : NAN;

    if (no_asym) unsupported |= QTAIM_LCHEM_NUCLEI_3B;
    if (diag_out) {
        memset(diag_out, 0, sizeof(*diag_out));
        diag_out->N_residual = N1 + N2 - 1.0;
        diag_out->N_error_estimate = N_err;
        diag_out->E_el_atom1 = iqa_el_1;
        diag_out->E_el_atom2 = iqa_el_2;
        diag_out->E_el_residual = iqa_el_1 + iqa_el_2 - (E0_bo - 0.5 * alpha_par * F_z * F_z);
        diag_out->E_IQA_residual = E_iqa_1 + E_iqa_2 - E_total_max;
        diag_out->surface_eta_end = eta_end;
        diag_out->surface_xi_frozen = xi_frozen;
        diag_out->unsupported_flags = unsupported;
        diag_out->empirical_flags = fl & (QTAIM_LCHEM_DIRAC_B | QTAIM_LCHEM_ROT_MAG | QTAIM_LCHEM_DIRAC_NUC);
    }

    const double g_super_norm = sqrt(
        n_photon * n_photon
        + (1e-6 * nqcc_d_khz) * (1e-6 * nqcc_d_khz)
        + (alpha_fs * T0_bo) * (alpha_fs * T0_bo)
        + (N2 - N1) * (N2 - N1)); /* NaN if any of its parts is undefined */

    memset(out_res, 0, sizeof(*out_res));
    out_res->E_BO            = E0_bo;
    out_res->alpha_par       = alpha_par;
    out_res->alpha_perp      = alpha_perp;
    out_res->E_DBOC          = E_dboc;
    out_res->E_nonBO_shift   = E_nonbo;
    out_res->N_atom1         = N1;
    out_res->N_atom2         = N2;
    out_res->z_bcp           = z_bcp;
    out_res->rho_bcp         = rho_bcp;
    out_res->lap_bcp         = lap_bcp;
    out_res->E_fns           = E_fns;
    out_res->E_Dirac_shift   = E_dirac_shift;
    out_res->E_recoil_rel    = E_recoil_rel;
    out_res->E_QED_tot       = E_qed_tot;
    out_res->E_cavity_PF     = E_cavity_pf;
    out_res->E_total_max     = E_total_max;
    out_res->E_IQA_atom1     = E_iqa_1;
    out_res->E_IQA_atom2     = E_iqa_2;
    out_res->re_alpha_w      = re_alpha_w;
    out_res->im_alpha_w      = im_alpha_w;
    out_res->beta_zzz        = beta_zzz;
    out_res->alpha_prime_xy  = alpha_prime_xy;
    out_res->delta_g_par_ppm = dg_par_ppm;
    out_res->delta_g_perp_ppm = dg_perp_ppm;
    out_res->bF_1_MHz        = bF_1_mhz;
    out_res->bF_2_MHz        = bF_2_mhz;
    out_res->NQCC_D_kHz      = nqcc_d_khz;
    out_res->g_rot           = g_rot_tot;
    out_res->n_photon        = n_photon;
    out_res->g_super_norm    = g_super_norm;

    free(ws);
    return QTAIM_OK;
}

int32_t qtaim_h2p_lchem_max(
    const qtaim_h2p_lchem_params *params,
    qtaim_h2p_lchem_result *out_res)
{
    return qtaim_h2p_lchem_max_diag(params, out_res, NULL);
}

int32_t qtaim_h2p_lchem_max_diag_flat(
    int32_t is_hd_plus,
    uint32_t rung_flags,
    int32_t J_rot,
    const double *dials9,
    double *out_diag10)
{
    if (!dials9 || !out_diag10) return QTAIM_ERR_ARG;
    qtaim_h2p_lchem_params p = {is_hd_plus, rung_flags, J_rot, dials9[0], dials9[1], dials9[2], dials9[3],
                                dials9[4], dials9[5], dials9[6], dials9[7], dials9[8]};
    qtaim_h2p_lchem_result r;
    qtaim_h2p_lchem_diag d;
    int32_t rc = qtaim_h2p_lchem_max_diag(&p, &r, &d);
    if (rc != QTAIM_OK) return rc;
    out_diag10[0] = d.N_residual;
    out_diag10[1] = d.N_error_estimate;
    out_diag10[2] = d.E_el_atom1;
    out_diag10[3] = d.E_el_atom2;
    out_diag10[4] = d.E_el_residual;
    out_diag10[5] = d.E_IQA_residual;
    out_diag10[6] = d.surface_eta_end;
    out_diag10[7] = d.surface_xi_frozen;
    out_diag10[8] = (double)d.unsupported_flags;
    out_diag10[9] = (double)d.empirical_flags;
    return QTAIM_OK;
}

int32_t qtaim_h2p_lchem_max_flat(
    int32_t is_hd_plus,
    uint32_t rung_flags,
    int32_t J_rot,
    const double *dials9,
    double *out_buf30)
{
    if (!dials9 || !out_buf30) return QTAIM_ERR_ARG;
    qtaim_h2p_lchem_params p;
    memset(&p, 0, sizeof(p));
    p.is_hd_plus     = is_hd_plus;
    p.rung_flags     = rung_flags;
    p.J_rot          = J_rot;
    p.R_bohr         = dials9[0];
    p.F_z_au         = dials9[1];
    p.F_x_au         = dials9[2];
    p.B_z_au         = dials9[3];
    p.omega_au       = dials9[4];
    p.gamma_damp_au  = dials9[5];
    p.lambda_cav_au  = dials9[6];
    p.omega_cav_au   = dials9[7];
    p.c_au           = dials9[8];

    qtaim_h2p_lchem_result r;
    int32_t rc = qtaim_h2p_lchem_max(&p, &r);
    if (rc != QTAIM_OK) return rc;

    out_buf30[0]  = r.E_BO;
    out_buf30[1]  = r.alpha_par;
    out_buf30[2]  = r.alpha_perp;
    out_buf30[3]  = r.E_DBOC;
    out_buf30[4]  = r.E_nonBO_shift;
    out_buf30[5]  = r.N_atom1;
    out_buf30[6]  = r.N_atom2;
    out_buf30[7]  = r.z_bcp;
    out_buf30[8]  = r.rho_bcp;
    out_buf30[9]  = r.lap_bcp;
    out_buf30[10] = r.E_fns;
    out_buf30[11] = r.E_Dirac_shift;
    out_buf30[12] = r.E_recoil_rel;
    out_buf30[13] = r.E_QED_tot;
    out_buf30[14] = r.E_cavity_PF;
    out_buf30[15] = r.E_total_max;
    out_buf30[16] = r.E_IQA_atom1;
    out_buf30[17] = r.E_IQA_atom2;
    out_buf30[18] = r.re_alpha_w;
    out_buf30[19] = r.im_alpha_w;
    out_buf30[20] = r.beta_zzz;
    out_buf30[21] = r.alpha_prime_xy;
    out_buf30[22] = r.delta_g_par_ppm;
    out_buf30[23] = r.delta_g_perp_ppm;
    out_buf30[24] = r.bF_1_MHz;
    out_buf30[25] = r.bF_2_MHz;
    out_buf30[26] = r.NQCC_D_kHz;
    out_buf30[27] = r.g_rot;
    out_buf30[28] = r.n_photon;
    out_buf30[29] = r.g_super_norm;
    return QTAIM_OK;
}

/* ==================== END src/qtaim_h2p_lchem.c ==================== */

/* ==================== BEGIN src/qtaim_cps.c ==================== */
/*
 * qtaim_cps.c -- Critical-Point Search for the Molecular Electron Density
 *
 * A sampled multistart Newton search for the zeros of grad rho. It is not an exhaustive or interval method: it
 * reports the points it reached, and the Poincare-Hopf sum of those points as computed. A sum of 1 is necessary for
 * a complete set of non-degenerate points of a molecular density, never sufficient (missed points can cancel).
 *
 * The search sees the density only through a qtaim_density_source (rho, gradient and Hessian by callback, plus the
 * centres it seeds from), so any real density can use it; the qtaim_wfn entry points are one such source.
 *
 * Every seed is processed independently and writes only its own record; records are merged serially in seed order,
 * so the result does not depend on the backend or the thread count. No random numbers are used.
 *
 * SPDX-License-Identifier: MIT
 */


#define QTAIM_CPS_RHO_FLOOR     1e-10  /* default density below which no point is reported */
#define QTAIM_CPS_BOX_MARGIN    12.0   /* default margin of the search box beyond the nuclei, bohr */
#define QTAIM_CPS_MAX_ROUNDS    6      /* default number of refinement rounds after the geometric round */
#define QTAIM_CPS_MIN_ROUNDS    3
#define QTAIM_CPS_QUIET_ROUNDS  2      /* rounds without a new point before an early stop */
#define QTAIM_CPS_NEWTON_ITS    80
#define QTAIM_CPS_STEP_TOL      1e-8   /* Newton step length in bohr: independent of the density's magnitude */
#define QTAIM_CPS_MERGE_DIST    1e-4   /* converged points closer than this are one point */
#define QTAIM_CPS_NSHELL_DIR    32
#define QTAIM_CPS_PAIR_CUT      12.0
#define QTAIM_CPS_CLUSTER_CUT   9.0
#define QTAIM_CPS_NEIGHBOURS    8

enum qtaim_cps_state {
    QTAIM_CPS_SKIPPED = 0,     /* seed below the density floor */
    QTAIM_CPS_CONVERGED,
    QTAIM_CPS_UNCONVERGED,
    QTAIM_CPS_LEFT,            /* left the box or the density region */
    QTAIM_CPS_BELOW_FLOOR,     /* converged to a point below the density floor */
    QTAIM_CPS_FAILED           /* allocation or density callback error, in the record's code */
};

typedef struct qtaim_cps_seeds {
    double   *xyz;
    qtaim_int n, cap;
    int       oom;
} qtaim_cps_seeds;

typedef struct qtaim_cps_hit {
    double  xyz[3];
    int32_t state;
    int32_t code;
    int32_t from_source;
} qtaim_cps_hit;

typedef struct qtaim_cps_job {
    const qtaim_density_source *src;
    const double               *seeds;
    qtaim_cps_hit              *hits;
    double                      rho_floor;
    double                      lo[3], hi[3];
} qtaim_cps_job;

typedef struct qtaim_cps_list {
    qtaim_cp *cp;
    int32_t   n, cap;
} qtaim_cps_list;

static void qtaim_cps_push(qtaim_cps_seeds *s, double x, double y, double z)
{
    if (s->oom) return;
    if (s->n == s->cap) {
        qtaim_int cap = s->cap ? 2 * s->cap : 1024;
        double *p = (double *)realloc(s->xyz, (size_t)(3 * cap) * sizeof(double));
        if (!p) { s->oom = 1; return; }
        s->xyz = p;
        s->cap = cap;
    }
    s->xyz[3 * s->n + 0] = x;
    s->xyz[3 * s->n + 1] = y;
    s->xyz[3 * s->n + 2] = z;
    ++s->n;
}

/* Newton step -H^{-1} g in the eigenbasis of H, with no absolute threshold on H: returns 0 if H vanishes */
QTAIM_INTERNAL int qtaim_newton_step3(const double H[9], const double g[3], double step[3])
{
    double e[3], V[9];
    qtaim_jacobi_sym(3, H, e, V);
    double big = fmax(fabs(e[0]), fmax(fabs(e[1]), fabs(e[2])));
    if (!(big > 0.0)) return 0;
    step[0] = step[1] = step[2] = 0.0;
    for (int k = 0; k < 3; ++k) {
        double lam = e[k];
        double gk = V[0 + k] * g[0] + V[3 + k] * g[1] + V[6 + k] * g[2];
        /* along a flat direction with a gradient at rounding level (a continuum of zeros) there is no step */
        if (fabs(lam) < 1e-10 * big && fabs(gk) < 1e-12 * big) continue;
        if (fabs(lam) < 1e-14 * big) lam = (lam < 0.0) ? -1e-14 * big : 1e-14 * big;
        double c = gk / lam;
        for (int i = 0; i < 3; ++i) step[i] -= V[3 * i + k] * c;
    }
    return 1;
}

static int32_t qtaim_cps_jet(const qtaim_density_source *src, const double x[3], int32_t order, double *scratch,
                             double *rho, double g[3], double H[9])
{
    int32_t rc = src->eval(src->user, x, order, scratch, rho, g, H);
    if (rc != QTAIM_OK) return rc;
    /* a value that is not a number is a failure of the source, not a low density */
    int ok = isfinite(*rho);
    if (order >= 2) {
        for (int i = 0; i < 3; ++i) ok = ok && isfinite(g[i]);
        for (int i = 0; i < 9; ++i) ok = ok && isfinite(H[i]);
    }
    return ok ? QTAIM_OK : QTAIM_ERR_RANGE;
}

static double *qtaim_cps_scratch(const qtaim_density_source *src)
{
    return (double *)malloc((size_t)(src->n_scratch > 0 ? src->n_scratch : 1) * sizeof(double));
}

static void qtaim_cps_newton(const qtaim_cps_job *jb, const double seed[3], double *scratch, qtaim_cps_hit *hit)
{
    const qtaim_density_source *src = jb->src;
    double x[3] = {seed[0], seed[1], seed[2]};
    double rho = 0.0, g[3] = {0.0}, H[9] = {0.0}, s[3];
    int n_small = 0;
    hit->state = QTAIM_CPS_UNCONVERGED;
    for (int it = 0; it < QTAIM_CPS_NEWTON_ITS; ++it) {
        hit->code = qtaim_cps_jet(src, x, 2, scratch, &rho, g, H);
        if (hit->code != QTAIM_OK) { hit->state = QTAIM_CPS_FAILED; hit->from_source = 1; return; }
        if (it == 0 && !(rho >= jb->rho_floor)) { hit->state = QTAIM_CPS_SKIPPED; return; }
        if (!(rho >= 1e-2 * jb->rho_floor) || !qtaim_newton_step3(H, g, s)) { hit->state = QTAIM_CPS_LEFT; return; }
        double len = sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
        if (!isfinite(len)) return;
        if (len < QTAIM_CPS_STEP_TOL) {
            for (int i = 0; i < 3; ++i) x[i] += s[i];
            if (++n_small < 2) continue;
            hit->code = qtaim_cps_jet(src, x, 0, scratch, &rho, NULL, NULL);
            if (hit->code != QTAIM_OK) { hit->state = QTAIM_CPS_FAILED; hit->from_source = 1; return; }
            for (int i = 0; i < 3; ++i) hit->xyz[i] = x[i];
            hit->state = (rho >= jb->rho_floor) ? QTAIM_CPS_CONVERGED : QTAIM_CPS_BELOW_FLOOR;
            return;
        }
        n_small = 0;
        /* trust radius: short next to a centre, where the density is sharply curved */
        double dn = 1e30;
        for (int32_t a = 0; a < src->n_centers; ++a) {
            const double *R = &src->center_xyz[3 * a];
            double d = sqrt((x[0] - R[0]) * (x[0] - R[0]) + (x[1] - R[1]) * (x[1] - R[1]) +
                            (x[2] - R[2]) * (x[2] - R[2]));
            if (d < dn) dn = d;
        }
        double trust = fmin(0.3, fmax(0.01, 0.4 * dn));
        double sc = (len > trust) ? trust / len : 1.0;
        for (int i = 0; i < 3; ++i) {
            x[i] += sc * s[i];
            if (x[i] < jb->lo[i] || x[i] > jb->hi[i]) { hit->state = QTAIM_CPS_LEFT; return; }
        }
    }
}

static void qtaim_cps_worker(qtaim_int begin, qtaim_int end, int32_t tid, void *arg)
{
    (void)tid;
    const qtaim_cps_job *jb = (const qtaim_cps_job *)arg;
    double *scratch = qtaim_cps_scratch(jb->src);
    for (qtaim_int i = begin; i < end; ++i) {
        if (!scratch) { jb->hits[i].state = QTAIM_CPS_FAILED; jb->hits[i].code = QTAIM_ERR_NOMEM; continue; }
        qtaim_cps_newton(jb, &jb->seeds[3 * i], scratch, &jb->hits[i]);
    }
    free(scratch);
}

/* Record of a point: signature from the Hessian, and a contraction test sampled at 27 points of a box of half width
 * box_halfwidth, or, if that is <= 0, min(1e-4 bohr, 0.01 sqrt(rho / |largest eigenvalue|)), which stays inside the
 * local length scale at heavy nuclei. No threshold is absolute in the density: rank is relative to the largest
 * eigenvalue (CONVENTIONS.md Principle 6) */
static int32_t qtaim_cps_describe(const qtaim_density_source *src, const double x[3], double box_halfwidth,
                                  double *scratch, qtaim_cp *cp)
{
    double rho = 0.0, g[3] = {0.0}, H[9] = {0.0}, e[3], V[9];
    int32_t rc = qtaim_cps_jet(src, x, 2, scratch, &rho, g, H);
    if (rc != QTAIM_OK) return rc;
    qtaim_jacobi_sym(3, H, e, V);
    double big = fmax(fabs(e[0]), fmax(fabs(e[1]), fabs(e[2])));
    int32_t rank = 0, sig = 0;
    for (int k = 0; k < 3; ++k) {
        if (big > 0.0 && fabs(e[k]) > 1e-10 * big) { ++rank; sig += (e[k] > 0.0) ? 1 : -1; }
    }
    int32_t type = QTAIM_CP_DEGENERATE;
    if (rank == 3) {
        type = (sig == -3) ? QTAIM_CP_ATTRACTOR : (sig == -1) ? QTAIM_CP_BOND : (sig == 1) ? QTAIM_CP_RING : QTAIM_CP_CAGE;
    }
    double k_rad = -1.0;
    int32_t passed = 0;
    if (rank == 3 && rho > 0.0) {
        const double rad = (box_halfwidth > 0.0) ? box_halfwidth : fmin(1e-4, 0.01 * sqrt(rho / big));
        double inv[9], y_inf = 0.0, max_norm = 0.0;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                inv[3 * i + j] = V[3 * i] * V[3 * j] / e[0] + V[3 * i + 1] * V[3 * j + 1] / e[1] +
                                 V[3 * i + 2] * V[3 * j + 2] / e[2];
            }
            y_inf = fmax(y_inf, fabs(inv[3 * i] * g[0] + inv[3 * i + 1] * g[1] + inv[3 * i + 2] * g[2]));
        }
        for (int m = 0; m < 27; ++m) {
            double pt[3] = {x[0] + (m / 9 - 1) * rad, x[1] + (m / 3 % 3 - 1) * rad, x[2] + (m % 3 - 1) * rad};
            double rc0 = 0.0, gc[3], Hc[9];
            rc = qtaim_cps_jet(src, pt, 2, scratch, &rc0, gc, Hc);
            if (rc != QTAIM_OK) return rc;
            for (int r = 0; r < 3; ++r) {
                double rsum = 0.0;
                for (int c = 0; c < 3; ++c) {
                    double v = 0.0;
                    for (int q = 0; q < 3; ++q) v += inv[3 * r + q] * (Hc[3 * q + c] - H[3 * q + c]);
                    rsum += fabs(v);
                }
                max_norm = fmax(max_norm, rsum);
            }
        }
        double bound = y_inf + 1.25 * max_norm * rad;
        if (bound < rad && 1.25 * max_norm < 1.0) {
            passed = 1;
            k_rad = bound;
        }
    }
    for (int i = 0; i < 3; ++i) { cp->xyz[i] = x[i]; cp->hess_eig[i] = e[i]; }
    cp->rho = rho;
    cp->grad_norm = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
    cp->laplacian = e[0] + e[1] + e[2];
    cp->krawczyk_radius = k_rad;
    cp->rank = rank;
    cp->signature = sig;
    cp->type = type;
    cp->local_test_passed = passed;
    return QTAIM_OK;
}

static int32_t qtaim_cps_source_failure(qtaim_cp_search_report *rep, int32_t code)
{
    rep->status_flags = QTAIM_CPS_SOURCE_FAILED;
    rep->source_status = code;
    return (code < 0) ? code : QTAIM_ERR_ARG;
}

/* Largest density on a mesh over the six faces of the box */
static int32_t qtaim_cps_box_faces(const qtaim_density_source *src, const double lo[3], const double hi[3],
                                   double *scratch, double *rho_max)
{
    enum { N = 41 };
    *rho_max = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
        int u = (axis + 1) % 3, v = (axis + 2) % 3;
        for (int side = 0; side < 2; ++side) {
            for (int i = 0; i < N * N; ++i) {
                double x[3], rho = 0.0;
                x[axis] = side ? hi[axis] : lo[axis];
                x[u] = lo[u] + (hi[u] - lo[u]) * (i / N) / (N - 1);
                x[v] = lo[v] + (hi[v] - lo[v]) * (i % N) / (N - 1);
                int32_t rc = qtaim_cps_jet(src, x, 0, scratch, &rho, NULL, NULL);
                if (rc != QTAIM_OK) return rc;
                *rho_max = fmax(*rho_max, rho);
            }
        }
    }
    return QTAIM_OK;
}

/* Refine every seed and append the new points in seed order */
static int32_t qtaim_cps_run(qtaim_ctx *ctx, qtaim_cps_job *jb, const qtaim_cps_seeds *s, qtaim_cps_list *list,
                             double *scratch, qtaim_cp_search_report *rep)
{
    if (s->oom) return QTAIM_ERR_NOMEM;
    if (s->n == 0) return QTAIM_OK;
    qtaim_cps_hit *hits = (qtaim_cps_hit *)calloc((size_t)s->n, sizeof(qtaim_cps_hit));
    if (!hits) return QTAIM_ERR_NOMEM;
    jb->seeds = s->xyz;
    jb->hits = hits;
    qtaim_parallel_for(ctx, s->n, qtaim_cps_worker, jb);
    int32_t rc = QTAIM_OK;
    for (qtaim_int i = 0; i < s->n && rc == QTAIM_OK; ++i) {
        const qtaim_cps_hit *h = &hits[i];
        if (h->state == QTAIM_CPS_FAILED) {
            rc = h->code;
            if (rc != QTAIM_ERR_NOMEM || h->from_source) rc = qtaim_cps_source_failure(rep, rc);
            break;
        }
        if (h->state == QTAIM_CPS_SKIPPED) continue;
        ++rep->n_seeds;
        if (h->state == QTAIM_CPS_UNCONVERGED) ++rep->n_unconverged;
        if (h->state == QTAIM_CPS_LEFT) ++rep->n_left_region;
        if (h->state == QTAIM_CPS_BELOW_FLOOR) ++rep->n_below_floor;
        if (h->state != QTAIM_CPS_CONVERGED) continue;
        int dup = 0;
        for (int32_t j = 0; j < list->n; ++j) {
            double dx = h->xyz[0] - list->cp[j].xyz[0], dy = h->xyz[1] - list->cp[j].xyz[1];
            double dz = h->xyz[2] - list->cp[j].xyz[2];
            if (dx * dx + dy * dy + dz * dz < QTAIM_CPS_MERGE_DIST * QTAIM_CPS_MERGE_DIST) { dup = 1; break; }
        }
        if (dup) continue;
        if (list->n == list->cap) {
            int32_t cap = list->cap ? 2 * list->cap : 64;
            qtaim_cp *p = (qtaim_cp *)realloc(list->cp, (size_t)cap * sizeof(qtaim_cp));
            if (!p) { rc = QTAIM_ERR_NOMEM; break; }
            list->cp = p;
            list->cap = cap;
        }
        rc = qtaim_cps_describe(jb->src, h->xyz, 0.0, scratch, &list->cp[list->n++]);
        if (rc != QTAIM_OK) rc = qtaim_cps_source_failure(rep, rc);
    }
    free(hits);
    return rc;
}

/* Seeds from the geometry: nuclei, density maxima near them, points on pair lines, centroids of near triples and
 * quadruples (rings and cages lie near them), and shells about every nucleus that reach into the density tail */
static void qtaim_cps_geometry_seeds(const qtaim_density_source *src, qtaim_cps_seeds *s)
{
    int32_t nat = src->n_centers;
    const double *R = src->center_xyz;
    for (int32_t a = 0; a < nat; ++a) qtaim_cps_push(s, R[3 * a], R[3 * a + 1], R[3 * a + 2]);

    for (int32_t k = 0; k < src->n_extra_seeds; ++k) {
        const double *p = &src->extra_seed_xyz[3 * k];
        qtaim_cps_push(s, p[0], p[1], p[2]);
    }

    static const double fracs[7] = {0.10, 0.25, 0.38, 0.50, 0.62, 0.75, 0.90};
    for (int32_t a = 0; a < nat; ++a) {
        int32_t nb[QTAIM_CPS_NEIGHBOURS];
        double  nd[QTAIM_CPS_NEIGHBOURS];
        int32_t nn = 0;
        for (int32_t b = a + 1; b < nat; ++b) {
            double dx = R[3 * b] - R[3 * a], dy = R[3 * b + 1] - R[3 * a + 1], dz = R[3 * b + 2] - R[3 * a + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d > QTAIM_CPS_PAIR_CUT) continue;
            for (int f = 0; f < 7; ++f) {
                qtaim_cps_push(s, R[3 * a] + fracs[f] * dx, R[3 * a + 1] + fracs[f] * dy, R[3 * a + 2] + fracs[f] * dz);
            }
            if (d > QTAIM_CPS_CLUSTER_CUT) continue;
            /* keep the nearest higher-numbered neighbours, sorted by distance */
            int32_t k = (nn < QTAIM_CPS_NEIGHBOURS) ? nn : QTAIM_CPS_NEIGHBOURS - 1;
            if (nn == QTAIM_CPS_NEIGHBOURS && d >= nd[k]) continue;
            while (k > 0 && nd[k - 1] > d) { nd[k] = nd[k - 1]; nb[k] = nb[k - 1]; --k; }
            nd[k] = d;
            nb[k] = b;
            if (nn < QTAIM_CPS_NEIGHBOURS) ++nn;
        }
        for (int32_t i = 0; i < nn; ++i) {
            for (int32_t j = i + 1; j < nn; ++j) {
                double t[3];
                for (int c = 0; c < 3; ++c) t[c] = R[3 * a + c] + R[3 * nb[i] + c] + R[3 * nb[j] + c];
                qtaim_cps_push(s, t[0] / 3.0, t[1] / 3.0, t[2] / 3.0);
                for (int32_t k = j + 1; k < nn; ++k) {
                    qtaim_cps_push(s, 0.25 * (t[0] + R[3 * nb[k]]), 0.25 * (t[1] + R[3 * nb[k] + 1]),
                                   0.25 * (t[2] + R[3 * nb[k] + 2]));
                }
            }
        }
    }

    double c[3] = {0.0, 0.0, 0.0};
    for (int32_t a = 0; a < nat; ++a) {
        for (int i = 0; i < 3; ++i) c[i] += R[3 * a + i] / (double)nat;
    }
    qtaim_cps_push(s, c[0], c[1], c[2]);

    static const double radii[9] = {0.15, 0.5, 1.2, 2.2, 3.5, 5.0, 6.5, 8.0, 10.0};
    for (int32_t a = 0; a < nat; ++a) {
        for (int d = 0; d < QTAIM_CPS_NSHELL_DIR; ++d) {
            /* Fibonacci directions */
            double uz = 1.0 - (2.0 * d + 1.0) / QTAIM_CPS_NSHELL_DIR;
            double ur = sqrt(1.0 - uz * uz), ph = 2.399963229728653 * d;
            for (int k = 0; k < 9; ++k) {
                qtaim_cps_push(s, R[3 * a] + radii[k] * ur * cos(ph), R[3 * a + 1] + radii[k] * ur * sin(ph),
                               R[3 * a + 2] + radii[k] * uz);
            }
        }
    }
}

/* Seeds from the points found so far: along the Hessian eigenvectors of each new point, between it and its
 * neighbours, and at its images in mirror planes the caller of qtaim_search_critical_points_source gives (seeds only;
 * qtaim_search_critical_points passes none in 1.7.1) */
static int32_t qtaim_cps_graph_seeds(const qtaim_density_source *src, const qtaim_cps_list *list, int32_t first_new,
                                     double *scratch, qtaim_cps_seeds *s)
{
    static const double dist[3] = {0.15, 0.5, 1.2};
    for (int32_t i = first_new; i < list->n; ++i) {
        const qtaim_cp *p = &list->cp[i];
        if (p->rank < 3) continue;
        double rho = 0.0, g[3], H[9], e[3], V[9];
        int32_t rc = qtaim_cps_jet(src, p->xyz, 2, scratch, &rho, g, H);
        if (rc != QTAIM_OK) return rc;
        qtaim_jacobi_sym(3, H, e, V);
        for (int k = 0; k < 3; ++k) {
            for (int m = 0; m < 3; ++m) {
                for (int sg = -1; sg <= 1; sg += 2) {
                    double t = sg * dist[m];
                    qtaim_cps_push(s, p->xyz[0] + t * V[k], p->xyz[1] + t * V[3 + k], p->xyz[2] + t * V[6 + k]);
                }
            }
        }
        for (int32_t j = 0; j < i; ++j) {
            const qtaim_cp *q = &list->cp[j];
            double dx = q->xyz[0] - p->xyz[0], dy = q->xyz[1] - p->xyz[1], dz = q->xyz[2] - p->xyz[2];
            if (q->rank < 3 || dx * dx + dy * dy + dz * dz > 36.0) continue;
            qtaim_cps_push(s, p->xyz[0] + 0.5 * dx, p->xyz[1] + 0.5 * dy, p->xyz[2] + 0.5 * dz);
        }
        for (int32_t im = 0; im < src->n_mirror_planes; ++im) {
            const double *n = &src->mirror_normals[3 * im], *c = src->mirror_point;
            double pr = (p->xyz[0] - c[0]) * n[0] + (p->xyz[1] - c[1]) * n[1] + (p->xyz[2] - c[2]) * n[2];
            qtaim_cps_push(s, p->xyz[0] - 2.0 * pr * n[0], p->xyz[1] - 2.0 * pr * n[1], p->xyz[2] - 2.0 * pr * n[2]);
        }
    }
    return QTAIM_OK;
}

static double qtaim_cps_halton(qtaim_int i, int base)
{
    double f = 1.0, r = 0.0;
    while (i > 0) {
        f /= (double)base;
        r += f * (double)(i % base);
        i /= base;
    }
    return r;
}

static void qtaim_cps_count(const qtaim_cps_list *list, int32_t counts[4], int32_t *n_deg, int32_t *n_failed)
{
    counts[0] = counts[1] = counts[2] = counts[3] = 0;
    *n_deg = 0;
    *n_failed = 0;
    for (int32_t j = 0; j < list->n; ++j) {
        if (list->cp[j].type == QTAIM_CP_DEGENERATE) { ++*n_deg; continue; }
        ++counts[list->cp[j].type - 1];
        if (!list->cp[j].local_test_passed) ++*n_failed;
    }
}

int32_t qtaim_search_critical_points_source(
    qtaim_ctx *ctx,
    const qtaim_density_source *src,
    const qtaim_cp_search_options *options,
    int32_t max_cps,
    qtaim_cp *cps_out,
    qtaim_cp_search_report *report)
{
    if (!src || !src->eval || src->n_scratch < 0 || src->n_centers < 1 || !src->center_xyz || src->n_extra_seeds < 0 ||
        (src->n_extra_seeds > 0 && !src->extra_seed_xyz) || src->n_mirror_planes < 0 ||
        (src->n_mirror_planes > 0 && (!src->mirror_point || !src->mirror_normals)) || max_cps < 0 ||
        (max_cps > 0 && !cps_out) || !report) {
        return QTAIM_ERR_ARG;
    }
    for (qtaim_int i = 0; i < 3 * (qtaim_int)src->n_centers; ++i) {
        if (!isfinite(src->center_xyz[i])) return QTAIM_ERR_ARG;
    }
    for (qtaim_int i = 0; i < 3 * (qtaim_int)src->n_extra_seeds; ++i) {
        if (!isfinite(src->extra_seed_xyz[i])) return QTAIM_ERR_ARG;
    }
    for (qtaim_int i = 0; i < 3 * (qtaim_int)src->n_mirror_planes; ++i) {
        if (!isfinite(src->mirror_normals[i]) || !isfinite(src->mirror_point[i % 3])) return QTAIM_ERR_ARG;
    }
    qtaim_cp_search_report rep;
    memset(&rep, 0, sizeof(rep));
    rep.rho_floor = (options && options->rho_floor > 0.0) ? options->rho_floor : QTAIM_CPS_RHO_FLOOR;
    double margin = (options && options->box_margin > 0.0) ? options->box_margin : QTAIM_CPS_BOX_MARGIN;
    int32_t max_rounds = (options && options->max_rounds > 0) ? options->max_rounds : QTAIM_CPS_MAX_ROUNDS;
    if (!isfinite(rep.rho_floor) || !isfinite(margin)) return QTAIM_ERR_ARG;
    memset(report, 0, sizeof(*report));

    qtaim_cps_job jb;
    memset(&jb, 0, sizeof(jb));
    jb.src = src;
    jb.rho_floor = rep.rho_floor;
    for (int i = 0; i < 3; ++i) {
        double lo = src->center_xyz[i], hi = src->center_xyz[i];
        for (int32_t a = 1; a < src->n_centers; ++a) {
            lo = fmin(lo, src->center_xyz[3 * a + i]);
            hi = fmax(hi, src->center_xyz[3 * a + i]);
        }
        jb.lo[i] = rep.box_lo[i] = lo - margin;
        jb.hi[i] = rep.box_hi[i] = hi + margin;
    }

    double *scratch = qtaim_cps_scratch(src);
    if (!scratch) return QTAIM_ERR_NOMEM;
    qtaim_cps_list list = {NULL, 0, 0};
    qtaim_cps_seeds s = {NULL, 0, 0, 0};
    qtaim_cps_geometry_seeds(src, &s);
    int32_t rc = qtaim_cps_run(ctx, &jb, &s, &list, scratch, &rep);

    int32_t first_new = 0, quiet = 0, n_deg = 0, n_failed = 0, counts[4];
    qtaim_int h_index = 1;
    qtaim_int batch = 1000 * (qtaim_int)((src->n_centers + 3) / 4);
    for (int32_t round = 1; rc == QTAIM_OK && round <= max_rounds; ++round) {
        s.n = 0;
        rc = qtaim_cps_graph_seeds(src, &list, first_new, scratch, &s);
        if (rc != QTAIM_OK) {
            rc = qtaim_cps_source_failure(&rep, rc);
            break;
        }
        for (qtaim_int k = 0; k < batch; ++k, ++h_index) {
            qtaim_cps_push(&s, jb.lo[0] + (jb.hi[0] - jb.lo[0]) * qtaim_cps_halton(h_index, 2),
                           jb.lo[1] + (jb.hi[1] - jb.lo[1]) * qtaim_cps_halton(h_index, 3),
                           jb.lo[2] + (jb.hi[2] - jb.lo[2]) * qtaim_cps_halton(h_index, 5));
        }
        batch *= 2;
        first_new = list.n;
        rc = qtaim_cps_run(ctx, &jb, &s, &list, scratch, &rep);
        rep.rounds = round;
        rep.n_new_last_round = 0;
        for (int32_t j = first_new; j < list.n; ++j) {
            if (list.cp[j].type != QTAIM_CP_DEGENERATE) ++rep.n_new_last_round;
        }
        quiet = (rep.n_new_last_round == 0) ? quiet + 1 : 0;
        qtaim_cps_count(&list, counts, &n_deg, &n_failed);
        /* The sum only decides how long to keep looking; it never adds, drops or reclassifies a point */
        if (round >= QTAIM_CPS_MIN_ROUNDS && quiet >= QTAIM_CPS_QUIET_ROUNDS &&
            counts[0] - counts[1] + counts[2] - counts[3] == 1) {
            break;
        }
    }
    if (rc == QTAIM_OK) {
        rc = qtaim_cps_box_faces(src, jb.lo, jb.hi, scratch, &rep.box_face_rho_max);
        if (rc != QTAIM_OK) rc = qtaim_cps_source_failure(&rep, rc);
    }
    free(s.xyz);
    free(scratch);
    if (rc != QTAIM_OK) {
        free(list.cp);
        if (rep.status_flags & QTAIM_CPS_SOURCE_FAILED) {
            report->status_flags = rep.status_flags;
            report->source_status = rep.source_status;
        }
        return rc;
    }

    qtaim_cps_count(&list, counts, &n_deg, &n_failed);
    memcpy(rep.counts_nbrc, counts, sizeof(counts));
    rep.euler = counts[0] - counts[1] + counts[2] - counts[3];
    rep.n_found = list.n - n_deg;
    rep.n_degenerate = n_deg;
    rep.n_local_test_failed = n_failed;
    for (int32_t j = 0; j < list.n && rep.n_written < max_cps; ++j) {
        if (list.cp[j].type != QTAIM_CP_DEGENERATE) cps_out[rep.n_written++] = list.cp[j];
    }
    free(list.cp);
    if (rep.euler != 1) rep.status_flags |= QTAIM_CPS_PH_MISMATCH;
    if (rep.n_written < rep.n_found) rep.status_flags |= QTAIM_CPS_TRUNCATED;
    if (rep.n_degenerate > 0) rep.status_flags |= QTAIM_CPS_DEGENERATE_POINTS;
    if (rep.n_local_test_failed > 0) rep.status_flags |= QTAIM_CPS_LOCAL_TEST_FAILED;
    if (rep.n_new_last_round > 0) rep.status_flags |= QTAIM_CPS_STILL_FINDING;
    if (rep.n_below_floor > 0) rep.status_flags |= QTAIM_CPS_BELOW_FLOOR_ZEROS;
    if (rep.box_face_rho_max >= rep.rho_floor) rep.status_flags |= QTAIM_CPS_DENSITY_AT_BOX;
    memcpy(report, &rep, sizeof(rep));
    if (rep.status_flags & QTAIM_CPS_TRUNCATED) return QTAIM_ERR_RANGE;
    if (rep.status_flags & QTAIM_CPS_PH_MISMATCH) return QTAIM_ERR_CONVERGE;
    return QTAIM_OK;
}

/* The qtaim_wfn density as a source */
static int32_t qtaim_cps_wfn_eval(void *user, const double xyz[3], int32_t deriv_order, double *scratch, double *rho,
                                  double grad[3], double hess[9])
{
    qtaim_eval_density_point_buf((const qtaim_wfn *)user, xyz, deriv_order, scratch, rho, grad, hess, NULL, NULL, NULL);
    return QTAIM_OK;
}

int32_t qtaim_refine_and_certify_cp(
    const qtaim_wfn *wfn, const double *seed_xyz, double krawczyk_box_halfwidth, qtaim_cp *cp_out)
{
    if (!wfn || !seed_xyz || !cp_out || !isfinite(krawczyk_box_halfwidth)) return QTAIM_ERR_ARG;
    qtaim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = qtaim_cps_wfn_eval;
    src.user = (void *)wfn; /* the callback only reads it */
    src.n_scratch = 10 * (qtaim_int)wfn->nao;
    double *scratch = qtaim_cps_scratch(&src);
    if (!scratch) return QTAIM_ERR_NOMEM;

    double x[3] = {seed_xyz[0], seed_xyz[1], seed_xyz[2]};
    double rho = 0.0, g[3] = {0.0}, H[9] = {0.0}, s[3];
    for (int it = 0; it < 35; ++it) {
        qtaim_eval_density_point_buf(wfn, x, 2, scratch, &rho, g, H, NULL, NULL, NULL);
        if (!qtaim_newton_step3(H, g, s)) break;
        double len = sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
        if (!(len >= 1e-12) || !isfinite(len)) break;
        double sc = (len > 0.25) ? 0.25 / len : 1.0;
        for (int i = 0; i < 3; ++i) x[i] += sc * s[i];
    }
    /* converged: the Newton step left at the final point is small, a test independent of the density's magnitude */
    qtaim_eval_density_point_buf(wfn, x, 2, scratch, &rho, g, H, NULL, NULL, NULL);
    int converged = qtaim_newton_step3(H, g, s) && sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]) < QTAIM_CPS_STEP_TOL;
    qtaim_cp cp;
    memset(&cp, 0, sizeof(cp));
    int32_t rc = qtaim_cps_describe(&src, x, (krawczyk_box_halfwidth > 0.0) ? krawczyk_box_halfwidth : 1e-4, scratch, &cp);
    free(scratch);
    if (rc != QTAIM_OK) return rc;
    if (!converged) {
        cp.local_test_passed = 0;
        cp.krawczyk_radius = -1.0;
    }
    *cp_out = cp;
    return converged ? QTAIM_OK : QTAIM_ERR_CONVERGE;
}

int32_t qtaim_certify_cp_flat(
    const qtaim_wfn *wfn, const double *seed_xyz, double krawczyk_box_halfwidth, double *out_buf14)
{
    if (!out_buf14) return QTAIM_ERR_ARG;
    qtaim_cp cp;
    int32_t rc = qtaim_refine_and_certify_cp(wfn, seed_xyz, krawczyk_box_halfwidth, &cp);
    if (rc != QTAIM_OK && rc != QTAIM_ERR_CONVERGE) return rc;
    const double v[14] = {cp.xyz[0], cp.xyz[1], cp.xyz[2], cp.rho, cp.grad_norm, cp.hess_eig[0], cp.hess_eig[1],
                          cp.hess_eig[2], cp.laplacian, cp.krawczyk_radius, (double)cp.rank, (double)cp.signature,
                          (double)cp.type, (double)cp.local_test_passed};
    memcpy(out_buf14, v, sizeof(v));
    return rc;
}

int32_t qtaim_search_critical_points(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    const qtaim_cp_search_options *options,
    int32_t max_cps,
    qtaim_cp *cps_out,
    qtaim_cp_search_report *report)
{
    if (!wfn || wfn->n_atoms < 1) return QTAIM_ERR_ARG;
    double *att = (double *)malloc((size_t)(3 * wfn->n_atoms) * sizeof(double));
    double *cap = (double *)malloc((size_t)wfn->n_atoms * sizeof(double));
    if (!att || !cap) {
        free(att);
        free(cap);
        return QTAIM_ERR_NOMEM;
    }
    /* density maxima near the nuclei (off the nucleus for hydrogen) are good seeds */
    qtaim_find_basin_attractors(wfn, att, cap);
    qtaim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = qtaim_cps_wfn_eval;
    src.user = (void *)wfn; /* the callback only reads it */
    src.n_scratch = 10 * (qtaim_int)wfn->nao;
    src.n_centers = wfn->n_atoms;
    src.center_xyz = wfn->atom_xyz;
    src.n_extra_seeds = wfn->n_atoms;
    src.extra_seed_xyz = att;
    src.n_mirror_planes = wfn->n_mirror_planes;
    src.mirror_point = wfn->mirror_cbar;
    src.mirror_normals = &wfn->mirror_normals[0][0];
    int32_t rc = qtaim_search_critical_points_source(ctx, &src, options, max_cps, cps_out, report);
    free(att);
    free(cap);
    return rc;
}

int32_t qtaim_search_critical_points_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    double rho_floor,
    double box_margin,
    int32_t max_rounds,
    int32_t max_cps,
    double *cps_out14,
    double *report_out20)
{
    if (max_cps < 0 || (max_cps > 0 && !cps_out14) || !report_out20) return QTAIM_ERR_ARG;
    qtaim_cp *cps = (qtaim_cp *)calloc((size_t)max_cps + 1, sizeof(qtaim_cp));
    if (!cps) return QTAIM_ERR_NOMEM;
    qtaim_cp_search_options opt = {rho_floor, box_margin, max_rounds, 0};
    qtaim_cp_search_report rep;
    memset(&rep, 0, sizeof(rep));
    int32_t rc = qtaim_search_critical_points(ctx, wfn, &opt, max_cps, cps, &rep);
    if (rc == QTAIM_OK || rc == QTAIM_ERR_CONVERGE || rc == QTAIM_ERR_RANGE) {
        for (int32_t j = 0; j < rep.n_written; ++j) {
            const qtaim_cp *p = &cps[j];
            double v[14] = {p->xyz[0], p->xyz[1], p->xyz[2], p->rho, p->grad_norm, p->hess_eig[0], p->hess_eig[1],
                            p->hess_eig[2], p->laplacian, p->krawczyk_radius, (double)p->rank, (double)p->signature,
                            (double)p->type, (double)p->local_test_passed};
            memcpy(&cps_out14[14 * j], v, sizeof(v));
        }
        double r[20] = {(double)rep.status_flags, (double)rep.n_found, (double)rep.n_written,
                        (double)rep.counts_nbrc[0], (double)rep.counts_nbrc[1], (double)rep.counts_nbrc[2],
                        (double)rep.counts_nbrc[3], (double)rep.euler, (double)rep.n_degenerate,
                        (double)rep.n_local_test_failed, (double)rep.rounds, (double)rep.n_new_last_round,
                        (double)rep.n_seeds, (double)rep.n_unconverged, (double)rep.n_left_region,
                        (double)rep.n_below_floor, rep.rho_floor, rep.box_lo[0], rep.box_hi[0], rep.box_face_rho_max};
        memcpy(report_out20, r, sizeof(r));
    }
    free(cps);
    return rc;
}

int32_t qtaim_find_critical_points(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t max_cps,
    qtaim_cp *cps_out,
    int32_t *counts_nbrc_out,
    int32_t *euler_out)
{
    if (!wfn || max_cps <= 0 || !cps_out) return QTAIM_ERR_ARG;
    qtaim_cp_search_report rep;
    memset(&rep, 0, sizeof(rep));
    int32_t rc = qtaim_search_critical_points(ctx, wfn, NULL, max_cps, cps_out, &rep);
    if (rc != QTAIM_OK && rc != QTAIM_ERR_CONVERGE && rc != QTAIM_ERR_RANGE) return rc;
    if (counts_nbrc_out) memcpy(counts_nbrc_out, rep.counts_nbrc, 4 * sizeof(int32_t));
    if (euler_out) *euler_out = rep.euler;
    return rep.n_written;
}

/* ==================== END src/qtaim_cps.c ==================== */

/* ==================== BEGIN src/qtaim_inertia.c ==================== */
/*
 * qtaim_inertia.c -- Rank and Signature of a Small Symmetric Matrix, With an Undetermined Outcome
 *
 * Sylvester: a congruence D A D with a positive diagonal D preserves the inertia. A is equilibrated that way (by
 * powers of two, so the scaling is exact) before its eigenvalues are judged, which makes the decision much less
 * sensitive to the units of the individual coordinates (t in atomic units or x0 = c t in bohr); independence needs
 * error bounds. An eigenvalue that cannot be told
 * from zero is counted as undetermined, never silently dropped from the rank.
 *
 * SPDX-License-Identifier: MIT
 */


#define QTAIM_INERTIA_TOL   1e-10
/* a row this small beside the largest entry cannot be told from the rounding of that entry's evaluation */
#define QTAIM_INERTIA_FLOOR (64.0 * DBL_EPSILON)

/* Half the binary exponent of r > 0, toward zero: 2^(-2 * this) r lies in [1/4, 2) */
static int qtaim_half_exp(double r)
{
    int e = 0;
    (void)frexp(r, &e);
    return e / 2;
}

/* Integer exponents k with max_j |S_ij| 2^(k_i + k_j) near 1; rows marked fixed keep their k */
static void qtaim_equilibrate(int n, const double S[16], const int fixed[4], int k[4])
{
    for (int it = 0; it < 64; ++it) {
        int step[4] = {0, 0, 0, 0}, moved = 0;
        for (int i = 0; i < n; ++i) {
            if (fixed[i]) continue;
            double r = 0.0;
            for (int j = 0; j < n; ++j) r = fmax(r, ldexp(fabs(S[n * i + j]), k[i] + k[j]));
            if (!(r > 0.0)) continue;
            step[i] = -qtaim_half_exp(r);
        }
        for (int i = 0; i < n; ++i) {
            k[i] += step[i];
            moved |= step[i] != 0;
        }
        if (!moved) break;
    }
}

int32_t qtaim_symmetric_inertia(
    int32_t n, const double *a_rowmajor, const double *err_rowmajor, double tol, int32_t *inertia_out4)
{
    if (n < 1 || n > 4 || !a_rowmajor || !inertia_out4 || !isfinite(tol)) return QTAIM_ERR_ARG;
    for (int i = 0; i < n * n; ++i) {
        if (!isfinite(a_rowmajor[i]) || (err_rowmajor && !(err_rowmajor[i] >= 0.0 && isfinite(err_rowmajor[i])))) {
            return QTAIM_ERR_ARG;
        }
    }
    /* drop the rows that are exactly zero with no error: each is an exact zero eigenvalue */
    int idx[4], m = 0;
    double big = 0.0;
    for (int i = 0; i < n; ++i) {
        double r = 0.0;
        for (int j = 0; j < n; ++j) {
            r = fmax(r, fmax(fabs(a_rowmajor[n * i + j]), fabs(a_rowmajor[n * j + i])));
            if (err_rowmajor) r = fmax(r, fmax(err_rowmajor[n * i + j], err_rowmajor[n * j + i]));
        }
        if (r > 0.0) idx[m++] = i;
        big = fmax(big, r);
    }
    int32_t n_pos = 0, n_neg = 0, n_und = 0;
    if (m > 0) {
        double A[16] = {0.0}, S[16] = {0.0}, B[16] = {0.0}, e[4] = {0.0};
        int fixed[4] = {0, 0, 0, 0}, k[4] = {0, 0, 0, 0};
        for (int i = 0; i < m; ++i) {
            double row = 0.0;
            for (int j = 0; j < m; ++j) {
                int p = n * idx[i] + idx[j], q = n * idx[j] + idx[i];
                A[m * i + j] = 0.5 * a_rowmajor[p] + 0.5 * a_rowmajor[q];
                /* with error bounds, the bounds (and at least the rounding of each entry) set the scale */
                S[m * i + j] = err_rowmajor ? fmax(fmax(err_rowmajor[p], err_rowmajor[q]), DBL_EPSILON * fabs(A[m * i + j]))
                                            : fabs(A[m * i + j]);
                row = fmax(row, fabs(A[m * i + j]));
            }
            if (!err_rowmajor && row <= QTAIM_INERTIA_FLOOR * big) {
                fixed[i] = 1;
                k[i] = -qtaim_half_exp(big);
            }
        }
        qtaim_equilibrate(m, S, fixed, k);
        double b_max = 0.0, f_norm = 0.0;
        for (int i = 0; i < m; ++i) {
            double f = 0.0;
            for (int j = 0; j < m; ++j) {
                B[m * i + j] = ldexp(A[m * i + j], k[i] + k[j]);
                f += ldexp(S[m * i + j], k[i] + k[j]);
                b_max = fmax(b_max, fabs(B[m * i + j]));
            }
            f_norm = fmax(f_norm, f);
        }
        if (!isfinite(b_max) || !isfinite(f_norm)) {
            n_und = m;
        } else {
            qtaim_jacobi_sym(m, B, e, NULL);
            double e_max = 0.0;
            for (int i = 0; i < m; ++i) e_max = fmax(e_max, fabs(e[i]));
            /* Weyl: no eigenvalue moves by more than the norm of the error; else a tolerance on the equilibrated one */
            double cut = err_rowmajor ? f_norm + 8.0 * m * DBL_EPSILON * b_max
                                      : ((tol > 0.0) ? tol : QTAIM_INERTIA_TOL) * e_max;
            for (int i = 0; i < m; ++i) {
                if (e[i] > cut) ++n_pos;
                else if (e[i] < -cut) ++n_neg;
                else ++n_und;
            }
        }
    }
    inertia_out4[0] = n_pos;
    inertia_out4[1] = n_neg;
    inertia_out4[2] = n - m;
    inertia_out4[3] = n_und;
    return n_und ? QTAIM_ERR_CONVERGE : QTAIM_OK;
}

int32_t qtaim_spacetime_sylvester_4d(
    const double *hess4x4_rowmajor, double eig_tol, int32_t *rank_sig_out)
{
    if (!hess4x4_rowmajor || !rank_sig_out) return QTAIM_ERR_ARG;
    int32_t in[4];
    int32_t rc = qtaim_symmetric_inertia(4, hess4x4_rowmajor, NULL, eig_tol, in);
    if (rc != QTAIM_OK && rc != QTAIM_ERR_CONVERGE) return rc;
    rank_sig_out[0] = in[0] + in[1];
    rank_sig_out[1] = in[0] - in[1];
    return rc;
}

/* ==================== END src/qtaim_inertia.c ==================== */

