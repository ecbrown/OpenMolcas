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
 * QTAIM.h -- Public ISO C17 / C++17 Header for the QTAIM Triple-Stack Library
 *
 * Authoritative conventions: see CONVENTIONS.md (schema: qtaim.conventions.v1 / QTAIM-WFX-3.0)
 *   - Units: Gaussian Hartree atomic units (hbar = m_e = |e| = 4*pi*eps_0 = 1)
 *   - Principles: (1) Maximal symmetry projection + explicit C1 mode + full-orbit unfolding;
 *                 (2) Analytic derivatives & McMurchie-Davidson integrals over FD/quadrature;
 *                 (3) Pure side-effect-free functions; (4) Bit-deterministic parallelism;
 *                 (5) Unforced physical honesty; (6) Scale-relative conditioning;
 *                 (7) Exact telescopic L_chem -> L_BO limit recovery.
 *   - Harmonics: Spherical Harmonics (cart = 0: 1s, 3p, 5d, 7f, 9g, 11h, 13i) by default;
 *                Cartesian GTOs (cart = 1: Keith types 1..84, s..i) for completeness & WFX.
 *   - Linear Algebra: 3-tier fallback (System BLAS/LAPACK -> optional FetchContent LAPACK ->
 *                     built-in pure-C17 mathlib under QTAIM_FORCE_INTERNAL_MATHLIB).
 *   - Portability: C17 (-std=c17 -Werror=vla) and C++17; zero VLAs, zero _Complex,
 *                  zero <threads.h>, zero mutable global state.
 *
 * SPDX-License-Identifier: MIT
 */

#ifndef QTAIM_H
#define QTAIM_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#if defined(_WIN32) && defined(QTAIM_BUILD_SHARED)
#  define QTAIM_API __declspec(dllexport)
#elif defined(_WIN32) && defined(QTAIM_USE_SHARED)
#  define QTAIM_API __declspec(dllimport)
#elif defined(__GNUC__) || defined(__clang__)
#  define QTAIM_API __attribute__((visibility("default")))
#else
#  define QTAIM_API
#endif

/* Semantic version (mirrors CONVENTIONS.md qtaim.conventions.v1) */
#define QTAIM_VERSION_MAJOR 1
#define QTAIM_VERSION_MINOR 6
#define QTAIM_VERSION_PATCH 0

/* Automatic symmetry-preserving Gamma-centered k-point selector sentinel */
#define QTAIM_KGRID_AUTO 0

/* Fundamental constants in Gaussian atomic units (CONVENTIONS.md Section 3) */
#define QTAIM_C_AU                  137.035999084
#define QTAIM_LAMBDA_COMPTON_AU     (1.0 / 137.035999084)   /* alpha * a_0 = 1 / c */
#define QTAIM_POISSON_RHS_FACTOR    12.56637061435917295385 /* 4 * pi */
#define QTAIM_MAXWELL_ENERGY_DIV    25.13274122871834590770 /* 8 * pi */
#define QTAIM_KATO_SLOPE_PER_Z      (-2.0)
#define QTAIM_MAX_ANGULAR_MOMENTUM  6                       /* s, p, d, f, g, h, i */
#define QTAIM_KEITH_MAX_WFX_TYPE    84

/* Execution backends (CONVENTIONS.md Section 1) */
enum qtaim_exec_backend {
    QTAIM_EXEC_SERIAL   = 0,
    QTAIM_EXEC_OPENMP   = 1,
    QTAIM_EXEC_OSTHREAD = 2,
    QTAIM_EXEC_CUSTOM   = 3
};

/* Symmetry modes (CONVENTIONS.md Principle 1: Do not compute what you can project) */
enum qtaim_sym_mode {
    QTAIM_SYM_C1      = 0, /* Explicit "dumb way" C1 reference evaluation */
    QTAIM_SYM_MAXIMAL = 1  /* Maximal point/space-group projection */
};

/* Three-tier linear algebra active backend (CONVENTIONS.md Section 1.5) */
enum qtaim_linalg_backend {
    QTAIM_LINALG_INTERNAL = 0, /* Built-in pure-C17 mathlib */
    QTAIM_LINALG_FETCH    = 1, /* CMake FetchContent Reference-LAPACK */
    QTAIM_LINALG_SYSTEM   = 2  /* System BLAS / LAPACK */
};

/* Wavefunction file formats (CONVENTIONS.md Section 4) */
enum qtaim_wfn_format {
    QTAIM_FMT_UNKNOWN     = 0,
    QTAIM_FMT_WFN_CLASSIC = 1,
    QTAIM_FMT_WIDE_WFN    = 2,
    QTAIM_FMT_WFX_1_0     = 3,
    QTAIM_FMT_PGA_WFX_2_0 = 4,
    QTAIM_FMT_QTAIM_WFX_3 = 5
};

/* Status codes */
enum qtaim_status {
    QTAIM_OK            =  0,
    QTAIM_ERR_ARG       = -1,
    QTAIM_ERR_NOMEM     = -2,
    QTAIM_ERR_RANGE     = -3,
    QTAIM_ERR_IO        = -4,
    QTAIM_ERR_PARSE     = -5,
    QTAIM_ERR_CONVERGE  = -6
};

/* Critical-point signatures (3, s) */
enum qtaim_cp_type {
    QTAIM_CP_DEGENERATE = 0,
    QTAIM_CP_ATTRACTOR  = 1, /* (3, -3) */
    QTAIM_CP_BOND       = 2, /* (3, -1) */
    QTAIM_CP_RING       = 3, /* (3, +1) */
    QTAIM_CP_CAGE       = 4  /* (3, +3) */
};

typedef int64_t qtaim_int;

/* Optional caller-provided parallel executor hook for host QC packages */
typedef void (*qtaim_range_fn)(qtaim_int begin, qtaim_int end, int32_t tid, void *arg);
typedef void (*qtaim_executor_fn)(qtaim_int n_items, int32_t n_threads, qtaim_range_fn body, void *arg, void *user_pool);

/* Opaque reentrant handles */
typedef struct qtaim_ctx     qtaim_ctx;
typedef struct qtaim_wfn     qtaim_wfn;
typedef struct qtaim_crystal qtaim_crystal;

/* Critical-point record with Krawczyk interval enclosure radius */
typedef struct qtaim_cp {
    double  xyz[3];
    double  rho;
    double  grad_norm;
    double  hess_eig[3];      /* ascending: eig[0] <= eig[1] <= eig[2] */
    double  laplacian;
    double  krawczyk_radius;  /* > 0 when enclosure contraction certified */
    int32_t rank;
    int32_t signature;        /* n_pos - n_neg in {-3, -1, +1, +3} */
    int32_t type;             /* enum qtaim_cp_type */
    int32_t certified;        /* 1 if Krawczyk contraction succeeded */
} qtaim_cp;

/* Per-atom basin & 3D punctured-Maxwell IQA result (honest unforced values) */
typedef struct qtaim_atom_result {
    int32_t atom_index;
    double  nuclear_charge;
    double  center[3];
    double  N;                /* basin electron population int_{Omega_A} rho dV */
    double  q;                /* net atomic charge Z_A - N(Omega_A) */
    double  dipole[3];        /* atomic polarization moment -int_{Omega_A} (r - R_A) rho dV */
    double  volume;           /* rho >= 0.001 a.u. isodensity basin volume */
    double  G;                /* positive-definite kinetic integral >= 0 */
    double  K;                /* Schrodinger Laplacian kinetic integral */
    double  L;                /* raw unforced Bader Lagrangian K(Omega_A) - G(Omega_A) */
    double  E_virial;         /* equilibrium regional virial estimate -G(Omega_A) */
    double  V_IQA;            /* local 3D punctured-Maxwell potential energy */
    double  E_IQA;            /* G(Omega_A) + V_IQA(Omega_A) */
    double  dV_surf;          /* interatomic Maxwell surface flux across partial Omega_A */
    double  lambda_loc;       /* 2-RDM localization index lambda(A) */
} qtaim_atom_result;

/* -------------------------------------------------------------------------
 * 1. Version, Conventions Metadata, & Reentrant Context Lifecycle
 * ------------------------------------------------------------------------- */
QTAIM_API int32_t qtaim_version_major(void);
QTAIM_API int32_t qtaim_version_minor(void);
QTAIM_API int32_t qtaim_version_patch(void);
QTAIM_API int32_t qtaim_has_openmp(void);
QTAIM_API int32_t qtaim_linalg_tier(void);
QTAIM_API int32_t qtaim_shell_ncomp(int32_t l, int32_t cart);

/* Canonical Keith 1..84 (s..i) <-> (lx, ly, lz) mapping (CONVENTIONS.md Section 4.2) */
QTAIM_API int32_t qtaim_keith_type_to_lxyz(int32_t ptype, int32_t *lxyz_out3);
QTAIM_API int32_t qtaim_lxyz_to_keith_type(int32_t lx, int32_t ly, int32_t lz);

QTAIM_API qtaim_ctx *qtaim_ctx_create(int32_t backend, int32_t n_threads);
QTAIM_API int32_t    qtaim_ctx_set_custom_executor(qtaim_ctx *ctx, qtaim_executor_fn exec_fn, void *user_pool);
QTAIM_API int32_t    qtaim_ctx_backend(const qtaim_ctx *ctx);
QTAIM_API int32_t    qtaim_ctx_num_threads(const qtaim_ctx *ctx);
QTAIM_API void       qtaim_ctx_destroy(qtaim_ctx *ctx);

/* -------------------------------------------------------------------------
 * 2. Three-Tier Linear Algebra (System BLAS/LAPACK -> Fetch -> C17 Mathlib)
 * ------------------------------------------------------------------------- */
/* Row-major C[m x n] = alpha * op(A)[m x k] * op(B)[k x n] + beta * C[m x n] */
QTAIM_API int32_t qtaim_dgemm(
    int32_t trans_a,
    int32_t trans_b,
    int32_t m,
    int32_t n,
    int32_t k,
    double alpha,
    const double *A,
    const double *B,
    double beta,
    double *C);

/* Real symmetric eigensolver (ascending evals[n], row-major evecs[n*n] with V[:,j] = eigenvector j) */
QTAIM_API int32_t qtaim_dsyev(
    int32_t n,
    const double *A_sym,
    double *evals_out,
    double *evecs_out);

/* Zero-_Complex Hermitian eigensolver (H = A_re + i A_im, evals[n] ascending, U_re[n*n], U_im[n*n]) */
QTAIM_API int32_t qtaim_hermitian_eig(
    int32_t n,
    const double *A_re,
    const double *A_im,
    double *evals_out,
    double *U_re_out,
    double *U_im_out);

/* Zero-_Complex Quaternion Kramers Hermitian eigensolver (Q = Q0 + i Q1 + j Q2 + k Q3):
 * returns n Kramers-pair eigenvalues evals_out[n] and quaternion eigenvectors Q_vecs_out[4 * n * n]. */
QTAIM_API int32_t qtaim_quat_eig(
    int32_t n,
    const double *Q_blocks4, /* [4 * n * n]: Q0 (sym), Q1, Q2, Q3 (skew-sym) */
    double *evals_out,
    double *Q_vecs_out);

/* Cholesky SPD linear solver A * X = B (row-major A[n*n], B[n*nrhs], X_out[n*nrhs]) */
QTAIM_API int32_t qtaim_cholesky_solve(
    int32_t n,
    int32_t nrhs,
    const double *A_spd,
    const double *B_rhs,
    double *X_out);

/* -------------------------------------------------------------------------
 * 3. Boys Function, Wavefunctions, .wfn / Wide-WFN / QTAIM-WFX-3.0, & <EDF>
 * ------------------------------------------------------------------------- */
QTAIM_API int32_t qtaim_boys_batch(
    int32_t m_max,
    qtaim_int n_pts,
    const double *T_arr,
    double *F_out);

QTAIM_API qtaim_wfn *qtaim_wfn_create_gto(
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
    const double *no_C);

/* Direct in-memory raw-primitive constructor for host quantum-chemistry packages
 * (DIRAC, Dalton, OpenMolcas, PySCF) -- produces the exact same qtaim_wfn handle as
 * exporting QTAIM-WFX-3.0 without touching disk:
 *   prim_center_0based : [n_prims] 0-based atom index (0 .. n_atoms - 1)
 *   prim_keith_type    : [n_prims] Keith primitive type 1..84 (ignored if prim_lxyz_explicit != NULL)
 *   prim_lxyz_explicit : nullable [3 * n_prims] explicit (lx, ly, lz) triples for l >= 7
 *   prim_exponents     : [n_prims] Gaussian exponents alpha_p
 *   mo_occ             : [n_mo] spin-summed orbital/channel occupations
 *   mo_prim_coeffs     : [n_mo * n_prims] row-major unnormalized primitive coefficients
 *   rdm1_mo_optional   : nullable [n_mo * n_mo] non-diagonal 1-RDM (e.g. ZVEC_RELAXED / CI_UNRELAXED)
 *   check_unit_mos     : 1 for scalar orthonormal MOs/NOs; 0 for split multi-channel 2c/4c spinor rows */
QTAIM_API qtaim_wfn *qtaim_wfn_create_raw_prims(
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
    int32_t *status_out);

/* "Caveman" geometry-only molecular constructor (d = 0):
 * Given ONLY atomic charges Z[n_atoms] and Cartesian coordinates atom_xyz[3*n_atoms] in bohr
 * (with net_charge = 0 and multiplicity = 0 selecting neutral lowest spin automatically),
 * builds a tight-nucleus Spherical-Harmonic GTO basis, evaluates analytical McMurchie-Davidson
 * 1e/2e integrals, solves RHF/ROHF SCF with direct J/K (no nao^4 storage; exact 1e for N_e = 1), and returns
 * qtaim_wfn*, or NULL if the SCF did not converge. */
QTAIM_API qtaim_wfn *qtaim_wfn_from_caveman(
    qtaim_ctx *ctx,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    double *scf_energy_out);

/* Attach AIMAll / ECP <EDF> core electron density primitives:
 * rho_EDF(r) = sum_k edf_coeff[k] * |r - R_{edf_atom[k]}|^0 * x^lx y^ly z^lz exp(-edf_exp[k] |r - R|^2) */
QTAIM_API int32_t qtaim_wfn_set_edf_primitives(
    qtaim_wfn *wfn,
    int32_t n_edf,
    const int32_t *edf_atom,
    const int32_t *edf_type,
    const double *edf_exp,
    const double *edf_coeff);

QTAIM_API int32_t qtaim_wfn_set_cumulant_modes(
    qtaim_wfn *wfn,
    int32_t n_modes,
    const double *mode_lambdas,
    const double *mode_ao_mats);

QTAIM_API int32_t qtaim_wfn_set_1e_exact_cumulant(qtaim_wfn *wfn);
QTAIM_API int32_t qtaim_wfn_set_rhf_exchange_cumulant(qtaim_wfn *wfn);

/* Attach correlated active-space 1-RDM & chemist 2-RDM P2[p,q,r,s] (e.g. KS-SA-GASSCF / CASSCF / FCI):
 *   n_inact       : number of doubly-occupied inactive core MOs
 *   inact_mo_idx  : nullable [n_inact] 0-based MO indices (NULL => 0 .. n_inact - 1)
 *   n_act         : number of correlated active MOs
 *   act_mo_idx    : nullable [n_act] 0-based MO indices (NULL => n_inact .. n_inact + n_act - 1)
 *   ref_mo_C      : nullable [n_ref_mo * nao] reference MO matrix if wfn->no_C was rotated to NOs
 *   rdm1_act      : [n_act * n_act] spin-summed active 1-RDM (trace = N_act)
 *   rdm2_act_chem : [n_act^4] chemist (pq|rs) spin-summed active 2-RDM (trace P2[p,p,r,r] = N_act*(N_act-1);
 *                   0.5*N_act*(N_act-1) PV-scaled tensors are auto-detected and normalized) */
QTAIM_API int32_t qtaim_wfn_set_active_2rdm(
    qtaim_wfn *wfn,
    int32_t n_inact,
    const int32_t *inact_mo_idx,
    int32_t n_act,
    const int32_t *act_mo_idx,
    const double *ref_mo_C,
    const double *rdm1_act,
    const double *rdm2_act_chem);

/* Unified loader for classic .wfn, arbitrary-width free-form Wide-WFN, and .wfx / QTAIM-WFX-3.0:
 * automatically computes analytic primitive overlap S and verifies MO/NO orthonormality
 * (detecting and repairing third-party f/g/h shell permutations when present). */
QTAIM_API qtaim_wfn *qtaim_wfn_load_file(
    const char *path,
    int32_t *format_out,
    double *ortho_err_out,
    int32_t *perm_repaired_out,
    int32_t *status_out);

QTAIM_API qtaim_wfn *qtaim_wfn_load_wfx(const char *wfx_path, int32_t *status_out);

/* Export free-form Wide-WFN (no Fortran *** column overflow) and QTAIM-WFX-3.0 */
QTAIM_API int32_t qtaim_wfn_write_wide_wfn(const qtaim_wfn *wfn, const char *path);
QTAIM_API int32_t qtaim_wfn_write_wfx3(const qtaim_wfn *wfn, const char *path);

QTAIM_API int32_t qtaim_wfn_nao(const qtaim_wfn *wfn);
QTAIM_API int32_t qtaim_wfn_natoms(const qtaim_wfn *wfn);
QTAIM_API double  qtaim_wfn_nelec(const qtaim_wfn *wfn);
QTAIM_API void    qtaim_wfn_destroy(qtaim_wfn *wfn);

/* -------------------------------------------------------------------------
 * 4. Native Analytical McMurchie-Davidson 1e & 2e Molecular Integrals
 * ------------------------------------------------------------------------- */
QTAIM_API int32_t qtaim_md_int1e(
    const qtaim_wfn *wfn,
    double *S_out,     /* [nao * nao] nullable */
    double *T_out,     /* [nao * nao] nullable */
    double *Vnuc_out); /* [nao * nao] nullable */

QTAIM_API int32_t qtaim_md_int2e_full(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    double *eri_out);  /* [nao * nao * nao * nao] chemists' (mu nu | kappa lambda) */

/* Shell-based integral handle. AOs sharing a centre, an angular momentum and an exponent list form a shell; the
 * handle holds the Hermite expansion of every primitive pair (memory O(nao^2)) and is read-only after creation, so
 * one handle may serve concurrent calls. Returns NULL for l > 8 or on allocation failure. */
typedef struct qtaim_ints qtaim_ints;

/* Screening threshold tau (hartree). A shell quartet is skipped when its Cauchy-Schwarz bound Q_ab Q_cd (J/K builds:
 * times the largest density element it multiplies) is below tau, and primitive quartets are skipped whose bounds sum
 * to less than tau per integral. For the dense integrals every element is therefore within about 2 tau of the
 * unscreened one, up to rounding. tau = 0 skips nothing. */
#define QTAIM_INTS_TAU_DEFAULT 1e-13

typedef struct qtaim_ints_stats {
    int64_t n_quartets;       /* unique shell quartets (J/K: summed over batches, same count) */
    int64_t n_screened;       /* shell quartets skipped */
    int64_t n_prim_screened;  /* primitive quartets skipped inside evaluated shell quartets */
    double  screened_bound;   /* largest bound of any skipped shell quartet */
    char    provider[40];     /* who computed the integrals: "internal" or "name version" */
} qtaim_ints_stats;

QTAIM_API qtaim_ints *qtaim_ints_create(const qtaim_wfn *wfn);
QTAIM_API void        qtaim_ints_destroy(qtaim_ints *ints);
QTAIM_API int32_t     qtaim_ints_nao(const qtaim_ints *ints);
QTAIM_API int32_t     qtaim_ints_nshells(const qtaim_ints *ints);

/* ao_out: nullable [nfunc] AO indices of the shell (not necessarily contiguous) */
QTAIM_API int32_t qtaim_ints_shell(
    const qtaim_ints *ints,
    int32_t shell,
    int32_t *l_out,
    int32_t *nfunc_out,
    int32_t *nprim_out,
    int32_t *ao_out);

/* Q_out[nshells * nshells]: |(ab|cd)| <= Q[a,b] Q[c,d] for all functions of the shells */
QTAIM_API int32_t qtaim_ints_schwarz(const qtaim_ints *ints, double *Q_out);

/* All integrals, eri_out[nao^4], threaded through ctx; results are bit-identical for any thread count */
QTAIM_API int32_t qtaim_ints_eri_dense(
    qtaim_ctx *ctx,
    const qtaim_ints *ints,
    double tau,
    double *eri_out,
    qtaim_ints_stats *stats_out /* nullable */);

/* Direct builds without nao^4 storage: J[d][mn] = sum_kl (mn|kl) D[d][kl], K[d][mn] = sum_kl (mk|nl) D[d][kl] for
 * n_dm densities, row-major [n_dm * nao * nao], D not necessarily symmetric. Screening uses the density elements a
 * quartet multiplies; tau bounds each skipped quartet, so the error of an element of J or K is a sum of such terms.
 * Bit-identical for any thread count. Memory: threads x (2 n_dm nao^2 + one quartet) beyond the handle. */
QTAIM_API int32_t qtaim_ints_jk(
    qtaim_ctx *ctx,
    const qtaim_ints *ints,
    int32_t n_dm,
    const double *D,
    double tau,
    double *J_out,                  /* nullable */
    double *K_out,                  /* nullable */
    qtaim_ints_stats *stats_out);   /* nullable */

/* Two- and three-centre Coulomb integrals over an auxiliary basis supplied by the caller (any qtaim_wfn, turned
 * into a handle with qtaim_ints_create): V_out[naux * naux] = (P|Q), out[nao * nao * naux] = (mn|P). Unscreened. */
QTAIM_API int32_t qtaim_ints_2c(const qtaim_ints *aux, double *V_out);
QTAIM_API int32_t qtaim_ints_3c(qtaim_ctx *ctx, const qtaim_ints *orb, const qtaim_ints *aux, double *out);

/* Density fitting in the Coulomb metric, (mn|kl) ~ sum_Q B[mn Q] B[kl Q]. The metric, scaled to unit diagonal, is
 * factorised by pivoted Cholesky; auxiliary functions whose pivot does not exceed lindep (> 0) are dropped as
 * linearly dependent and counted. The fitting error is measured exactly: residual r_mn = (mn|mn) - sum_Q B[mn Q]^2
 * (>= 0 up to rounding) bounds every element, |(mn|kl) - fit| <= sqrt(r_mn r_kl) <= max_residual.
 * Memory: nao^2 naux doubles. */
#define QTAIM_DF_LINDEP_DEFAULT 1e-12

typedef struct qtaim_df qtaim_df;

typedef struct qtaim_df_report {
    int32_t n_aux;                  /* auxiliary functions supplied */
    int32_t n_fit;                  /* kept; n_aux - n_fit were dropped as linearly dependent */
    double  smallest_pivot;         /* smallest kept pivot of the unit-diagonal metric */
    double  largest_dropped_pivot;  /* 0 if none was dropped */
    double  max_residual;           /* hartree */
    double  min_residual;           /* negative values show the rounding level */
} qtaim_df_report;

QTAIM_API qtaim_df *qtaim_df_create(
    qtaim_ctx *ctx,
    const qtaim_ints *orb,
    const qtaim_ints *aux,
    double lindep,
    qtaim_df_report *report_out /* nullable */);
QTAIM_API void    qtaim_df_destroy(qtaim_df *df);
QTAIM_API int32_t qtaim_df_residual(const qtaim_df *df, double *residual_out /* [nao * nao] */);
/* as qtaim_ints_jk, with the fitted integrals */
QTAIM_API int32_t qtaim_df_jk(
    qtaim_ctx *ctx,
    const qtaim_df *df,
    int32_t n_dm,
    const double *D,
    double *J_out,   /* nullable */
    double *K_out);  /* nullable */

/* The Boys function as the engine evaluates it: F_out[m_max + 1] = F_0..F_m_max(T), T >= 0, for m_max up to four
 * times the largest l in the handle, to better than 1e-14 relative (table with a bounded Taylor remainder below
 * T = 36, erf and upward recursion above). */
QTAIM_API int32_t qtaim_ints_boys(const qtaim_ints *ints, int32_t m_max, double T, double *F_out);

/* S, T and V_ne (each [nao * nao], nullable) from the handle's provider */
QTAIM_API int32_t qtaim_ints_int1e(const qtaim_ints *ints, double *S_out, double *T_out, double *Vnuc_out);

/* Optional external providers of the shell integrals. The internal engine is the default and the reference; a
 * provider is used only by a handle created with qtaim_ints_create_with_provider, and never as a fallback. The
 * library links none: a provider is a table of functions, filled by the caller or by the init symbol of a shared
 * library loaded explicitly with qtaim_ints_provider_load. Handles with a provider serve int1e, eri_shells,
 * schwarz, eri_dense and jk (shell-level screening only); two-/three-centre integrals and density fitting are
 * internal and refuse such handles.
 *
 * Contract. Function f of a shell is sum_k sum_c weights[(k * nfunc + f) * ncart + c] x^lx y^ly z^lz
 * exp(-exponents[k] r^2), r from center, ncart = (l+1)(l+2)/2 monomials with lx descending, then ly descending; all
 * normalisation is in the weights. Integral blocks are row-major in shell function order: pair_1e writes [na * nb]
 * blocks (nullable), eri_shells writes (ab|cd) into [na * nb * nc * nd]. Both must be callable concurrently on one
 * state and deterministic, and return QTAIM_OK or an error code. create returns NULL and sets *status on failure;
 * the views are valid only during the call. */
#define QTAIM_INTS_PROVIDER_ABI 1u

typedef struct qtaim_ints_shell_view {
    int32_t       l, nfunc, nprim;
    double        center[3];
    const double *exponents;   /* [nprim] */
    const double *weights;     /* [nprim * nfunc * ncart] */
} qtaim_ints_shell_view;

typedef struct qtaim_ints_provider {
    uint32_t    abi_version;   /* QTAIM_INTS_PROVIDER_ABI */
    const char *name;
    const char *version;
    void *(*create)(int32_t n_shells, const qtaim_ints_shell_view *shells, int32_t n_atoms, const double *atomic_Z,
                    const double *atom_xyz, int32_t *status);
    void (*destroy)(void *state);
    int32_t (*pair_1e)(const void *state, int32_t a, int32_t b, double *S, double *T, double *Vnuc);
    int32_t (*eri_shells)(const void *state, int32_t a, int32_t b, int32_t c, int32_t d, double *out);
} qtaim_ints_provider;

typedef int32_t (*qtaim_ints_provider_init_fn)(qtaim_ints_provider *provider_out);
typedef struct qtaim_ints_provider_dso qtaim_ints_provider_dso;

/* init_symbol NULL: "qtaim_ints_provider_init". Unload only after every handle using the provider is destroyed. */
QTAIM_API qtaim_ints_provider_dso *qtaim_ints_provider_load(
    const char *dso_path,
    const char *init_symbol,
    qtaim_ints_provider *provider_out,
    int32_t *status_out);
QTAIM_API void qtaim_ints_provider_unload(qtaim_ints_provider_dso *dso);

QTAIM_API qtaim_ints *qtaim_ints_create_with_provider(
    const qtaim_wfn *wfn,
    const qtaim_ints_provider *provider,
    int32_t *status_out /* nullable */);
QTAIM_API const char *qtaim_ints_provider_name(const qtaim_ints *ints);

/* (ab|cd) of one shell quartet, row-major out[na * nb * nc * nd] in the AO order of qtaim_ints_shell */
QTAIM_API int32_t qtaim_ints_eri_shells(
    const qtaim_ints *ints,
    int32_t a,
    int32_t b,
    int32_t c,
    int32_t d,
    double *out);

/* -------------------------------------------------------------------------
 * 5. Analytic Density, Gradient, Hessian, Kinetic (G, K), & Lagrangian Jets
 * ------------------------------------------------------------------------- */
QTAIM_API int32_t qtaim_eval_ao_jet(
    const qtaim_wfn *wfn,
    const double *xyz,
    int32_t deriv_order,
    double *ao_out);

QTAIM_API int32_t qtaim_eval_density_batch(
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
    double *K_out);

/* -------------------------------------------------------------------------
 * 6. Certified Critical Points (Krawczyk), Bond Paths, & 4D Sylvester Inertia
 * ------------------------------------------------------------------------- */
QTAIM_API int32_t qtaim_refine_and_certify_cp(
    const qtaim_wfn *wfn,
    const double *seed_xyz,
    double krawczyk_box_halfwidth,
    qtaim_cp *cp_out);

QTAIM_API int32_t qtaim_certify_cp_flat(
    const qtaim_wfn *wfn,
    const double *seed_xyz,
    double krawczyk_box_halfwidth,
    double *out_buf14);

QTAIM_API int32_t qtaim_find_critical_points(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t max_cps,
    qtaim_cp *cps_out,
    int32_t *counts_nbrc_out,
    int32_t *euler_out);

QTAIM_API int32_t qtaim_trace_bond_path(
    const qtaim_wfn *wfn,
    const double *bcp_xyz,
    int32_t direction_sign,
    double step_bohr,
    int32_t max_steps,
    double *path_xyz_out,
    int32_t *termi_atom_out);

QTAIM_API int32_t qtaim_spacetime_sylvester_4d(
    const double *hess4x4_rowmajor,
    double eig_tol,
    int32_t *rank_sig_out);

/* -------------------------------------------------------------------------
 * 7. Analytical Boys-Hermite / McMurchie-Davidson 3D Punctured-Maxwell Fields
 * ------------------------------------------------------------------------- */
QTAIM_API int32_t qtaim_eval_maxwell_fields_batch(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    qtaim_int n_pts,
    const double *xyz_pts,
    int32_t punctured_atom_A,
    double *phi_tot_out,
    double *E_tot_out,
    double *phi_e_out,
    double *E_e_out,
    double *u_iqa_A_out);

/* -------------------------------------------------------------------------
 * 8. Symmetry-Projected & C1 Zero-Flux Basin + 3D Punctured-Maxwell IQA
 * ------------------------------------------------------------------------- */
QTAIM_API int32_t qtaim_integrate_basins_sym(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    int32_t sym_mode,          /* QTAIM_SYM_MAXIMAL or QTAIM_SYM_C1 */
    int32_t unfold_full_orbit, /* 1 = populate all atoms by projection, 0 = unique reps only */
    qtaim_atom_result *atoms_out,
    int32_t *n_unique_computed_out,
    double *delta_pair_out,
    double *summary_out);

QTAIM_API int32_t qtaim_integrate_basins(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    qtaim_atom_result *atoms_out,
    double *delta_pair_out,
    double *summary_out);

QTAIM_API int32_t qtaim_integrate_basins_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    double *atoms_flat_out,
    double *summary_out4);

/* Radial quadrature report of one basin. The estimates cover the radial rule only; the angular estimate is in
 * qtaim_basin_report. */
typedef struct qtaim_basin_error {
    double  radial_error_N;       /* electrons: sum of |Kronrod - Gauss| over accepted panels */
    double  radial_error_L;       /* hartree, for int (K - G) */
    int64_t n_points;
    int32_t n_unconverged_panels; /* panels accepted at the bisection limit */
} qtaim_basin_error;

/* Achieved errors of one basin integrated adaptively in angle and radius. The estimates are differences between
 * successive rules; they do not bound the error of the surface position (lateral ascent tolerance 3e-7 bohr per
 * step) nor segments shorter than the radial probe spacing (0.3 bohr to 8 bohr, then 30 percent of r). */
typedef struct qtaim_basin_report {
    double  radial_error_N;
    double  radial_error_L;
    double  radial_error_E;       /* hartree, for G + V_IQA; 0 without compute_iqa */
    double  angular_error_N;      /* electrons */
    double  angular_error_E;      /* hartree */
    int64_t n_rays;
    int64_t n_points;
    int32_t n_unconverged_panels; /* includes rays with more than 16 segments */
    int32_t converged;            /* 1: angular estimates met tol_N (and tol_E) within max_rays */
} qtaim_basin_report;

/* One basin: every segment of every ray from the nucleus that ascends to it, out to infinity, with a 4 x 4
 * Gauss-Lobatto rule on (cos theta, phi) cells, refined until the angular estimates meet tol_N electrons and, with
 * compute_iqa, tol_E hartree, or max_rays is reached (0: first mesh only). n_theta and n_phi size the first mesh
 * (one cell per 12 points, at least 4 x 8 cells, 8 x 16 with compute_iqa). Atomic IQA energies cover all of space
 * exactly once: the ascent follows grad ln(rho), which remains defined where rho underflows.
 * qtaim_integrate_basins* use the same rule with tol_N = 5e-5, tol_E = 3e-3 and max_rays = 400000 per atom. */
QTAIM_API int32_t qtaim_integrate_atom_adaptive(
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
    qtaim_basin_report *report_out /* may be NULL */);

/* One direction (unit vector dir3) from the nucleus of an atom, integrated over all of its in-basin segments, per
 * steradian: out11 = {N, dx, dy, dz, volume, G, K, V_IQA, radial error of N, of K - G, of G + V_IQA}. */
QTAIM_API int32_t qtaim_ray_basin_integrals(
    const qtaim_wfn *wfn,
    int32_t atom,
    const double *dir3,
    double tol_N,
    double tol_E,
    int32_t compute_iqa,
    double *out11);

/* atom_out14 as one row of qtaim_integrate_basins_flat; report_out9: the members of qtaim_basin_report in order */
QTAIM_API int32_t qtaim_integrate_atom_adaptive_flat(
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
    double *report_out9);

/* All atoms without symmetry reuse, adaptive in angle and radius to tol_N electrons and tol_L hartree per atom
 * (the angular rule of qtaim_integrate_atom_adaptive, with tol_N and tol_E = 3e-3; n_rad of the other entry
 * points is validated but unused). */
QTAIM_API int32_t qtaim_integrate_basins_tol(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    double tol_L,
    int32_t compute_iqa,
    qtaim_atom_result *atoms_out,
    qtaim_basin_error *errors_out);

/* Result of Bounded-Ball 2D Chebyshev-Fourier Zero-ODE IAS + Gauss-Maxwell Flux Solver */
typedef struct qtaim_zero_ode_ias_result {
    double  bcp_xyz[3];        /* Krawczyk-certified (3,-1) bond critical point */
    double  bcp_rho;           /* electron density rho(r_bcp) */
    double  r0_bcp;            /* |r_bcp - R_cup| in bohr */
    double  r_ball;            /* bounding sphere radius R_ball in bohr */
    double  rms_zero_flux_cos; /* RMS |grad(rho) . n| / (|grad(rho)| |n|) on 2D IAS patch */
    double  flux_ias;          /* (1 / 4*pi) int_{IAS cap B_R} E_tot . n_out dS */
    double  flux_cap;          /* (1 / 4*pi) int_{S_R cap Omega_cup} E_tot . n_out dS */
    double  Q_net;             /* net basin charge flux_ias + flux_cap (0 ODEs, 0 3D grid pts) */
    double  N_elec;            /* basin electron population Z_cup - Q_net */
    double  L_defect_2d;       /* -(1/4) oint_{partial(Omega_cup cap B_R)} grad(rho) . n_out dS */
    double  ias_area;          /* 2D area of IAS patch inside B_R (bohr^2) */
    int32_t n_iters;           /* Gauss-Newton / LM collocation iterations (0 if mirror_exact) */
    int32_t mirror_exact;      /* 1 if closed-form mirror disk used, 0 otherwise */
} qtaim_zero_ode_ias_result;

/* Zero-ODE 2D Chebyshev-Fourier IAS Collocation + Bounded-Ball Gauss-Maxwell Surface Flux:
 * Solves nabla(rho) . n_out == 0 algebraically on S_{cup|other} cap B_{R_ball}(R_cup) via
 * analytical-Hessian Gauss-Newton collocation (or 0-iteration exact mirror disk on symmetric
 * bonds), closes partial(Omega_cup cap B_{R_ball}) with the analytical spherical cap on S_{R_ball},
 * and computes Q(Omega_cup) & N(Omega_cup) from 2D Boys-Hermite electric flux (0 ODEs, 0 3D pts). */
QTAIM_API int32_t qtaim_ias_gauss_maxwell_zero_ode(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    qtaim_zero_ode_ias_result *res_out);

QTAIM_API int32_t qtaim_ias_gauss_maxwell_zero_ode_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t atom_cup,
    int32_t atom_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    double *out_flat15);

/* Compatibility basin entry point. Despite its historical name it is NOT trajectory-free: it returns the results
 * of qtaim_integrate_basins. (Its earlier Becke-grid V_IQA is gone: the ray integrator now covers all of space.) */
QTAIM_API int32_t qtaim_integrate_basins_zero_ode(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    qtaim_atom_result *atoms_out,
    double *summary_out4);

QTAIM_API int32_t qtaim_integrate_basins_zero_ode_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    double *atoms_flat_out,
    double *summary_out4);

/* -------------------------------------------------------------------------
 * 9. Periodic Solids (Auto k-Selector, Caveman Solids, & Crystal Zero-Flux)
 * ------------------------------------------------------------------------- */
/* Automatic symmetry-preserving Gamma-centered k-grid selector (CONVENTIONS.md Section 5.3):
 * Given primitive lattice vectors lat_vec9[9] (row-major [a1; a2; a3] in bohr; zero row = non-periodic)
 * and atomic coordinates atom_xyz[3 * n_atoms], infers periodicity d in {0,1,2,3} (detecting vacuum
 * slab/wire gaps > 12 bohr) and chooses point-group-preserving Gamma-centered counts nk_out3[3]
 * for cutoff length R_k (30 bohr when is_metallic == 0; 50 bohr when is_metallic != 0). */
QTAIM_API int32_t qtaim_select_kgrid_auto(
    int32_t n_atoms,
    const double *atom_xyz,
    const double *lat_vec9,
    int32_t is_metallic,
    int32_t *dim_periodic_out,
    int32_t *nk_out3);

/* Self-consistent Monkhorst-Pack Bloch crystal constructors (pass nk_mp = QTAIM_KGRID_AUTO = 0
 * for automatic symmetry-preserving Gamma-centered R_k + gap-adaptive metallic refinement!):
 *   - BCC Li (Im-3m, space group 229, a_bohr ~ 6.597): 14-face Wigner-Seitz cell with <EDF> 1s^2 core;
 *   - Rock-Salt LiH (Fm-3m, space group 225, a_bohr ~ 7.716): Li(4a) + H(4b) ionic crystal. */
QTAIM_API qtaim_crystal *qtaim_crystal_create_bcc_li(double a_bohr, int32_t nk_mp);
QTAIM_API qtaim_crystal *qtaim_crystal_create_rocksalt_lih(double a_bohr, int32_t nk_mp);

/* "Caveman" periodic crystal/slab/wire constructor:
 * Given ONLY n_atoms, atomic_Z, atom_xyz, and primitive lattice vectors lat_vec9[9],
 * automatically detects periodicity, runs Gamma-centered R_k + gap-adaptive metal refinement,
 * and constructs a self-consistent Bloch + core-<EDF> periodic crystal handle. */
QTAIM_API qtaim_crystal *qtaim_crystal_from_caveman(
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    const double *lat_vec9);

QTAIM_API int32_t qtaim_crystal_kgrid_info(
    const qtaim_crystal *cr,
    int32_t *dim_periodic_out,
    int32_t *nk_xyz_out3,
    int32_t *n_kpts_total_out,
    double *band_gap_ha_out,
    int32_t *is_metallic_out);

QTAIM_API void           qtaim_crystal_destroy(qtaim_crystal *cr);

QTAIM_API int32_t qtaim_crystal_eval_density_batch(
    qtaim_ctx *ctx,
    const qtaim_crystal *cr,
    qtaim_int n_pts,
    const double *xyz_pts,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out,
    double *lap_out);

/* Verify zero-flux nabla(rho) . n == 0 across crystallographic Wigner-Seitz / mirror faces:
 * writes max |nabla(rho) . n| on {111} and {100} faces into face_flux_out[2]. */
QTAIM_API int32_t qtaim_crystal_verify_ws_zero_flux(
    const qtaim_crystal *cr,
    int32_t n_grid_per_face,
    double *face_flux_out2);

/* Classify torus critical points per primitive cell and verify chi(T^3) = n - b + r - c == 0:
 * writes counts_nbrc_out[4] = {n, b, r, c} and *euler_torus_out = n - b + r - c. */
QTAIM_API int32_t qtaim_crystal_torus_topology(
    const qtaim_crystal *cr,
    int32_t *counts_nbrc_out4,
    int32_t *euler_torus_out);

/* Integrate primitive-cell atomic basins in either QTAIM_SYM_MAXIMAL (48-fold octahedral wedge)
 * or explicit QTAIM_SYM_C1 ("dumb way" full 4*pi rays), reporting honest N(Omega), q, G, K, L:
 * out_atoms_flat[n_basis_atoms * 8] = {Z, N, q, volume, G, K, L, r_bcp_along_bond}
 * summary_out[3] = {N_sum - N_cell_exact, sum_L, max_abs_L}. */
QTAIM_API int32_t qtaim_crystal_integrate_cell_flat(
    qtaim_ctx *ctx,
    const qtaim_crystal *cr,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t sym_mode,
    double *out_atoms_flat,
    double *summary_out3);

/* -------------------------------------------------------------------------
 * 10. G_{4+M_F,4+M_F,0|M_B,M_B} Schwinger-Bader Core, Dyadic <-> Witt
 *     Isomorphism, Auto-Telescoping Compton Horizon, & Sector Plugins
 * ------------------------------------------------------------------------- */
#define QTAIM_GA44_DIM       256
#define QTAIM_PLUGIN_ABI_V1  1u

/* Explicitly tagged 2-body XC / cumulant tiers (CONVENTIONS.md Section 6, Principle 5) */
enum qtaim_xc_tier {
    QTAIM_XC_NONE          = 0, /* Hartree only / 1e exact */
    QTAIM_XC_EXACT_2RDM    = 1, /* Exact inactive + active 2-RDM cumulant (KS/KR-SA-GASSCF, FCI) */
    QTAIM_XC_LOWRANK_MODES = 2, /* Low-rank Cholesky / DF / natural-geminal modes + honest residual */
    QTAIM_XC_KS_DFT        = 3, /* Semilocal/hybrid Kohn-Sham DFT adapter (never conflated with 2-RDM) */
    QTAIM_XC_HF_EXCHANGE   = 4  /* Single-determinant RHF/ROHF/UHF Fock exchange cumulant */
};

/* Auto-telescoping Schwinger-Bader horizon selector (lambda_C = 0 on L_BO; 1/c on L_chem) */
enum qtaim_horizon_mode {
    QTAIM_HORIZON_AUTO    = 0,
    QTAIM_HORIZON_SHARP   = 1, /* Heaviside zero-flux basin (lambda_C = 0) */
    QTAIM_HORIZON_COMPTON = 2  /* Furry Compton POVM + Erf-Maxwell (lambda_C = 1/c) */
};

/* Sector plugin capability flags */
enum qtaim_plugin_caps {
    QTAIM_PCAP_WITT_1RDM      = (1u << 0),
    QTAIM_PCAP_EXACT_2RDM     = (1u << 1),
    QTAIM_PCAP_LOWRANK_MODES  = (1u << 2),
    QTAIM_PCAP_KS_DFT         = (1u << 3),
    QTAIM_PCAP_RELATIVISTIC   = (1u << 4),
    QTAIM_PCAP_NONBO_WEYL     = (1u << 5),
    QTAIM_PCAP_PERIODIC_BLOCH = (1u << 6)
};

/* Fixed 256-blade West-Coast G_{4,4,0} multivector (+1,-1,-1,-1, +1,-1, +1,+1):
 * bitmask b in 0..255 represents canonical ordered wedge product of g_0 .. g_7. */
typedef struct qtaim_mv44 {
    double c[QTAIM_GA44_DIM];
} qtaim_mv44;

typedef struct qtaim_plugin_dso qtaim_plugin_dso;

/* Polynomial-scaling osp(2 M_F | 2 M_B) -> G_{4,4,0} sector plugin vtable */
typedef struct qtaim_sector_plugin {
    uint32_t    abi_version;        /* QTAIM_PLUGIN_ABI_V1 */
    const char *name;               /* e.g. "dirac_4c_krgas", "pyscf_manybody", "cp2k_quickstep" */
    int32_t     m_fermi;            /* M_F fermionic Witt pairs in G_{M_F, M_F, 0} */
    int32_t     m_bose;             /* M_B bosonic Weyl pairs in W_{M_B, M_B} */
    int32_t     xc_tier;            /* enum qtaim_xc_tier */
    int32_t     horizon_mode;       /* enum qtaim_horizon_mode */
    uint32_t    capabilities;       /* bitwise OR of enum qtaim_plugin_caps */
    double      xc_trunc_residual;  /* raw unforced cumulant trace residual for LOWRANK_MODES */
    void       *provider_ctx;

    /* Project osp(2 M_F | 2 M_B) state into a qtaim_wfn* handle (1-RDM + tagged cumulant + <EDF>) */
    int32_t   (*build_wfn)(void *pctx, qtaim_ctx *ctx, qtaim_wfn **wfn_out);

    /* Optional provider-supplied body-frame scalar/current jet. Its field definition and status
     * belong to the provider; this callback alone does not define an all-particle MC-QTAIM Gamma
     * or connect the field to QTAIM critical-point/basin analysis. */
    int32_t   (*eval_osmotic_ga44)(
        void *pctx,
        qtaim_int n_pts,
        const double *xyz_pts,
        double *gamma_osm_out,
        double *grad_gamma_out,
        qtaim_mv44 *mv_current_out);

    /* Optional symplectic Weyl W_{M_B, M_B} bosonic nuclear/phonon/cavity moments {occ, <q>, <p>} */
    int32_t   (*fetch_weyl_moments)(void *pctx, int32_t *n_modes_out, double *moments_out3);

    void      (*destroy)(void *pctx);
} qtaim_sector_plugin;

typedef int32_t (*qtaim_plugin_init_fn)(qtaim_sector_plugin *out_plugin);

/* West-Coast G_{4,4,0} multivector algebra (+1,-1,-1,-1, +1,-1, +1,+1) */
QTAIM_API int32_t qtaim_ga44_metric_sig(int32_t *sig_out8);
QTAIM_API void    qtaim_mv44_zero(qtaim_mv44 *out);
QTAIM_API void    qtaim_mv44_scalar(double s, qtaim_mv44 *out);
QTAIM_API int32_t qtaim_mv44_blade(uint32_t mask, double coeff, qtaim_mv44 *out);
QTAIM_API int32_t qtaim_mv44_gp(const qtaim_mv44 *A, const qtaim_mv44 *B, qtaim_mv44 *out);
QTAIM_API int32_t qtaim_mv44_wedge(const qtaim_mv44 *A, const qtaim_mv44 *B, qtaim_mv44 *out);
QTAIM_API int32_t qtaim_mv44_lcontract(const qtaim_mv44 *A, const qtaim_mv44 *B, qtaim_mv44 *out);
QTAIM_API int32_t qtaim_mv44_reverse(const qtaim_mv44 *A, qtaim_mv44 *out);
QTAIM_API int32_t qtaim_mv44_commutator(const qtaim_mv44 *A, const qtaim_mv44 *B, qtaim_mv44 *out);

/* Conformal G_{1,1,0} null Witt pair (e_o, e_inf) & Bader virial bivector D_vir = e_o ^ e_inf */
QTAIM_API int32_t qtaim_mv44_null_conformal(
    qtaim_mv44 *eo_out,
    qtaim_mv44 *einf_out,
    qtaim_mv44 *dvir_out);

/* Bijective Isomorphism: 3x3 Gibbs Dyadic M[9] <-> G_{3,3,0}^+ Grade-2 Witt Bivector B_M in G_{4,4,0}
 *   B_M = 0.5 * sum_{i,j=1}^3 M_{ij} (w_i ^ w^j),  [B_A, B_B] == B_{[A, B]},  Tr(M) recovered exactly. */
QTAIM_API int32_t qtaim_dyadic3x3_to_witt44(const double *M9, qtaim_mv44 *B_out);
QTAIM_API int32_t qtaim_witt44_to_dyadic3x3(const qtaim_mv44 *B_in, double *M9_out, double *trace_out);

/* Faraday bivector F = E + c I_4 B & Maxwell stress sandwich -F v F / (8 pi) == 3x3 Maxwell dyadic */
QTAIM_API int32_t qtaim_maxwell_faraday_stress44(
    const double *E3,
    const double *B3,
    double c_au,
    qtaim_mv44 *F_out,
    double *lagrangian_em_out,
    double *energy_dens_out,
    double *poynting3_out,
    double *T_dyadic9_out);

/* Origin-covariant charged-basin dipole D_A = d_raw + Q_A e_o under rotor T_{-Y0} = 1 + 0.5 Y0 ^ e_inf */
QTAIM_API int32_t qtaim_covariant_dipole44(
    const double *d_raw3,
    double Q_net,
    const double *shift_Y3,
    qtaim_mv44 *D_orig_out,
    qtaim_mv44 *D_shifted_out,
    double *d_shifted3_out);

/* Madelung-Takabayasi-Hestenes 4c polar spinor decomposition in G_{1,3,0}^+ (zero _Complex):
 * returns the electron-sector density Gamma_e = J^0 = |psi_L|^2 + |psi_S|^2 >= 0. It may vanish
 * at nodes and is not the mass-weighted all-particle MC-QTAIM field. */
QTAIM_API int32_t qtaim_dirac_polar_mth(
    const double *spinor_even8,
    double *gamma_osm_out,
    double *sigma_bar_out,
    double *omega_ps_out,
    double *rho0_out,
    double *beta_yt_out,
    double *current4_out,
    double *rotor_even8_out);

/* Auto-telescoping Compton Erf-Maxwell kernel & Furry POVM skin (lambda_C = 0 -> sharp L_BO Bader) */
QTAIM_API double  qtaim_resolve_horizon_lambda_c(int32_t horizon_mode, uint32_t plugin_caps, double c_au);
QTAIM_API int32_t qtaim_compton_erf_coulomb(double r, double lambda_c, double *phi_out, double *e_rad_out);
QTAIM_API double  qtaim_compton_povm_weight(double s_signed, double mean_curv_H, double lambda_c);

/* Tagged XC metadata & dual static/DSO sector-plugin loaders (dlopen / LoadLibraryA) */
QTAIM_API int32_t qtaim_wfn_set_xc_metadata(qtaim_wfn *wfn, int32_t xc_tier, double trunc_residual, double lambda_c);
QTAIM_API int32_t qtaim_wfn_xc_info(const qtaim_wfn *wfn, int32_t *xc_tier_out, double *trunc_residual_out, double *lambda_c_out);
QTAIM_API qtaim_wfn *qtaim_wfn_from_sector_plugin(qtaim_ctx *ctx, const qtaim_sector_plugin *plugin, int32_t *status_out);
QTAIM_API qtaim_plugin_dso *qtaim_plugin_load_dso(const char *dso_path, const char *init_symbol, qtaim_sector_plugin *plugin_out, int32_t *status_out);
QTAIM_API void    qtaim_plugin_unload_dso(qtaim_plugin_dso *dso, qtaim_sector_plugin *plugin_inout);

/* -------------------------------------------------------------------------
 * 10. 15-Rung L_chem Summit Model for H2+ & HD+ (v1.5.0)
 * ------------------------------------------------------------------------- */
enum qtaim_lchem_rung_flags {
    QTAIM_LCHEM_BO_ONLY     = 0u,
    QTAIM_LCHEM_E_PAR       = (1u << 0),
    QTAIM_LCHEM_E_PERP      = (1u << 1),
    QTAIM_LCHEM_B_STATIC    = (1u << 2),
    QTAIM_LCHEM_E_OMEGA     = (1u << 3),
    QTAIM_LCHEM_MASS_DBOC   = (1u << 4),
    QTAIM_LCHEM_NUCLEI_3B   = (1u << 5),
    QTAIM_LCHEM_FINITE_SIZE = (1u << 6),
    QTAIM_LCHEM_DIRAC       = (1u << 7),
    QTAIM_LCHEM_DIRAC_B     = (1u << 8),
    QTAIM_LCHEM_MOMENTS     = (1u << 9),
    QTAIM_LCHEM_ROT_MAG     = (1u << 10),
    QTAIM_LCHEM_DIRAC_NUC   = (1u << 11),
    QTAIM_LCHEM_MIXED_OPT   = (1u << 12),
    QTAIM_LCHEM_CAVITY      = (1u << 13),
    QTAIM_LCHEM_QED_LAMB    = (1u << 14),
    QTAIM_LCHEM_ALL_MAX     = 0x7FFFu
};

typedef struct qtaim_h2p_lchem_params {
    int32_t  is_hd_plus;     /* 0 = H2+, 1 = HD+ */
    uint32_t rung_flags;     /* bitmask of enum qtaim_lchem_rung_flags */
    int32_t  J_rot;          /* rotational angular momentum J >= 0 */
    double   R_bohr;         /* internuclear distance R > 0.15; QED flag requires R <= 7 bohr */
    double   F_z_au;         /* static axial electric field */
    double   F_x_au;         /* static transverse electric field */
    double   B_z_au;         /* static axial magnetic induction */
    double   omega_au;       /* optical driving frequency */
    double   gamma_damp_au;  /* resonant Lorentzian damping */
    double   lambda_cav_au;  /* Pauli-Fierz cavity coupling strength */
    double   omega_cav_au;   /* quantized cavity mode frequency */
    double   c_au;           /* speed of light (<= 0 uses QTAIM_C_AU) */
} qtaim_h2p_lchem_params;

typedef struct qtaim_h2p_lchem_result {
    double E_BO;
    double alpha_par;
    double alpha_perp;
    double E_DBOC;
    double E_nonBO_shift;
    double N_atom1;
    double N_atom2;
    double z_bcp;
    double rho_bcp;
    double lap_bcp;
    double E_fns;
    double E_Dirac_shift;
    double E_recoil_rel;
    double E_QED_tot; /* fixed-nucleus electronic O(alpha^3) Bethe-log radiative contact term only */
    double E_cavity_PF;
    double E_total_max;
    double E_IQA_atom1;
    double E_IQA_atom2;
    double re_alpha_w;
    double im_alpha_w;
    double beta_zzz;
    double alpha_prime_xy;
    double delta_g_par_ppm;
    double delta_g_perp_ppm;
    double bF_1_MHz;
    double bF_2_MHz;
    double NQCC_D_kHz;
    double g_rot;
    double n_photon;
    double g_super_norm;
} qtaim_h2p_lchem_result;

/* Sign convention of this model: a positive F_z (F_x) draws the electron toward +z (+x), toward atom 2.
 * Populations: the zero-flux surface of the first-order density is followed from the bond critical point and
 * both atoms are integrated independently; N_atom1 + N_atom2 - 1 is not forced.
 * NaN marks what the model cannot supply:
 *  - E_DBOC (MASS_DBOC or NUCLEI_3B): not computed; hence E_total_max;
 *  - HD+ with NUCLEI_3B: the finite-mass g/u asymmetry, hence every quantity that depends on the density;
 *  - F_x and F_z both nonzero: the surface is not one of revolution, so no populations;
 *  - F_x nonzero: no bond-critical-point values;
 *  - an F_z so strong (or R so large) that the first-order density has no bond critical point or no surface
 *    reaching the density tail: no BCP, populations or atomic energies;
 *  - E_IQA_atom1/2: whenever a requested term has no basin partition (transverse field, B^2 diamagnetic,
 *    DBOC, mass-velocity, recoil, rotation, cavity). Otherwise they are the one-electron IQA energies plus
 *    each nucleus' contact terms, and their sum is not forced onto E_total_max.
 * The B-field g-shift anisotropy (DIRAC_B), the rotational g factor (ROT_MAG) and the recoil expression
 * (DIRAC_NUC) contain coefficients with no cited derivation; qtaim_h2p_lchem_diag.empirical_flags marks them. */
typedef struct qtaim_h2p_lchem_diag {
    double   N_residual;        /* N_atom1 + N_atom2 - 1, as computed */
    double   N_error_estimate;  /* embedded error estimate of the surface-direction quadrature */
    double   E_el_atom1;        /* one-electron IQA energy of the density (NaN if F_x != 0) */
    double   E_el_atom2;
    double   E_el_residual;     /* E_el_atom1 + E_el_atom2 - (E_BO - alpha_par F_z^2 / 2); O(F_z^4) */
    double   E_IQA_residual;    /* E_IQA_atom1 + E_IQA_atom2 - E_total_max */
    double   surface_eta_end;   /* eta of the surface at large xi */
    double   surface_xi_frozen; /* beyond this xi (negligible density) eta is held constant */
    uint32_t unsupported_flags; /* requested rungs with outputs returned as NaN */
    uint32_t empirical_flags;   /* requested rungs whose values contain uncited coefficients */
} qtaim_h2p_lchem_diag;

QTAIM_API int32_t qtaim_h2p_lchem_max_diag(
    const qtaim_h2p_lchem_params *params,
    qtaim_h2p_lchem_result *out_res,
    qtaim_h2p_lchem_diag *diag_out /* may be NULL */);

/* out_diag10: the members of qtaim_h2p_lchem_diag in order */
QTAIM_API int32_t qtaim_h2p_lchem_max_diag_flat(
    int32_t is_hd_plus,
    uint32_t rung_flags,
    int32_t J_rot,
    const double *dials9,
    double *out_diag10);

QTAIM_API int32_t qtaim_h2p_lchem_max(
    const qtaim_h2p_lchem_params *params,
    qtaim_h2p_lchem_result *out_res);

QTAIM_API int32_t qtaim_h2p_lchem_max_flat(
    int32_t is_hd_plus,
    uint32_t rung_flags,
    int32_t J_rot,
    const double *dials9,
    double *out_buf30);

#ifdef __cplusplus
}
#endif

#endif /* QTAIM_H */
