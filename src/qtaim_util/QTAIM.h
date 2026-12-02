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
#define QTAIM_VERSION_MINOR 4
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
 * 1e/2e integrals, solves RHF/ROHF SCF (exact 1e for N_e = 1), and returns qtaim_wfn*. */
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

/* Zero-ODE 3D Monotone Lyapunov DAG Basin Classifier & Punctured-Maxwell IQA Integrator:
 * Evaluates (rho, grad_rho, G, K) ONCE per multi-center Becke-Bragg-Slater vertex, sorts vertices
 * in strictly decreasing order of rho(r_p), seeds certified (3,-3) attractors, and assigns basin
 * ownership in one algebraic upwind DAG sweep respecting interatomic mirror zero-flux planes. */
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

    /* Optional direct G_{4,4,0} body-frame osmotic scalar Gamma_chem(y) > 0 & 4-current/Faraday jet */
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
 * proves Gamma_e = J^0 = |psi_L|^2 + |psi_S|^2 > 0 even at the beta = pi/2 Klein horizon (sigma = 0). */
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

#ifdef __cplusplus
}
#endif

#endif /* QTAIM_H */
