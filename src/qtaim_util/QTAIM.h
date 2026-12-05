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
#define QTAIM_VERSION_MINOR 7
#define QTAIM_VERSION_PATCH 1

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

/* Symmetry modes (CONVENTIONS.md Principle 1: Do not compute what you can project). Symmetry shortcuts are off in
 * 1.7.1 until they can be proven: QTAIM_SYM_MAXIMAL is accepted and integrates every atom of a molecule, as
 * QTAIM_SYM_C1 does, and no mirror plane is taken from a wavefunction (see qtaim_integrate_basins_sym). Crystals keep
 * the octant rule only where the cubic group passes the tests of qtaim_crystal_integrate_cell_flat. */
enum qtaim_sym_mode {
    QTAIM_SYM_C1      = 0, /* Explicit "dumb way" C1 reference evaluation */
    QTAIM_SYM_MAXIMAL = 1  /* Maximal point/space-group projection; for molecules the same as QTAIM_SYM_C1 in 1.7.1 */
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
    QTAIM_ERR_CONVERGE  = -6,
    QTAIM_ERR_UNSUPPORTED = -8  /* the data cannot be represented, or do not determine the requested quantity */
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

/* Critical-point record. local_test_passed is a contraction test sampled at 27 points of a small box: it is not an
 * interval enclosure and not a proof of existence, uniqueness or completeness. `certified` is the former name of the
 * same member, deprecated and kept so that existing code compiles; it certifies nothing. The anonymous union needs
 * C11 or C++ (C99 rejects it), and a full positional brace initializer of qtaim_cp now draws -Wmissing-braces. */
typedef struct qtaim_cp {
    double  xyz[3];
    double  rho;
    double  grad_norm;
    double  hess_eig[3];      /* ascending: eig[0] <= eig[1] <= eig[2] */
    double  laplacian;
    double  krawczyk_radius;  /* radius estimate of the sampled test when it passed, else -1 */
    int32_t rank;
    int32_t signature;        /* n_pos - n_neg in {-3, -1, +1, +3} */
    int32_t type;             /* enum qtaim_cp_type */
    union {
        int32_t local_test_passed; /* 1 if the iteration converged and the sampled test passed; not a proof */
        int32_t certified;         /* deprecated name of local_test_passed */
    };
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

/* Zero-_Complex Hermitian eigensolver (H = A_re + i A_im, evals[n] ascending, U_re[n*n], U_im[n*n]). Up to 1.7.0
 * this and qtaim_quat_eig could lose an eigenvalue of a matrix with a repeated or nearly repeated eigenvalue and
 * return QTAIM_OK (see README, Changes in 1.7.1). */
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
 *   prim_lxyz_explicit : nullable [3 * n_prims] explicit (lx, ly, lz) triples, used instead of prim_keith_type
 *   prim_exponents     : [n_prims] Gaussian exponents alpha_p
 *   mo_occ             : [n_mo] spin-summed orbital/channel occupations
 *   mo_prim_coeffs     : [n_mo * n_prims] row-major unnormalized primitive coefficients
 *   rdm1_mo_optional   : nullable [n_mo * n_mo] non-diagonal 1-RDM (e.g. ZVEC_RELAXED / CI_UNRELAXED)
 *   check_unit_mos     : 1 for scalar orthonormal MOs/NOs; 0 for split multi-channel 2c/4c spinor rows
 *                        (with more than one electron such a handle starts at QTAIM_XC_UNAVAILABLE)
 * Angular momentum: a primitive used by an orbital of non-zero occupation is limited to lx + ly + lz <=
 * QTAIM_MAX_ANGULAR_MOMENTUM (6). Primitives of total 7 or 8 are accepted only where every such orbital has a zero
 * coefficient (they serve the integral engine). A negative lx, ly or lz gives QTAIM_ERR_ARG; a total above 8, or
 * above 6 on an occupied orbital, QTAIM_ERR_UNSUPPORTED. With rdm1_mo_optional the condition applies to the natural
 * orbitals computed from it, whose zeros need not stay exact: an empty high primitive may then be refused unless it
 * belongs to the first two or the last orbital.
 * qtaim_wfn_set_cumulant_modes and qtaim_wfn_set_active_2rdm refuse with QTAIM_ERR_UNSUPPORTED any matrix or listed
 * orbital that touches a primitive above 6. Before 1.7.0 such input could overflow the stack. The writers do write a
 * handle with unused primitives of total 7 or 8, and the loader refuses the file.
 * Numbers: every Gaussian exponent must be finite and within [1e-30, 1e30], and every charge, coordinate, occupation,
 * coefficient and 1-RDM element finite, and no coordinate beyond 1e6 bohr; otherwise the result is NULL with
 * QTAIM_ERR_ARG (a file with such a coordinate: QTAIM_ERR_PARSE). The Wolfram mirror and bridge do not apply the
 * 1e6 bohr bound themselves. At most 46340 primitives
 * and orbitals (QTAIM_ERR_RANGE). qtaim_wfn_create_gto applies the same rules to its numbers, takes at most 46340
 * orbitals and AO functions, and returns NULL otherwise.
 * qtaim_wfn_set_edf_primitives and qtaim_wfn_set_cumulant_modes return QTAIM_ERR_ARG for such values and leave the
 * handle as it was. */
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
/* Exchange cumulant -sum_spin |gamma_spin(r1, r2)|^2 of the single determinant fixed by the occupations (and, for
 * handles from a spin-labelled .wfx or qtaim_wfn_from_caveman, the orbital spins): occupations 0 or 2 (within 1e-6), at most one
 * singly occupied orbital without a spin label, or spin-labelled orbitals of occupation 0 or 1. Anything else
 * (fractional occupations, several unlabelled singly occupied orbitals) returns QTAIM_ERR_UNSUPPORTED and leaves
 * the handle at QTAIM_XC_UNAVAILABLE. The orbitals must be orthonormal within each spin; this call does not test it.
 * A handle withheld for a reason the occupations do not show (spin-orbit spinors, spinor channel rows,
 * non-orthonormal orbitals, unreadable pair data in the file) refuses this call as well. A refused call leaves a
 * handle with an exact 2-RDM unchanged. qtaim_wfn_set_1e_exact_cumulant refuses more than one electron.
 * qtaim_wfn_set_cumulant_modes is taken at the caller's word; with n_modes = 0 it asks for Hartree only.
 * While a handle is unavailable, qtaim_wfn_xc_info reports QTAIM_XC_UNAVAILABLE and every IQA request returns
 * QTAIM_ERR_UNSUPPORTED; explicit qtaim_wfn_set_cumulant_modes or qtaim_wfn_set_active_2rdm supply a pair density.
 * A handle from qtaim_wfn_create_gto with more than one electron carries no cumulant (QTAIM_XC_NONE, Hartree only)
 * until one is set. */
QTAIM_API int32_t qtaim_wfn_set_rhf_exchange_cumulant(qtaim_wfn *wfn);

/* Attach correlated active-space 1-RDM & chemist 2-RDM P2[p,q,r,s] (e.g. KS-SA-GASSCF / CASSCF / FCI):
 *   n_inact       : number of doubly-occupied inactive core MOs
 *   inact_mo_idx  : nullable [n_inact] 0-based MO indices (NULL => 0 .. n_inact - 1)
 *   n_act         : number of correlated active MOs
 *   act_mo_idx    : nullable [n_act] 0-based MO indices (NULL => n_inact .. n_inact + n_act - 1)
 *   ref_mo_C      : nullable [n_ref_mo * nao] reference MO matrix if wfn->no_C was rotated to NOs
 *   rdm1_act      : [n_act * n_act] spin-summed active 1-RDM (trace = N_act)
 *   rdm2_act_chem : [n_act^4] chemist (pq|rs) spin-summed active 2-RDM (trace P2[p,p,r,r] = N_act*(N_act-1);
 *                   0.5*N_act*(N_act-1) PV-scaled tensors are auto-detected and normalized)
 * Non-finite matrices, a 2-RDM trace that is neither of the two (to 1e-6 relative), or 2 n_inact + N_act differing
 * from the electron count of the handle by more than 1e-3 are refused with QTAIM_ERR_UNSUPPORTED; a handle without
 * an earlier exact 2-RDM is then unavailable. */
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
 * (detecting and repairing third-party f/g/h shell permutations when present).
 * Files with small-component (four-component) spinor blocks are refused with QTAIM_ERR_UNSUPPORTED: the scalar
 * orbitals hold the large component only. Two-component spinor files load (density and kinetic energy), but unless
 * the Hamiltonian is spin free and the shells are closed (or a spin-free file carries <Active 2-RDMs>) the handle is
 * QTAIM_XC_UNAVAILABLE. So is any file whose occupations, <Molecular Orbital Spin Types>, alpha/beta electron
 * counts and <Active 2-RDMs> do not determine the pair density (see qtaim_wfn_set_rhf_exchange_cumulant); an
 * <Active 2-RDMs> section with values missing, non-finite or inconsistent is such a case.
 * Incomplete one-particle data are refused with QTAIM_ERR_PARSE: a block with too few or too many or non-finite
 * values, a block opened and not closed, a .wfn without END DATA, an extended .wfx without <End of WFX File>, or a
 * handle whose electron count differs from <Number of Electrons> by more than 1e-3. A file without the optional
 * markers that is cut exactly between blocks cannot be recognised. In spin-free X2C files the orbitals give the
 * determinant and its exchange, but G and E_IQA use non-relativistic operators: E_IQA is not the source energy.
 * Known limits: a self-consistent .wfx that stores a density as non-orthonormal rows (for instance a picture-change
 * corrected density) is refused with QTAIM_ERR_PARSE, because the electron count is compared with the sum of the row
 * occupations. In a .wfn the mark of an unavailable pair density is the line after END DATA: a file cut there, or
 * rewritten by a tool that stops at END DATA, loads with exchange if its occupations look like a determinant.
 * Orthonormality is judged to 1e-3. */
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
 * 6. Critical Points, Bond Paths, & 4D Sylvester Inertia
 * ------------------------------------------------------------------------- */
/* Newton refinement of one critical point from seed_xyz, followed by the sampled local test (the "certify" in these
 * two names is historical). Returns QTAIM_OK when the iteration converged (Newton step below 1e-8 bohr). Returns
 * QTAIM_ERR_CONVERGE when it did not; cp_out then holds the last iterate, with local_test_passed = 0 and
 * krawczyk_radius = -1, and its type does not describe a critical point. Other negative values leave cp_out
 * untouched. krawczyk_box_halfwidth <= 0 selects 1e-4 bohr. No threshold is absolute in the density: convergence is
 * judged on the step, rank relative to the largest Hessian eigenvalue (1e-10). */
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

/* -------------------------------------------------------------------------
 * Critical-point search of a molecular density
 *
 * A sampled multistart Newton search (seeds from the geometry, from the points already found, and from a
 * deterministic low-discrepancy sequence in a box about the nuclei), refined in rounds. It carries no completeness
 * guarantee: points can be missed. The Poincare-Hopf sum n - b + r - c of the points found is reported as computed.
 * A sum other than 1 means points are missing (or lie below rho_floor, outside the box, or are degenerate); a sum of
 * 1 does not show that none are missing. The local_test_passed member of qtaim_cp is a contraction test sampled at
 * 27 points of a small box, not an interval proof. The result is the same for every backend and thread count.
 * ------------------------------------------------------------------------- */
enum qtaim_cp_search_flag {
    QTAIM_CPS_PH_MISMATCH        = 1,  /* n - b + r - c != 1 */
    QTAIM_CPS_TRUNCATED          = 2,  /* more points found than max_cps */
    QTAIM_CPS_DEGENERATE_POINTS  = 4,  /* rank < 3 zeros of grad rho were reached; not listed or counted */
    QTAIM_CPS_LOCAL_TEST_FAILED  = 8,  /* some listed points fail the sampled contraction test */
    QTAIM_CPS_STILL_FINDING      = 16, /* the last round still added points */
    QTAIM_CPS_BELOW_FLOOR_ZEROS  = 32, /* zeros of grad rho below rho_floor were reached and discarded */
    QTAIM_CPS_DENSITY_AT_BOX     = 64, /* rho >= rho_floor on a face of the box: points may lie outside it */
    QTAIM_CPS_SOURCE_FAILED      = 128 /* the density callback failed: nothing else in the report is a result */
};

typedef struct qtaim_cp_search_options {
    double  rho_floor;    /* points of lower density are not reported; <= 0 selects 1e-10 */
    double  box_margin;   /* search box margin beyond the nuclei in bohr; <= 0 selects 12 */
    int32_t max_rounds;   /* refinement rounds after the geometric round; <= 0 selects 6 */
    int32_t reserved;     /* set to 0 */
} qtaim_cp_search_options;

typedef struct qtaim_cp_search_report {
    int32_t status_flags;       /* OR of enum qtaim_cp_search_flag */
    int32_t n_found;            /* non-degenerate points found */
    int32_t n_written;          /* points stored in cps_out */
    int32_t counts_nbrc[4];     /* over all n_found points */
    int32_t euler;              /* n - b + r - c of those counts */
    int32_t n_degenerate;       /* distinct degenerate zeros reached; a continuum of them gives many */
    int32_t n_local_test_failed;
    int32_t rounds;             /* refinement rounds run */
    int32_t n_new_last_round;   /* non-degenerate points first reached in the last round */
    int32_t source_status;      /* the callback's status when QTAIM_CPS_SOURCE_FAILED is set, else 0 */
    int64_t n_seeds;            /* Newton iterations started (seeds at or above the floor) */
    int64_t n_unconverged;
    int64_t n_left_region;      /* left the box or fell far below the floor */
    int64_t n_below_floor;      /* converged below the floor and discarded */
    double  rho_floor;
    double  box_lo[3];
    double  box_hi[3];
    double  box_face_rho_max;   /* largest density sampled on a 41 x 41 mesh of each box face */
} qtaim_cp_search_report;

/* A real density seen by the search. eval writes rho at xyz, and for deriv_order 2 also grad[3] and the row-major
 * hess[9] (both NULL for deriv_order 0); it returns QTAIM_OK or a negative status. The values must be finite wherever
 * it is called in the box: a value that is not counts as a failure with QTAIM_ERR_RANGE. A failure ends the search: that
 * status is returned (QTAIM_ERR_ARG for a positive one) and report carries QTAIM_CPS_SOURCE_FAILED, which tells a
 * callback's QTAIM_ERR_RANGE or QTAIM_ERR_CONVERGE apart from the search's own. It is called concurrently, each caller with its own scratch of n_scratch doubles, and must be deterministic.
 * The centres (usually the nuclei, at least one) fix the search box and the geometric seeds. */
typedef int32_t (*qtaim_density_jet_fn)(void *user, const double xyz[3], int32_t deriv_order, double *scratch,
                                        double *rho, double grad[3], double hess[9]);

typedef struct qtaim_density_source {
    qtaim_density_jet_fn eval;
    void           *user;
    qtaim_int       n_scratch;
    int32_t         n_centers;
    int32_t         n_extra_seeds;   /* optional further seeds */
    int32_t         n_mirror_planes; /* optional symmetry planes (r - mirror_point) . n = 0 of the caller, used only for
                                      * seeding; qtaim_search_critical_points takes none from a wavefunction in 1.7.1 */
    int32_t         reserved;        /* set to 0 */
    const double   *center_xyz;      /* [3 * n_centers] */
    const double   *extra_seed_xyz;  /* [3 * n_extra_seeds] */
    const double   *mirror_point;    /* [3] */
    const double   *mirror_normals;  /* [3 * n_mirror_planes], unit vectors */
} qtaim_density_source;

/* As qtaim_search_critical_points, for any density source */
QTAIM_API int32_t qtaim_search_critical_points_source(
    qtaim_ctx *ctx,
    const qtaim_density_source *source,
    const qtaim_cp_search_options *options,
    int32_t max_cps,
    qtaim_cp *cps_out,
    qtaim_cp_search_report *report);

/* options may be NULL. Returns QTAIM_OK, QTAIM_ERR_RANGE if truncated, else QTAIM_ERR_CONVERGE if the Poincare-Hopf
 * sum is not 1; in all three cases cps_out (up to max_cps points, in order of discovery) and report are filled.
 * Past the argument checks report is always written (zeroed first); on any other failure it holds no result, and
 * cps_out is not written. */
QTAIM_API int32_t qtaim_search_critical_points(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    const qtaim_cp_search_options *options,
    int32_t max_cps,
    qtaim_cp *cps_out,
    qtaim_cp_search_report *report);

/* Flat form for foreign-function callers: cps_out14[14 * max_cps] as qtaim_certify_cp_flat; report_out20 =
 * {status_flags, n_found, n_written, n, b, r, c, euler, n_degenerate, n_local_test_failed, rounds, n_new_last_round,
 *  n_seeds, n_unconverged, n_left_region, n_below_floor, rho_floor, box_lo_x, box_hi_x, box_face_rho_max} */
QTAIM_API int32_t qtaim_search_critical_points_flat(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    double rho_floor,
    double box_margin,
    int32_t max_rounds,
    int32_t max_cps,
    double *cps_out14,
    double *report_out20);

/* The search above with default options. Returns the number of points stored (<= max_cps), or a negative status;
 * counts_nbrc_out and euler_out cover all points found. It does not signal a Poincare-Hopf mismatch or truncation
 * through its return value, and discards every other report flag (density at the box, failed local tests, degenerate
 * zeros, still finding): check *euler_out, or call qtaim_search_critical_points. This search costs one to two orders of
 * magnitude more CPU time than that of libqtaim 1.6.0. */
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

/* Inertia of a symmetric n x n matrix (n <= 4) after a diagonal congruence that equilibrates it, which preserves
 * the inertia; with error bounds the decision follows a change of the units of any coordinate, without them it can
 * still depend on those units. inertia_out4 = {n_pos, n_neg, n_zero, n_undetermined}; n_zero counts rows that are exactly zero. Returns QTAIM_OK when n_undetermined is 0, else
 * QTAIM_ERR_CONVERGE with the output filled.
 * err_rowmajor (n x n, >= 0) bounds the error of each entry: a sign is decided only where the equilibrated
 * eigenvalue exceeds the norm of the equilibrated error (tol is not used). With err_rowmajor NULL there is no such
 * bound: eigenvalues within tol (<= 0 selects 1e-10) of zero, relative to the largest equilibrated one, are
 * undetermined, as are rows no larger than 64 machine epsilons of the largest entry. That is a heuristic: noise above
 * that level in an otherwise null direction is taken for curvature. */
QTAIM_API int32_t qtaim_symmetric_inertia(
    int32_t n,
    const double *a_rowmajor,
    const double *err_rowmajor,
    double tol,
    int32_t *inertia_out4);

/* qtaim_symmetric_inertia of a 4 x 4 matrix without error bounds: rank_sig_out = {n_pos + n_neg, n_pos - n_neg}.
 * Returns QTAIM_ERR_CONVERGE, with rank_sig_out filled from the decided eigenvalues, when any is undetermined. */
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
/* The whole-molecule entry points of this section (qtaim_integrate_basins, _sym, _flat, _tol, _zero_ode and
 * _zero_ode_flat) partition space among one attractor per nucleus. They return QTAIM_ERR_CONVERGE, with every output
 * written as for QTAIM_OK, when some basin is not converged (qtaim_basin_report.converged = 0): its angular tolerance
 * was not met, or some ascent ended on a density maximum of 1e-8 or more that belongs to no nucleus (a non-nuclear
 * attractor, or a maximum in the tail of a Gaussian basis; the electrons of its basin are then shared among the nuclei
 * on no topological ground: since 1.7.1 a point whose ascent ends there goes to the atom whose attractor (its density
 * maximum, which for hydrogen lies off the nucleus) is nearest to that point, on every call path, where 1.7.0 took the
 * atom whose attractor is nearest to the maximum, which rounding decides when the maximum
 * lies midway between two, as in Li2), or the capture ball of some nucleus or ghost centre cannot be verified (as at a
 * counterpoise ghost atom without a density maximum; qtaim_integrate_atom_adaptive then reports converged = 0 on every
 * atom, also where its population is not affected). qtaim_integrate_density_basins gives each such non-nuclear maximum that the critical-point search lists
 * its own basin. Before 1.7.0 these calls returned QTAIM_OK in all these cases.
 *
 * Symmetry shortcuts are off in 1.7.1 until they can be proven. QTAIM_SYM_MAXIMAL integrates every atom, as
 * QTAIM_SYM_C1 does, with the same numbers; n_unique_computed_out is the number of atoms, and unfold_full_orbit has
 * no effect because nothing is copied. No basin call of any kind confines its ascents to mirror planes, and no
 * attractor is symmetrised. In 1.6.0 and 1.7.0 a mirror plane, inversion or twofold or threefold axis of the nuclei
 * was accepted once the density agreed at two points near their centre; the basins of one atom could then be copied
 * onto an inequivalent one, and false mirror planes changed the basins in every mode, with QTAIM_OK. */
QTAIM_API int32_t qtaim_integrate_basins_sym(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    int32_t n_theta,
    int32_t n_phi,
    int32_t n_rad,
    int32_t compute_iqa,
    int32_t sym_mode,          /* QTAIM_SYM_MAXIMAL or QTAIM_SYM_C1; the same in 1.7.1 */
    int32_t unfold_full_orbit, /* no effect in 1.7.1: every atom is integrated and written */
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
 * qtaim_basin_report. There is no converged member: qtaim_integrate_basins_tol says it by QTAIM_ERR_CONVERGE. */
typedef struct qtaim_basin_error {
    double  radial_error_N;       /* electrons: sum of |Kronrod - Gauss| over accepted panels */
    double  radial_error_L;       /* hartree, for int (K - G) */
    int64_t n_points;
    int32_t n_unconverged_panels; /* panels accepted at the bisection limit */
} qtaim_basin_error;

/* Achieved errors of one basin integrated adaptively in angle and radius. The estimates are differences between
 * successive rules; they do not bound the error of the surface position (lateral ascent tolerance 3e-7 bohr per
 * step). The segments of a ray are sampled every 0.3 bohr to 8 bohr, then every 30 percent of r (finer near atoms
 * more than 6 bohr from the origin); between samples they are found where two other basins meet and where
 * |grad ln rho| on the ascent has a minimum along the ray. Since 1.7.1 the points on either side of every change of
 * owner are ascended at 3e-7 bohr per step before a crossing is placed between them (1.7.0 kept the owners of its
 * coarser samples there), unless the ray's list of 2048 points fills first, which takes on the order of a hundred
 * changes of owner along one ray: its crossings then stay between owners of the coarser points, and the ray is
 * counted in n_unconverged_panels with converged 0. A segment or gap that neither shows can be missed, and so can a
 * change of surfaces narrower than the meridian scan and the quadrature nodes. Further limits:
 *  - converged does not cover radial panels accepted at the bisection limit; they are counted in
 *    n_unconverged_panels only. Changes of surfaces beyond 24 on one meridian are dropped without a flag.
 *  - L = K - G and the volume have no angular error estimate. On H2O the angular error of L(O) at tol_N 5e-5 was
 *    fifteen times the radial estimate, and volumes converge more slowly than populations.
 *  - A single ray near tangency to an interatomic surface has been seen wrong by up to 4e-4 electron per steradian.
 *  - A missing attractor is detected only where a sampled ascent ends on it, on a maximum of density 1e-8 or more
 *    over 0.5 bohr from every listed one. A listed point that is no maximum is not reliably detected. Where ascents
 *    from its capture ball go to another listed point, every basin of the call gets converged = 0; a point that only
 *    misses its maximum (0.3 bohr in a test) is accepted with converged = 1. Listed beside the maxima, a point in the
 *    vacuum gets no electrons.
 *  - An incomplete attractor list can cost about ten times the complete one before it reports converged = 0, and a
 *    very extended system (a chain of 290 bohr) can run out of ray probes and report converged = 0. */
typedef struct qtaim_basin_report {
    double  radial_error_N;
    double  radial_error_L;
    double  radial_error_E;       /* hartree, for G + V_IQA; 0 without compute_iqa */
    double  angular_error_N;      /* electrons */
    double  angular_error_E;      /* hartree */
    int64_t n_rays;
    int64_t n_points;
    int32_t n_unconverged_panels; /* includes rays with more than 16 segments and rays left unresolved */
    int32_t converged;            /* 1: angular estimates met tol_N (and tol_E) within max_rays, no ray was left
                                   * unresolved (an ascent ending on a maximum of density 1e-8 or more that is not a
                                   * listed attractor, more than 16 segments, or probes exhausted), and every capture
                                   * ball was verified (below) */
} qtaim_basin_report;

/* An ascent that comes within a capture radius of a maximum, 0.12 of the distance to the nearest other one within
 * 0.008 to 0.04 bohr, is taken to be in its basin. Each such ball is checked by ascents from sample points on its
 * sphere and reduced where one of them belongs elsewhere (a saddle inside the ball, as just after a pitchfork);
 * report.converged is 0 for every basin of the call when any ball cannot be verified, as happens at a counterpoise
 * ghost atom or a proton inside the density of a heavy neighbour; the check does not establish that every listed point
 * is a maximum. qtaim_integrate_density_basins also keeps each radius below a tenth of the distance to the nearest
 * listed saddle or minimum.
 *
 * This much reduces, and does not remove, a basin reported converged while too large. Measured on variants of a
 * three-Gaussian model with a small central basin:
 *  - the check is sampled and can miss a saddle where it knows none: saddles 0.036 bohr from the maximum, off every
 *    sample direction and with the other maxima beyond 6 bohr: qtaim_integrate_atom_adaptive (whose check the
 *    whole-molecule calls share) and qtaim_integrate_attractor_basin gave 0.010067 against 0.009175 electron,
 *    converged, estimate 5.6e-6; qtaim_integrate_density_basins gave 0.009188;
 *  - very near a bifurcation, saddles 0.0036 bohr from the maximum: qtaim_integrate_attractor_basin gave 0.003389
 *    against 0.003178 (7 percent), converged;
 *  - saddles 0.0011 bohr from the maximum: qtaim_integrate_attractor_basin and qtaim_integrate_density_basins gave
 *    0.002296 against 0.001005 (2.3 times), converged, and the same at ten times the length scale (saddles 0.011 bohr,
 *    0.002323, attractor basin). The cause of the last two is not established; the capture radius is inside the saddle
 *    distance there.
 * Maxima that are not in the list, and nuclei closer than 0.3 bohr, are not helped by the check.
 *
 * One basin: every segment of every ray from the nucleus that ascends to it. With compute_iqa ownership is followed
 * to 1e4 bohr and a ray still inside there runs to infinity; without it a ray still inside ends once it has left
 * every nucleus by 4 bohr and the density is negligible. The directions are
 * (theta, phi) about a pole towards a neighbouring atom. Each meridian is split at the polar angles where the set of
 * interatomic surfaces met by the ray changes (the ray integral has a square-root onset there) and integrated with
 * adaptive Gauss-Kronrod 7/15 panels; the meridians are integrated over phi with the same rule, adaptively, until
 * the angular estimates meet tol_N electrons and, with compute_iqa, tol_E hartree, or max_rays is reached (0: first
 * mesh only). The angular estimate is the difference |Kronrod - Gauss| in phi plus that of the meridians. n_theta
 * sizes the meridian scan (one interval per 4 points, 8 to 64) and n_phi the first mesh in phi (one sector per 32
 * points, at least 2). Atomic IQA energies cover all of space exactly once: the ascent follows grad ln(rho), which
 * remains defined where rho underflows. qtaim_integrate_basins* use the same rule with tol_N = 5e-5, tol_E = 3e-3
 * and max_rays = 400000 per atom.
 *
 * max_rays limits refinement only: the first mesh is always evaluated in full, and it grows as tol_N falls (a call
 * with max_rays = 1 can take thousands of rays). n_theta and n_phi must be moderate; values near INT32_MAX overflow.
 * QTAIM_OK does not mean converged: this call and qtaim_integrate_attractor_basin return QTAIM_OK with
 * report_out->converged = 0, and say nothing when report_out is NULL. */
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

/* As qtaim_integrate_atom_adaptive without IQA, for the basin of attractor target in a list of the maxima of the
 * density given by the caller (from a critical-point search): attractor_xyz[3 n_attractors]. The maxima need not
 * belong to nuclei. The list must hold them all: an ascent that reaches none is assigned to the nearest one; when
 * it ends on a maximum of density 1e-8 or more that lies over 0.5 bohr from every listed one, the point goes to the
 * listed attractor nearest to the point itself and the report has converged = 0. This includes maxima in the tail of
 * a Gaussian basis, whose basin the one-attractor-per-nucleus entry points thus share among the atoms by distance.
 * Maxima of lower density are not reported. The attractors must be finite,
 * within 1e6 bohr of the origin and 1e-4 bohr apart. An attractor within 0.3 bohr of a nucleus counts as that atom's (its
 * rays start on the nucleus and atom_out carries its charge); otherwise atom_out->nuclear_charge is 0.
 * atom_out->atom_index is target. */
QTAIM_API int32_t qtaim_integrate_attractor_basin(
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
    qtaim_basin_report *report_out /* may be NULL */);

/* Flat form of qtaim_integrate_attractor_basin; atom_out14 and report_out9 as qtaim_integrate_atom_adaptive_flat */
QTAIM_API int32_t qtaim_integrate_attractor_basin_flat(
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
    double *report_out9);

/* -------------------------------------------------------------------------
 * Basins of all density maxima that the critical-point search lists, nuclear or not
 *
 * qtaim_integrate_basins and the other entry points above partition space among one attractor per nucleus: where the
 * density has a non-nuclear maximum of 1e-8 or more (over 0.5 bohr from every attractor), its electrons are shared
 * among the atoms there, each point of its basin going to the atom whose attractor is nearest to that point (the
 * whole-molecule calls of section 8 then return -6 with every output written; qtaim_integrate_atom_adaptive returns
 * QTAIM_OK with converged = 0). The basin of a smaller maximum goes to the attractor nearest to that maximum, and no
 * status shows it. This call searches for the
 * critical points first and integrates one basin per (3,-3) point. The search is sampled and carries no completeness
 * guarantee: a maximum that it misses gets no basin, and its electrons go to others. closure_residual is reported as
 * computed and does not show that; the basins are left unconverged when an ascent ends on such a maximum of density
 * 1e-8 or more over 0.5 bohr from every listed one, which a sampled set of rays need not do. No IQA energies.
 * ------------------------------------------------------------------------- */
enum qtaim_density_basins_flag {
    QTAIM_DBAS_PH_MISMATCH               = 1,  /* the search's n - b + r - c != 1: points are missing */
    QTAIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR = 2,  /* a nucleus of positive charge has no listed maximum within 0.3 bohr */
    QTAIM_DBAS_NUCLEUS_WITH_SEVERAL      = 4,  /* a nucleus has more than one listed maximum within 0.3 bohr */
    QTAIM_DBAS_NO_ROOM                   = 8,  /* more maxima than max_basins */
    QTAIM_DBAS_UNCONVERGED_BASIN         = 16  /* some basin misses its angular tolerance or has unconverged panels */
};

typedef struct qtaim_density_basins_report {
    int32_t status_flags;               /* OR of enum qtaim_density_basins_flag */
    int32_t n_attractors;               /* maxima listed by the search */
    int32_t n_nuclear;                  /* of those, within 0.3 bohr of a nucleus */
    int32_t n_non_nuclear;
    int32_t n_basins;                   /* basins written to basins_out: n_attractors, or 0 on refusal */
    int32_t n_nuclei_without_attractor;
    int32_t n_nuclei_with_several;
    int32_t n_unconverged_basins;
    double  sum_N;                      /* over the basins written */
    double  n_electrons;                /* qtaim_wfn_nelec */
    double  closure_residual;           /* sum_N - n_electrons, as computed (0 when n_basins is 0) */
    double  sum_L;
    double  max_abs_L;
    qtaim_cp_search_report search;      /* of the critical-point search */
} qtaim_density_basins_report;

/* The basins are ordered with the nuclear ones first, in atom order, then the non-nuclear ones in the order the search
 * found them; basins_out[i].atom_index is i, center is the nucleus or the maximum, and nuclear_charge is 0 for a
 * non-nuclear basin. Nuclear and non-nuclear are told apart by the 0.3 bohr rule of qtaim_integrate_attractor_basin.
 * options may be NULL; n_theta, n_phi, tol_N and max_rays apply to every basin.
 *
 * Returns QTAIM_OK; QTAIM_ERR_CONVERGE with the basins written when the Poincare-Hopf sum is not 1 or some basin is
 * not converged (status_flags tells which);
 * QTAIM_ERR_CONVERGE with n_basins = 0 when a nucleus cannot be assigned exactly one maximum or no maximum is listed;
 * QTAIM_ERR_RANGE with n_basins = 0 when max_basins is too small (QTAIM_DBAS_NO_ROOM; n_attractors gives the size)
 * or the search list was truncated; else the status of the search or of the integration, with n_basins = 0.
 * Past the argument checks report is always written (zeroed first). */
QTAIM_API int32_t qtaim_integrate_density_basins(
    qtaim_ctx *ctx,
    const qtaim_wfn *wfn,
    const qtaim_cp_search_options *options,
    int32_t n_theta,
    int32_t n_phi,
    double tol_N,
    int64_t max_rays,
    int32_t max_basins,
    qtaim_atom_result *basins_out,       /* [max_basins] */
    qtaim_basin_report *reports_out,     /* [max_basins], may be NULL */
    qtaim_density_basins_report *report);

/* Flat form with default search options: basins_out14[14 * max_basins] as rows of qtaim_integrate_basins_flat,
 * centers_out3[3 * max_basins], reports_out9[9 * max_basins]; summary_out14 = {status_flags, n_attractors, n_nuclear,
 * n_non_nuclear, n_basins, n_nuclei_without_attractor, n_nuclei_with_several, n_unconverged_basins, sum_N,
 * n_electrons, closure_residual, sum_L, max_abs_L, search.status_flags} */
QTAIM_API int32_t qtaim_integrate_density_basins_flat(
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
    double *summary_out14);

/* One direction (unit vector dir3) from the nucleus of an atom, integrated over all of its in-basin segments, per
 * steradian: out11 = {N, dx, dy, dz, volume, G, K, V_IQA, radial error of N, of K - G, of G + V_IQA}. No flag says
 * that the segments of the ray were left unresolved. */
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
    double  bcp_xyz[3];        /* refined (3,-1) bond critical point */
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
    int32_t mirror_exact;      /* 1 if closed-form mirror disk used, 0 otherwise; always 0 in 1.7.1 */
} qtaim_zero_ode_ias_result;

/* Zero-ODE 2D Chebyshev-Fourier IAS Collocation + Bounded-Ball Gauss-Maxwell Surface Flux:
 * Solves nabla(rho) . n_out == 0 algebraically on S_{cup|other} cap B_{R_ball}(R_cup) via
 * analytical-Hessian Gauss-Newton collocation, closes partial(Omega_cup cap B_{R_ball}) with the analytical
 * spherical cap on S_{R_ball}, and computes Q(Omega_cup) & N(Omega_cup) from 2D Boys-Hermite electric flux
 * (0 ODEs, 0 3D pts). Up to 1.7.0 a symmetric diatomic took the exact mirror disk in 0 iterations once the density
 * agreed at two points; in 1.7.1 the disk is never taken, because that symmetry is not proven.
 * A pair whose bond path does not join its two atoms (a density maximum between the nuclei, as the non-nuclear one
 * midway in Li2, or a third atom on the segment) has no single surface between them. Since 1.7.1 it is refused with
 * QTAIM_ERR_UNSUPPORTED and res_out zeroed: the bond path of the saddle found must end at both atoms; and when the
 * density at the 25 points of the segment that the bond point is sought on has two minima or more, the pair is
 * refused before any saddle is chosen (25 points can miss a narrow maximum; the bond path then decides). Where the
 * search for a bond saddle runs and finds none, as for the para carbons of benzene, the status is QTAIM_ERR_CONVERGE
 * (-6) instead (1.7.0 answered those from the ring point). 1.7.0 gave Li2 the mirror disk with QTAIM_OK. */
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
 *   - Rock-Salt LiH (Fm-3m, space group 225, a_bohr ~ 7.716): Li(4a) + H(4b) ionic crystal.
 * a_bohr is used as given. Since 1.7.1 they return NULL for an a_bohr that is not a positive finite number, and where
 * the lattice sums of the model would be cut short: when a lattice vector within 22 bohr lies outside the index box
 * |i|, |j|, |k| <= 5 of the primitive vectors, or when more than 512 lie within 22 bohr (the most images the density
 * keeps at a point). That is a_bohr <= 5.728312 for BCC Li and a_bohr <= 7.137742 for rock-salt LiH. 1.6.0 and 1.7.0
 * built the default cell (6.597 or 7.716 bohr) in place of an a_bohr of at most 2 (BCC) or 3 (rock salt), cut these
 * sums short above that up to 5.185449 (BCC) and 6.350852 bohr (rock salt), and could return wrong numbers there with
 * QTAIM_OK. */
QTAIM_API qtaim_crystal *qtaim_crystal_create_bcc_li(double a_bohr, int32_t nk_mp);
QTAIM_API qtaim_crystal *qtaim_crystal_create_rocksalt_lih(double a_bohr, int32_t nk_mp);

/* "Caveman" crystal constructor: given n_atoms, atomic_Z, atom_xyz and primitive lattice vectors lat_vec9[9], it
 * returns one of the two models above, BCC Li for one atom and rock-salt LiH otherwise (the atoms and the shape of the
 * cell are not used), on the automatic k grid, with a_bohr = cbrt(2 V) or cbrt(4 V) from the cell volume V, and NULL
 * where that model refuses it. A lattice of zero volume (a slab or a wire) is refused; 1.6.0 and 1.7.0 built the
 * default cell for it and for volumes up to 4 bohr^3 (one atom) or 6.75 bohr^3 (more atoms). */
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
 * writes counts_nbrc_out[4] = {n, b, r, c} and *euler_torus_out = n - b + r - c. The sites and multiplicities are
 * those of a cubic density. They are used only where the cubic group maps the lattice, every atom (modulo the lattice)
 * and the set of k points with its weights and band occupations onto themselves, in a cell whose lattice sums are
 * not cut short (the constructors refuse those); otherwise QTAIM_ERR_UNSUPPORTED, with nothing written, as for a
 * rock-salt cell with an even number of grid points per axis, or a metal whose band occupations at a k point and at
 * its images differ by more than 1e-9 (an odd automatic grid does not rule that out). */
QTAIM_API int32_t qtaim_crystal_torus_topology(
    const qtaim_crystal *cr,
    int32_t *counts_nbrc_out4,
    int32_t *euler_torus_out);

/* Integrate primitive-cell atomic basins in either QTAIM_SYM_MAXIMAL (one octant times eight)
 * or explicit QTAIM_SYM_C1 ("dumb way" full 4*pi rays), reporting honest N(Omega), q, G, K, L:
 * out_atoms_flat[n_basis_atoms * 8] = {Z, N, q, volume, G, K, L, r_bcp_along_bond}
 * summary_out[3] = {N_sum - N_cell_exact, sum_L, max_abs_L}. QTAIM_SYM_MAXIMAL uses the octants only where the
 * cubic group passes the tests of qtaim_crystal_torus_topology; otherwise it integrates as QTAIM_SYM_C1, and
 * r_bcp_along_bond, which rests on that group, is NaN in both modes. */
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
    QTAIM_XC_HF_EXCHANGE   = 4, /* Single-determinant RHF/ROHF/UHF Fock exchange cumulant */
    QTAIM_XC_UNAVAILABLE   = 5  /* The data do not determine the pair density: IQA requests return QTAIM_ERR_UNSUPPORTED */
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
